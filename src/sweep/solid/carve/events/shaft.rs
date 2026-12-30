//! Control hulls for a finite face. A loft's end spans can continue
//! far beyond either trim. In a nonperiodic coordinate the extremes
//! of a bounded parameter region lie on its boundary. Bound every
//! boundary image before omitting any end spans.
use crate::{
    geom::{NurbsSurface, Surface},
    math::Vec3,
    numeric::iv::{Iv, Iv3},
    sweep::Motion,
    tol,
    topo::{Brep, FaceId, PCurve},
};

include!("spiral.rs");
include!("reader.rs");
include!("feet.rs");
include!("collar.rs");

fn bounded(v: Iv) -> bool {
    v.lo.is_finite() && v.hi.is_finite() && v.lo <= v.hi
}

// A projected trim shared with a plane lies in its distance band.
// Keep *every* span whose control hull can enter that band, including
// distant parameter images. This is the convex hull property of
// positive-weight splines (Piegl and Tiller, The NURBS Book, ch. 4).
pub(super) fn finite_strip(
    body: &Brep,
    face: FaceId,
    along_v: bool,
) -> Option<(Iv, std::ops::Range<usize>)> {
    let f = body.face(face);
    let Surface::Nurbs(n) = &f.surface else {
        return None;
    };
    let (knots, p, count, period) = if along_v {
        (n.knots().1, n.degrees().1, n.counts().1, n.v_period())
    } else {
        (n.knots().0, n.degrees().0, n.counts().0, n.u_period())
    };
    if period.is_some() {
        return None;
    }
    let mut band: Option<Iv> = None;
    let mut planes = Vec::new();
    for &lp in &f.loops {
        for &id in &body.lp(lp).coedges {
            let co = body.coedge(id);
            let axis = |v: crate::math::Vec2| if along_v { v.y } else { v.x };
            let range = match &co.pcurve {
                PCurve::Affine { origin, dir } => {
                    let (a, b) = body.edge(co.edge).range;
                    Iv::point(axis(*origin)).add(Iv::new(a, b).scale(axis(*dir)))
                }
                PCurve::Spline { uv } => uv
                    .control_points()
                    .iter()
                    .map(|v| Iv::point(if along_v { v.y } else { v.x }))
                    .reduce(Iv::hull)?,
                PCurve::Projected { .. } => {
                    let other = body.partner(id)?;
                    let mate = body.lp(body.coedge(other).lp).face;
                    let Surface::Plane(plane) = &body.face(mate).surface else {
                        return None;
                    };
                    planes.push(plane.frame);
                    continue;
                }
            };
            if !bounded(range) {
                return None;
            }
            band = Some(band.map_or(range, |b| b.hull(range)));
        }
    }
    let spans = || (p..count).filter(|&i| knots[i] < knots[i + 1]);
    for plane in planes {
        let normal = Iv3::point(plane.z);
        let origin = Iv3::point(plane.origin);
        // The common edge may be LINEAR from each face.
        let limit = Iv::point(normal.mag()).scale(2. * tol::LINEAR).hi;
        let mut image: Option<Iv> = None;
        for i in spans() {
            let h = controls(n, along_v, i - p..i + 1)
                .map(|p| normal.dot(Iv3::point(p).sub(origin)))
                .reduce(Iv::hull)?;
            if !bounded(h) || !limit.is_finite() {
                return None;
            }
            if h.mig() <= limit {
                let span = Iv::new(knots[i], knots[i + 1]);
                image = Some(image.map_or(span, |b| b.hull(span)));
            }
        }
        let range = image?;
        band = Some(band.map_or(range, |b| b.hull(range)));
    }
    let band = band?;
    let mut kept = spans().filter(|&i| knots[i] <= band.hi && knots[i + 1] >= band.lo);
    let first = kept.next()?;
    let last = kept.next_back().unwrap_or(first);
    Some((band, first - p..last + 1))
}

// Clip a ruled wall by two shaft-normal planes. If axial advance
// is positive along both extended rails, each section is a single
// graph over the ruling parameter. Its cap curves cannot reverse
// between their two affine trims.
struct Wall<'a> {
    surface: &'a NurbsSurface,
    along_v: bool,
    ends: Iv,
    across: Iv,
    domain: Iv,
    advance: Iv,
    speed: f64,
    section_speed: f64,
}

impl<'a> Wall<'a> {
    fn of(body: &'a Brep, face: FaceId) -> Option<Self> {
        let f = body.face(face);
        let Surface::Nurbs(n) = &f.surface else {
            return None;
        };
        if n.weights().is_some() || n.u_period().is_some() || n.v_period().is_some() {
            return None;
        }
        let (u, v) = n.counts();
        let (ku, kv) = n.knots();
        let (p, q) = n.degrees();
        let (along_v, k, degree, count) = match (u, v, p, q) {
            (2, _, 1, _) => (true, kv, q, v),
            (_, 2, _, 1) => (false, ku, p, u),
            _ => return None,
        };
        let mut ends = Vec::new();
        let mut sides = Vec::new();
        let [lp] = f.loops.as_slice() else {
            return None;
        };
        let mut previous = None;
        for &id in &body.lp(*lp).coedges {
            let co = body.coedge(id);
            let across = |p: crate::math::Vec2| if along_v { p.x } else { p.y };
            let cap = match &co.pcurve {
                PCurve::Projected { .. } => {
                    let other = body.partner(id)?;
                    let mate = body.lp(body.coedge(other).lp).face;
                    let Surface::Plane(p) = &body.face(mate).surface else {
                        return None;
                    };
                    if p.frame.z != Vec3::X && p.frame.z != -Vec3::X {
                        return None;
                    }
                    ends.push(p.frame.origin.x);
                    true
                }
                PCurve::Affine { origin, dir }
                    if across(*dir) == 0. && *dir != crate::math::Vec2::ZERO =>
                {
                    sides.push(across(*origin));
                    false
                }
                _ => return None,
            };
            if previous.replace(cap) == Some(cap) {
                return None;
            }
        }
        let [l, h] = ends[..] else { return None };
        let [a, b] = sides[..] else { return None };
        let ends = Iv::new(l, h);
        let across = Iv::new(a, b);
        let transverse = if along_v { n.domain().0 } else { n.domain().1 };
        if !(l != h && a != b && transverse.0 <= across.lo && across.hi <= transverse.1) {
            return None;
        }
        let (_, strip) = finite_strip(body, face, along_v)?;
        let first = strip.start + degree;
        let last = strip.end - 1;
        let point = |i: usize, j: usize| {
            Iv3::point(n.control_points()[if along_v { j * count + i } else { 2 * i + j }])
        };
        let mut advance: Option<Iv> = None;
        let mut speed = 0_f64;
        let mut ruling = 0_f64;
        let mut drift = 0_f64;
        for i in strip.clone() {
            let chord = point(i, 1).sub(point(i, 0));
            if !chord.mag().is_finite() {
                return None;
            }
            ruling = ruling.max(chord.mag());
            drift = drift.max(chord.0[0].mag());
        }
        for i in strip.start..last {
            // A fully repeated knot would make this denominator zero.
            let span = Iv::point(k[i + degree + 1]).sub(Iv::point(k[i + 1]));
            for j in [0, 1] {
                let d = point(i + 1, j)
                    .sub(point(i, j))
                    .scale(Iv::point(degree as f64).div(span)?);
                if !d.0.into_iter().all(bounded) || d.0[0].lo <= 0. || !d.mag().is_finite() {
                    return None;
                }
                speed = speed.max(d.mag());
                advance = Some(advance.map_or(d.0[0], |v| v.hull(d.0[0])));
            }
        }
        let domain = Iv::new(k[first], k[last + 1]);
        // Evaluate the actual end spans by interval de Boor; their
        // control hulls alone can straddle the plane beyond the span.
        for j in [0, 1] {
            let at = |i: usize, t: f64| -> Option<Iv> {
                Some(Self::rail(k, degree, i, t, |r| point(r, j))?.0[0])
            };
            let guard = ends.spread(2. * tol::LINEAR);
            if !(at(first, domain.lo)?.hi < guard.lo && at(last, domain.hi)?.lo > guard.hi) {
                return None;
            }
        }
        // Along a plane section dt/du = -X_u/X_t. The transverse
        // derivative is a convex sum of ruling chords divided by
        // the parameter width, including at longitudinal knots.
        let advance = advance?;
        let section_speed = Iv::point(ruling)
            .add(Iv::point(drift).div(advance)?.scale(speed))
            .div(Iv::point(transverse.1).sub(Iv::point(transverse.0)))?
            .hi;
        if !section_speed.is_finite() {
            return None;
        }
        Some(Self {
            surface: n,
            along_v,
            ends,
            across,
            domain,
            advance,
            speed,
            section_speed,
        })
    }

    // Interval de Boor evaluation (Piegl and Tiller, ch. 2).
    fn rail(
        k: &[f64],
        degree: usize,
        i: usize,
        t: f64,
        point: impl Fn(usize) -> Iv3,
    ) -> Option<Iv3> {
        let mut row: Vec<_> = (i - degree..=i).map(point).collect();
        for level in 1..=degree {
            for m in (level..=degree).rev() {
                let left = Iv::point(k[i + m - degree]);
                let right = Iv::point(k[i + m + 1 - level]);
                let u = Iv::point(t).sub(left).div(right.sub(left))?;
                row[m] = row[m - 1].scale(Iv::point(1.).sub(u)).add(row[m].scale(u));
            }
        }
        row[degree]
            .0
            .into_iter()
            .all(bounded)
            .then_some(row[degree])
    }

    // Actual surface on the plane X=x, with a spatial error bound.
    // A floating Newton step proposes a parameter. Positive axial
    // advance converts its interval residual to a parameter error
    // even when the section falls on a neighbouring knot span.
    fn section(&self, x: f64, side: f64, limit: f64) -> Option<(Vec3, f64)> {
        if !(self.ends.lo <= x
            && x <= self.ends.hi
            && self.across.lo <= side
            && side <= self.across.hi
            && limit.is_finite()
            && limit > 0.)
        {
            return None;
        }
        let n = self.surface;
        let (k, p, short, count) = if self.along_v {
            (n.knots().1, n.degrees().1, n.domain().0, n.counts().1)
        } else {
            (n.knots().0, n.degrees().0, n.domain().1, n.counts().0)
        };
        let s = Iv::point(side)
            .sub(Iv::point(short.0))
            .div(Iv::point(short.1).sub(Iv::point(short.0)))?;
        let mut t = self.domain.mid();
        let mut bracket = self.domain;
        for _ in 0..f64::MANTISSA_DIGITS {
            let (a, d) = if self.along_v {
                let (a, _, d) = n.d1(side, t);
                (a, d)
            } else {
                let (a, d, _) = n.d1(t, side);
                (a, d)
            };
            let i = k
                .partition_point(|&v| v <= t)
                .checked_sub(1)?
                .min(count - 1);
            if i < p || k[i] >= k[i + 1] {
                return None;
            }
            let at = Self::rail(k, p, i, t, |r| {
                let point = |j: usize| {
                    Iv3::point(
                        n.control_points()[if self.along_v {
                            j * count + r
                        } else {
                            2 * r + j
                        }],
                    )
                };
                point(0).scale(Iv::point(1.).sub(s)).add(point(1).scale(s))
            })?;
            let offset = Iv::point(x).sub(at.0[0]).div(self.advance)?;
            let error = Iv::point(at.sub(Iv3::point(a)).mag())
                .add(Iv::point(offset.mag()).scale(self.speed))
                .hi;
            if error <= limit && a.is_finite() {
                return Some((a, error));
            }
            bracket = bracket.meet(Iv::point(t).add(offset))?;
            let next = t + (x - a.x) / d.x;
            t = if bracket.lo < next && next < bracket.hi {
                next
            } else {
                bracket.mid()
            };
            if !(self.domain.lo < t && t < self.domain.hi) {
                return None;
            }
        }
        None
    }

    // All possible intersections with a circle coaxial with the
    // shaft. Each survivor is a box in the original ruling parameter.
    // Retain distinct images; even a whole circular side may survive.
    // These boxes bound candidates, not the number of roots.
    fn circle(&self, center: Vec3, radius: f64, band: f64, budget: usize) -> Option<Vec<Iv>> {
        if !center.is_finite()
            || !radius.is_finite()
            || radius < 0.
            || !band.is_finite()
            || band <= 0.
        {
            return None;
        }
        let mut pending = vec![self.across];
        let mut found: Vec<Iv> = Vec::new();
        let mut left = budget;
        while let Some(s) = pending.pop() {
            left = left.checked_sub(1)?;
            let m = s.mid();
            let (p, error) = self.section(center.x, m, band)?;
            let [_, y, z] = Iv3::point(p).sub(Iv3::point(center)).0;
            let mut d = y.sqr().add(z.sqr());
            d.lo = d.lo.max(0.);
            let offset = d.sqrt()?.sub(Iv::point(radius));
            let travel = s.sub(Iv::point(m)).scale(self.section_speed).mag();
            if !bounded(offset) || !travel.is_finite() {
                return None;
            }
            if offset.mig()
                > Iv::point(band)
                    .add(Iv::point(error))
                    .add(Iv::point(travel))
                    .hi
            {
                continue;
            }
            if travel > band && s.lo < m && m < s.hi {
                pending.extend([Iv::new(m, s.hi), Iv::new(s.lo, m)]);
            } else if let Some(last) = found.last_mut()
                && last.hi == s.lo
            {
                last.hi = s.hi;
            } else {
                found.push(s);
            }
        }
        Some(found)
    }
}

// In the frame with the table on Z and the shaft through (0,y,z)
// parallel to X. A support r <= intercept + slope*x stays unchanged
// through any shaft turn. The slope is a proposal only: convexity of
// r-slope*x bounds it on each positive-weight control hull and each
// planar cap by the values along its boundary.
pub(super) struct Support {
    y: f64,
    z: f64,
    slope: f64,
    intercept: f64,
}

impl Support {
    pub(super) fn of(body: &Brep, axis: Vec3, slope: f64) -> Option<Self> {
        if axis.x != 0. || ![axis.y, axis.z, slope].into_iter().all(f64::is_finite) {
            return None;
        }
        let mut intercept = f64::NEG_INFINITY;
        for face in body.face_ids() {
            let f = body.face(face);
            match &f.surface {
                Surface::Nurbs(n) => {
                    let along_v = n.counts().1 > n.counts().0;
                    let (_, strip) = finite_strip(body, face, along_v)?;
                    for p in controls(n, along_v, strip) {
                        let [x, y, z] = Iv3::point(p).sub(Iv3::point(axis)).0;
                        let mut d = y.sqr().add(z.sqr());
                        d.lo = d.lo.max(0.);
                        let bound = d.sqrt()?.sub(x.scale(slope));
                        if !bounded(bound) {
                            return None;
                        }
                        intercept = intercept.max(bound.hi);
                    }
                }
                Surface::Cylinder(c)
                    if slope == 0.
                        && c.frame.origin == axis
                        && (c.frame.z == Vec3::X || c.frame.z == -Vec3::X) =>
                {
                    intercept = intercept.max(c.radius);
                }
                Surface::Plane(p) if p.frame.z == Vec3::X || p.frame.z == -Vec3::X => {
                    for &lp in &f.loops {
                        for &id in &body.lp(lp).coedges {
                            let other = body.partner(id)?;
                            let mate = body.lp(body.coedge(other).lp).face;
                            if matches!(body.face(mate).surface, Surface::Plane(_)) {
                                return None;
                            }
                        }
                    }
                }
                _ => return None,
            }
        }
        // Transfer the two edge tolerances through the Lipschitz
        // constant of the radial support function.
        let error = Iv::point(slope)
            .sqr()
            .add(Iv::point(1.))
            .sqrt()?
            .scale(2. * tol::LINEAR);
        let intercept = Iv::point(intercept).add(error).hi;
        intercept.is_finite().then_some(Self {
            y: axis.y,
            z: axis.z,
            slope,
            intercept,
        })
    }

    // Undo any table turn: x²+y² and height stay fixed. At a given
    // shaft coordinate this bounds both images of y in the blank.
    pub(super) fn gap(&self, along: Iv, radii: Iv, height: Iv) -> Option<f64> {
        if ![along, radii, height].into_iter().all(bounded) || radii.lo < 0. {
            return None;
        }
        let x = along.spread(tol::LINEAR);
        let mut y2 = radii.sqr().sub(x.sqr());
        if !bounded(y2) {
            return None;
        }
        if y2.hi < 0. {
            return Some(f64::INFINITY);
        }
        y2.lo = y2.lo.max(0.);
        let y = y2.sqrt()?.sub(Iv::point(self.y.abs()));
        let z = height.sub(Iv::point(self.z));
        let mut d = y.sqr().add(z.sqr());
        d.lo = d.lo.max(0.);
        let gap = d
            .sqrt()?
            .sub(Iv::point(self.intercept).add(x.scale(self.slope)));
        bounded(gap).then_some(gap.lo)
    }

    // Contact intervals for a stationary ball. Back through the
    // second turn the centre moves on a circle. Back through the
    // first, its shaft coordinate and radius are unchanged. Split
    // only ambiguous intervals, stopping when the circle travels
    // at most the ball radius. A stop retains the whole interval.
    fn possible(
        &self,
        motion: &Motion,
        center: Vec3,
        radius: f64,
        budget: usize,
    ) -> Option<Vec<Iv>> {
        let Motion::Then(first, second) = motion else {
            return None;
        };
        let Motion::Turn { axis, origin, .. } = **first else {
            return None;
        };
        if (axis != Vec3::X && axis != -Vec3::X) || origin.y != self.y || origin.z != self.z {
            return None;
        }
        let Motion::Turn {
            axis,
            origin,
            from,
            to,
        } = **second
        else {
            return None;
        };
        if axis != Vec3::Z || origin.x != 0. || origin.y != 0. || !radius.is_finite() || radius < 0.
        {
            return None;
        }
        let [a, b, c] = Iv3::point(center).0;
        let start = Iv::point(from);
        let travel = Iv::point(to).sub(start);
        let speed = Iv::point(Iv3([a, b, Iv::ZERO]).mag()).mul(travel).mag();
        let reach = Iv::point(radius).add(Iv::point(tol::LINEAR));
        let margin = Iv::point(self.slope)
            .sqr()
            .add(Iv::point(1.))
            .sqrt()?
            .mul(reach);
        let z = c.sub(Iv::point(self.z));
        let mut pending = vec![Iv::new(0., 1.)];
        let mut out: Vec<Iv> = vec![];
        let mut left = budget;
        while let Some(t) = pending.pop() {
            left = left.checked_sub(1)?;
            let alpha = start.add(travel.mul(t));
            if !bounded(alpha) {
                return None;
            }
            let (sin, cos) = (alpha.sin(), alpha.cos());
            let x = a.mul(cos).add(b.mul(sin));
            let y = b.mul(cos).sub(a.mul(sin)).sub(Iv::point(self.y));
            let mut d = y.sqr().add(z.sqr());
            d.lo = d.lo.max(0.);
            let gap = d
                .sqrt()?
                .sub(x.scale(self.slope))
                .sub(Iv::point(self.intercept))
                .sub(margin);
            if !bounded(gap) {
                return None;
            }
            if gap.lo > 0. {
                continue;
            }
            let m = t.mid();
            if gap.hi > 0.
                && t.lo < m
                && m < t.hi
                && Iv::point(t.hi).sub(Iv::point(t.lo)).scale(speed).hi > reach.lo
            {
                pending.extend([Iv::new(m, t.hi), Iv::new(t.lo, m)]);
            } else if let Some(last) = out.last_mut()
                && last.hi == t.lo
            {
                last.hi = t.hi;
            } else {
                out.push(t);
            }
        }
        Some(out)
    }
}

#[test]
fn a_spinning_cap_can_miss_both_sides_of_an_annulus() {
    let axis = Vec3::new(0., -3., 0.);
    let frame = crate::math::Frame::new(axis, Vec3::X, Vec3::Y).unwrap();
    let b = crate::primitive::cylinder(&frame, 1., 2., "round").unwrap();
    let support = Support::of(&b, axis, 0.).unwrap();
    let radii = Iv::new(5., 6.);
    let gap = |x, h| support.gap(Iv::point(x), radii, Iv::point(h)).unwrap();
    assert!(gap(0., 0.) > tol::LINEAR);
    assert!(gap(4., 0.) <= 0.);
    assert!(gap(4., 1.) <= 0.);
    assert!(gap(4., 2.) > tol::LINEAR);
    assert!(gap(6., 0.) > tol::LINEAR);
    let motion = Motion::Then(
        Box::new(Motion::Turn {
            axis: Vec3::X,
            origin: axis,
            from: 0.,
            to: 1.,
        }),
        Box::new(Motion::Turn {
            axis: Vec3::Z,
            origin: Vec3::ZERO,
            from: 0.,
            to: std::f64::consts::TAU,
        }),
    );
    let p = axis + Vec3::X;
    let times = support
        .possible(&motion, p, 0.25, super::super::MOST)
        .unwrap();
    assert_eq!(times.first().unwrap().lo, 0.);
    assert_eq!(times.last().unwrap().hi, 1.);
    assert!(times.iter().all(|t| t.meet(Iv::point(0.5)).is_none()));
    assert_eq!(support.possible(&motion, p, 0.25, 0), None);
}

pub(super) fn controls(
    n: &NurbsSurface,
    along_v: bool,
    range: std::ops::Range<usize>,
) -> impl Iterator<Item = crate::math::Vec3> + '_ {
    let (nu, nv) = n.counts();
    let (u, v) = if along_v {
        (0..nu, range)
    } else {
        (range, 0..nv)
    };
    u.flat_map(move |i| {
        n.control_points()[i * nv + v.start..i * nv + v.end]
            .iter()
            .copied()
    })
}

#[test]
fn a_clipped_screw_keeps_both_projected_end_images() {
    use crate::{
        boolean,
        math::{Frame, Vec2},
        primitive,
        profile::Profile,
        sweep::{Helix, helix},
    };
    let axis = Vec3::new(0., 6., 0.);
    let plane = Frame::new(axis, Vec3::Z, Vec3::X).unwrap();
    let profile = Profile::rect(Vec2::new(0., 1.5), 0.75, 1.);
    let screw = Helix {
        origin: axis,
        axis: Vec3::X,
        rise: 1.,
        sign: 1.,
    };
    let tool = helix(&profile, &plane, &screw, std::f64::consts::TAU, "strip").unwrap();
    let base = Frame::new(Vec3::new(2., 3., -3.), Vec3::Z, Vec3::X).unwrap();
    let slab = primitive::block(&base, Vec3::new(2., 6., 6.), "stock").unwrap();
    let cut = boolean::intersection(&tool, &slab).unwrap();
    let mut strips = 0;
    for id in cut.face_ids() {
        if let Surface::Nurbs(n) = &cut.face(id).surface {
            let (band, range) = finite_strip(&cut, id, false).unwrap();
            let wall = Wall::of(&cut, id).unwrap();
            assert!(!wall.along_v && std::ptr::eq(wall.surface, n.as_ref()));
            assert_eq!(wall.ends, Iv::new(2., 4.));
            assert!(wall.domain.lo <= band.lo && wall.domain.hi >= band.hi);
            assert!(wall.advance.lo > 0. && wall.advance.hi < 2.);
            assert!(wall.section(1., 0., tol::LINEAR).is_none());
            for x in [2., 3., 4.] {
                let (p, error) = wall.section(x, 0.5, tol::LINEAR).unwrap();
                assert!((p.x - x).abs() <= error);
                assert!(((p.y - axis.y).hypot(p.z) - 1.5).abs() <= error + tol::LINEAR);
                let arcs =
                    |radius, budget| wall.circle(axis + Vec3::X * x, radius, tol::LINEAR, budget);
                let hit = arcs(1.5, super::super::MOST).unwrap();
                assert_eq!(hit.len(), 1);
                assert!(hit[0].lo < 0.5 && 0.5 < hit[0].hi);
                assert!(arcs(3., super::super::MOST).unwrap().is_empty());
                assert!(arcs(1.5, 1).is_none());
            }
            // Axial advance equals the angle plus the initial x.
            let (_, (v, _)) = n.domain();
            let start = n.eval(0., v).x;
            // The initial rectangle lies on the positive y side of
            // the shaft. Each corner gives (radius offset, x - angle).
            let corners = [[-0.5, -0.375], [-0.5, 0.375], [0.5, 0.375], [0.5, -0.375]];
            let read = |corners, rise| wall.candidate(axis, 1.5, 0., rise, corners, tol::LINEAR);
            let matched = read(corners, 1.).unwrap();
            let index = matched.index;
            assert_eq!(index, if start > 0. { 1 } else { 3 });
            assert!(matched.reach < tol::LINEAR);
            assert!(matched.foot_bound(&wall, tol::LINEAR).is_none());
            assert!(matched.foot_bound(&wall, 0.).unwrap() < tol::LINEAR);
            assert!(read(corners, 2.).is_none());
            let mut shifted = corners;
            for corner in &mut shifted {
                corner[1] += tol::LINEAR.sqrt();
            }
            assert!(read(shifted, 1.).is_none());
            let mut reversed = corners;
            reversed.reverse();
            assert_eq!(read(reversed, 1.).unwrap().index, index);
            assert!(band.lo <= 2. - start && band.hi >= 4. - start);
            assert!(range.start > 0 && range.end < n.counts().0);
            strips += 1;
        }
    }
    assert_eq!(strips, 2);
    let bound = Support::of(&cut, axis, 0.).unwrap();
    assert!(bound.intercept >= 2. && bound.intercept < 3.);
}

#[test]
fn a_plane_is_not_a_bounded_spline_strip() {
    let b = crate::primitive::cylinder(&crate::math::Frame::WORLD, 1., 2., "round").unwrap();
    for face in b.face_ids() {
        assert!(finite_strip(&b, face, true).is_none());
    }
}
