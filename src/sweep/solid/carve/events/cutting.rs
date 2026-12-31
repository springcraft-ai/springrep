//! Direct cuts under test. A fixed boundary and a moving boundary
//! have separate owners; only where both can enter a cell do we
//! need to look for intersections between them.
use super::{Brep, Ctx, Motion, V, event_side, radial_tube, tube_section};
use crate::{
    Result, check,
    math::{Frame, Vec2},
    measure, primitive,
    profile::region::{Op, Region},
    sweep::{
        revolve,
        solid::carve::{Body, Carve, Class, child, instants, walk::unsupported},
    },
    tol,
};
use std::f64::consts::{PI, TAU};

#[derive(Default, Debug)]
struct Boundary {
    fixed: usize,
    moving: usize,
    both: usize,
    stationary_points: usize,
    tool_points: usize,
    result_points: usize,
    kept: f64,
    undecided: f64,
}

// Independent full-motion check for a parallel ring. At a query point
// the planar distance to the moving centre runs through every value
// between the difference and sum of the two orbit radii. Choose the
// value closest to the major radius and realize it by the cosine law.
// This reads the source ring, without the clipped section or its arcs.
struct Orbit {
    hub: V,
    axis: V,
    arm: V,
    major: f64,
    minor: f64,
}

impl Orbit {
    fn of(tool: &Brep, motion: &Motion) -> Option<Self> {
        let Motion::Turn {
            origin,
            axis,
            from,
            to,
        } = *motion
        else {
            return None;
        };
        let axis = axis.unit()?;
        let mut faces = tool.face_ids();
        let face = tool.face(faces.next()?);
        let crate::geom::Surface::Torus(t) = &face.surface else {
            return None;
        };
        if faces.next().is_some()
            || face.reversed
            || !(to - from).is_finite()
            || (to - from).abs() < TAU
            || (t.frame.z != axis && t.frame.z != -axis)
            || t.major <= t.minor
        {
            return None;
        }
        let hub = origin + axis * (t.frame.origin - origin).dot(axis);
        let arm = t.frame.origin - hub;
        arm.unit()?;
        Some(Self {
            hub,
            axis,
            arm,
            major: t.major,
            minor: t.minor,
        })
    }

    fn reach(&self, p: V) -> (f64, V) {
        let v = p - self.hub;
        let z = v.dot(self.axis);
        let planar = v - self.axis * z;
        let (a, b) = (self.arm.norm(), planar.norm());
        let s = self.major.clamp((a - b).abs(), a + b);
        let depth = self.minor - (s - self.major).hypot(z);
        let direction = planar.unit().unwrap_or_else(|| self.arm.unit().unwrap());
        let center = if s == (a - b).abs() {
            direction * a
        } else if s == a + b {
            -direction * a
        } else {
            let h = (a * a + b * b - s * s) / (2. * b);
            direction * h + self.axis.cross(direction) * (a * a - h * h).max(0.).sqrt()
        };
        let core = center + (planar - center).unit().unwrap_or(direction) * self.major;
        let wall = core + (v - core).unit().unwrap_or(self.axis) * self.minor;
        (depth, self.hub + wall)
    }
}

impl Boundary {
    fn wall(
        &mut self,
        fixed: &Carve<'_>,
        orbit: &Orbit,
        read: &Body<'_>,
        c: V,
        r: f64,
    ) -> Result<()> {
        let (b, stock) = fixed.exact(c, 0., r);
        let (d, tool) = orbit.reach(c);
        let (actual, foot) = read.nearest_within(c, r);
        let expected = b.min(-d).clamp(-r, r);
        let measured = actual.clamp(-r, r);
        let same = 2. * tol::LINEAR;
        // A ball inside both constraints survives. Outside, reaching
        // material requires clearing both constraints, possibly farther
        // than the distance to either of their walls.
        if ![b, d, actual].into_iter().all(f64::is_finite)
            || measured > expected + same
            || (expected >= 0. && measured < expected - same)
        {
            return Err(unsupported("wrong side at a cut wall centre"));
        }
        if let Some((p, _)) = stock
            && p.dist(c) <= r
            && orbit.reach(p).0 < -same
        {
            if read.nearest_within(p, r).0.abs() > same {
                return Err(unsupported("missing stationary wall"));
            }
            self.stationary_points += 1;
        }
        if tool.dist(c) <= r && fixed.exact(tool, 0., r).0 > same {
            if orbit.reach(tool).0.abs() > same || read.nearest_within(tool, r).0.abs() > same {
                return Err(unsupported("missing moving wall"));
            }
            self.tool_points += 1;
        }
        if let Some((p, _)) = foot
            && p.dist(c) <= r
        {
            let source = fixed.exact(p, 0., r).0.min(-orbit.reach(p).0);
            if !source.is_finite() || source.abs() > same {
                return Err(unsupported("cut wall has no exposed source"));
            }
            self.result_points += 1;
        }
        Ok(())
    }
}

// For blank depth B and greatest tool depth D, material survives
// where min(B,-D)>0. Neither depth needs to be a signed distance
// to the result. In particular a sharp intersection need not have
// the distance to either of the two untrimmed walls.
fn verify(
    run: &Ctx,
    blank: &Brep,
    tool: &Brep,
    motion: &Motion,
    result: &Brep,
) -> Result<Boundary> {
    run.poll()?;
    if !check::check_in(run, result)?.is_empty() {
        return Err(unsupported("invalid cut"));
    }
    let fixed = Carve::new(blank, &Motion::Slide(V::ZERO)).ok_or_else(|| unsupported("blank"))?;
    let moving = Carve::new(tool, motion).ok_or_else(|| unsupported("tool"))?;
    let orbit = Orbit::of(tool, motion).ok_or_else(|| unsupported("no full ring orbit"))?;
    let read = Body::of(result).ok_or_else(|| unsupported("cut depth"))?;
    let depth = fixed.depth_for(event_side(tool)?.min(event_side(blank)?));
    if depth >= i64::BITS as usize - 1 {
        return Err(unsupported("cut cell indices"));
    }
    let mut out = Boundary::default();
    let mut pending = vec![(0, [0; 3], vec![(0., 1.)])];
    while let Some((level, index, within)) = pending.pop() {
        run.poll()?;
        let (c, r) = fixed.cell(level, index);
        let volume = (fixed.size / (1u64 << level) as f64).powi(3);
        let b = fixed.depth(c, 0.);
        let mut times = Vec::new();
        let inside = if b < -r {
            Some(false)
        } else {
            let w = moving.walk(c, r, &within);
            match w.class {
                Class::Removed => Some(false),
                Class::Untouched if b > r => Some(true),
                Class::Untouched => None,
                Class::Wall => {
                    times = instants(&w.runs);
                    None
                }
            }
        };
        if let Some(inside) = inside {
            let d = read.nearest_within(c, r).0;
            if (if inside { d } else { -d }) < r - tol::LINEAR || !d.is_finite() {
                return Err(unsupported(
                    "the cut enters a settled cell on the wrong side",
                ));
            }
            if inside {
                out.kept += volume;
            }
        } else if level == depth {
            out.wall(&fixed, &orbit, &read, c, r)?;
            out.undecided += volume;
            if times.is_empty() {
                out.fixed += 1;
            } else if b > r {
                out.moving += 1;
            } else {
                out.both += 1;
            }
        } else {
            // A child only needs the parent's possible contact times.
            // An empty list carries a proof the whole subtree is clear.
            pending.extend((0..8).map(|k| (level + 1, child(index, k), times.clone())));
        }
    }
    let slack = tol::LINEAR * measure::area(result);
    if !(out.kept - slack..=out.kept + out.undecided + slack).contains(&measure::volume(result)) {
        return Err(unsupported("cut outside its volume bracket"));
    }
    Ok(out)
}

// Read a single closed meridian from the stationary solid. A seam
// occurs twice on the same face and contributes no boundary. After
// removing seams, each full circle in the boundary becomes one node.
// A disk supplies a node on the axis; only a single axial interval
// can be closed unambiguously here.
pub(super) fn section(blank: &Brep, frame: Frame) -> Option<Region> {
    meridian(blank, frame).map(|points| Region::polygon(&points))
}

pub(super) fn meridian(blank: &Brep, frame: Frame) -> Option<Vec<Vec2>> {
    use crate::geom::{Curve, Surface};
    let axis = frame.y;
    let on_axis = |p: V| (p - frame.origin).cross(axis) == V::ZERO;
    let parallel = |v: V| v == axis || v == -axis;
    if blank.solid_ids().count() != 1 || blank.shell_ids().count() != 1 {
        return None;
    }
    let mut links = Vec::new();
    let mut poles = Vec::new();
    for id in blank.face_ids() {
        let face = blank.face(id);
        let mut rims = Vec::new();
        for &lp in &face.loops {
            for &c in &blank.lp(lp).coedges {
                let edge = blank.coedge(c).edge;
                let [a, b] = *blank.edge_uses(edge) else {
                    return None;
                };
                let e = blank.edge(edge);
                if blank.lp(blank.coedge(a).lp).face == blank.lp(blank.coedge(b).lp).face {
                    if blank.coedge(a).reversed == blank.coedge(b).reversed {
                        return None;
                    }
                    continue;
                }
                let Curve::Circle(circle) = e.curve.as_ref()? else {
                    return None;
                };
                if !parallel(circle.frame.z)
                    || !on_axis(circle.frame.origin)
                    || e.start != e.end
                    || e.range.1 - e.range.0 != TAU
                {
                    return None;
                }
                rims.push(Vec2::new(
                    circle.radius,
                    (circle.frame.origin - frame.origin).dot(axis),
                ));
            }
        }
        let (mut a, mut b, out) = match &face.surface {
            Surface::Plane(p) if parallel(p.frame.z) => {
                let z = (p.frame.origin - frame.origin).dot(axis);
                let (a, b) = match rims[..] {
                    [a, b] => (a, b),
                    [a] => {
                        let pole = Vec2::new(0., z);
                        poles.push(pole);
                        (a, pole)
                    }
                    _ => return None,
                };
                if a.y != z || b.y != z {
                    return None;
                }
                (a, b, Vec2::new(0., p.frame.z.dot(axis)))
            }
            Surface::Cone(c) if parallel(c.frame.z) && on_axis(c.frame.origin) => {
                use crate::numeric::iv::{Iv, Iv3};
                let [a, b] = rims[..] else { return None };
                let direction = c.frame.z.dot(axis);
                if a.y == b.y || direction.abs() != 1. || a.x.min(b.x) <= tol::LINEAR {
                    return None;
                }
                // At equal height the radial residual is affine on
                // the positive nappe. Test both ends: distance along
                // the normal alone can hide a large radial error.
                // The generator may run toward decreasing height.
                // Division requires the axial rate to exclude zero;
                // its sign also orients the radial normal below.
                let angle = Iv::point(c.half_angle);
                let slope = angle.sin().div(angle.cos())?.scale(direction);
                let z = Iv3::point(c.frame.origin)
                    .sub(Iv3::point(frame.origin))
                    .dot(Iv3::point(axis));
                for p in [a, b] {
                    let r = Iv::point(c.radius).add(Iv::point(p.y).sub(z).mul(slope));
                    if !(r.lo > 0. && r.sub(Iv::point(p.x)).mag() <= tol::LINEAR / 10.) {
                        return None;
                    }
                }
                let (sin, cos) = c.half_angle.sin_cos();
                (a, b, Vec2::new(cos, -sin * direction))
            }
            Surface::Cylinder(c) if parallel(c.frame.z) && on_axis(c.frame.origin) => {
                let [a, b] = rims[..] else { return None };
                if a.x != c.radius || b.x != c.radius {
                    return None;
                }
                (a, b, Vec2::new(1., 0.))
            }
            _ => return None,
        };
        if a == b {
            return None;
        }
        if ((b - a).cross(out) > 0.) != face.reversed {
            std::mem::swap(&mut a, &mut b)
        }
        links.push((a, b));
    }
    match poles.as_slice() {
        [] => {}
        &[a, b] if a.y != b.y => links.push(if a.y > b.y { (a, b) } else { (b, a) }),
        _ => return None,
    }
    let (first, mut next) = links.pop()?;
    let mut points = vec![first];
    while next != first {
        points.push(next);
        let mut matches = links.iter().enumerate().filter(|(_, pair)| pair.0 == next);
        let (i, _) = matches.next()?;
        if matches.next().is_some() {
            return None;
        }
        next = links.swap_remove(i).1;
    }
    (links.is_empty() && points.len() >= 3).then_some(points)
}

// Clip both sets of generators before building any faces. Verify the
// result against the original solids, including the stationary faces
// which disappear entirely during the cut.
fn cut(run: &Ctx, blank: &Brep, tool: &Brep, motion: &Motion) -> Result<(Brep, Boundary)> {
    run.poll()?;
    let Motion::Turn { from, to, .. } = *motion else {
        return Err(unsupported("not a turn"));
    };
    let (frame, lo, hi, r) =
        radial_tube(tool, motion).ok_or_else(|| unsupported("no radial interval"))?;
    if !(to - from).is_finite()
        || !check::check_in(run, blank)?.is_empty()
        || !check::check_in(run, tool)?.is_empty()
    {
        return Err(unsupported("invalid cut inputs"));
    }
    let stock = section(blank, frame).ok_or_else(|| unsupported("no full stock meridian"))?;
    let removed = Region::of(&tube_section(lo, hi, r))?;
    let profiles = stock.combine(&removed, Op::Cut)?.profiles()?;
    let [section] = profiles.as_slice() else {
        return Err(unsupported("separated sections"));
    };
    run.poll()?;
    let result = revolve(section, &frame, frame.origin, frame.y, TAU, "cut")?;
    let bounds = verify(run, blank, tool, motion, &result)?;
    Ok((result, bounds))
}

#[test]
fn a_turn_trims_the_generators_before_revolution() {
    use crate::profile::Profile;
    let frame = Frame::new(V::new(5., 0., 0.), V::Z, V::X).unwrap();
    let tool = primitive::torus(&frame, 1., 0.5, "tool").unwrap();
    let meridian = Frame::new(V::ZERO, -V::Y, V::X).unwrap();
    let profile = Profile::rect(Vec2::new(5., -1.), 6., 2.);
    let blank = revolve(&profile, &meridian, V::ZERO, V::Z, TAU, "stock").unwrap();
    let turn = |to| Motion::Turn {
        origin: V::ZERO,
        axis: V::Z,
        from: 0.,
        to,
    };
    assert!(cut(&Ctx::NONE, &blank, &tool, &turn(TAU.next_down())).is_err());
    assert!(cut(&Ctx::canceling_at(1), &blank, &tool, &turn(TAU)).is_err());
    for angle in [TAU, -TAU] {
        let motion = turn(angle);
        let (part, bounds) = cut(&Ctx::NONE, &blank, &tool, &motion).unwrap();
        assert!(
            bounds.fixed > 0 && bounds.moving > 0 && bounds.both > 0,
            "{bounds:?}"
        );
        assert!(bounds.stationary_points > 0 && bounds.tool_points > 0 && bounds.result_points > 0);
        // The lower half of the stadium removes a rectangle and two
        // quarter disks. Its two arcs and floor replace a straight rim.
        let path = TAU * 5.;
        let volume = PI * (64. - 4.) * 2. - path * (1. + PI / 8.);
        let area = TAU * (64. - 4. + (8. + 2.) * 2.) + path * (PI / 2. - 1.);
        assert!((measure::volume(&part) / volume - 1.).abs() < tol::ANGULAR);
        assert!((measure::area(&part) / area - 1.).abs() < tol::ANGULAR);
        assert!(part.face_ids().all(|f| matches!(
            part.face(f).surface,
            crate::geom::Surface::Cylinder(_)
                | crate::geom::Surface::Plane(_)
                | crate::geom::Surface::Torus(_)
        )));
        assert!(verify(&Ctx::NONE, &blank, &tool, &motion, &blank).is_err());
        // A shallow overcut can leave every coarse cell unchanged.
        let offset = (0.5 * tol::LINEAR).sqrt();
        let larger = primitive::torus(&frame, 1., 0.5 + offset, "larger").unwrap();
        let (wrong, _) = cut(&Ctx::NONE, &blank, &larger, &motion).unwrap();
        assert!(verify(&Ctx::NONE, &blank, &tool, &motion, &wrong).is_err());
    }
}

#[test]
fn a_tilted_floor_survives_the_cut_as_a_cone() {
    use crate::{geom::Surface, profile::Profile};
    let frame = Frame::new(V::ZERO, -V::Y, V::X).unwrap();
    let tool =
        primitive::torus(&Frame::new(V::X * 5., V::Z, V::X).unwrap(), 1., 0.5, "ring").unwrap();
    let (l, r) = (2., 8.);
    for (a, b) in [(2., 3.), (3., 2.)] {
        let profile = Profile::polygon(
            &[
                Vec2::new(l, -a),
                Vec2::new(r, -b),
                Vec2::new(r, 0.),
                Vec2::new(l, 0.),
            ],
            &["floor", "outside", "top", "inside"],
        );
        let blank = revolve(&profile, &frame, V::ZERO, V::Z, TAU, "stock").unwrap();
        let off = Frame::new(V::X * tol::LINEAR, -V::Y, V::X).unwrap();
        assert!(section(&blank, off).is_none());
        // Integrate radius times the linear height. The slanted
        // bottom has the lateral area of a frustum.
        let volume = TAU * (r - l) * ((2. * l + r) * a + (l + 2. * r) * b) / 6.;
        let area = PI * (l + r) * ((r - l) + (r - l).hypot(a - b)) + TAU * (l * a + r * b);
        for axis in [V::Z, -V::Z] {
            let motion = Motion::Turn {
                origin: V::ZERO,
                axis,
                from: 0.,
                to: TAU,
            };
            let (part, bounds) = cut(&Ctx::NONE, &blank, &tool, &motion).unwrap();
            assert!(bounds.fixed > 0 && bounds.moving > 0 && bounds.both > 0);
            assert_eq!(
                part.face_ids()
                    .filter(|&f| matches!(part.face(f).surface, Surface::Cone(_)))
                    .count(),
                1
            );
            let path = TAU * 5.;
            assert!(
                (measure::volume(&part) / (volume - path * (1. + PI / 8.)) - 1.).abs()
                    < tol::ANGULAR
            );
            assert!(
                (measure::area(&part) / (area + path * (PI / 2. - 1.)) - 1.).abs() < tol::ANGULAR
            );
        }
    }
}

#[test]
fn a_disk_and_an_annulus_have_different_axis_ownership() {
    let tool =
        primitive::torus(&Frame::new(V::X * 5., V::Z, V::X).unwrap(), 1., 0.5, "ring").unwrap();
    let motion = Motion::Turn {
        origin: V::Z * 3.,
        axis: -V::Z,
        from: 0.,
        to: TAU,
    };
    let stock = |offset| {
        primitive::cylinder(
            &Frame::new(V::X * offset - V::Z * 2., V::Z, V::X).unwrap(),
            8.,
            2.,
            "disk",
        )
        .unwrap()
    };
    assert!(cut(&Ctx::NONE, &stock(tol::LINEAR), &tool, &motion).is_err());
    let (part, _) = cut(&Ctx::NONE, &stock(0.), &tool, &motion).unwrap();
    let volume = PI * 64. * 2. - TAU * 5. * (1. + PI / 8.);
    let area = TAU * (64. + 8. * 2.) + TAU * 5. * (PI / 2. - 1.);
    assert!((measure::volume(&part) / volume - 1.).abs() < tol::ANGULAR);
    assert!((measure::area(&part) / area - 1.).abs() < tol::ANGULAR);
}
