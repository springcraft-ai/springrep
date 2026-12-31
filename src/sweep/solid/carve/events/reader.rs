impl Wall<'_> {
    // The same spline edge may be represented on two different
    // longitudinal surfaces. Match the complete finite parameter
    // interval, including spans on either side of a repeated knot.
    // Equal knots imply identical basis functions, so the largest
    // control difference bounds every corresponding pair.
    fn shared_rail(
        &self,
        b: &Brep,
        id: crate::topo::CoedgeId,
        tr: &crate::boolean::domain::Trim,
        limit: f64,
    ) -> Option<(bool, f64)> {
        let co = b.coedge(id);
        let PCurve::Affine { origin, dir } = &co.pcurve else {
            return None;
        };
        let (along, across, speed, drift) = if self.along_v {
            (origin.y, origin.x, dir.y, dir.x)
        } else {
            (origin.x, origin.y, dir.x, dir.y)
        };
        if along != 0.
            || speed != 1.
            || drift != 0.
            || !(across == self.across.lo || across == self.across.hi)
        {
            return None;
        }
        let edge = b.edge(co.edge);
        let crate::geom::Curve::Nurbs(curve) = edge.curve.as_ref()? else {
            return None;
        };
        if curve.weights().is_some() || curve.period().is_some() {
            return None;
        }
        let (l, h) = edge.range;
        // The transverse coordinate is constant even if the
        // winding subdivides the rail. Its entire chord chain can
        // be contracted to its endpoints on this same line.
        let (vertices, t) = affine_rail(tr, &co.pcurve)?;
        if t.lo < self.domain.lo
            || t.hi > self.domain.hi
            || vertices.iter().any(|q| {
                let (a, c) = if self.along_v { (q.y, q.x) } else { (q.x, q.y) };
                c != across || !(self.domain.lo..=self.domain.hi).contains(&a)
            })
        {
            return None;
        }
        if !(self.domain.lo <= l && l < h && h <= self.domain.hi) {
            return None;
        }
        let n = self.surface;
        let (k, p, count, (a, z)) = if self.along_v {
            (n.knots().1, n.degrees().1, n.counts().1, n.domain().0)
        } else {
            (n.knots().0, n.degrees().0, n.counts().0, n.domain().1)
        };
        let pts = curve.control_points();
        if curve.degree() != p || pts.len() != count {
            return None;
        }
        let start = k[p..count].partition_point(|&x| x < l).saturating_sub(1) + p;
        let last = k[..count].partition_point(|&x| x <= h).checked_sub(1)?;
        if start > last || k[start] > l || k[last + 1] < h {
            return None;
        }
        let knots = start - p..=last + p + 1;
        if k[knots.clone()] != curve.knots()[knots] {
            return None;
        }
        let val = Iv::point;
        let u = val(across).sub(val(a)).div(val(z).sub(val(a)))?;
        let mut worst = 0_f64;
        let mut axial = 0_f64;
        for i in start - p..=last {
            let point = |j: usize| {
                Iv3::point(
                    n.control_points()[if self.along_v {
                        j * count + i
                    } else {
                        2 * i + j
                    }],
                )
            };
            let delta = point(0)
                .scale(val(1.).sub(u))
                .add(point(1).scale(u))
                .sub(Iv3::point(pts[i]));
            if !delta.0.into_iter().all(bounded) {
                return None;
            }
            if i < last && !(pts[i].x < pts[i + 1].x && k[i + p + 1] > k[i + 1]) {
                return None;
            }
            axial = axial.max(delta.0[0].mag());
            worst = worst.max(delta.mag());
        }
        // A shared edge reaches each section once, away from
        // the endpoint inset below. Transfer its same-parameter
        // discrepancy to the rail at the edge's axial coordinate.
        let fixed = val(worst).add(val(axial).div(self.advance)?.scale(self.speed));
        if !bounded(fixed) {
            return None;
        }
        worst = fixed.hi;
        for (t, x) in [(l, self.ends.lo), (h, self.ends.hi)] {
            let i = k
                .partition_point(|&v| v <= t)
                .checked_sub(1)?
                .min(count - 1);
            let end = Self::rail(k, p, i, t, |j| Iv3::point(pts[j]))?.0[0];
            if !bounded(end) {
                return None;
            }
            worst = worst.max(end.sub(val(x)).mag());
        }
        (worst <= limit).then_some((across == self.across.hi, worst))
    }
}

// Every chord used by the live or frozen winding starts with these
// endpoints. Subsequent vertices use the same affine map, evaluated
// at successive averages of the first two parameters.
fn affine_rail(
    tr: &crate::boolean::domain::Trim,
    curve: &PCurve,
) -> Option<([crate::math::Vec2; 2], Iv)> {
    use crate::boolean::domain::{Run, UvMap};
    if tr.map != UvMap::of(curve) {
        return None;
    }
    let ends = tr.straight()?;
    let t = Iv::point(tr.param(0.)).hull(Iv::point(tr.param(1.)));
    // Rounded averaging is monotone. Require that averaging each
    // endpoint with itself preserves it (including at extreme scale).
    (bounded(t) && [t.lo, t.hi].into_iter().all(|v| (v + v) * 0.5 == v)).then_some((ends, t))
}

// At fixed axial position y, the angular discrepancy from a
// helical rail is affine in both chart coordinates. Its extrema on
// any chord occur at vertices. Include the actual end vertices and
// roundoff in both multiply-adds at all possible subdivision points.
fn cylinder_chords(
    origin: crate::math::Vec2,
    dir: crate::math::Vec2,
    ends: [crate::math::Vec2; 2],
    t: Iv,
    rise: f64,
    offset: Iv,
) -> Option<f64> {
    let p = Iv::point;
    let error = |a: f64, b: f64| {
        let product = t.scale(b);
        let rounding = |x: Iv| p(x.mag()).scale(f64::EPSILON).add(p(f64::MIN_POSITIVE));
        rounding(product).add(rounding(product.add(p(a))))
    };
    let pad = error(origin.x, dir.x).add(error(origin.y, dir.y).div(p(rise))?);
    let residual = |x: Iv, y: Iv| Some(y.div(p(rise))?.sub(x).sub(offset));
    let mut bound = 0_f64;
    for (q, v) in ends.into_iter().zip([t.lo, t.hi]) {
        let vertex = residual(p(q.x), p(q.y))?;
        let along = residual(
            p(origin.x).add(p(v).scale(dir.x)),
            p(origin.y).add(p(v).scale(dir.y)),
        )?;
        let reach = p(along.mag()).add(pad);
        if !bounded(vertex) || !bounded(along) || !bounded(reach) {
            return None;
        }
        bound = bound.max(vertex.mag()).max(reach.hi);
    }
    Some(bound)
}

#[test]
fn a_winding_chord_keeps_its_lift_even_at_a_rounded_endpoint() {
    use crate::math::Vec2;
    let a = Vec2::new(1., 0.);
    let b = Vec2::new(1., 2.);
    let bound = |q| cylinder_chords(a, b, [q, a + b], Iv::new(0., 1.), 2., Iv::point(-1.)).unwrap();
    assert!(bound(a) < tol::ANGULAR);
    assert!(bound(Vec2::new(1. + std::f64::consts::TAU, 0.)) >= std::f64::consts::TAU);
}

// Match one lift for the entire axial interval. Linear interpolation
// between the two boundary angles then has the same bound.
fn cylinder_rail(
    body: &Brep,
    id: crate::topo::CoedgeId,
    tr: &crate::boolean::domain::Trim,
    model: &Spiral,
    ends: Iv,
    corner: [f64; 2],
) -> Option<(f64, f64)> {
    let co = body.coedge(id);
    let face = body.lp(co.lp).face;
    let Surface::Cylinder(c) = &body.face(face).surface else {
        return None;
    };
    let PCurve::Affine { origin, dir } = &co.pcurve else {
        return None;
    };
    if model.slope != 0.
        || model.rise <= 0.
        || model.axis.x != 0.
        || c.frame.origin != model.axis
        || c.frame.z != Vec3::X
        || c.frame.x != Vec3::Y
        || c.frame.y != Vec3::Z
        || dir.y <= 0.
    {
        return None;
    }
    let (l, h) = body.edge(co.edge).range;
    let val = Iv::point;
    let [delta, w] = corner;
    let radial = val(model.base).add(val(delta)).sub(val(c.radius));
    let tau = val(std::f64::consts::TAU).scale(1.);
    let along = |t: Iv| val(origin.y).add(t.scale(dir.y));
    let at = |x: Iv| -> Option<Iv> {
        let t = x.sub(val(origin.y)).div(val(dir.y))?;
        Some(
            x.div(val(model.rise))?
                .sub(val(w))
                .sub(val(origin.x).add(t.scale(dir.x))),
        )
    };
    let lift = (at(val(ends.lo))?.mid() / tau.mid()).round();
    let shift = tau.scale(lift);
    let (vertices, t) = affine_rail(tr, &co.pcurve)?;
    let deviation = cylinder_chords(*origin, *dir, vertices, t, model.rise, val(w).add(shift))?;
    let chord = val(radial.mag()).add(val(deviation).scale(c.radius));
    if !bounded(chord) {
        return None;
    }
    let mut worst = chord.hi;
    for (t, x) in [(l, ends.lo), (h, ends.hi)] {
        let axial = along(val(t)).sub(val(x));
        let angle = at(val(x))?.sub(shift);
        if !bounded(axial) || !bounded(angle) || !bounded(radial) {
            return None;
        }
        let dist = val(radial.mag()).add(val(angle.mag()).scale(c.radius));
        if !bounded(dist) {
            return None;
        }
        worst = worst.max(axial.mag()).max(dist.hi);
    }
    Some((worst, lift))
}

#[derive(Default, Debug)]
pub(super) struct SectionErrors {
    pub(super) boundary: [f64; 4],
    pub(super) rail: f64,
    pub(super) edge: f64,
    pub(super) cylinder: f64,
}

// Close the two short gaps from the projected end to its adjacent
// rails in the same chart. If the whole path stays in the end collar,
// replacing it by the straight join preserves winding at every query
// outside that collar. This covers these domain samples only.
fn end_collars(body: &Brep, f: FaceId, ends: Iv, samples: &[Vec<crate::math::Vec2>]) -> Option<()> {
    let face = body.face(f);
    let [lp] = face.loops[..] else { return None };
    let ids = &body.lp(lp).coedges;
    if ids.len() != 4
        || samples.len() != ids.len()
        || Iv::point(ends.hi).sub(Iv::point(ends.lo)).lo <= 2. * tol::LINEAR
    {
        return None;
    }
    let mut seen = [false; 2];
    for (j, &id) in ids.iter().enumerate() {
        if !matches!(body.coedge(id).pcurve, PCurve::Projected { .. }) {
            continue;
        }
        let before = (j + 3) % 4;
        let after = (j + 1) % 4;
        if ![before, after]
            .into_iter()
            .all(|i| matches!(body.coedge(ids[i]).pcurve, PCurve::Affine { .. }))
        {
            return None;
        }
        let mate = body.coedge_face(body.partner(id)?);
        let Surface::Plane(p) = &body.face(mate).surface else {
            return None;
        };
        let x = p.frame.origin.x;
        let index = [ends.lo, ends.hi].iter().position(|&v| v == x)?;
        if seen[index] || samples[j].len() < 2 {
            return None;
        }
        seen[index] = true;
        let mut path = vec![*samples[before].last()?];
        path.extend_from_slice(&samples[j]);
        path.push(*samples[after].first()?);
        let range = match &face.surface {
            Surface::Nurbs(_) => Wall::of(body, f)?.axial_polygon(&path)?,
            Surface::Cylinder(c) if c.frame.z == Vec3::X && c.frame.origin.x == 0. => {
                if path.iter().any(|q| !q.x.is_finite() || !q.y.is_finite()) {
                    return None;
                }
                path.iter()
                    .fold(Iv::point(x), |a, q| a.hull(Iv::point(q.y)))
            }
            _ => return None,
        };
        if range.sub(Iv::point(x)).mag() > tol::LINEAR {
            return None;
        }
    }
    seen.into_iter().all(|v| v).then_some(())
}

// Identify the four oriented longitudinal sides independently from the
// two plane ends. Side i joins corner i to i+1 in the section, and
// the material lies to the left of that traversal looking down +x.
// Check adjacency, rail enclosures and the two end polygons.
fn ring(
    body: &Brep,
    axis: Vec3,
    base: f64,
    slope: f64,
    rise: f64,
    ends: Iv,
    corners: [[f64; 2]; 4],
) -> Option<SectionErrors> {
    let mut labels = [None; 4];
    let mut caps = [None; 2];
    let mut edges = [None; 4];
    let mut section = SectionErrors::default();
    let errors = &mut section.boundary;
    let mut cylinders = Vec::new();
    let trims = |f| {
        let domain = crate::boolean::face_domain(body, f);
        let [samples] = domain.samples() else {
            return None;
        };
        end_collars(body, f, ends, samples)?;
        let [run]: [_; 1] = domain.loops.try_into().ok()?;
        <[_; 4]>::try_from(run).ok()
    };
    if body.face_ids().count() != 6 || body.edge_ids().count() != 12 {
        return None;
    }
    for f in body.face_ids() {
        let face = body.face(f);
        let [lp] = face.loops[..] else { return None };
        if body.lp(lp).coedges.len() != 4 {
            return None;
        }
        match &face.surface {
            Surface::Plane(p) => {
                let x = p.frame.origin.x;
                let index = if x == ends.lo {
                    0
                } else if x == ends.hi {
                    1
                } else {
                    return None;
                };
                let out = if face.reversed { -p.frame.z } else { p.frame.z };
                if out != [-Vec3::X, Vec3::X][index] || caps[index].replace(f).is_some() {
                    return None;
                }
            }
            Surface::Cylinder(_) => cylinders.push(f),
            Surface::Nurbs(_) => {
                let wall = Wall::of(body, f)?;
                if wall.ends != ends {
                    return None;
                }
                let matched = wall.candidate(axis, base, slope, rise, corners, tol::LINEAR)?;
                matched.section_direction(ends, corners)?;
                let (i, rev) = (matched.index, matched.reversed);
                if labels[i].replace(f).is_some() {
                    return None;
                }
                errors[i] = matched.reach;
                section.rail = section.rail.max(matched.errors[0]);
                for (&id, tr) in body.lp(lp).coedges.iter().zip(trims(f)?) {
                    let co = body.coedge(id);
                    if matches!(co.pcurve, PCurve::Affine { .. }) {
                        let (high, gap) = wall.shared_rail(body, id, &tr, tol::LINEAR)?;
                        section.edge = section.edge.max(gap);
                        let first = high == rev;
                        let j = (i + usize::from(!first)) % 4;
                        if first != co.reversed
                            || edges[j].replace(co.edge).is_some_and(|old| old != co.edge)
                        {
                            return None;
                        }
                        errors[i] = errors[i].max(gap);
                    } else {
                        let mate = body.lp(body.coedge(body.partner(id)?).lp).face;
                        let Surface::Plane(p) = &body.face(mate).surface else {
                            return None;
                        };
                        let x = p.frame.origin.x;
                        let gap = cap_rail(
                            body,
                            id,
                            &matched.model,
                            x,
                            [corners[i], corners[(i + 1) % 4]],
                            x == ends.hi,
                        )?;
                        errors[i] = errors[i].max(matched.foot_bound(&wall, gap)?);
                    }
                }
            }
            _ => return None,
        }
    }
    let sh = Spiral {
        axis,
        base,
        slope,
        rise,
        rails: [corners[0], corners[1]],
        start: 0.,
        rate: 1.,
    };
    for f in cylinders {
        let face = body.face(f);
        let mut side = None;
        let mut rails = 0;
        let mut lift = None;
        for (&id, tr) in body.lp(face.loops[0]).coedges.iter().zip(trims(f)?) {
            let co = body.coedge(id);
            if !matches!(co.pcurve, PCurve::Affine { .. }) {
                continue;
            }
            let j = edges.iter().position(|&v| v == Some(co.edge))?;
            let i = if co.reversed { j } else { (j + 3) % 4 };
            if side.replace(i).is_some_and(|old| old != i)
                || corners[i][0] != corners[(i + 1) % 4][0]
            {
                return None;
            }
            let (gap, turns) = cylinder_rail(body, id, &tr, &sh, ends, corners[j])?;
            section.cylinder = section.cylinder.max(gap);
            if lift.replace(turns).is_some_and(|n| n != turns) {
                return None;
            }
            if gap > tol::LINEAR {
                return None;
            }
            errors[i] = errors[i].max(gap);
            rails += 1;
        }
        let i = side?;
        for &id in &body.lp(face.loops[0]).coedges {
            let co = body.coedge(id);
            if matches!(co.pcurve, PCurve::Affine { .. }) {
                continue;
            }
            let mate = body.lp(body.coedge(body.partner(id)?).lp).face;
            let upper = Some(mate) == caps[1];
            let x = if upper { ends.hi } else { ends.lo };
            let gap = cylinder_end(
                body,
                id,
                &sh,
                x,
                [corners[i], corners[(i + 1) % 4]],
                upper,
                lift?,
            )?;

            if gap > tol::LINEAR {
                return None;
            }
            errors[i] = errors[i].max(gap);
        }
        if rails != 2 || labels[i].replace(f).is_some() {
            return None;
        }
    }
    if edges.iter().any(Option::is_none) {
        return None;
    }
    for (i, face) in labels.into_iter().enumerate() {
        let mut order = [None; 4];
        for (position, &id) in body
            .lp(body.face(face?).loops[0])
            .coedges
            .iter()
            .enumerate()
        {
            let co = body.coedge(id);
            let other = body.coedge(body.partner(id)?);
            if other.reversed == co.reversed {
                return None;
            }
            let mate = body.lp(other.lp).face;
            let j = if Some(co.edge) == edges[i] && Some(mate) == labels[(i + 3) % 4] && co.reversed
            {
                0
            } else if Some(co.edge) == edges[(i + 1) % 4]
                && Some(mate) == labels[(i + 1) % 4]
                && !co.reversed
            {
                1
            } else {
                2 + caps.iter().position(|&x| x == Some(mate))?
            };
            if order[j].replace(position).is_some() {
                return None;
            }
        }
        // Follow the first rail backwards to the low end, then
        // the second forwards to the high end. This fixes the
        // succession of the four sides through their shared edges.
        let start = order[0]?;
        if order != [0, 2, 1, 3].map(|offset| Some((start + offset) % 4)) {
            return None;
        }
    }
    Some(section)
}
// Compare the unwrapped arc at an end of the shaft to the angle
// between the two labelled corners. Matching one lift at both
// endpoints controls all intermediate angles by affinity.
fn cylinder_end(
    body: &Brep,
    id: crate::topo::CoedgeId,
    model: &Spiral,
    x: f64,
    mut rails: [[f64; 2]; 2],
    upper: bool,
    lift: f64,
) -> Option<f64> {
    let co = body.coedge(id);
    let edge = body.edge(co.edge);
    let crate::geom::Curve::Circle(circle) = edge.curve.as_ref()? else {
        return None;
    };
    if upper != co.reversed {
        rails.swap(0, 1)
    }
    let [[d, a], [e, b]] = rails;
    let frame = &circle.frame;
    let (l, h) = edge.range;
    let val = Iv::point;
    if !(d == e && a > b && l < h && frame.z == Vec3::X && frame.x.x == 0. && frame.y.x == 0.) {
        return None;
    }
    let center = Iv3::point(frame.origin)
        .sub(Iv3::point(model.axis))
        .sub(Iv3::point(Vec3::X * x));
    let radius = val(model.base).add(val(d));
    let start = val(x).div(val(model.rise))?;
    let period = val(std::f64::consts::TAU).scale(1.);
    let PCurve::Projected { seed } = co.pcurve else {
        return None;
    };
    let w = if co.reversed { b } else { a };
    let seed_angle = val(seed.x).sub(start).add(val(w)).add(period.scale(lift));
    let seed_gap = val(seed_angle.mag())
        .scale(circle.radius)
        .add(val(val(seed.y).sub(val(x)).mag()));
    if !bounded(seed_gap) || seed_gap.hi > tol::LINEAR {
        return None;
    }
    let shift = period.scale(((l - start.mid() + a) / period.mid()).round());
    let error = |t, w| val(t).sub(start).add(val(w)).sub(shift).mag();
    let angle = error(l, a).max(error(h, b));
    let radial = radius.sub(val(circle.radius)).mag();
    let axis_error = Iv3::point(frame.x).sub(Iv3::point(Vec3::Y)).mag();
    let other_error = Iv3::point(frame.y).sub(Iv3::point(Vec3::Z)).mag();
    let bound = val(center.mag()).add(val(radial)).add(
        val(angle)
            .add(val(axis_error))
            .add(val(other_error))
            .scale(circle.radius),
    );
    bounded(bound).then_some(bound.hi.max(seed_gap.hi))
}

// A finite planar end of a ruled strip. In the shaft-normal plane
// the comparison curve has radius affine in its lifted angle.
fn cap_rail(
    body: &Brep,
    id: crate::topo::CoedgeId,
    model: &Spiral,
    x: f64,
    mut rails: [[f64; 2]; 2],
    upper: bool,
) -> Option<f64> {
    use std::f64::consts::PI;
    let co = body.coedge(id);
    let edge = body.edge(co.edge);
    if upper != co.reversed {
        rails.swap(0, 1)
    }
    let [[d, a], [e, b]] = rails;
    let val = Iv::point;
    let pi = Iv::new(PI.next_down(), PI.next_up());
    let start = val(x).div(val(model.rise))?.sub(val(a));
    let width = val(a).sub(val(b));
    if !bounded(width) || width.mag() >= pi.scale(2.).lo {
        return None;
    }
    let middle = start.add(width.scale(0.5));
    let base = val(model.base).add(val(x).scale(model.slope));
    let r0 = base.add(val(d));
    let r1 = base.add(val(e));
    if !(r0.lo > 0. && r1.lo > 0.) {
        return None;
    }
    let center = Iv3::point(model.axis).add(Iv3::point(Vec3::X * x));
    if r0.hull(r1).scale(width.mag()).scale(0.5).hi <= tol::LINEAR {
        return radial_end(
            edge.curve.as_ref()?,
            edge.range,
            center,
            middle,
            width,
            r0,
            r1,
        );
    }
    let crate::geom::Curve::Intersection(c) = edge.curve.as_ref()? else {
        return None;
    };
    let slope = val(e).sub(val(d)).div(width)?;
    let angle = |y: Iv, z: Iv| -> Option<Iv> {
        let t = val(z.mid().atan2(y.mid()));
        let (cs, sn) = (t.cos(), t.sin());
        let dot = cs.mul(y).add(sn.mul(z));
        if dot.lo <= 0. {
            return None;
        }
        let tan = cs.mul(z).sub(sn.mul(y)).div(dot)?;
        let turns = ((middle.mid() - t.mid()) / (2. * PI)).round();
        let out = t.spread(tan.mag()).add(pi.scale(2. * turns));
        (bounded(out) && out.sub(middle).mag() < pi.lo).then_some(out)
    };
    let spline = &c.approx;
    let k = spline.knots();
    let p = spline.control_points();
    let (lo, hi) = edge.range;
    if spline.degree() != 3
        || spline.period().is_some()
        || !(k[3] <= lo && lo < hi && hi <= k[p.len()])
    {
        return None;
    }
    let point = |j: usize| Iv3::point(p[j]).sub(center);
    let mut worst = 0_f64;
    let mut ends = [None, None];
    // Taylor polynomials in the relative complex displacement
    // through degree 12 are of degree <=36 in a cubic span. At
    // 128 cosine roots the second-derivative error below is <1/10
    // of the polynomial norm. Larger remainders cause refusal.
    const ORDER: usize = 12;
    const COUNT: usize = 128;
    let spacing = pi.scale(0.5 / COUNT as f64);
    let loss = spacing.scale((ORDER * 3) as f64).sqr().scale(0.5);
    let one = val(1.);
    let nodes: [Iv; COUNT] =
        std::array::from_fn(|j| one.add(spacing.scale((2 * j + 1) as f64).cos()).scale(0.5));
    for i in 3..p.len() {
        let l = k[i].max(lo);
        let h = k[i + 1].min(hi);
        if l >= h {
            continue;
        }
        if i >= 6 && k[i] == k[i - 3] && l > lo {
            return None;
        }
        let at = |t: Iv| -> Option<[Iv; 3]> {
            let mut row: [Iv3; 4] = std::array::from_fn(|j| point(i - 3 + j));
            for level in 1..=3 {
                for j in (level..=3).rev() {
                    let left = val(k[i + j - 3]);
                    let right = val(k[i + j + 1 - level]);
                    let u = t.sub(left).div(right.sub(left))?;
                    row[j] = row[j - 1].scale(one.sub(u)).add(row[j].scale(u));
                }
            }
            row[3].0.into_iter().all(bounded).then_some(row[3].0)
        };
        let [_, y, z] = at(val(l).add(val(h)).scale(0.5))?;
        let radius = y.sqr().add(z.sqr()).sqrt()?;
        if radius.lo <= 0. {
            return None;
        }
        let mut eta = 0_f64;
        let mut plane = 0_f64;
        for j in i - 3..=i {
            let v = point(j);
            let [dx, u, w] = v.0;
            plane = plane.max(dx.mag());
            let off = u.sub(y).sqr().add(w.sub(z).sqr()).sqrt()?.div(radius)?;
            if !bounded(off) {
                return None;
            }
            eta = eta.max(off.hi);
            for m in i - 3..i {
                let cross = v.cross(point(m + 1).sub(point(m))).0[0];
                if cross.mul(width).lo <= 0. {
                    return None;
                }
            }
        }
        let q = val(eta);
        if eta >= 1.
            || val(angle(y, z)?.sub(middle).mag())
                .add(q.div(one.sub(q))?)
                .hi
                >= pi.lo
        {
            return None;
        }
        if l == lo {
            let [_, u, w] = at(val(l))?;
            ends[0] = Some(angle(u, w)?.sub(start).mag());
        }
        if h == hi {
            let [_, u, w] = at(val(h))?;
            ends[1] = Some(angle(u, w)?.sub(start.add(width)).mag());
        }
        // log(1+z) controls angle; sqrt(1+z)sqrt(1+conj z)
        // controls radius. At degree j the absolute coefficient
        // sum of either is at most j+1.
        let power = (0..=ORDER).fold(one, |u, _| u.mul(q));
        let tail = power
            .scale((ORDER + 2) as f64)
            .div(one.sub(q).sqr())?
            .mul(radius.add(val(slope.mag())));
        let mut sample = 0_f64;
        for node in &nodes {
            let [_, u, w] = at(val(l).add(val(h).sub(val(l)).mul(*node)))?;
            let r = u.sqr().add(w.sqr()).sqrt()?;
            let dr = r.sub(r0).sub(angle(u, w)?.sub(start).mul(slope));
            if !bounded(dr) {
                return None;
            }
            sample = sample.max(dr.mag());
        }
        // Bernstein's inequality for trigonometric polynomials
        // twice after cosine substitution. The slope vanishes at
        // a maximum of absolute value, including the endpoints.
        let bound = val(sample)
            .add(tail)
            .div(one.sub(loss))?
            .add(tail)
            .add(val(plane));
        if !bounded(bound) {
            return None;
        }
        worst = worst.max(bound.hi);
    }
    let correction = val(ends[0]?.max(ends[1]?)).mul(r0.hull(r1).add(val(slope.mag())));
    let result = val(worst).add(correction);
    bounded(result).then_some(result.hi)
}

// In a nearly radial end, angle is a poor coordinate. Project
// along the middle radial direction instead. Strictly ordered
// projections give a one-to-one parameter; bound transverse
// displacement by convexity, longitudinal by the two endpoints.
fn radial_end(
    curve: &crate::geom::Curve,
    range: (f64, f64),
    center: Iv3,
    middle: Iv,
    width: Iv,
    r0: Iv,
    r1: Iv,
) -> Option<f64> {
    use crate::geom::Curve;
    let (lo, hi) = range;
    if !lo.is_finite() || !hi.is_finite() || lo >= hi {
        return None;
    }
    let c = middle.cos();
    let s = middle.sin();
    let axial = |p: Iv3| p.0[1].mul(c).add(p.0[2].mul(s));
    let off = |p: Iv3| {
        let mut r2 = p.0[1].mul(s).sub(p.0[2].mul(c)).sqr().add(p.0[0].sqr());
        r2.lo = r2.lo.max(0.);
        r2.sqrt()
    };
    let mut transverse = 0_f64;
    let ends = match curve {
        Curve::Line(line) => {
            let at = |t| {
                Iv3::point(line.origin)
                    .sub(center)
                    .add(Iv3::point(line.dir).scale(Iv::point(t)))
            };
            [at(lo), at(hi)]
        }
        Curve::Intersection(arc) => {
            let n = &arc.approx;
            let k = n.knots();
            let pts = n.control_points();
            let p = n.degree();
            if n.period().is_some() || !(k[p] <= lo && hi <= k[pts.len()]) {
                return None;
            }
            let point = |i: usize| Iv3::point(pts[i]).sub(center);
            let first = k.partition_point(|&t| t <= lo).checked_sub(1)?;
            let last = k.partition_point(|&t| t < hi).checked_sub(1)?;
            for j in first - p..=last {
                transverse = transverse.max(off(point(j))?.hi);
                if j < last
                    && (k[j + p + 1] <= k[j + 1]
                        || axial(point(j + 1).sub(point(j))).mul(r1.sub(r0)).lo <= 0.)
                {
                    return None;
                }
            }
            [
                Wall::rail(k, p, first, lo, point)?,
                Wall::rail(k, p, last, hi, point)?,
            ]
        }
        _ => return None,
    };
    if axial(ends[1].sub(ends[0])).mul(r1.sub(r0)).lo <= 0. {
        return None;
    }
    let mut delta = 0_f64;
    for (p, r) in ends.into_iter().zip([r0, r1]) {
        delta = delta.max(axial(p).sub(r).mag());
        transverse = transverse.max(off(p)?.hi);
    }
    let err = Iv::point(delta)
        .add(Iv::point(transverse))
        .add(r0.hull(r1).scale(width.mag()).scale(0.5));
    bounded(err).then_some(err.hi)
}

type SectionRails = (Iv, f64, f64, f64, [[f64; 2]; 4], SectionErrors);

// The four longitudinal edges suggest a common screw. A knot walk
// proposes the number of turns only. Endpoint angles determine the
// rate on that lift, without summing the rounding of each step.
// Acceptance depends on the subsequent continuous wall checks.
pub(super) fn read_band(body: &Brep, axis: Vec3) -> Option<SectionRails> {
    use std::f64::consts::TAU;
    if axis.x != 0. || !axis.is_finite() {
        return None;
    }
    let mut planes = body.face_ids().filter_map(|f| match &body.face(f).surface {
        Surface::Plane(p) => Some(p.frame.origin.x),
        _ => None,
    });
    let ends = Iv::new(planes.next()?, planes.next()?);
    if planes.next().is_some() || !bounded(ends) || ends.lo >= ends.hi {
        return None;
    }
    let mut rails = Vec::new();
    for e in body.edge_ids() {
        let edge = body.edge(e);
        let Some(crate::geom::Curve::Nurbs(n)) = &edge.curve else {
            continue;
        };
        let (l, h) = edge.range;
        let (p, q) = (n.eval(l) - axis, n.eval(h) - axis);
        let mut last = p;
        let mut total = 0.;
        let angle = |a: Vec3, b: Vec3| (a.y * b.z - a.z * b.y).atan2(a.y * b.y + a.z * b.z);
        for &t in n.knots() {
            if l < t && t < h {
                let next = n.eval(t) - axis;
                total += angle(last, next);
                last = next;
            }
        }
        total += angle(last, q);
        let turn = angle(p, q);
        let spin = turn + TAU * ((total - turn) / TAU).round();
        if !(spin > 0. && p.x < q.x) {
            return None;
        }
        rails.push((p.y.hypot(p.z), q.y.hypot(q.z), spin / (q.x - p.x), p, q, e));
    }
    rails.sort_by(|a, b| a.0.total_cmp(&b.0));
    if rails.len() != 4 {
        return None;
    }
    let rise = 4. / rails.iter().map(|r| r.2).sum::<f64>();
    let slope = if body
        .face_ids()
        .any(|f| matches!(body.face(f).surface, Surface::Cylinder(_)))
    {
        0.
    } else {
        rails
            .iter()
            .map(|r| (r.1 - r.0) / (r.4.x - r.3.x))
            .sum::<f64>()
            / 4.
    };
    let r = rails
        .iter()
        .map(|&(a, b, _, p, q, _)| ((a - slope * p.x) + (b - slope * q.x)) / 2.)
        .collect::<Vec<_>>();
    let base = r.iter().sum::<f64>() / 4.;
    let half = (r[2] + r[3] - r[0] - r[1]) / 4.;
    if !(half > 0. && rise > 0.) {
        return None;
    }
    let mut corners = [[0.; 2]; 4];
    for (pair, offset, indices) in [(&rails[..2], -half, [0, 1]), (&rails[2..], half, [3, 2])] {
        // At the inner radius the outgoing axial edge is at
        // the high phase. At the outer radius it is at the low.
        let mut seen = [false; 2];
        for &(_, _, _, p, q, e) in pair {
            let face = body.edge_uses(e).iter().find(|&&id| {
                let lp = body.coedge(id).lp;
                body.lp(lp).coedges.iter().any(|&c| {
                    let other = body.coedge(c).edge;
                    other != e && pair.iter().any(|r| r.5 == other)
                })
            })?;
            let high = body.coedge(*face).reversed == (offset > 0.);
            let j = usize::from(high);
            if seen[j] {
                return None;
            }
            seen[j] = true;
            let w = p.x / rise - p.z.atan2(p.y);
            let z = q.x / rise - q.z.atan2(q.y);
            let mid = w + ((z - w) - TAU * ((z - w) / TAU).round()) / 2.;
            corners[indices[j]] = [offset, mid - TAU * (mid / TAU).round()];
        }
        let [a, b] = indices;
        if corners[b][1] < corners[a][1] {
            corners[b][1] += TAU
        }
        if !(0. < corners[b][1] - corners[a][1] && corners[b][1] - corners[a][1] < TAU) {
            return None;
        }
    }
    let move_by = TAU
        * ((corners[0][1] + corners[1][1] - corners[2][1] - corners[3][1]) / (2. * TAU)).round();
    corners[2][1] += move_by;
    corners[3][1] += move_by;
    let errors = ring(body, axis, base, slope, rise, ends, corners)?;
    Some((ends, base, slope, rise, corners, errors))
}

#[test]
fn finite_sections_follow_the_axial_advance_and_the_angular_seam() {
    use crate::{
        boolean,
        math::{Frame, Vec2},
        primitive,
        profile::Profile,
        sweep::{Helix, helix},
    };
    use std::f64::consts::{PI, TAU};
    let axis = Vec3::new(0., 6., 0.);
    let sketch = Frame::new(axis, Vec3::Z, Vec3::X).unwrap();
    for (rise, offset) in [(1., 0.), (2., 0.25), (1., PI)] {
        let shift = offset * rise;
        let profile = Profile::rect(Vec2::new(shift, 1.5), 0.75 * rise, 1.);
        let screw = Helix {
            origin: axis,
            axis: Vec3::X,
            rise,
            sign: 1.,
        };
        let tool = helix(&profile, &sketch, &screw, TAU, "strip").unwrap();
        let base = Frame::new(Vec3::new(shift + 2. * rise, 3., -3.), Vec3::Z, Vec3::X).unwrap();
        let slab = primitive::block(&base, Vec3::new(2. * rise, 6., 6.), "stock").unwrap();
        let cut = boolean::intersection(&tool, &slab).unwrap();
        let mut checked = 0;
        for f in cut.face_ids() {
            let Some(wall) = Wall::of(&cut, f) else {
                continue;
            };
            let domain = crate::boolean::face_domain(&cut, f);
            let mut samples = domain.samples()[0].clone();
            end_collars(&cut, f, wall.ends, &samples).unwrap();
            for (i, &co) in cut.lp(cut.face(f).loops[0]).coedges.iter().enumerate() {
                let use_ = cut.coedge(co);
                if !matches!(use_.pcurve, PCurve::Projected { .. }) {
                    continue;
                }
                let Surface::Plane(plane) =
                    &cut.face(cut.coedge_face(cut.partner(co).unwrap())).surface
                else {
                    panic!()
                };
                let (a, b) = cut.edge(use_.edge).range;
                let mut ts = [a, (a + b) * 0.5, b];
                if use_.reversed {
                    ts.reverse();
                }
                let mut uv = cut.coedge_uvs(co, &ts);
                let range = wall.axial_polygon(&uv).unwrap();
                let cap = Iv::point(plane.frame.origin.x).spread(tol::LINEAR);
                assert!(cap.holds_inside(range));
                let other = wall.domain.mid();
                let rail = &mut samples[(i + 1) % 4][0];
                let original = *rail;
                if wall.along_v {
                    rail.y = other
                } else {
                    rail.x = other
                }
                assert!(end_collars(&cut, f, wall.ends, &samples).is_none());
                samples[(i + 1) % 4][0] = original;
                if wall.along_v {
                    uv[1].y = other;
                } else {
                    uv[1].x = other;
                }
                assert!(!cap.holds_inside(wall.axial_polygon(&uv).unwrap()));
                assert!(wall.axial_polygon(&[]).is_none());
                uv[1].x = f64::NAN;
                assert!(wall.axial_polygon(&uv).is_none());
                checked += 1;
            }
        }
        assert_eq!(checked, 4);
        super::phase::check_section(&cut, axis, shift + 3. * rise);
        let (ends, r, k, h, corners, errors) = read_band(&cut, axis).unwrap();
        assert_eq!(ends, Iv::new(shift + 2. * rise, shift + 4. * rise));
        assert!(errors.boundary.into_iter().all(|e| e <= tol::LINEAR));
        assert!((h - rise).abs() * TAU < tol::LINEAR);
        assert_eq!(k, 0.);
        for ([d, w], (radius, side)) in
            corners
                .into_iter()
                .zip([(1., -1.), (1., 1.), (2., 1.), (2., -1.)])
        {
            assert!((r + d - radius).abs() < tol::LINEAR);
            let difference = w - (offset + side * 0.375);
            assert!((difference - TAU * (difference / TAU).round()).abs() * radius < tol::LINEAR);
        }
        assert!(read_band(&slab, axis).is_none());
        assert!(read_band(&cut, axis + Vec3::Y * tol::LINEAR.sqrt()).is_none());
    }
}
