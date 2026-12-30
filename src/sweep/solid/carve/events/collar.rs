// A winding query can subdivide an end chord only if its computed
// distance is at most four times the middle deviation (chord_angles).
// Enclose the entire region where that first subdivision is possible.
// This avoids making any assumption about projections on later chords.
fn chord_reach(
    a: crate::math::Vec2,
    b: crate::math::Vec2,
    middle: crate::math::Vec2,
) -> Option<f64> {
    let p = Iv::point;
    let dev = middle.dist((a + b) * 0.5);
    if !dev.is_finite() {
        return None;
    }
    // In segment_distance the fraction is clamped. Compare the
    // computed nearest point to the exact convex combination at
    // that same fraction. Pay for subtraction, product and sum.
    let round = |x: Iv| p(x.mag()).scale(f64::EPSILON).add(p(f64::MIN_POSITIVE));
    let mut reach = 0_f64;
    for (u, v) in [(a.x, b.x), (a.y, b.y)] {
        let d = p(v - u);
        let err = round(p(v).sub(p(u)))
            .add(round(d))
            .add(round(p(u).add(d.mul(Iv::new(0., 1.)))));
        // A factor two covers rounding in the norm: for a coordinate
        // above twice sqrt(MIN_POSITIVE), subtraction, square, sum
        // and square root each retain at least 1-EPSILON relatively.
        // Include the entire smaller range even if its square vanishes.
        let guard = err
            .add(p(dev).scale(2. * 4.))
            .add(p(f64::MIN_POSITIVE.sqrt()).scale(2.));
        if !bounded(guard) {
            return None;
        }
        reach = reach.max(guard.hi);
    }
    Some(reach)
}

#[test]
fn a_bowed_end_extends_the_region_that_can_request_a_new_projection() {
    use crate::math::Vec2;
    let a = Vec2::new(-1., 0.);
    let b = Vec2::new(1., 0.);
    let bow = Vec2::new(0., tol::LINEAR);
    assert!(chord_reach(a, b, Vec2::ZERO).unwrap() < tol::LINEAR);
    for (l, r) in [(a, b), (b, a)] {
        let reach = chord_reach(l, r, bow).unwrap();
        assert!(reach >= 4. * tol::LINEAR);
        assert!(chord_reach(l, r, Vec2::new(f64::NAN, 0.)).is_none());
    }
}

impl Support {
    // For a side already accepted by ring, bound both the end chords
    // and the straight joins to the two rails. At twice the largest
    // join length from each join the angular gradient integrates to
    // at most 1/2 radian per join. All four missing angles together
    // are therefore below pi, the rounding threshold for winding.
    pub(super) fn clear_joins(&self, body: &Brep, radii: Iv, heights: Iv) -> Option<()> {
        use crate::boolean::domain::Run;
        let p = Iv::point;
        for f in body.face_ids() {
            let face = body.face(f);
            if matches!(face.surface, Surface::Plane(_)) {
                continue;
            }
            let domain = crate::boolean::face_domain(body, f);
            let [samples] = domain.samples() else {
                return None;
            };
            let [loop_id] = face.loops[..] else {
                return None;
            };
            let ids = &body.lp(loop_id).coedges;
            if samples.len() != 4 || ids.len() != 4 {
                return None;
            }
            let mut join = 0_f64;
            for k in 0..4 {
                let a = *samples[k].last()?;
                let b = *samples[(k + 1) % 4].first()?;
                let gap = p(p(a.x).sub(p(b.x)).mag()).add(p(p(a.y).sub(p(b.y)).mag()));
                if !bounded(gap) {
                    return None;
                }
                join = join.max(gap.hi);
            }
            let frozen = domain.clone().frozen();
            for (j, &id) in ids.iter().enumerate() {
                if !matches!(body.coedge(id).pcurve, PCurve::Projected { .. }) {
                    continue;
                }
                let mate = body.coedge_face(body.partner(id)?);
                let Surface::Plane(cap) = &body.face(mate).surface else {
                    return None;
                };
                let mut pad = p(join).scale(2.).hi;
                let n = samples[j].len().checked_sub(1)?;
                for (i, pair) in samples[j].windows(2).enumerate() {
                    let (a, b) = (pair[0], pair[1]);
                    let reach = |tr: &dyn Run| {
                        let t = 0.5
                            * (tr.param(i as f64 / n as f64) + tr.param((i + 1) as f64 / n as f64));
                        chord_reach(a, b, tr.uv(&domain.surface, t, (a + b) * 0.5))
                    };
                    pad = pad
                        .max(reach(&domain.loops[0][j])?)
                        .max(reach(&frozen.loops[0][j])?);
                }
                let mut path = vec![*samples[(j + 3) % 4].last()?];
                path.extend_from_slice(&samples[j]);
                path.push(*samples[(j + 1) % 4].first()?);
                let x = p(cap.frame.origin.x);
                let collar = match &face.surface {
                    Surface::Nurbs(_) => Wall::of(body, f)?.axial_neighborhood(&path, pad)?,
                    Surface::Cylinder(_) => path.iter().fold(x, |r, q| r.hull(p(q.y))).spread(pad),
                    _ => return None,
                };
                if self.gap(collar.hull(x), radii, heights)? <= 0. {
                    return None;
                }
            }
        }
        Some(())
    }
}
