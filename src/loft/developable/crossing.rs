//! The convex hull of two crossing circles on perpendicular planes.
use super::*;
use crate::{
    geom::{NurbsSurface, bernstein::Net},
    profile::Segment,
    sew,
    topo::FaceName,
};
use std::f64::consts::{FRAC_PI_2, PI};

fn circle(s: &Section) -> Result<(Point3, f64)> {
    if let [lp] = s.profile.loops.as_slice()
        && let [edge] = lp.segments.as_slice()
        && let Segment::Circle { center, radius, .. } = edge.segment
        && radius > tol::LINEAR
        && radius.is_finite()
    {
        return Ok((s.frame.to_world(Vec3::new(center.x, center.y, 0.)), radius));
    }
    invalid("a perpendicular developable loft needs two circles")
}

/// Bound the distance to a pair of exact contacts over a whole Bezier
/// span. On the first half keep the first contact's direction, on the
/// other exchange the circles and reverse x. This puts the pole (where
/// recovering a transverse coordinate from x is ill-conditioned) on
/// the circle whose direction we keep.
fn bounded(rows: &[[f64; 4]], l: f64, right: bool, limit: f64) -> bool {
    let net = |i: usize| Net {
        rows: rows.len(),
        cols: 1,
        c: rows.iter().map(|row| row[i]).collect(),
    };
    let (u, v, j, w) = if right {
        (net(2).scaled(-1.), net(3), net(0).scaled(-1.), net(1))
    } else {
        (net(0), net(1), net(2), net(3))
    };
    let one = Net {
        rows: rows.len(),
        cols: 1,
        c: vec![1.; rows.len()],
    };
    // Bernstein coefficients enclose each polynomial by convexity.
    // |length - 1| <= |length² - 1|. Clamp u to the negative half
    // and v to the upper half before normalizing, paying twice the
    // clamping distance by the triangle inequality.
    let bound = |p: Net| p.c.iter().map(|x| x.abs()).fold(0., f64::max);
    let unit = one.times(&one);
    let radius = |x: &Net, y: &Net| bound(x.times(x).plus(&y.times(y)).minus(&unit));
    let first = radius(&u, &v) + 2. * (u.range().1.max(0.) + (-v.range().0).max(0.));
    if first >= limit || first >= 0.5 {
        return false;
    }
    // For the corrected U <= 0, J = U/(1-lU). Bound |J-j| from
    // the common-support residual, since 1-lU >= 1.
    let residual = bound(u.minus(&j).times(&one).plus(&u.times(&j).scaled(l)));
    let dx = residual + first * (1. + l * bound(j.clone()));
    // W = sqrt(1-J²) >= sqrt(1-1/(1+l)²). Factor W²-w²
    // and account for any negative excursion of w.
    let floor = (l * (2. + l)).sqrt() / (1. + l);
    let dy = (radius(&j, &w) + dx * (1. + bound(j))) / floor + 2. * (-w.range().0).max(0.);
    dx.hypot(dy) < limit
}

pub(super) fn hull(a: &Section, b: &Section, feature: &str) -> Result<crate::topo::Brep> {
    let (o, r) = circle(a)?;
    let (q, s) = circle(b)?;
    let h = q.dist(o);
    if !(h > tol::LINEAR
        && h < 2. * r - tol::LINEAR
        && (s - r).abs() <= tol::LINEAR
        && (q - o).dot(a.frame.z).abs() <= tol::LINEAR
        && (q - o).dot(b.frame.z).abs() <= tol::LINEAR)
    {
        return invalid("equal crossing circles need distinct centers on the planes' intersection");
    }
    let x = (q - o) / h;
    let y = a.frame.z.cross(x);
    let z = b.frame.z.cross(x);
    // Normalize the supporting normal so its projection into the first
    // plane has length 1. If its x component is u, equal supports give
    // the length of the second projection as k = 1 - h u/r. Thus the
    // contacts have axial coordinates u and u/k relative to their centers.
    // Substitute sin² to remove the square roots at the two ends.
    let l = h / r;
    let width = 1. + 1. / (1. + l);
    let contacts = |t: f64| {
        let (sn, cs) = (FRAC_PI_2 * t).sin_cos();
        let u = width * sn * sn - 1.;
        let k = 1. - l * u;
        let v = sn * (width * (1. - u)).sqrt();
        let w = cs * (width * (1. + l) * (k + u)).sqrt();
        [u, v, u / k, w / k]
    };
    const P: usize = 7;
    let nodes: Vec<_> = (0..=P)
        .map(|i| 0.5 * (1. - (PI * i as f64 / P as f64).cos()))
        .collect();
    let fit = super::super::rail::bezier_fit(&nodes, P)?;
    for n in [4, 8, 16, 32, 64, 128] {
        // Split where u = j = 0. Pin this common ruling exactly so
        // both half-curves cover the full range of support directions.
        let mid = (1. / width.sqrt()).asin() / FRAC_PI_2;
        let mut knots = vec![0.; P + 1];
        let mut rows = Vec::new();
        for i in 0..n {
            let (start, len) = if i < n / 2 {
                (0., mid)
            } else {
                (mid, 1. - mid)
            };
            let data: Vec<_> = nodes
                .iter()
                .map(|t| contacts(start + len * ((i % (n / 2)) as f64 + t) / (n / 2) as f64))
                .collect();
            rows.extend(fit.apply(&data).into_iter().skip(usize::from(i > 0)));
            knots.extend(std::iter::repeat_n((i + 1) as f64 / n as f64, P));
        }
        knots.push(1.);
        rows[P * n / 2] = [0., 1., 0., 1.];
        rows[P * n][3] = 0.;
        // A ruling is linear, so its error is bounded by the larger
        // endpoint error. Reserve most of the tolerance for roundoff,
        // placement and sewing.
        if !(0..n).all(|i| {
            bounded(
                &rows[i * P..=i * P + P],
                l,
                i >= n / 2,
                0.1 * tol::LINEAR / r,
            )
        }) {
            continue;
        }
        let patch = |a: f64, b: f64| {
            let ctrl = rows
                .iter()
                .flat_map(|&[u, v, t, w]| {
                    [o + (x * u + y * (a * v)) * r, q + (x * t + z * (b * w)) * r]
                })
                .collect();
            NurbsSurface::new(
                (P, 1),
                (knots.clone(), vec![0., 0., 1., 1.]),
                (rows.len(), 2),
                ctrl,
                None,
            )
        };
        let first = patch(1., 1.)?;
        let pieces = [first, patch(-1., 1.)?, patch(-1., -1.)?, patch(1., -1.)?]
            .into_iter()
            .map(|p| sew::Piece::whole(p, FaceName::SIDE))
            .collect::<Result<Vec<_>>>()?;
        return sew::sew(&pieces, tol::LINEAR, feature);
    }
    Err(Error::Unsupported(
        "a developable circle hull beyond the spline fit tolerance".into(),
    ))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        math::{Frame, Vec2},
        measure,
        profile::Profile,
    };

    #[test]
    fn a_ruling_touches_both_disks_in_one_support_plane() {
        for h in [5., 15.] {
            let a = Section::new(Profile::circle(Vec2::ZERO, 20.), Frame::WORLD);
            let b = Section::new(
                a.profile.clone(),
                Frame::new(Vec3::X * h, Vec3::Y, Vec3::X).unwrap(),
            );
            let body = loft_developable(&[a, b], "hull").unwrap();
            for f in body.face_ids() {
                let face = body.face(f);
                for t in [0.17, 0.43, 0.82] {
                    let n = face.surface.normal(t, 0.5);
                    let n = if face.reversed { -n } else { n };
                    let support = face.surface.eval(t, 0.5).dot(n);
                    assert!((support - 10. * n.x.hypot(n.y)).abs() < tol::LINEAR);
                    assert!((support - h * n.x - 10. * n.x.hypot(n.z)).abs() < tol::LINEAR);
                }
            }
        }
    }

    #[test]
    fn perpendicular_circles_make_an_oloid() {
        for r in [10., 1.] {
            let a = Section::new(Profile::circle(Vec2::ZERO, 2. * r), Frame::WORLD);
            let b = Section::new(
                a.profile.clone(),
                Frame::new(Vec3::X * r, Vec3::Y, Vec3::X).unwrap(),
            );
            let body = loft_developable(&[a, b], "hull").unwrap();
            let area = measure::area(&body);
            let volume = measure::volume(&body);
            assert!(
                (area / (4. * PI * r * r) - 1.).abs() < 1e-7,
                "{area} {volume}"
            );
            // V = 2 r³ (2 E + K)/3 at elliptic parameter 3/4.
            let mut integrand = |t: f64| {
                let q = (1. - 0.75 * t.sin().powi(2)).sqrt();
                2. * q + 1. / q
            };
            let want =
                2. * r.powi(3) * crate::numeric::integrate(&mut integrand, 0., FRAC_PI_2, 1e-12)
                    / 3.;
            assert!((volume / want - 1.).abs() < 1e-7, "{volume}");
        }
    }
}
