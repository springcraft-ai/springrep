//! Distance bounds for face grids and edge samples.

use std::f64::consts::TAU;

use super::{Aabb, Curve, Domain, Point3, Surface, Vec2, Vec3, csi, ssi, tol};
use crate::mesh::bvh::point_gap;

pub(super) fn apart(from: &Domain, to: &Domain, region: &Aabb, n: usize) -> bool {
    let speed = match profile(from) {
        Some((_, speed)) => speed,
        None if ssi::analytic(&from.surface) => 0.,
        None => return false,
    };
    let far = far_from(&to.surface, profile(to));
    let origin = |s: &Surface| match s {
        Surface::Plane(p) => p.frame.origin.norm(),
        Surface::Revolution(r) => r.origin.norm(),
        _ => s.band_frame().map_or(0., |f| f.origin.norm()),
    };
    let scale = 1. + origin(&from.surface) + origin(&to.surface);
    let clear = |at: Vec2, h: Vec2| {
        let (p, u, v) = from.surface.d1(at.x, at.y);
        let h = h + Vec2::new(at.x.abs(), at.y.abs()) * 1e-13;
        // Travel along u first, then v. On the five analytic surfaces each leg has
        // constant speed and the second's is independent of u, even on a cone.
        let reach = match &from.surface {
            Surface::Revolution(r) => {
                (p - r.origin).cross(r.axis.unit_or_zero()).norm() * h.x + speed * h.y
            }
            Surface::Extrusion(_) => speed * h.x + v.norm() * h.y,
            _ => u.norm() * h.x + v.norm() * h.y,
        };
        let r = reach * (1. + 1e-9) + tol::LINEAR + 1e-12 * (scale + p.norm());
        r.is_finite() && (point_gap(region, p) > r || far(p, r))
    };
    let half = (from.hi - from.lo) * (0.5 / n as f64);
    (0..n).all(|i| {
        (0..n).all(|j| {
            let offset = Vec2::new(half.x * (2 * i + 1) as f64, half.y * (2 * j + 1) as f64);
            cell_apart(&clear, from.lo + offset, half, 3)
        })
    })
}

fn cell_apart(clear: &impl Fn(Vec2, Vec2) -> bool, at: Vec2, h: Vec2, depth: u8) -> bool {
    let half = h * 0.5;
    let (x, y) = (half, Vec2::new(half.x, -half.y));
    let away = |q| cell_apart(clear, q, half, depth - 1);
    clear(at, h) || depth > 0 && [at + x, at - x, at + y, at - y].into_iter().all(away)
}

/// Which intervals between samples may reach the surface. A distance read
/// along the normal at a projected foot cannot prove an interval clear.
pub(super) fn near_intervals(c: &Curve, s: &Surface, at: &[f64]) -> Option<Vec<bool>> {
    let last = at.len() - 1;
    // A projection can run past an open extrusion's end, or read a
    // zero along the end tangent of a bounded meridian.
    let (profile, scale) = match s {
        Surface::Extrusion(e) => (&e.curve, 1.),
        Surface::Revolution(r) => (&r.curve, 1. + r.origin.norm()),
        _ => return None,
    };
    let (Curve::Circle(_) | Curve::Ellipse(_)) = profile else {
        return None;
    };
    let speed = match c {
        Curve::Line(l) => l.dir.norm(),
        _ => speed_bound(c, at[0], at[last])?,
    };
    let far = far_from(s, Some((profile, speed_bound(profile, 0., TAU)?)));
    let mut near = vec![true; last];
    let mut i = 0;
    while i < last {
        let p = c.eval(at[i]);
        let pad = 2. * tol::LINEAR + 1e-12 * (scale + p.norm());
        // Double the number of intervals covered from the same point while
        // the distance bound exceeds the most the curve can travel.
        let mut end = i;
        let mut step = 1;
        while end < last {
            let j = (i + step).min(last);
            let h = (at[j] - at[i]).abs() + 1e-13 * (at[i].abs() + at[j].abs());
            let r = speed * h * (1. + 1e-9) + pad;
            if !r.is_finite() || !far(p, r) {
                break;
            }
            end = j;
            step *= 2;
        }
        near[i..end].fill(false);
        i = end.max(i + 1);
    }
    Some(near)
}

fn profile(d: &Domain) -> Option<(&Curve, f64)> {
    let (c, lo, hi) = match &d.surface {
        Surface::Extrusion(e) => (&e.curve, d.lo.x, d.hi.x),
        Surface::Revolution(r) => (&r.curve, d.lo.y, d.hi.y),
        _ => return None,
    };
    Some((c, speed_bound(c, lo, hi)?))
}

fn speed_bound(c: &Curve, lo: f64, hi: f64) -> Option<f64> {
    let bound = match c {
        Curve::Circle(k) => k.radius.abs(),
        Curve::Ellipse(k) => k.major.abs().max(k.minor.abs()),
        Curve::BSpline(b) if !b.is_periodic() && lo >= b.domain().0 && hi <= b.domain().1 => {
            // A spline derivative is a convex combination of these control vectors.
            let (p, k, q) = (b.degree(), b.knots(), b.control_points());
            let mut speed = 0.0_f64;
            for i in 1..q.len() {
                let v = (q[i] - q[i - 1]) * (p as f64 / (k[i + p] - k[i]));
                if !v.is_finite() {
                    return None;
                }
                speed = speed.max(v.norm());
            }
            speed
        }
        _ => return None,
    };
    bound.is_finite().then_some(bound)
}

// Dropping the coordinate along a ruling or taking radius and height cannot
// increase distances. The whole sweep then lies in the image of its profile.
fn far_from(s: &Surface, profile: Option<(&Curve, f64)>) -> impl Fn(Point3, f64) -> bool {
    let analytic = ssi::analytic(s);
    let flat = |p: Point3| match s {
        Surface::Extrusion(e) => p.cross(e.dir.unit_or_zero()),
        Surface::Revolution(r) => {
            let d = p - r.origin;
            let z = r.axis.unit_or_zero();
            Vec3::new(d.cross(z).norm(), d.dot(z), 0.)
        }
        _ => p,
    };
    // Each arc lies in a ball about its middle of radius half its parameter width
    // times the speed bound. Cover the whole profile once.
    let cover = profile.map(|(c, speed)| {
        let (a, b) = c.domain();
        const N: usize = 64;
        let h = (b - a) / (2 * N) as f64;
        let pad = 1e-13 * (a.abs() + b.abs());
        let radius = speed * (h + pad) * (1. + 1e-9);
        std::array::from_fn::<_, N, _>(|i| {
            let p = c.eval(a + (2 * i + 1) as f64 * h);
            (flat(p), radius + 1e-12 * p.norm())
        })
    });
    move |p, r| {
        if analytic {
            return csi::signed_distance(s, p).abs() > r;
        }
        let Some(balls) = &cover else { return false };
        let q = flat(p);
        let gap = r + 1e-12 * q.norm();
        balls.iter().all(|(c, radius)| c.dist(q) > gap + radius)
    }
}
