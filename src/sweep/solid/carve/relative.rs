//! The first divided difference of a plane's height under two steady motions.

use super::super::motion::{Motion, Twist};
use crate::{
    geom::Curve,
    math::{Vec2, Vec3},
};

/// For a twist T and a displacement d, send T(y) to
/// D(y) = (exp(−dT)y − y)/d and its derivative in d. The same map
/// takes ω × v to the linear part of D applied to a vector v.
/// Integrating Rodrigues' rotation formula for the velocity leaves
/// the axial velocity unchanged and gives sinc and (1 − cos z)/z
/// for the two perpendicular components, z = d |ω|.
fn divided(w: Vec3, d: f64) -> impl Fn(Vec3) -> (Vec3, Vec3) {
    let speed = w.norm();
    let axis = if speed == 0.0 { Vec3::ZERO } else { w / speed };
    let z = d * speed;
    let sinc = |x: f64| if x == 0.0 { 1.0 } else { x.sin() / x };
    let s = sinc(z);
    let h = sinc(0.5 * z);
    let c = 0.5 * h * h;
    // Avoid cancellation in sinc′. For |z| ≤ 1 the alternating
    // series has decreasing terms; the next bounds the remainder.
    let ds = if z.abs() <= 1.0 {
        let mut term = -z / 3.0;
        let mut sum = term;
        let mut k = 1.0;
        loop {
            term *= -z * z / (2.0 * k * (2.0 * k + 3.0));
            if term.abs() <= f64::EPSILON * sum.abs() {
                break sum;
            }
            sum += term;
            k += 1.0;
        }
    } else {
        (z.cos() - s) / z
    };
    move |v| {
        let axial = axis * axis.dot(v);
        let across = w.cross(v);
        (
            across * (d * c) - v * s + axial * (s - 1.0),
            across * (s - c) - (v - axial) * (speed * ds),
        )
    }
}

/// [`super::walk::Net::quotient`] for an edge on a plane of normal n.
/// In the frame of the first pose at the edge's instant, the relative
/// motion is exp(−dA) exp(−dB), with the second twist B expressed in
/// that frame. Its divided displacement is D_A(y) + R_A D_B(y).
pub(super) fn contact(
    motion: &Motion,
    q: Vec2,
    at: f64,
    curve: &Curve,
    n: Vec3,
) -> Option<(f64, Vec2, f64)> {
    let Motion::Then(first, last) = motion else {
        return None;
    };
    let (a, b) = (first.steady()?, last.steady()?);
    let pose = first.rate(q.x).0;
    let inv = pose.inverse();
    let b = Twist {
        omega: inv.vector(b.omega),
        v: inv.vector(b.at(pose.t)),
    };
    let d = at - q.x;
    let (y, dy) = curve.d1(q.y);
    let da = divided(a.omega, d);
    let db = divided(b.omega, d);
    let rotate = |v: Vec3| v + da(a.omega.cross(v)).0 * d;
    let (u, du) = da(a.at(y));
    let (v, dv) = db(b.at(y));
    let value = u + rotate(v);
    let end = du + rotate(dv - a.omega.cross(v));
    // At fixed d only B's frame changes. Differentiate the point
    // entering that frame and the vector coming back out of it.
    let change = rotate(db(b.omega.cross(a.at(y))).0 - a.omega.cross(v));
    let slope = da(a.omega.cross(dy)).0 + rotate(db(b.omega.cross(dy)).0);
    Some((
        n.dot(value),
        Vec2::new(n.dot(change - end), n.dot(slope)),
        n.dot(end),
    ))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{geom::Line, sweep::Helix, tol};
    use std::f64::consts::PI;

    #[test]
    fn a_radial_edge_screwed_then_slid_returns_to_its_planes() {
        let screw = Motion::Screw {
            screw: Helix {
                origin: Vec3::ZERO,
                axis: Vec3::Z,
                rise: 1.0,
                sign: 1.0,
            },
            from: 0.0,
            to: PI,
        };
        let motion = Motion::Then(Box::new(screw), Box::new(Motion::Slide(Vec3::X)));
        let edge = Curve::Line(Line {
            origin: Vec3::ZERO,
            dir: Vec3::X,
        });
        let q = Vec2::new(0.5, 2.0);
        // The inverse placement at t leaves height −πd and ordinate
        // −u sin(πd) + d sin(πt), where d = t − τ, u the radius.
        for t in [0.0, 0.5, 1.0] {
            let d = t - q.x;
            let (s, ds) = if d == 0.0 { (PI, 0.0) } else { (2.0, -2.0 / d) };
            let (v, g, end) = contact(&motion, q, t, &edge, Vec3::Y).unwrap();
            let expected = Vec3::new((PI * t).sin() - q.y * s, q.y * ds, -s);
            assert!(expected.dist(Vec3::new(v, g.x, g.y)) <= tol::LINEAR);
            assert!((end + q.y * ds - PI * (PI * t).cos()).abs() <= tol::LINEAR);
            let (v, g, end) = contact(&motion, q, t, &edge, Vec3::Z).unwrap();
            assert!((v + PI).abs() + g.norm() + end.abs() <= tol::LINEAR);
        }
    }
}
