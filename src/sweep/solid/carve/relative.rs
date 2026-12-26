//! Divided differences of a plane's height under two steady motions.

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

/// The two twists in the frame of the first pose at `tau`.
fn twists(motion: &Motion, tau: f64) -> Option<(Twist, Twist)> {
    let Motion::Then(first, last) = motion else {
        return None;
    };
    let (a, b) = (first.steady()?, last.steady()?);
    let pose = first.rate(tau).0;
    let inv = pose.inverse();
    Some((
        a,
        Twist {
            omega: inv.vector(b.omega),
            v: inv.vector(b.at(pose.t)),
        },
    ))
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
    let (a, b) = twists(motion, q.x)?;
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

/// Send T(y) to E(y) = (D(y) + T(y))/d and its derivative in d.
/// With W v = ω × v, Rodrigues' formula gives E = c W T − d k W² T,
/// c = (1 − cos z)/z² and k = (1 − sinc z)/z².
fn second(w: Vec3, d: f64) -> impl Fn(Vec3) -> (Vec3, Vec3) {
    let speed = w.norm();
    let z = speed * d;
    // Sum c, c′, k and (z k)′ together. Up to one radian the terms
    // decrease in magnitude; stop when none changes its sum.
    let (c, dc, k, dk) = if z.abs() <= 1.0 {
        let mut sums = (0.5, 0.0, 1.0 / 6.0, 1.0 / 6.0);
        let mut term = 0.5;
        let mut j = 2.0;
        loop {
            let over_z = -z * term / ((j + 1.0) * (j + 2.0));
            term = over_z * z;
            let (c, dc, k, dk) = sums;
            let next = (
                c + term,
                dc + j * over_z,
                k + term / (j + 3.0),
                dk + (j + 1.0) * term / (j + 3.0),
            );
            if sums == next {
                break sums;
            }
            sums = next;
            j += 2.0;
        }
    } else {
        let s = z.sin() / z;
        let c = 2.0 * ((0.5 * z).sin() / z).powi(2);
        let k = (1.0 - s) / (z * z);
        (c, (s - 2.0 * c) / z, k, (s - z.cos()) / (z * z) - k)
    };
    move |u| {
        let v = w.cross(u);
        let b = w.cross(v);
        (v * c - b * (d * k), v * (speed * dc) - b * dk)
    }
}

/// A grazing generator y on its own plane has zero height and rate.
/// Removing both from the composed displacement leaves
/// E_A(y) + R_A E_B(y) − linear(D_A) B(y).
pub(super) fn graze(
    motion: &Motion,
    tau: f64,
    at: f64,
    [y, yt, yu]: [Vec3; 3],
    n: Vec3,
) -> Option<(f64, Vec2, f64)> {
    let (a, b) = twists(motion, tau)?;
    let d = at - tau;
    let wa = |v| a.omega.cross(v);
    let wb = |v| b.omega.cross(v);
    let da = divided(a.omega, d);
    let ea = second(a.omega, d);
    let eb = second(b.omega, d);
    let rotate = |v| v + da(wa(v)).0 * d;
    let (ay, by) = (a.at(y), b.at(y));
    let (u, du) = ea(ay);
    let (v, dv) = eb(by);
    let (h, dh) = da(wa(by));
    let value = u + rotate(v) - h;
    let end = du + rotate(dv - wa(v)) - dh;
    let slope = ea(wa(yu)).0 + rotate(eb(wb(yu)).0) - da(wa(wb(yu))).0;
    // At fixed d the generator enters B's frame with velocity yt + A(y).
    let entering = wb(yt + ay);
    let change = ea(wa(yt)).0 + rotate(eb(entering).0 - wa(v)) - da(wa(entering - wa(by))).0;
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
        // On the plane y = 0 the grazing line is x = sin(πτ)/π.
        // Its returning height is d sin(πt) − x sin(πd). At τ = 1/2
        // the first term left is −π²d³/3.
        let line = [Vec3::X / PI, Vec3::ZERO, Vec3::Z];
        for t in [0.0, 0.5, 1.0] {
            let d = t - 0.5;
            let (v, g, end) = graze(&motion, 0.5, t, line, Vec3::Y).unwrap();
            let expected = if d == 0.0 {
                Vec3::new(0.0, -2.0 * PI * PI / 3.0, -PI * PI / 3.0)
            } else {
                // At either endpoint sin(πd) = 2d, so the height
                // divided by d² is odd and both partials are even.
                Vec3::new(-2.0 / (PI * d), -16.0 / PI, 16.0 / PI - 2.0 * PI)
            };
            assert!(expected.dist(Vec3::new(v, g.x, end)) + g.y.abs() <= tol::LINEAR);
        }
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
