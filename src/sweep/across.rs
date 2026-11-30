//! Whether a profile crosses the axis it turns about, decided from each segment's exact extremes
//! across the axis line rather than from points sampled along it.

use std::f64::consts::TAU;

use crate::{
    Result,
    error::invalid,
    math::{Vec2, Vec3},
    profile::{Profile, Segment},
    tol,
};

/// Whether some point `p` of `seg` has `n·p + c` above the tolerance, decided from the segment's
/// exact extremes of that linear function: a line's ends; an arc's, a circle's or an ellipse's
/// ends and the stationary point of `A cos t + B sin t` in its sweep; a spline's ends and the
/// stationary points of its pieces, of degree at most three, solved exactly; and a rational
/// Bézier from its control values, between which it lies, halved where they alone cannot tell.
fn beyond(seg: &Segment, n: Vec2, c: f64) -> Result<bool> {
    let g = |p: Vec2| n.dot(p) + c;
    let past = |v: f64| v > tol::LINEAR;
    let ends = past(g(seg.start())) || past(g(seg.end()));
    Ok(ends
        || match seg {
            Segment::Line { .. } => false,
            Segment::Arc {
                center,
                radius,
                start,
                sweep,
            } => within(n.y.atan2(n.x), *start, *sweep) && past(g(*center) + radius * n.norm()),
            Segment::Circle { center, radius, .. } => past(g(*center) + radius * n.norm()),
            Segment::Ellipse {
                center,
                rotation,
                major,
                minor,
                start,
                sweep,
            } => {
                let (ca, cb) = ellipse_terms(*rotation, *major, *minor, n);
                within(cb.atan2(ca), *start, *sweep) && past(g(*center) + ca.hypot(cb))
            }
            Segment::Spline { curve, .. } => {
                let (t0, t1) = curve.domain();
                curve
                    .extremes(Vec3::new(n.x, n.y, 0.0), t0, t1)
                    .into_iter()
                    .any(|t| {
                        let p = curve.eval(t);
                        past(g(Vec2::new(p.x, p.y)))
                    })
            }
            Segment::Bezier { ctrl, weights } => {
                check_weights(ctrl, weights)?;
                let h: Vec<Weighted<f64>> = ctrl
                    .iter()
                    .zip(weights)
                    .map(|(&p, &w)| Weighted(w * g(p), w))
                    .collect();
                hull_beyond(&h, 60)
            }
        })
}

/// Whether some point of `profile` lies past the line `n·p + c = 0` on each side of it.
pub(super) fn sides(profile: &Profile, n: Vec2, c: f64) -> Result<(bool, bool)> {
    let (mut above, mut below) = (false, false);
    for s in profile.loops.iter().flat_map(|lp| &lp.segments) {
        above = above || beyond(&s.segment, n, c)?;
        below = below || beyond(&s.segment, -n, -c)?;
    }
    Ok((above, below))
}

fn check_weights(ctrl: &[Vec2], weights: &[f64]) -> Result<()> {
    if weights.len() != ctrl.len() || weights.iter().any(|&w| !(w > 0.0 && w.is_finite())) {
        return invalid("a Bézier's weights must be positive, one for each point");
    }
    Ok(())
}

/// Whether angle `t` lies in the sweep from `start` through `sweep`.
fn within(t: f64, start: f64, sweep: f64) -> bool {
    sweep.abs() >= TAU || fraction(t, start, sweep) <= 1.0
}

/// How far along the sweep from `start` through `sweep` angle `t` lies, as a fraction of it.
fn fraction(t: f64, start: f64, sweep: f64) -> f64 {
    let d = if sweep >= 0.0 {
        (t - start).rem_euclid(TAU)
    } else {
        (start - t).rem_euclid(TAU)
    };
    d / sweep.abs()
}

/// `n·p` along an ellipse is `A cos t + B sin t` about its centre: `(A, B)`.
fn ellipse_terms(rotation: f64, major: f64, minor: f64, n: Vec2) -> (f64, f64) {
    let m = Vec2::new(rotation.cos(), rotation.sin());
    (major * n.dot(m), minor * n.dot(Vec2::new(-m.y, m.x)))
}

/// Whether the rational Bézier of homogeneous scalar control values `h` (`w·v` and `w`, every weight
/// positive) rises above the tolerance. It lies within its control values: past it at an end, it
/// does; within it at every control value, it does not; otherwise it is halved, by de Casteljau,
/// until either holds. A hull that rises above its ends by under a thousandth of the tolerance
/// is taken as within it, which misjudges a rise past the tolerance by no more than that.
fn hull_beyond(h: &[Weighted<f64>], depth: u32) -> bool {
    let v = |k: usize| h[k].0 / h[k].1;
    let ends = v(0).max(v(h.len() - 1));
    if ends > tol::LINEAR {
        return true;
    }
    let top = (0..h.len()).map(v).fold(f64::NEG_INFINITY, f64::max);
    if top <= tol::LINEAR || top - ends <= 1e-3 * tol::LINEAR || depth == 0 {
        return false;
    }
    let [left, right] = halves(h, 0.5);
    hull_beyond(&left, depth - 1) || hull_beyond(&right, depth - 1)
}

/// De Casteljau's split of the Bézier of control values `h` at `s`: the parts before and after.
fn halves<T: Copy + std::ops::Mul<f64, Output = T> + std::ops::Add<Output = T>>(
    h: &[T],
    s: f64,
) -> [Vec<T>; 2] {
    let k = h.len();
    let (mut left, mut right) = (Vec::with_capacity(k), Vec::with_capacity(k));
    let mut row = h.to_vec();
    for m in (0..k).rev() {
        left.push(row[0]);
        right.push(row[m]);
        for i in 0..m {
            row[i] = row[i] * (1.0 - s) + row[i + 1] * s;
        }
    }
    right.reverse();
    [left, right]
}

/// A homogeneous control value of a rational Bézier: the value times its weight, and the weight.
#[derive(Clone, Copy)]
struct Weighted<T>(T, f64);

impl<T: std::ops::Mul<f64, Output = T>> std::ops::Mul<f64> for Weighted<T> {
    type Output = Weighted<T>;
    fn mul(self, k: f64) -> Weighted<T> {
        Weighted(self.0 * k, self.1 * k)
    }
}

impl<T: std::ops::Add<Output = T>> std::ops::Add for Weighted<T> {
    type Output = Weighted<T>;
    fn add(self, o: Weighted<T>) -> Weighted<T> {
        Weighted(self.0 + o.0, self.1 + o.1)
    }
}
