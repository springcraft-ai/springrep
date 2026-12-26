//! Whether the faces that curves sweep under a steady motion pass through themselves or each
//! other. A steady motion carries each point along its orbit: a line, a circle or a helix. Two
//! points of the curves on one orbit, less than the motion's span apart along it, are one point of
//! two sheets, or of one sheet twice. An orbit is named by two lengths the motion keeps, so the
//! curves are drawn in the plane of those two, and the sheets cross where the drawings do.

use std::{cell::OnceCell, f64::consts::TAU};

use super::{
    funnel::iv::{Iv, Iv3},
    motion::ROUNDED,
    sheet::Steady,
};
use crate::{
    Result,
    boolean::{
        csi,
        domain::{Domain, Where},
        hulls::Tree,
    },
    geom::Curve,
    math::{Aabb, Vec2, Vec3},
    tol,
};

/// Samples along each curve.
const SAMPLES: usize = 128;

/// A curve and the range of it that is swept.
type Swept = (Curve, (f64, f64));

/// A curve drawn in the plane of the two lengths the motion keeps, and how far along its orbit
/// each point is, in the motion's own parameter.
struct Drawing {
    pts: Vec<Vec2>,
    phase: Vec<f64>,
    chords: Tree,
}

/// What a whole turn about the axis adds to a point's drawing and to its place along the orbit.
fn turn_of(motion: &Steady) -> Option<(Vec2, f64)> {
    match motion {
        Steady::Slide { .. } => None,
        Steady::Turn { .. } => Some((Vec2::ZERO, TAU)),
        Steady::Screw { screw, .. } => Some((Vec2::new(0.0, -screw.rise * TAU), TAU)),
    }
}

/// Where the point `p` is drawn and how far along its orbit it is, an angle about the axis read
/// within half a turn of `near`.
fn drawn(motion: &Steady, p: Vec3, near: f64) -> (Vec2, f64) {
    let (origin, axis, sign, rise) = match motion {
        Steady::Slide { by } => (Vec3::ZERO, by.unit_or_zero(), 0.0, 0.0),
        Steady::Turn { origin, axis, .. } => (*origin, *axis, 1.0, 0.0),
        Steady::Screw { screw, .. } => (screw.origin, screw.axis, screw.sign, screw.rise),
    };
    let x = axis.any_perpendicular().unit_or_zero();
    let y = axis.cross(x);
    let q = p - origin;
    let (a, b, z) = (q.dot(x), q.dot(y), q.dot(axis));
    if sign == 0.0 {
        return (Vec2::new(a, b), z);
    }
    let mut phase = sign * b.atan2(a);
    phase += TAU * ((near - phase) / TAU).round();
    (Vec2::new(a.hypot(b), z - rise * phase), phase)
}

fn draw(motion: &Steady, (curve, range): &Swept) -> Drawing {
    let mut pts = Vec::with_capacity(SAMPLES + 1);
    let mut phase = Vec::with_capacity(SAMPLES + 1);
    for k in 0..=SAMPLES {
        let p = curve.eval(range.0 + (range.1 - range.0) * k as f64 / SAMPLES as f64);
        // An angle is carried on from the last sample's without a jump.
        let (at, along) = drawn(motion, p, phase.last().copied().unwrap_or(0.0));
        pts.push(at);
        phase.push(along);
    }
    let chords = Tree::new(
        pts.windows(2)
            .map(|pair| {
                let mut bb = Aabb::EMPTY;
                for p in pair {
                    bb.add(Vec3::new(p.x, p.y, 0.0));
                }
                bb
            })
            .collect(),
    );
    Drawing { pts, phase, chords }
}

/// Where two curves' drawings cross, the second drawn `shift` on, and how far along their orbit
/// the first curve's point is past the second's: Newton's method on the two parameters from
/// `seed`, where their chords cross, the points there `phases` along their orbits. Chords cross
/// where the curves only touch, as two that leave a shared end along one line do; there the steps
/// run to the end, or nowhere.
fn crossing(
    motion: &Steady,
    curves: [&Swept; 2],
    seed: [f64; 2],
    phases: [f64; 2],
    shift: Vec2,
    size: f64,
) -> Option<(Vec2, f64)> {
    let at = |k: usize, t: f64| drawn(motion, curves[k].0.eval(t), phases[k]);
    let inside = |k: usize, t: f64| {
        let (a, b) = curves[k].1;
        t >= a.min(b) && t <= a.max(b)
    };
    let mut t = seed;
    for _ in 0..50 {
        let (a, b) = (at(0, t[0]), at(1, t[1]));
        let gap = a.0 - b.0 - shift;
        if gap.norm() <= 1e-12 * size {
            return (inside(0, t[0]) && inside(1, t[1])).then_some((a.0, a.1 - b.1));
        }
        let rate = |k: usize| {
            let h = 1e-6 * (curves[k].1.1 - curves[k].1.0);
            (at(k, t[k] + h).0 - at(k, t[k] - h).0) / (2.0 * h)
        };
        // gap + da·δ₀ − db·δ₁ = 0.
        let (da, db) = (rate(0), rate(1));
        let det = db.cross(da);
        if det.abs() <= 1e-12 * da.norm() * db.norm() {
            return None;
        }
        t[0] += gap.cross(db) / det;
        t[1] += gap.cross(da) / det;
        if !t[0].is_finite() || !t[1].is_finite() {
            return None;
        }
    }
    None
}

struct Segment {
    start: Vec3,
    delta: Vec3,
    height: f64,
    ends: [Vec2; 2],
}

fn segment(motion: &Steady, (curve, (lo, hi)): &Swept) -> Option<Segment> {
    let (Steady::Turn { origin, axis, .. }, Curve::Line(_)) = (motion, curve) else {
        return None;
    };
    let [a, b] = [*lo, *hi].map(|t| curve.eval(t) - *origin);
    let ends = [a, b].map(|p| Vec2::new(p.cross(*axis).norm(), p.dot(*axis)));
    Some(Segment {
        start: a,
        delta: b - a,
        height: (b - a).dot(*axis),
        ends,
    })
}

/// A double root can split in rounding. Check the discriminant again
/// with outward rounding, and only treat an ambiguous pair as a touch
/// when its entire lobe is thinner than the linear tolerance.
/// Between the roots the squared radii differ by at most |D/A| (the
/// value at the vertex of the quadratic). Divide by a lower bound on
/// their sum of radii, or bound the gap by sqrt(|D/A|) at the axis.
fn rounded_touch(axis: Vec3, a: &Segment, b: &Segment) -> Option<bool> {
    let k = Iv3::point(axis);
    let (x, y) = (Iv3::point(a.start), Iv3::point(b.start));
    let (dx, dy) = (Iv3::point(a.delta), Iv3::point(b.delta));
    let height = dy.dot(k);
    let offset = x.sub(y).dot(k).div(height)?;
    let slope = dx.dot(k).div(height)?;
    let (p, u) = (x.cross(k), dx.cross(k));
    let (q, v) = (y.add(dy.scale(offset)).cross(k), dy.scale(slope).cross(k));
    let aa = u.sub(v).dot(u.add(v));
    let bb = p.dot(u).sub(q.dot(v));
    let cc = p.sub(q).dot(p.add(q));
    let disc = bb.sqr().sub(aa.mul(cc));
    if !disc.holds_zero() {
        return Some(disc.hi < 0.0);
    }
    let gap = Iv::point(disc.div(aa)?.mag());
    let tol2 = Iv::point(tol::LINEAR).sqr();
    if gap.hi <= tol2.lo {
        return Some(true);
    }
    let radius2 = |z: Iv3| z.0.into_iter().map(Iv::sqr).fold(Iv::ZERO, Iv::add);
    let unit = Iv::new(0.0, 1.0);
    let sum = radius2(p.add(u.scale(unit))).add(radius2(q.add(v.scale(unit))));
    Some(gap.sqr().hi <= tol2.mul(sum).lo)
}

/// Straight generators under a turn. At a common height the square of
/// each radius is quadratic. Parameterise by the segment with the
/// smaller height change, so the other parameter changes no faster.
/// This includes a level segment, which may pass the same radius twice.
fn turning_lines(axis: Vec3, span: f64, a: &Segment, b: &Segment, near: f64, slack: f64) -> bool {
    let (a, b) = if a.height.abs() <= b.height.abs() {
        (a, b)
    } else {
        (b, a)
    };
    if b.height == 0.0 {
        return false;
    }
    let offset = (a.start - b.start).dot(axis) / b.height;
    let slope = a.height / b.height;
    if offset.min(offset + slope) > 1.0 || offset.max(offset + slope) < 0.0 {
        return false;
    }
    let (p, u) = (a.start.cross(axis), a.delta.cross(axis));
    let (q, v) = (
        (b.start + b.delta * offset).cross(axis),
        b.delta.cross(axis) * slope,
    );
    // |p+tu|² - |q+tv|² = A t² + 2 B t + C.
    let aa = (u - v).dot(u + v);
    let bb = p.dot(u) - q.dot(v);
    let cc = (p - q).dot(p + q);
    let disc = bb * bb - aa * cc;
    if disc > 0.0
        && disc <= ROUNDED * (bb * bb + (aa * cc).abs())
        && rounded_touch(axis, a, b) == Some(true)
    {
        return false;
    }
    // Equal graphs and double roots do not cross.
    if disc <= 0.0 {
        return false;
    }
    let root = -bb - disc.sqrt().copysign(bb);
    for t in [cc / root, root / aa] {
        let s = offset + slope * t;
        if !(0.0..=1.0).contains(&t) || !(0.0..=1.0).contains(&s) {
            continue;
        }
        let x = a.start + a.delta * t;
        let y = b.start + b.delta * s;
        let at = Vec2::new(x.cross(axis).norm(), x.dot(axis));
        if a.ends.iter().chain(&b.ends).any(|end| end.dist(at) <= near) {
            continue;
        }
        let (x, y) = (x.cross(axis), y.cross(axis));
        let lag = axis.dot(x.cross(y)).atan2(x.dot(y)).abs();
        if [lag, TAU - lag]
            .into_iter()
            .any(|d| d > slack && d < span - slack)
        {
            return true;
        }
    }
    false
}

/// Whether two of the faces that `curves` sweep under `motion`, or one of them twice, hold one
/// point away from the curves' ends: the drawings cross, at points less than the motion's span
/// apart along their orbit. `size` is the body's.
pub(super) fn crossed(motion: &Steady, curves: &[Swept], size: f64) -> bool {
    let span = motion.span();
    let near = 1e-6 * size;
    let slack = 1e-6 * span;
    let drawings: Vec<_> = curves
        .iter()
        .map(|c| (segment(motion, c), OnceCell::new()))
        .collect();
    let turn = turn_of(motion);
    let turns = match turn {
        Some(_) => (span / TAU).ceil() as i32 + 1,
        None => 0,
    };
    let param = |c: usize, m: usize, s: f64| {
        let (t0, t1) = curves[c].1;
        t0 + (t1 - t0) * (m as f64 + s) / SAMPLES as f64
    };
    for (i, a) in drawings.iter().enumerate() {
        for (j, b) in drawings.iter().enumerate().skip(i) {
            if let (Steady::Turn { axis, .. }, Some(x), Some(y)) = (motion, &a.0, &b.0) {
                if i != j && turning_lines(*axis, span, x, y, near, slack) {
                    return true;
                }
                continue;
            }
            let a = a.1.get_or_init(|| draw(motion, &curves[i]));
            let b = b.1.get_or_init(|| draw(motion, &curves[j]));
            for k in -turns..=turns {
                let (shift, lag) = turn.map_or((Vec2::ZERO, 0.0), |(s, p)| {
                    (s * f64::from(k), p * f64::from(k))
                });
                let ends = [
                    a.pts[0],
                    a.pts[SAMPLES],
                    b.pts[0] + shift,
                    b.pts[SAMPLES] + shift,
                ];
                // Only the chords supply seeds here. Their boxes need not
                // bound the curved drawings between the samples.
                let overlap = |u: &Aabb, v: &Aabb| {
                    u.min.x <= v.max.x + shift.x
                        && v.min.x + shift.x <= u.max.x
                        && u.min.y <= v.max.y + shift.y
                        && v.min.y + shift.y <= u.max.y
                };
                if a.chords.any_pair(&b.chords, overlap, |m, n| {
                    // A curve's neighbouring stretches meet where they join.
                    if i == j && k == 0 && n < m + 2 {
                        return false;
                    }
                    let (p, q) = (a.pts[m], b.pts[n] + shift);
                    let (dp, dq) = (a.pts[m + 1] - p, b.pts[n + 1] - b.pts[n]);
                    let det = dp.cross(dq);
                    if det.abs() <= 1e-9 * dp.norm() * dq.norm() {
                        return false;
                    }
                    let (s, t) = ((q - p).cross(dq) / det, (q - p).cross(dp) / det);
                    if !(0.0..1.0).contains(&s) || !(0.0..1.0).contains(&t) {
                        return false;
                    }
                    let phases = [
                        a.phase[m] + (a.phase[m + 1] - a.phase[m]) * s,
                        b.phase[n] + (b.phase[n + 1] - b.phase[n]) * t,
                    ];
                    let seed = [param(i, m, s), param(j, n, t)];
                    let pair = [&curves[i], &curves[j]];
                    let Some((at, apart)) = crossing(motion, pair, seed, phases, shift, size)
                    else {
                        return false;
                    };
                    let apart = (apart - lag).abs();
                    ends.iter().all(|e| e.dist(at) > near) && apart > slack && apart < span - slack
                }) {
                    return true;
                }
            }
        }
    }
    false
}

/// Paths followed from each swept curve.
const PATHS: usize = 32;

/// Whether a face that a curve of `curves` sweeps under `motion` passes through one of `caps`, the
/// faces the sweep starts and ends on: the path of a point of the curve comes through the inside
/// of one. A swept face shares an edge with the caps beside its curve, and may cross any cap along
/// a curve that meets no edge, so the checker's pairs do not show it.
pub(super) fn pierced(motion: &Steady, curves: &[Swept], caps: &[Domain]) -> Result<bool> {
    let span = motion.span();
    for (curve, range) in curves {
        for k in 0..PATHS {
            let t = range.0 + (range.1 - range.0) * (k as f64 + 0.5) / PATHS as f64;
            let path = motion.path(curve.eval(t))?;
            for cap in caps {
                let hits = csi::curve_surface(&path, (0.0, span), &cap.surface);
                // The path starts and ends on edges of the caps beside its curve. Where it leaves
                // one of those at a shallow angle, the meeting found is the path's own end if
                // the path stays on the cap's surface from there to the end.
                let at_end = |s: f64| {
                    [0.0, span].iter().any(|&end| {
                        (0..=8).all(|k| {
                            let x = path.eval(s + (end - s) * f64::from(k) / 8.0);
                            csi::signed_distance(&cap.surface, x).abs() <= tol::LINEAR
                        })
                    })
                };
                let inside =
                    |&s: &f64| !at_end(s) && matches!(cap.locate(path.eval(s)), Where::Inside(_));
                if hits.ts.iter().any(inside) {
                    return Ok(true);
                }
            }
        }
    }
    Ok(false)
}

#[cfg(test)]
mod tests {
    use std::f64::consts::PI;

    use super::*;
    use crate::geom::Line;

    #[test]
    fn a_turn_can_cross_twice_between_two_nearby_heights() {
        let motion = Steady::Turn {
            origin: Vec3::ZERO,
            axis: Vec3::Z,
            from: 0.0,
            angle: PI,
        };
        let segment = |origin: Vec3, dir: Vec3| {
            (
                Curve::Line(Line {
                    origin,
                    dir: dir.unit().unwrap(),
                }),
                (0.0, dir.norm()),
            )
        };
        // Radius squared 1+z² against (3/5 + 4z/5 + delta)².
        // At delta zero the difference is (3z-4)²/25. The second
        // generator is on the negative y axis to separate the phases.
        let a = segment(Vec3::X, Vec3::new(0.0, 2.0, 2.0));
        let b = |delta| segment(-Vec3::Y * (0.6 + delta), Vec3::new(0.0, -1.6, 2.0));
        assert!(!crossed(&motion, &[a.clone(), b(0.0)], 3.0));
        assert!(!crossed(&motion, &[a.clone(), b(-tol::LINEAR)], 3.0));
        assert!(crossed(&motion, &[a, b(tol::LINEAR)], 3.0));
    }

    #[test]
    fn sheets_cross_where_two_points_share_an_orbit_within_the_span() {
        let turn = |angle: f64| Steady::Turn {
            origin: Vec3::ZERO,
            axis: Vec3::Z,
            from: 0.0,
            angle,
        };
        let line = |origin: Vec3, dir: Vec3| {
            Curve::Line(Line {
                origin,
                dir: dir.unit().unwrap(),
            })
        };
        // A line in a plane square to the axis is drawn running back along itself, and a leaning
        // one has its points at one distance from the axis at different heights: neither crosses.
        let level = line(Vec3::new(1.0, -2.0, 0.0), Vec3::Y);
        assert!(!crossed(&turn(PI), &[(level, (0.0, 4.0))], 4.0));
        let leaning = line(Vec3::new(1.0, -2.0, -1.0), Vec3::new(0.0, 2.0, 1.0));
        assert!(!crossed(&turn(PI), &[(leaning, (0.0, 4.4))], 4.0));
        // `aslant` passes (1, −0.5, 0.5), a quarter turn back round the axis from `upright` there.
        let aslant = line(Vec3::new(1.0, -2.0, -1.0), Vec3::new(0.0, 1.0, 1.0));
        let upright = line(Vec3::new(0.5, 1.0, 0.5), Vec3::Z);
        let pair = [(aslant, (0.0, 3.0)), (upright, (-1.0, 1.0))];
        assert!(crossed(&turn(2.0), &pair, 4.0));
        assert!(!crossed(&turn(1.5), &pair, 4.0));
    }
}
