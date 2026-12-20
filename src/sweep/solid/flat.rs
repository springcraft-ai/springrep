//! The sweep of a right prism that a motion moves only across its axis, turning about lines
//! along it: a flat problem. Every instant's prism stands over its outline carried in one plane,
//! so the solid is the prism over the region the outline passes through.
//!
//! The boundary of what a moving flat region passes through lies on its outline where the motion
//! starts and ends, on the paths of its corners, and on the envelope of each side. A side touches
//! its envelope at its one point whose velocity has no part across the side, and in a plane that
//! point is where the perpendicular from the instant's turning center meets the side (K. Abdel-Malek, J. Yang, D. Blackmore and K. Joy, "Swept volumes:
//! foundation, perspectives, and applications", Int. J. Shape Modeling 12(1), 2006). Those
//! curves are cut where they cross one another, a piece is kept where the motion reaches one side
//! of it and not the other ([`Reach`]), and the kept pieces close into the region's loops.

use super::{
    Motion,
    funnel::{
        iv::{D, D3, Iv},
        twist,
    },
    grazing::FIT,
    moving::roots::{Bound, Event, isolate},
    trim::{Reach, prism},
};
use crate::{
    Error, Result,
    geom::{BSpline, Surface},
    hash::{HashMap, HashSet},
    math::{Frame, Point3, Transform, Vec2, Vec3},
    measure,
    profile::{NamedSegment, Profile, ProfileLoop, Segment},
    tol,
    topo::Brep,
};

/// A candidate curve: its point at each parameter over `range`, and whether it is straight.
struct Path<'a> {
    at: Box<dyn Fn(f64) -> Vec2 + 'a>,
    range: (f64, f64),
    straight: bool,
}

/// A piece of a candidate curve kept on the boundary, run from `from` to `to` with the region on
/// its left.
struct Piece {
    path: usize,
    from: f64,
    to: f64,
}

/// `body` swept under `motion` as the prism over a flat region. `Ok(None)` leaves the job to the
/// general sweep: `body` is no right prism, `motion` takes it out of its plane, or the region did
/// not come out as one outer loop with holes.
pub(super) fn sweep(body: &Brep, motion: &Motion, feature: &str) -> Result<Option<Brep>> {
    // A body with a face that is no plane is no prism: told before anything is measured.
    let flat = |f| matches!(body.face(f).surface, Surface::Plane(_));
    if !body.face_ids().all(flat) {
        return Ok(None);
    }
    // The line the motion turns about runs along the prism's axis, and the motion keeps the
    // prism's planes in themselves: both read from the motion as it is written.
    let Some(turning) = motion.turns_about() else {
        return Ok(None);
    };
    let Some(prism) = prism(body, Some(turning)) else {
        return Ok(None);
    };
    let (axis, x, y) = (prism.axis, prism.x, prism.y);
    if !motion.keeps_planes_across(axis) {
        return Ok(None);
    }
    // A side's envelope is read below as the path of the foot of the center the outline turns
    // about, which is there, and moves smoothly, only while the outline turns: at an instant
    // it does not, a side whose way runs along it is on the boundary whole. So the motion turns
    // at one rate throughout, and not at none.
    let Some(turn) = motion.steady_turn_about(axis) else {
        return Ok(None);
    };
    if turn.abs() <= tol::ANGULAR {
        return Ok(None);
    }
    let size = measure::bbox(body).diagonal();
    let Some(reach) = Reach::new(body, motion, (0.0, 1.0)) else {
        return Ok(None);
    };
    let mid = 0.5 * (prism.low + prism.high);
    let sides = prism_sides(&prism.sides, size);
    match region(motion, &sides, turn, (axis, x, y), mid, &reach, size) {
        Ok(loops) => {
            let Some(profile) = profile(&loops) else {
                return Ok(None);
            };
            let frame = Frame::new(Point3::ZERO + axis * prism.low, axis, x)?;
            let mut solid =
                crate::sweep::extrude(&profile, &frame, prism.high - prism.low, feature)?;
            solid.transform(&motion.rate(0.0).0);
            Ok(Some(solid))
        }
        Err(Error::Canceled) => Err(Error::Canceled),
        Err(_) => Ok(None),
    }
}

/// The sides with those of no length left out.
fn prism_sides(sides: &[(Vec2, Vec2)], size: f64) -> Vec<(Vec2, Vec2)> {
    sides
        .iter()
        .copied()
        .filter(|(a, b)| a.dist(*b) > 1e-9 * size)
        .collect()
}

/// A loop of the region: its pieces in order, each as its segment and points along it.
struct Closed {
    segments: Vec<Segment>,
    points: Vec<Vec2>,
}

/// The loops of the region the outline `sides` passes through, in the plane of the prism as the
/// motion starts.
fn region(
    motion: &Motion,
    sides: &[(Vec2, Vec2)],
    turn: f64,
    (axis, x, y): (Vec3, Vec3, Vec3),
    mid: f64,
    reach: &Reach,
    size: f64,
) -> Result<Vec<Closed>> {
    let failed = |why: &str| Error::Numerical(format!("a prism's flat sweep {why}"));
    let start = motion.rate(0.0).0;
    let back = start.inverse();
    let lift = move |q: Vec2| Point3::ZERO + x * q.x + y * q.y;
    let drop = move |p: Point3| {
        let p = p - Point3::ZERO;
        Vec2::new(p.dot(x), p.dot(y))
    };
    // The outline's point `q` at `tau`, in the plane as the motion starts.
    let carried = move |tau: f64, q: Vec2| -> Vec2 {
        let pose: Transform = motion.rate(tau).0;
        drop(back.point(pose.point(lift(q))))
    };
    // Where the foot of the turning center lies along side `(a, b)` at `tau`, as a share of it.
    let foot = move |tau: f64, a: Vec2, b: Vec2| -> f64 {
        let tw = motion.body_twist(tau);
        // The velocity of the outline's point `q` is `turn·perp(q) + v`: zero at the center.
        let v = Vec2::new(tw.v.dot(x), tw.v.dot(y));
        let c = Vec2::new(-v.y / turn, v.x / turn);
        let d = b - a;
        (c - a).dot(d) / d.dot(d)
    };
    let mut corners: Vec<Vec2> = Vec::new();
    for &(a, b) in sides {
        for q in [a, b] {
            if !corners.iter().any(|c| c.dist(q) <= 1e-9 * size) {
                corners.push(q);
            }
        }
    }
    let mut paths: Vec<Path> = Vec::new();
    for &(a, b) in sides {
        paths.push(Path {
            at: Box::new(move |s| a.lerp(b, s)),
            range: (0.0, 1.0),
            straight: true,
        });
        let (a1, b1) = (carried(1.0, a), carried(1.0, b));
        paths.push(Path {
            at: Box::new(move |s| a1.lerp(b1, s)),
            range: (0.0, 1.0),
            straight: true,
        });
    }
    for &q in &corners {
        paths.push(Path {
            at: Box::new(move |tau| carried(tau, q)),
            range: (0.0, 1.0),
            straight: false,
        });
    }
    for &(a, b) in sides {
        // The foot is on the side while its share of it is above 0 and below 1: every instant it
        // comes to an end of the side is proved, none missed, or the route is left.
        let share = Share {
            motion,
            turn,
            axes: (x, y),
            side: (a, b),
        };
        let stretches = if motion.steady().is_some() {
            // One twist throughout, so one foot: on the side for the whole motion or for none of
            // it. A foot on an end of the side is that corner, whose path is a curve already.
            let t = foot(0.0, a, b);
            if 0.0 < t && t < 1.0 {
                vec![(0.0, 1.0)]
            } else {
                Vec::new()
            }
        } else {
            let lost = |_| failed("has a side whose foot rests on its end");
            let above = kept(&isolate(&share.less(0.0)).map_err(lost)?, 1);
            let below = kept(&isolate(&share.less(1.0)).map_err(lost)?, -1);
            both(&above, &below)
        };
        for (t0, t1) in stretches {
            paths.push(Path {
                at: Box::new(move |tau| carried(tau, a.lerp(b, foot(tau, a, b).clamp(0.0, 1.0)))),
                range: (t0, t1),
                straight: false,
            });
        }
    }
    // Each curve as a polyline fine enough to find its crossings by.
    let lines: Vec<Vec<(f64, Vec2)>> = paths.iter().map(|p| polyline(p, size)).collect();
    let near = 1e-8 * size;
    let mut cuts: Vec<Vec<f64>> = paths.iter().map(|p| vec![p.range.0, p.range.1]).collect();
    for (i, j, s, t) in crossings(&lines) {
        if let Some((s, t)) = settle(&paths[i], &paths[j], s, t, size) {
            cuts[i].push(s);
            cuts[j].push(t);
        }
    }
    // A curve's end on another curve cuts that one too: a corner's path leaves the start outline
    // at a corner, and a side's envelope joins a corner's path where the foot leaves the side.
    for i in 0..paths.len() {
        for end in [paths[i].range.0, paths[i].range.1] {
            let e = (paths[i].at)(end);
            for j in 0..paths.len() {
                if j == i {
                    continue;
                }
                if let Some(t) = nearest(&paths[j], &lines[j], e)
                    && (paths[j].at)(t).dist(e) <= near
                {
                    cuts[j].push(t);
                }
            }
        }
    }
    // A piece is on the boundary where the motion reaches one side of it and not the other.
    let step = 1e-5 * size;
    let held = |q: Vec2| reach.holds(start.point(lift(q) + axis * mid));
    let mut pieces: Vec<Piece> = Vec::new();
    let mut seen: Vec<Vec2> = Vec::new();
    for (i, path) in paths.iter().enumerate() {
        let c = &mut cuts[i];
        c.sort_by(f64::total_cmp);
        let mut last = c[0];
        for &s1 in c.iter().skip(1) {
            let s0 = last;
            if (path.at)(s0).dist((path.at)(s1)) <= near
                && s1 - s0 < 0.5 * (path.range.1 - path.range.0)
            {
                continue;
            }
            last = s1;
            let m = 0.5 * (s0 + s1);
            let h = 1e-4 * (s1 - s0);
            let (p, d) = ((path.at)(m), (path.at)(m + h) - (path.at)(m - h));
            if d.norm() <= 1e-300 {
                continue;
            }
            let n = d.perp() * (1.0 / d.norm());
            let (left, right) = (held(p + n * step), held(p - n * step));
            if left == right || seen.iter().any(|q| q.dist(p) <= near) {
                continue;
            }
            seen.push(p);
            pieces.push(if left {
                Piece {
                    path: i,
                    from: s0,
                    to: s1,
                }
            } else {
                Piece {
                    path: i,
                    from: s1,
                    to: s0,
                }
            });
        }
    }
    if pieces.is_empty() {
        return Err(failed("bounds nothing"));
    }
    // The kept pieces close into loops: each ends where one other starts.
    let ends: Vec<(Vec2, Vec2)> = pieces
        .iter()
        .map(|p| ((paths[p.path].at)(p.from), (paths[p.path].at)(p.to)))
        .collect();
    let join = 1e-6 * size;
    let mut used = vec![false; pieces.len()];
    let mut loops = Vec::new();
    for first in 0..pieces.len() {
        if used[first] {
            continue;
        }
        let mut chain = vec![first];
        used[first] = true;
        loop {
            let at = ends[*chain.last().expect("a chain has a piece")].1;
            if at.dist(ends[first].0) <= join && chain.len() > 1 {
                break;
            }
            // Exactly one unused piece starts where this one ends.
            let mut starts = ends
                .iter()
                .enumerate()
                .filter(|&(k, e)| e.0.dist(at) <= join && !used[k])
                .map(|(k, _)| k);
            let (Some(k), None) = (starts.next(), starts.next()) else {
                // A piece that ends where it starts is a loop by itself.
                if chain.len() == 1 && at.dist(ends[first].0) <= join {
                    break;
                }
                return Err(failed("has a boundary that does not close"));
            };
            used[k] = true;
            chain.push(k);
        }
        let mut segments = Vec::new();
        let mut points = Vec::new();
        for (n, &k) in chain.iter().enumerate() {
            let piece = &pieces[k];
            let path = &paths[piece.path];
            // Each piece starts on the point the one before ends on.
            let a = ends[chain[(n + chain.len() - 1) % chain.len()]].1;
            let b = ends[k].1;
            segments.push(if path.straight {
                Segment::Line { a, b }
            } else {
                spline(path, piece, a, b)?
            });
            points.extend(
                (0..16).map(|i| (path.at)(piece.from + (piece.to - piece.from) * i as f64 / 16.0)),
            );
        }
        loops.push(Closed { segments, points });
    }
    Ok(loops)
}

/// Where along side `(a, b)` the foot of the center the outline turns about lies, as a share of
/// the side, less a constant: a function of the instant, bounded with its rate over a stretch of
/// instants by the motion's twist there. The center is `perp(v)/turn`, `v` the body's velocity at
/// the origin, so the share is linear in the twist.
struct Share<'a> {
    motion: &'a Motion,
    turn: f64,
    axes: (Vec3, Vec3),
    side: (Vec2, Vec2),
}

struct Less<'a>(&'a Share<'a>, f64);

impl<'a> Share<'a> {
    fn less(&'a self, k: f64) -> Less<'a> {
        Less(self, k)
    }
}

impl Bound for Less<'_> {
    fn over(&self, s: Iv) -> Vec<D> {
        let Less(share, k) = self;
        let Some((_, v)) = twist(share.motion, D::var(s.lo, s.hi)) else {
            return Vec::new();
        };
        let (a, b) = share.side;
        let d = b - a;
        let scale = 1.0 / (share.turn * d.dot(d));
        let (vx, vy) = (
            D3::constant(share.axes.0).dot(v),
            D3::constant(share.axes.1).dot(v),
        );
        // `(c − a)·d / d·d` with `c = (−v_y, v_x)/turn`.
        let t = vx
            .scale(d.y * scale)
            .sub(vy.scale(d.x * scale))
            .plus(-a.dot(d) / d.dot(d) - k);
        vec![t]
    }
}

/// The stretches of `[0, 1]` over which a function keeps the sign `want`, from the events its
/// search gave in order.
fn kept(events: &[Event], want: i8) -> Vec<(f64, f64)> {
    let mut out = Vec::new();
    let mut from = 0.0;
    for (n, e) in events.iter().enumerate() {
        match *e {
            Event::Root(r) => from = r,
            Event::Sign(s) if s == want => {
                let to = events[n + 1..]
                    .iter()
                    .find_map(|e| match e {
                        Event::Root(r) => Some(*r),
                        Event::Sign(_) => None,
                    })
                    .unwrap_or(1.0);
                if to > from {
                    out.push((from, to));
                }
            }
            Event::Sign(_) => {}
        }
    }
    out
}

/// The stretches in both of two lists of stretches, each in order.
fn both(a: &[(f64, f64)], b: &[(f64, f64)]) -> Vec<(f64, f64)> {
    let mut out = Vec::new();
    for &(a0, a1) in a {
        for &(b0, b1) in b {
            let (lo, hi) = (a0.max(b0), a1.min(b1));
            if lo < hi {
                out.push((lo, hi));
            }
        }
    }
    out
}

/// Points along `path` with their parameters, halved until each chord's middle lies within a
/// thousandth of `size` of the curve.
fn polyline(path: &Path, size: f64) -> Vec<(f64, Vec2)> {
    let (a, b) = path.range;
    if path.straight {
        return vec![(a, (path.at)(a)), (b, (path.at)(b))];
    }
    let mut n = 64usize;
    loop {
        let pts: Vec<(f64, Vec2)> = (0..=n)
            .map(|k| {
                let s = a + (b - a) * k as f64 / n as f64;
                (s, (path.at)(s))
            })
            .collect();
        let fine = pts.windows(2).all(|w| {
            let m = (path.at)(0.5 * (w[0].0 + w[1].0));
            m.dist(w[0].1.lerp(w[1].1, 0.5)) <= 1e-4 * size
        });
        if fine || n >= 8192 {
            return pts;
        }
        n *= 2;
    }
}

/// Where the polylines cross: the two curves and a parameter on each.
fn crossings(lines: &[Vec<(f64, Vec2)>]) -> Vec<(usize, usize, f64, f64)> {
    let mut lo = Vec2::new(f64::INFINITY, f64::INFINITY);
    let mut hi = Vec2::new(f64::NEG_INFINITY, f64::NEG_INFINITY);
    for (_, p) in lines.iter().flatten() {
        lo = Vec2::new(lo.x.min(p.x), lo.y.min(p.y));
        hi = Vec2::new(hi.x.max(p.x), hi.y.max(p.y));
    }
    let cells = 256usize;
    let w = ((hi.x - lo.x).max(hi.y - lo.y) / cells as f64).max(1e-300);
    let cell = |p: Vec2| -> (usize, usize) {
        (
            (((p.x - lo.x) / w) as usize).min(cells),
            (((p.y - lo.y) / w) as usize).min(cells),
        )
    };
    let mut grid: HashMap<(usize, usize), Vec<(usize, usize)>> = HashMap::default();
    for (curve, line) in lines.iter().enumerate() {
        for (k, chord) in line.windows(2).enumerate() {
            let i = curve;
            let (a, b) = (cell(chord[0].1), cell(chord[1].1));
            for cx in a.0.min(b.0)..=a.0.max(b.0) {
                for cy in a.1.min(b.1)..=a.1.max(b.1) {
                    grid.entry((cx, cy)).or_default().push((i, k));
                }
            }
        }
    }
    let mut done: HashSet<(usize, usize, usize, usize)> = HashSet::default();
    let mut out = Vec::new();
    let mut keys: Vec<&(usize, usize)> = grid.keys().collect();
    keys.sort();
    for key in keys {
        let segs = &grid[key];
        for (m, &(i, k)) in segs.iter().enumerate() {
            for &(j, l) in &segs[m + 1..] {
                if (i == j && k.abs_diff(l) <= 1) || !done.insert((i, k, j, l)) {
                    continue;
                }
                let (a, b) = (lines[i][k], lines[i][k + 1]);
                let (c, d) = (lines[j][l], lines[j][l + 1]);
                let (r, s) = (b.1 - a.1, d.1 - c.1);
                let den = r.cross(s);
                if den.abs() <= 1e-300 {
                    continue;
                }
                let u = (c.1 - a.1).cross(s) / den;
                let v = (c.1 - a.1).cross(r) / den;
                if (-1e-9..=1.0 + 1e-9).contains(&u) && (-1e-9..=1.0 + 1e-9).contains(&v) {
                    out.push((i, j, a.0 + (b.0 - a.0) * u, c.0 + (d.0 - c.0) * v));
                }
            }
        }
    }
    out
}

/// The crossing of two curves near parameters `s` and `t`, by Newton's steps on the curves
/// themselves; `None` where they do not meet there.
fn settle(p: &Path, q: &Path, mut s: f64, mut t: f64, size: f64) -> Option<(f64, f64)> {
    let (hs, ht) = (
        1e-6 * (p.range.1 - p.range.0),
        1e-6 * (q.range.1 - q.range.0),
    );
    for _ in 0..30 {
        let f = (p.at)(s) - (q.at)(t);
        if f.norm() <= 1e-13 * size {
            break;
        }
        let dp = ((p.at)(s + hs) - (p.at)(s - hs)) * (0.5 / hs);
        let dq = ((q.at)(t + ht) - (q.at)(t - ht)) * (0.5 / ht);
        let den = dp.cross(dq);
        if den.abs() <= 1e-300 {
            return None;
        }
        // `f + dp·ds − dq·dt = 0`.
        let ds = -f.cross(dq) / den;
        let dt = -f.cross(dp) / den;
        s = (s + ds).clamp(p.range.0, p.range.1);
        t = (t + dt).clamp(q.range.0, q.range.1);
    }
    ((p.at)(s).dist((q.at)(t)) <= 1e-9 * size).then_some((s, t))
}

/// The parameter of the point of `path` nearest `e`: the nearest of its polyline's points, then a
/// golden-section search between that point's neighbors.
fn nearest(path: &Path, line: &[(f64, Vec2)], e: Vec2) -> Option<f64> {
    let k = (0..line.len()).min_by(|&a, &b| line[a].1.dist(e).total_cmp(&line[b].1.dist(e)))?;
    let (mut a, mut b) = (
        line[k.saturating_sub(1)].0,
        line[(k + 1).min(line.len() - 1)].0,
    );
    let g = 0.5 * (5f64.sqrt() - 1.0);
    for _ in 0..80 {
        let (x1, x2) = (b - g * (b - a), a + g * (b - a));
        if (path.at)(x1).dist(e) < (path.at)(x2).dist(e) {
            b = x2;
        } else {
            a = x1;
        }
    }
    Some(0.5 * (a + b))
}

/// The cubic spline through `piece` of `path` from `a` to `b`, its points doubled until it lies
/// within [`FIT`] of the curve halfway between them.
fn spline(path: &Path, piece: &Piece, a: Vec2, b: Vec2) -> Result<Segment> {
    let (lo, hi) = (piece.from.min(piece.to), piece.from.max(piece.to));
    let reversed = piece.from > piece.to;
    // The spline runs up the curve's parameter, so against the piece where that runs down.
    let [first, last] = if reversed { [b, a] } else { [a, b] };
    let at = |s: f64| {
        let q = if s <= lo {
            first
        } else if s >= hi {
            last
        } else {
            (path.at)(s)
        };
        Point3::new(q.x, q.y, 0.0)
    };
    let mut n = 8usize;
    while n <= 1 << 14 {
        let step = (hi - lo) / n as f64;
        let xs: Vec<f64> = (0..=n).map(|i| lo + step * i as f64).collect();
        let pts: Vec<Point3> = xs.iter().map(|&s| at(s)).collect();
        let curve = BSpline::interpolate_at(&pts, &xs)?;
        let worst = (0..n)
            .map(|i| {
                let s = 0.5 * (xs[i] + xs[i + 1]);
                curve.eval(s).dist(at(s))
            })
            .fold(0.0, f64::max);
        if worst <= FIT {
            return Ok(Segment::Spline { curve, reversed });
        }
        n *= 2;
    }
    Err(Error::Numerical(
        "a prism's flat sweep has a boundary curve whose fit did not reach its tolerance".into(),
    ))
}

/// The profile of the loops: the one that runs counter-clockwise outside, the rest its holes.
/// `None` where they are not one outer loop with holes.
fn profile(loops: &[Closed]) -> Option<Profile> {
    let area = |l: &Closed| -> f64 {
        let n = l.points.len();
        (0..n)
            .map(|i| l.points[i].cross(l.points[(i + 1) % n]))
            .sum()
    };
    let outer: Vec<usize> = (0..loops.len())
        .filter(|&i| area(&loops[i]) > 0.0)
        .collect();
    let [outer] = outer[..] else {
        return None;
    };
    let make = |l: &Closed| ProfileLoop {
        segments: l
            .segments
            .iter()
            .map(|s| NamedSegment::new(s.clone(), "side"))
            .collect(),
    };
    let mut out = vec![make(&loops[outer])];
    out.extend(
        (0..loops.len())
            .filter(|&i| i != outer)
            .map(|i| make(&loops[i])),
    );
    Some(Profile { loops: out })
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::f64::consts::PI;

    // A side's foot under two turns about upright lines at once, as a cutter turns in mesh: the
    // instants its share of the side passes 0 and 1 are each a root of the share read straight
    // from the motion, the share keeps the proved sign between them, and no change of sign read
    // at a thousand instants is without its root.
    #[test]
    fn every_instant_a_foot_comes_to_an_end_of_its_side_is_found() {
        let motion = Motion::Then(
            Box::new(Motion::Turn {
                origin: Point3::ZERO,
                axis: Vec3::Z,
                from: 0.0,
                to: 3.0 * PI,
            }),
            Box::new(Motion::Turn {
                origin: Point3::new(-14.0, 0.0, 0.0),
                axis: Vec3::Z,
                from: 0.0,
                to: 2.0 * PI,
            }),
        );
        let turn = motion.steady_turn_about(Vec3::Z).unwrap();
        assert!((turn - 5.0 * PI).abs() < 1e-12);
        let (a, b) = (Vec2::new(9.0, -1.0), Vec2::new(9.0, 1.0));
        let share = Share {
            motion: &motion,
            turn,
            axes: (Vec3::X, Vec3::Y),
            side: (a, b),
        };
        let direct = |tau: f64| {
            let v = motion.body_twist(tau).v;
            let c = Vec2::new(-v.y / turn, v.x / turn);
            (c - a).dot(b - a) / (b - a).dot(b - a)
        };
        let mut found = 0;
        for (k, want) in [(0.0, 1), (1.0, -1)] {
            let events = isolate(&share.less(k)).unwrap();
            let roots: Vec<f64> = events
                .iter()
                .filter_map(|e| match e {
                    Event::Root(r) => Some(*r),
                    Event::Sign(_) => None,
                })
                .collect();
            found += roots.len();
            for &r in &roots {
                assert!((direct(r) - k).abs() < 1e-9, "{r} {}", direct(r));
            }
            let stretches = kept(&events, want);
            for i in 0..=1000 {
                let tau = i as f64 / 1000.0;
                if roots.iter().any(|r| (r - tau).abs() < 1e-6) {
                    continue;
                }
                let inside = stretches.iter().any(|&(lo, hi)| lo <= tau && tau <= hi);
                assert_eq!(inside, (direct(tau) - k) * f64::from(want) > 0.0, "{tau}");
            }
        }
        assert!(found > 0);
        assert_eq!(
            both(&[(0.0, 0.4), (0.6, 1.0)], &[(0.3, 0.7)]),
            vec![(0.3, 0.4), (0.6, 0.7)]
        );
    }
}
