//! Making a file's geometry agree with itself within the kernel tolerance.
//!
//! Exporters write each vertex, edge curve and surface separately, and many hold them together
//! only to their own, looser tolerance (often 1e-6 to 1e-2 mm). The kernel's own tolerance is
//! [`tol::LINEAR`], so where a vertex or edge misses its faces by more, the vertex
//! is moved onto every surface that meets there and the edge is refitted as the intersection of
//! its two faces' surfaces, through its vertices. Where faces miss each other, so that no vertex
//! or edge can lie on both (two tangent faces the file holds apart, a B-spline face that stops
//! short of its corner), their surfaces are moved too ([`adjust`]). Every solid records how far
//! its geometry moved, and one that would move more than [`MAX_HEAL`] is an error. Where healing
//! fails, or moves geometry further than the file says it meets, [`tolerate`] keeps the file's
//! geometry and gives its edges and vertices the local tolerances it does meet within.

use crate::hash::HashMap;
use std::collections::BTreeSet;

use super::adjust::{Target, adjust};
use super::topology::{Raw, edge_range, param_of};
use crate::{
    Error, Result,
    ctx::Ctx,
    geom::{BSpline, Circle, Curve, IntersectionCurve, Line, Meridian, Surface, refine_onto_both},
    math::{Frame, Point3, Vec2, Vec3},
    numeric::solve_dense,
    tol,
    topo::PCurve,
};

/// How far healing may move a vertex, in mm, and in multiples of how far it was from meeting its
/// constraints: a vertex that has to go further has found some other meeting of its surfaces.
const MAX_MOVE: f64 = 0.5;
const MOVE_PER_GAP: f64 = 10.0;

fn fail<T>(id: u64, what: &str) -> Result<T> {
    Err(Error::InvalidInput(format!("STEP #{id}: {what}")))
}

/// The distance from `p` to `s`, to its nearest point.
fn surface_gap(s: &Surface, p: Point3) -> f64 {
    Projecting::new(s).gap(p)
}

/// A surface for the many points a refit projects onto it: a surface of revolution's meridian is
/// read once ([`Meridian::with_angles`]), where [`Surface::project`] reads it again for each point.
/// The parameters are [`Surface::project`]'s.
struct Projecting<'a> {
    surface: &'a Surface,
    meridian: Option<Meridian>,
}

impl<'a> Projecting<'a> {
    fn new(surface: &'a Surface) -> Projecting<'a> {
        let meridian = match surface {
            Surface::Revolution(r) => Some(Meridian::with_angles(r)),
            _ => None,
        };
        Projecting { surface, meridian }
    }

    fn project(&self, p: Point3) -> Vec2 {
        match &self.meridian {
            Some(m) => self.surface.project_meridian(m, p),
            None => self.surface.project(p),
        }
    }

    /// [`surface_gap`].
    fn gap(&self, p: Point3) -> f64 {
        let uv = self.project(p);
        self.surface.eval(uv.x, uv.y).dist(p)
    }

    /// The gap from `p` to the surface where it is above `small`, and otherwise a bound on it no
    /// larger than `small`, with the parameters of a point of the surface that far from `p` at
    /// most. A walk from `hint`, the foot of a point near `p`, finds a point of the surface within
    /// the gap of the nearest in a few steps where the global search takes many; a walk that stops
    /// farther than `small` shows nothing, and the global search settles it. A comparison of the
    /// result with `small` or anything above it is the comparison of the gap.
    fn gap_near(&self, p: Point3, hint: Vec2, small: f64) -> (f64, Vec2) {
        let s = self.surface;
        let uv = s.project_near_by(p, hint, |q| self.project(q));
        let d = s.eval(uv.x, uv.y).dist(p);
        if d <= small {
            return (d, uv);
        }
        let uv = self.project(p);
        (s.eval(uv.x, uv.y).dist(p), uv)
    }
}

/// Why a refit gave up when its run was canceled.
const CANCELED: &str = "the run was canceled";

/// The even steps [`crate::check`] samples an edge at.
const CHECK_SAMPLES: usize = 16;

fn sample_params(c: &Curve, r: (f64, f64), per_span: usize) -> Vec<f64> {
    let mut cuts = vec![r.0];
    cuts.extend(c.breakpoints(r.0, r.1));
    cuts.push(r.1);
    let per = if matches!(c, Curve::Line(_)) {
        2
    } else {
        per_span.max(16 / (cuts.len() - 1))
    };
    let mut ts = Vec::new();
    for w in cuts.windows(2) {
        for k in 0..per {
            ts.push(w[0] + (w[1] - w[0]) * k as f64 / per as f64);
        }
    }
    // The checker samples every edge at even steps; an edge that fits must fit there too.
    if per > 2 {
        ts.extend((1..CHECK_SAMPLES).map(|k| r.0 + (r.1 - r.0) * k as f64 / CHECK_SAMPLES as f64));
        ts.sort_by(f64::total_cmp);
    }
    ts.push(r.1);
    ts
}

/// Whether edge `e` over `range` ends at its vertices and lies on each of its faces.
fn edge_fits(raw: &Raw, e: usize, range: Option<(f64, f64)>) -> bool {
    let Some(r) = range else { return false };
    let edge = &raw.edges[e];
    let c = &edge.curve;
    if c.eval(r.0).dist(raw.points[edge.start]) > tol::LINEAR
        || c.eval(r.1).dist(raw.points[edge.end]) > tol::LINEAR
    {
        return false;
    }
    let ts = sample_params(c, r, 4);
    let mut faces = edge.faces.clone();
    faces.dedup();
    faces.iter().all(|&f| {
        let s = &raw.faces[f].surface;
        let mut hint = s.project(c.eval(ts[0]));
        ts.iter().all(|&t| {
            let p = c.eval(t);
            let uv = s.project_near(p, hint);
            // A point the walk from the last finds that near shows the edge is on the face there.
            // A walk that stops farther off shows nothing: where the surface's map drops rank,
            // as a swept sheet's does at a swallowtail, Newton's steps cannot move along its
            // kernel. The certain search then settles it, and the walk goes on from its point.
            if s.eval(uv.x, uv.y).dist(p) <= tol::LINEAR {
                hint = uv;
                return true;
            }
            s.point_within(p, tol::LINEAR).map(|uv| hint = uv).is_some()
        })
    })
}

/// A constraint on a vertex: lie on a surface, on a curve, or on the plane through a point
/// square to a direction.
enum On<'a> {
    Surface(&'a Surface),
    Curve(&'a Curve),
    Plane(Point3, Vec3),
}

/// How far from the file's curve a point of a refitted edge may be found: edges whose faces meet
/// away from it are moved onto their meeting.
const MEET_REACH: f64 = 0.05;

/// The point nearest `p0` that lies on every constraint within a small part of the tolerance, by
/// damped Gauss–Newton on the distances; `None` if they do not meet within `reach` of `p0`
/// (by default, a few times the distance `p0` misses them by).
fn solve_vertex(p0: Point3, on: &[On], reach: Option<f64>) -> Option<Point3> {
    let (x, worst, reach, solved) = nearest_meeting(p0, on, reach);
    (solved && worst <= 0.25 * tol::LINEAR && x.dist(p0) <= reach).then_some(x)
}

/// The point [`solve_vertex`] finds, whether or not it is near enough: the point of its search
/// within `reach` of `p0` nearest all of `on`, how far it lies from the farthest of them, the
/// reach, and false where a step could not be solved for, which ends the search.
///
/// Each surface's foot is found by the certain search from `p0`, and from then on by a walk from
/// the last step's foot: a step moves the point a little, and the walk follows its foot in a few
/// Newton steps where the search subdivides the whole surface. Any foot is a point of the surface,
/// so the distance to it is no less than to the nearest; the point is judged at the end by the
/// certain search alone.
fn nearest_meeting(p0: Point3, on: &[On], reach: Option<f64>) -> (Point3, f64, f64, bool) {
    let mut x = p0;
    let mut reach = reach;
    let mut best = (f64::INFINITY, p0);
    let mut solved = true;
    let mut feet: Vec<Option<Vec2>> = vec![None; on.len()];
    for _ in 0..100 {
        let mut rows: Vec<(Vec3, f64)> = Vec::new();
        for (c, foot) in on.iter().zip(feet.iter_mut()) {
            match c {
                On::Surface(s) => {
                    let uv = match *foot {
                        Some(h) => s.project_near(x, h),
                        None => s.project(x),
                    };
                    *foot = Some(uv);
                    let q = s.eval(uv.x, uv.y);
                    let d = x - q;
                    let n = d
                        .unit()
                        .filter(|_| d.norm() > 1e-14)
                        .unwrap_or(s.normal(uv.x, uv.y));
                    rows.push((n, n.dot(d)));
                }
                On::Curve(c) => {
                    let t = param_of(c, x);
                    let (q, tan) = c.d1(t);
                    let d = x - q;
                    let tan = tan.unit_or_zero();
                    let e1 = (d - tan * d.dot(tan))
                        .unit()
                        .filter(|_| d.norm() > 1e-14)
                        .unwrap_or(tan.any_perpendicular().unit_or_zero());
                    let e2 = tan.cross(e1);
                    rows.push((e1, e1.dot(d)));
                    rows.push((e2, e2.dot(d)));
                }
                On::Plane(o, n) => rows.push((*n, n.dot(x - *o))),
            }
        }
        let worst = rows.iter().map(|r| r.1.abs()).fold(0.0, f64::max);
        let reach = *reach.get_or_insert((MOVE_PER_GAP * (worst + tol::LINEAR)).min(MAX_MOVE));
        if worst < best.0 {
            best = (worst, x);
        }
        if worst <= 1e-3 * tol::LINEAR {
            break;
        }
        let mut a = vec![0.0; 9];
        let mut b = vec![0.0; 3];
        for (n, r) in &rows {
            let n = n.to_array();
            for i in 0..3 {
                for j in 0..3 {
                    a[i * 3 + j] += n[i] * n[j];
                }
                b[i] -= n[i] * r;
            }
        }
        // Where the constraints nearly agree in direction (faces that touch), the plain step runs
        // far along their common tangent; more damping shortens it until it stays within reach.
        let trace = a[0] + a[4] + a[8];
        let mut damp = 1e-10 * trace + 1e-300;
        let step = loop {
            let mut ad = a.clone();
            for i in 0..3 {
                ad[i * 3 + i] += damp;
            }
            let Ok(st) = solve_dense(ad, b.clone(), 3, 1) else {
                break None;
            };
            let st = Vec3::new(st[0], st[1], st[2]);
            if (x + st).dist(p0) <= reach || damp > trace {
                break Some(st);
            }
            damp *= 100.0;
        };
        let Some(step) = step else {
            solved = false;
            break;
        };
        if (x + step).dist(p0) > reach {
            break;
        }
        x += step;
        if step.norm() <= 1e-16 * (1.0 + x.norm()) {
            break;
        }
    }
    let x = best.1;
    let worst = on
        .iter()
        .map(|c| match c {
            On::Surface(s) => surface_gap(s, x),
            On::Curve(c) => c.eval(param_of(c, x)).dist(x),
            On::Plane(o, n) => n.dot(x - *o).abs(),
        })
        .fold(0.0, f64::max);
    (x, worst, reach.unwrap_or(0.0), solved)
}

/// Below this sine of the angle between two faces' normals at a vertex they touch there rather
/// than cross, as [`adjust`] has it.
const TOUCHING: f64 = 0.1;

/// The point the surfaces `on` fix near `p0`, and how far it lies from the farthest of them, where
/// some of them touch there. Surfaces whose normals agree within [`TOUCHING`] are a stack of nearly
/// parallel sheets: to first order they fix the point only along their common normal, where the
/// point nearest the farthest of them lies midway between the outermost two (the centre of an
/// interval, which minimises the largest distance). Stacks that cross fix it along each of their
/// normals; the point is the least move from `p0` that meets every stack's middle, the
/// minimum-norm solution of at most three equations in three unknowns. More than three stacks
/// overdetermine the point, which is then no such point: those faces cross and miss.
fn touching_centre(p0: Point3, on: &[&Surface]) -> Option<(Point3, f64)> {
    let mut x = p0;
    let mut hints: Vec<Vec2> = on.iter().map(|s| s.project(x)).collect();
    let mut touching = false;
    for _ in 0..16 {
        // Each stack's unit normal and the least and greatest signed offset of `x` from its sheets.
        let mut stacks: Vec<(Vec3, f64, f64)> = Vec::new();
        for (s, h) in on.iter().zip(hints.iter_mut()) {
            *h = s.project_near(x, *h);
            let q = s.eval(h.x, h.y);
            let n = s.normal(h.x, h.y);
            if n.norm() < 0.5 {
                return None;
            }
            match stacks.iter_mut().find(|g| g.0.cross(n).norm() < TOUCHING) {
                Some(g) => {
                    let n = if g.0.dot(n) < 0.0 { -n } else { n };
                    let o = n.dot(x - q);
                    g.1 = g.1.min(o);
                    g.2 = g.2.max(o);
                    touching = true;
                }
                None => {
                    let o = n.dot(x - q);
                    stacks.push((n, o, o));
                }
            }
        }
        let m = stacks.len();
        if m > 3 {
            return None;
        }
        // δ = Nᵀ (N Nᵀ)⁻¹ c, with N the stacks' normals and c the moves onto their middles.
        let mut a = vec![0.0; m * m];
        let mut c = vec![0.0; m];
        for i in 0..m {
            for j in 0..m {
                a[i * m + j] = stacks[i].0.dot(stacks[j].0);
            }
            c[i] = -0.5 * (stacks[i].1 + stacks[i].2);
        }
        let y = solve_dense(a, c, m, 1).ok()?;
        let step = (0..m).fold(Vec3::ZERO, |d, i| d + stacks[i].0 * y[i]);
        x += step;
        if step.norm() <= 1e-3 * tol::LINEAR {
            break;
        }
    }
    if !touching {
        return None;
    }
    let worst = on.iter().map(|s| surface_gap(s, x)).fold(0.0, f64::max);
    Some((x, worst))
}

/// The most points a refit puts through an edge before it gives up on the faces meeting along one
/// curve: halving further only finds the same band where they touch.
const MAX_REFIT_POINTS: usize = 4096;

/// The point on both surfaces nearest `p`: by their tangent planes where they cross, by
/// alternating projection where they touch, or onto the one surface of a seam. Where neither
/// reaches them, the point on both in the plane through `p` square to `along`, the edge's
/// direction there.
fn onto_both(
    pa: &Projecting,
    pb: &Projecting,
    same: bool,
    p: Point3,
    along: Vec3,
) -> Option<Point3> {
    let (a, b) = (pa.surface, pb.surface);
    let ok = |x: Point3| pa.gap(x) <= 0.25 * tol::LINEAR && pb.gap(x) <= 0.25 * tol::LINEAR;
    if same {
        let uv = pa.project(p);
        return Some(a.eval(uv.x, uv.y));
    }
    if ok(p) {
        return Some(p);
    }
    if let Some(x) = refine_onto_both(a, b, p).filter(|&x| ok(x)) {
        return Some(x);
    }
    let mut x = p;
    let (mut ha, mut hb) = (pa.project(x), pb.project(x));
    for _ in 0..400 {
        ha = a.project_near(x, ha);
        x = a.eval(ha.x, ha.y);
        hb = b.project_near(x, hb);
        let y = b.eval(hb.x, hb.y);
        let moved = y.dist(x);
        x = y;
        if moved <= 1e-3 * tol::LINEAR {
            break;
        }
    }
    if ok(x) {
        return Some(x);
    }
    let along = along.unit()?;
    let on = [On::Surface(a), On::Surface(b), On::Plane(p, along)];
    solve_vertex(p, &on, Some(MEET_REACH))
}

fn chord_params(points: &[Point3], closed: bool) -> Vec<f64> {
    let n = points.len();
    let count = if closed { n } else { n - 1 };
    let mut params = vec![0.0];
    for i in 0..count {
        params.push(params[i] + points[i].dist(points[(i + 1) % n]));
    }
    params
}

/// Edge `e` refitted onto both its faces' surfaces through its vertices, following its file
/// curve; why not, where the surfaces do not meet along it within tolerance. Polls `ctx` once a
/// pass, and gives up at a cancel, which its caller's next poll reports.
fn refit(
    ctx: &Ctx,
    raw: &Raw,
    e: usize,
    range: Option<(f64, f64)>,
    samples: Option<&Vec<Point3>>,
    (held, reach): (&[bool], f64),
) -> std::result::Result<(Curve, (f64, f64)), String> {
    let edge = &raw.edges[e];
    let mut faces = edge.faces.clone();
    faces.sort_unstable();
    if faces.len() != 2 {
        return Err(format!("the edge is used by {} faces, not 2", faces.len()));
    }
    let (a, b) = (&raw.faces[faces[0]].surface, &raw.faces[faces[1]].surface);
    let (pa, pb) = (Projecting::new(a), Projecting::new(b));
    let same = faces[0] == faces[1];
    let closed = edge.start == edge.end;
    let (mut ps, mut pe) = (raw.points[edge.start], raw.points[edge.end]);
    let c = &edge.curve;
    // At a held vertex the edge ends on its own two faces, as near the vertex as they meet, within
    // `reach` of it: the vertex's tolerance, found after, must hold that end.
    let end_on = |p: Point3| {
        if same {
            return p;
        }
        touching_centre(p, &[a, b])
            .filter(|&(x, g)| g <= 0.25 * tol::LINEAR && x.dist(p) <= reach)
            .map(|(x, _)| x)
            .or_else(|| {
                let along = c.d1(param_of(c, p)).1;
                onto_both(&pa, &pb, false, p, along).filter(|x| x.dist(p) <= reach)
            })
            .unwrap_or(p)
    };
    if held[edge.start] {
        ps = end_on(ps);
    }
    if held[edge.end] {
        pe = if closed { ps } else { end_on(pe) };
    }
    let r = match range {
        Some(r) => r,
        None => {
            let (t0, t1) = (param_of(c, ps), param_of(c, pe));
            match c.period() {
                Some(p) if closed => (t0, t0 + p),
                Some(p) => (t0, t0 + (t1 - t0).rem_euclid(p)),
                None => (t0.min(t1), t0.max(t1)),
            }
        }
    };
    let length: f64 = {
        let ts = sample_params(c, r, 8);
        ts.windows(2).map(|w| c.eval(w[0]).dist(c.eval(w[1]))).sum()
    };
    let n = ((length / (100.0 * tol::LINEAR)) as usize).clamp(1, 8);
    // Where the surface step placed points along the edge, they lie on both faces already: two
    // faces that touch meet anywhere across a band, and refining points onto both picks a line.
    let placed = samples.filter(|s| !s.is_empty());
    let mut pts = match placed {
        Some(s) => {
            let mut p = vec![ps];
            p.extend(s.iter().copied());
            if !closed {
                p.push(pe);
            }
            p
        }
        None => {
            let mut p = bent(c, r, n, (ps, pe));
            if closed {
                p.pop();
            }
            p
        }
    };
    if closed && pts.len() < 3 {
        return Err("the closed edge is too short to refit".into());
    }
    let kinds = format!("{} and {}", a.kind(), b.kind());
    let refine = |p: Point3, along: Vec3| onto_both(&pa, &pb, same, p, along);
    let last = pts.len() - 1;
    let count = pts.len();
    let before = pts.clone();
    // Each point refined onto both faces, and each segment checked or halved, may search a whole
    // surface: it polls before each.
    let canceled = || ctx.poll().is_err().then(|| CANCELED.to_string());
    for (i, p) in pts.iter_mut().enumerate() {
        if let Some(why) = canceled() {
            return Err(why);
        }
        if closed || (i != 0 && i != last) {
            let t = r.0 + (r.1 - r.0) * i as f64 / (if closed { count } else { last }) as f64;
            let along = match placed {
                Some(_) => before[(i + 1) % count] - before[(i + count - 1) % count],
                None => c.d1(t).1,
            };
            *p = refine(*p, along)
                .ok_or_else(|| format!("its {kinds} faces do not meet near it"))?;
        }
    }
    // Each point's feet on the two surfaces, from which the points checked between it and the
    // next are found ([`Projecting::gap_near`]).
    let foot = |p: Point3, from: Option<(Vec2, Vec2)>| match from {
        Some((ha, hb)) => (
            pa.gap_near(p, ha, 0.25 * tol::LINEAR).1,
            pb.gap_near(p, hb, 0.25 * tol::LINEAR).1,
        ),
        None => (pa.project(p), pb.project(p)),
    };
    let mut feet: Vec<(Vec2, Vec2)> = Vec::with_capacity(pts.len());
    for &p in &pts {
        if let Some(why) = canceled() {
            return Err(why);
        }
        let f = foot(p, feet.last().copied());
        feet.push(f);
    }
    // The larger of the two surfaces' gaps to `m`, found from the feet `h`, as [`Projecting::gap_near`] gives
    // it for `small`.
    let gap = |m: Point3, h: (Vec2, Vec2), small: f64| {
        pa.gap_near(m, h.0, small)
            .0
            .max(pb.gap_near(m, h.1, small).0)
    };
    for _ in 0..16 {
        let approx = if closed {
            BSpline::interpolate_periodic(&pts).ok()
        } else {
            BSpline::interpolate(&pts).ok()
        };
        let Some(approx) = approx else {
            return Err("its points on both faces could not be interpolated".into());
        };
        let params = chord_params(&pts, closed);
        let n_seg = params.len() - 1;
        // The feet of the point of segment `i` nearer the parameter `t` in it.
        let near = |i: usize, t: f64| {
            if t - params[i] <= params[i + 1] - t {
                feet[i]
            } else {
                feet[(i + 1) % feet.len()]
            }
        };
        // Its gaps are compared with an eighth of the tolerance and more only.
        let small = 0.125 * tol::LINEAR;
        let mut err = Vec::with_capacity(n_seg);
        for i in 0..n_seg {
            if let Some(why) = canceled() {
                return Err(why);
            }
            err.push(
                [0.25, 0.5, 0.75]
                    .iter()
                    .map(|f| {
                        let t = params[i] + (params[i + 1] - params[i]) * f;
                        gap(approx.eval(t), near(i, t), small)
                    })
                    .fold(0.0, f64::max),
            );
        }
        if err.iter().all(|&x| x <= 0.5 * tol::LINEAR) {
            let dom = approx.domain();
            let half = 0.5 * tol::LINEAR;
            // A spline that stays on both faces everywhere is the edge as it is: evaluating it
            // costs nothing, where an intersection curve refines every point onto both faces.
            let on_both = (0..n_seg).all(|i| {
                canceled().is_none()
                    && (1..8).all(|k| {
                        let t = params[i] + (params[i + 1] - params[i]) * k as f64 / 8.0;
                        gap(approx.eval(t), near(i, t), half) <= half
                    })
            }) && (1..CHECK_SAMPLES).all(|k| {
                let t = dom.0 + (dom.1 - dom.0) * k as f64 / CHECK_SAMPLES as f64;
                let i = params.partition_point(|&x| x <= t).clamp(1, n_seg) - 1;
                gap(approx.eval(t), near(i, t), half) <= half
            });
            if let Some(why) = canceled() {
                return Err(why);
            }
            let curve = if on_both {
                Curve::BSpline(approx)
            } else {
                Curve::Intersection(Box::new(IntersectionCurve {
                    approx,
                    surfaces: [a.clone(), b.clone()],
                }))
            };
            return Ok((curve, dom));
        }
        let mut next = Vec::with_capacity(pts.len() * 2);
        let mut next_feet = Vec::with_capacity(pts.len() * 2);
        for i in 0..n_seg {
            if let Some(why) = canceled() {
                return Err(why);
            }
            next.push(pts[i]);
            next_feet.push(feet[i]);
            if err[i] > 0.125 * tol::LINEAR {
                let m = approx.eval(0.5 * (params[i] + params[i + 1]));
                let along = pts[(i + 1) % pts.len()] - pts[i];
                let q =
                    refine(m, along).ok_or_else(|| format!("its {kinds} faces part along it"))?;
                // A midpoint that lands on its neighbours means the faces meet along no single
                // curve here: they touch, or meet the file's curve somewhere else.
                if q.dist(pts[i]) <= 4.0 * tol::LINEAR
                    || q.dist(pts[(i + 1) % pts.len()]) <= 4.0 * tol::LINEAR
                {
                    return Err(format!(
                        "its {kinds} faces meet {:.1e} mm off the curve through its ends",
                        err[i]
                    ));
                }
                next.push(q);
                next_feet.push(foot(q, Some(feet[i])));
            }
        }
        if !closed {
            next.push(pts[pts.len() - 1]);
            next_feet.push(feet[feet.len() - 1]);
        }
        pts = next;
        feet = next_feet;
        if pts.len() > MAX_REFIT_POINTS {
            break;
        }
    }
    Err(format!(
        "no curve through {} points stays within tolerance of its {kinds} faces, which touch \
         rather than cross",
        pts.len()
    ))
}

/// The range of edge `e` between its (moved) vertices nearest its range `old` before they moved:
/// on a periodic curve a vertex moved back past its end must not turn a short arc into a long one.
fn range_near(raw: &Raw, e: usize, old: (f64, f64)) -> (f64, f64) {
    let edge = &raw.edges[e];
    let c = &edge.curve;
    let near = |p: Point3, to: f64| {
        let t = param_of(c, p);
        match c.period() {
            Some(per) => t + ((to - t) / per).round() * per,
            None => t,
        }
    };
    let t0 = near(raw.points[edge.start], old.0);
    match c.period() {
        Some(per) if edge.start == edge.end => (t0, t0 + per),
        _ => (t0, near(raw.points[edge.end], old.1)),
    }
}

/// How far healing moved a solid's geometry: the largest movement, where, and what moved.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct Healed {
    pub moved: f64,
    pub at: Point3,
    pub what: String,
    /// The largest distance any surface moved, which bounds how far the solid's faces moved.
    pub surfaces: f64,
}

/// Each edge's parameter range, and how far healing moved the solid's geometry.
pub(super) type Ranges = (Vec<(f64, f64)>, Option<Healed>);

/// The most healing may move any of a solid's geometry, in mm.
pub const MAX_HEAL: f64 = 0.05;

/// How many times surfaces are moved before a solid that still does not close is rejected.
const ADJUST_ROUNDS: usize = 3;

/// A vertex or edge that would not fit, and why.
enum Failure {
    Vertex(usize, String),
    Edge(usize, String),
}

fn range_of(raw: &Raw, e: usize) -> Option<(f64, f64)> {
    let edge = &raw.edges[e];
    edge_range(
        &edge.curve,
        raw.points[edge.start],
        raw.points[edge.end],
        edge.start == edge.end,
    )
}

/// Each edge's range, or every vertex and edge that would not fit.
type Tried = std::result::Result<Vec<(f64, f64)>, Vec<Failure>>;

/// Moves each vertex that misses its faces onto them, starting from `start` where given, and
/// refits each edge that still misses. Returns each edge's range, or every vertex and edge that
/// would not fit. `loose` refits the edges at a vertex that would not move too, from where it is.
/// `hold`, the file's stated uncertainty, is how far apart a vertex or an edge whose faces touch
/// there may hold its edges' ends or its faces ([`touching_centre`], [`held_edge`]), and no
/// further than healing may move geometry ([`MAX_HEAL`]); without it, as for a file that states
/// none, nothing is held. `memo` keeps what [`held_edge`] found from one attempt to the next.
///
/// Polls `ctx` at each vertex and edge it works on, and in each pass of each refit; a cancel
/// stops it at the next and returns [`Error::Canceled`], leaving `raw` part done.
fn attempt(
    ctx: &Ctx,
    raw: &mut Raw,
    start: &HashMap<usize, Point3>,
    samples: &HashMap<usize, Vec<Point3>>,
    (loose, hold): (bool, Option<f64>),
    memo: &mut Held,
) -> Result<Tried> {
    let tried = attempt_in(ctx, raw, start, samples, (loose, hold), memo);
    // A canceled run stays canceled: what it gave up with is not returned.
    ctx.poll()?;
    Ok(tried)
}

/// [`attempt`], giving up with no failures at the first poll after a cancel.
fn attempt_in(
    ctx: &Ctx,
    raw: &mut Raw,
    start: &HashMap<usize, Point3>,
    samples: &HashMap<usize, Vec<Point3>>,
    (loose, hold): (bool, Option<f64>),
    memo: &mut Held,
) -> Tried {
    let ranges: Vec<Option<(f64, f64)>> = (0..raw.edges.len()).map(|e| range_of(raw, e)).collect();
    let fits: Vec<bool> = (0..raw.edges.len())
        .map(|e| edge_fits(raw, e, ranges[e]))
        .collect();
    let mut at_vertex: Vec<Vec<usize>> = vec![Vec::new(); raw.points.len()];
    for (e, edge) in raw.edges.iter().enumerate() {
        at_vertex[edge.start].push(e);
        if edge.end != edge.start {
            at_vertex[edge.end].push(e);
        }
    }
    let mut failures = Vec::new();
    let mut moved = raw.points.clone();
    let mut stuck = vec![false; raw.points.len()];
    // Vertices whose faces touch there and have no common point: each edge ends on its own faces,
    // and the vertex's tolerance holds those ends.
    let mut held = vec![false; raw.points.len()];
    let mut holds = 0;
    let hold = hold.map(|u| u.min(MAX_HEAL));
    for (v, edges) in at_vertex.iter().enumerate() {
        let p0 = start.get(&v).copied().unwrap_or(raw.points[v]);
        if edges.iter().all(|&e| fits[e]) && p0 == raw.points[v] {
            continue;
        }
        if ctx.poll().is_err() {
            return Err(Vec::new());
        }
        let mut faces: Vec<usize> = edges
            .iter()
            .flat_map(|&e| raw.edges[e].faces.iter().copied())
            .collect();
        faces.sort_unstable();
        faces.dedup();
        let mut on: Vec<On> = faces
            .iter()
            .map(|&f| On::Surface(&raw.faces[f].surface))
            .collect();
        let surfaces_only = on.len();
        on.extend(
            edges
                .iter()
                .filter(|&&e| fits[e])
                .map(|&e| On::Curve(&raw.edges[e].curve)),
        );
        let p =
            solve_vertex(p0, &on, None).or_else(|| solve_vertex(p0, &on[..surfaces_only], None));
        // Where faces touch, the point midway between their sheets, within the reach a vertex
        // may move.
        let centre = || {
            let surfaces: Vec<&Surface> = faces.iter().map(|&f| &raw.faces[f].surface).collect();
            let gap = surfaces
                .iter()
                .map(|s| surface_gap(s, p0))
                .fold(0.0, f64::max);
            let reach = (MOVE_PER_GAP * (gap + tol::LINEAR)).min(MAX_MOVE);
            touching_centre(p0, &surfaces).filter(|&(x, _)| x.dist(p0) <= reach)
        };
        match p {
            Some(p) => moved[v] = p,
            None => match hold.and_then(|cap| Some((cap, centre()?))) {
                Some((cap, (x, r))) if r <= cap => {
                    moved[v] = x;
                    held[v] = true;
                    holds += 1;
                }
                c => {
                    stuck[v] = true;
                    // The reason is the best point's distance from the faces, not the file's
                    // vertex's: where faces touch, the point midway between them; else the
                    // point nearest them all that the search found.
                    let why = match c {
                        Some((_, (_, r))) => format!(
                            "the {} faces at an end of this edge touch there and come no closer \
                             than {r:.1e} mm to one point",
                            faces.len()
                        ),
                        None => format!(
                            "the {} faces at an end of this edge have no common point near it (the \
                             nearest point found is {:.1e} mm off one)",
                            faces.len(),
                            nearest_meeting(p0, &on[..surfaces_only], None).1
                        ),
                    };
                    failures.push(Failure::Vertex(v, why));
                }
            },
        }
    }
    let before = std::mem::replace(&mut raw.points, moved);
    // A vertex moved without its edge's curve keeps the edge only where the curve still ends
    // close by: a face's pcurves meet there only as closely as the curves' ends, measured in
    // parameters, which on a thin cylinder is stricter than the tolerance in space.
    let ends_close = |raw: &Raw, e: usize, r: Option<(f64, f64)>| {
        let edge = &raw.edges[e];
        r.is_some_and(|r| {
            [(r.0, edge.start), (r.1, edge.end)].iter().all(|&(t, v)| {
                raw.points[v] == before[v]
                    || held[v]
                    || edge.curve.eval(t).dist(raw.points[v]) <= 0.25 * tol::LINEAR
            })
        })
    };

    // Each edge's curve before it was refitted or held, for a hold that fails to leave as it was.
    let curves: Vec<Curve> = raw.edges.iter().map(|e| e.curve.clone()).collect();
    let mut out = Vec::with_capacity(raw.edges.len());
    let mut held_edges: HashMap<usize, f64> = HashMap::default();
    let reach = hold.unwrap_or(tol::LINEAR);
    for (e, &old) in ranges.iter().enumerate() {
        if ctx.poll().is_err() {
            return Err(Vec::new());
        }
        let edge = &raw.edges[e];
        if !loose && (stuck[edge.start] || stuck[edge.end]) {
            out.push((0.0, 0.0));
            continue;
        }
        let r = match old {
            Some(old) => Some(range_near(raw, e, old)),
            None => range_of(raw, e),
        };
        if edge_fits(raw, e, r) && ends_close(raw, e, r) {
            out.push(r.unwrap_or((0.0, 0.0)));
            continue;
        }
        // Where the faces touch along the edge, the curve midway between them is the edge; a
        // refit could only find the same band, and fails where they lie apart. Faces that cross
        // near the edge, however shallow the angle, meet along a curve a refit finds: there the
        // refit is tried first, and the edge is held only where it fails.
        let crossing = hold.is_some_and(|cap| memo.crosses(raw, e, r.or(old), cap));
        let touching = match hold {
            Some(cap) if !crossing => memo.held_edge(raw, e, r.or(old), cap),
            _ => Err(None),
        };
        if let Ok((curve, r, t)) = touching {
            raw.edges[e].curve = curve;
            out.push(r);
            holds += 1;
            if t > tol::LINEAR {
                held_edges.insert(e, t);
            }
            continue;
        }
        // Touching sheets further apart than half the tolerance have no point within a quarter
        // of it of both, which is what a refit's points must be.
        if let Err(Some(gap)) = touching
            && gap > 0.25 * tol::LINEAR
        {
            failures.push(Failure::Edge(
                e,
                format!(
                    "its faces touch along it and lie {:.1e} mm apart",
                    2.0 * gap
                ),
            ));
            out.push((0.0, 0.0));
            continue;
        }
        let rf = match samples.get(&e) {
            Some(s) => refit(ctx, raw, e, r.or(old), Some(s), (&held, reach))
                .or_else(|_| refit(ctx, raw, e, r.or(old), None, (&held, reach))),
            None => refit(ctx, raw, e, r.or(old), None, (&held, reach)),
        };
        let touching = match (&rf, hold) {
            (Err(_), Some(cap)) if crossing => memo.held_edge(raw, e, r.or(old), cap),
            _ => touching,
        };
        if rf.is_err()
            && let Ok((curve, r, t)) = touching
        {
            raw.edges[e].curve = curve;
            out.push(r);
            holds += 1;
            if t > tol::LINEAR {
                held_edges.insert(e, t);
            }
            continue;
        }
        match rf {
            Ok((curve, r)) => {
                raw.edges[e].curve = curve;
                out.push(r);
            }
            Err(why) => {
                let held = match touching {
                    Err(Some(gap)) => {
                        format!(", and a curve midway between them misses them by {gap:.1e} mm")
                    }
                    _ => String::new(),
                };
                failures.push(Failure::Edge(e, format!("{why}{held}")));
                out.push((0.0, 0.0));
            }
        }
    }
    // A held vertex's tolerance is the widest gap between it and its edges' ends, widened as
    // [`tolerate`] widens a gap, and no more than the file's stated uncertainty or a quarter of an
    // edge it holds. Only a file that states one holds any. A vertex whose hold fails is left
    // where the file has it, and its edges as they were, so that a heal that goes on past
    // failures ([`heal_loosely`]) keeps no hold that failed.
    let cap = hold.unwrap_or(tol::LINEAR);
    raw.held.clear();
    let mut failed_holds = Vec::new();
    for (v, edges) in at_vertex.iter().enumerate() {
        let widest = edges
            .iter()
            .filter_map(|e| held_edges.get(e))
            .fold(0.0, |a: f64, &b| a.max(b));
        if !held[v] && widest == 0.0 {
            continue;
        }
        let x = raw.points[v];
        let mut far: f64 = 0.0;
        // How far holding the vertex moves it from the file's vertex, and its edges from where the
        // file has them, measured as the solid's movement measures them ([`movement`]): an edge's
        // ends, and the points along a curve it was given, from the file's curve.
        let mut moves = x.dist(before[v]);
        let mut shortest = f64::INFINITY;
        for &e in edges {
            let edge = &raw.edges[e];
            let r = out[e];
            if r == (0.0, 0.0) {
                continue;
            }
            for (t, w) in [(r.0, edge.start), (r.1, edge.end)] {
                if w == v {
                    far = far.max(edge.curve.eval(t).dist(x));
                    moves = moves.max(edge.curve.eval(t).dist(before[v]));
                }
            }
            if held[v] && edge.curve != curves[e] {
                for p in inner_samples(raw, e, 7) {
                    moves = moves.max(p.dist(curves[e].eval(param_of(&curves[e], p))));
                }
            }
            shortest = shortest.min(edge_length(&edge.curve, r));
        }
        let own = if far <= tol::LINEAR {
            tol::LINEAR
        } else {
            GAP_MARGIN * far
        };
        let t = own.max(widest);
        if held[v] && moves > cap {
            failures.push(Failure::Vertex(
                v,
                format!(
                    "the faces at an end of this edge touch there, and holding it moves it or its \
                     edges {moves:.1e} mm from where the file has them, more than the {cap:.1e} mm \
                     a hold may"
                ),
            ));
            failed_holds.push(v);
        } else if t > cap || (t > tol::LINEAR && t > MAX_SHARE * shortest) {
            failures.push(Failure::Vertex(
                v,
                held_too_wide(far, own, widest, cap, shortest),
            ));
            failed_holds.push(v);
        } else if t > tol::LINEAR {
            raw.held.insert(v, t);
        }
    }
    for v in failed_holds {
        if held[v] {
            raw.points[v] = before[v];
            raw.held.remove(&v);
        }
        for &e in &at_vertex[v] {
            raw.edges[e].curve = curves[e].clone();
            held_edges.remove(&e);
        }
    }
    raw.held_edges = held_edges;
    raw.holds = holds;
    if failures.is_empty() {
        Ok(out)
    } else {
        Err(failures)
    }
}

/// Why a vertex whose faces touch there cannot be held with the tolerance `own` its edges' ends
/// `far` apart need, or `widest`, the widest of an edge beside it held where its faces touch,
/// whichever is wider: it is more than `cap`, the most a hold may, or a quarter of `shortest`, the
/// shortest edge there.
fn held_too_wide(far: f64, own: f64, widest: f64, cap: f64, shortest: f64) -> String {
    let t = own.max(widest);
    let past = if t > cap {
        format!("more than the {cap:.1e} mm a hold may")
    } else {
        format!("more than a quarter of its shortest edge, {shortest:.1e} mm long")
    };
    if widest > own {
        format!(
            "the faces at an end of this edge touch there, and an edge held beside it where its \
             faces touch has a tolerance of {widest:.1e} mm, which the vertex would need too, \
             {past}"
        )
    } else {
        format!(
            "the faces at an end of this edge touch there, and its edges end {far:.1e} mm apart \
             on them, which needs a tolerance of {t:.1e} mm, {past}"
        )
    }
}

/// What [`crosses_near`] and [`held_edge`] found for each edge, with what they found it from: the
/// edge's curve and range, the cap, its vertices' points and its faces' surfaces. Healing tries the
/// same edges round after round, mostly unchanged, and once more loosely, and both cost
/// projections onto the faces' surfaces, which onto a spline search the whole surface.
#[derive(Default)]
pub(super) struct Held(HashMap<usize, Vec<Found>>);

/// What was found for an edge from `from`, once asked.
struct Found {
    from: HeldFrom,
    crosses: Option<bool>,
    held: Option<HeldEdge>,
}

/// What [`held_edge`] finds for an edge.
type HeldEdge = std::result::Result<(Curve, (f64, f64), f64), Option<f64>>;

/// What [`held_edge`] finds an edge's hold from.
#[derive(PartialEq)]
struct HeldFrom {
    curve: Curve,
    range: Option<(f64, f64)>,
    cap: f64,
    ends: (Point3, Point3),
    surfaces: Vec<Surface>,
}

impl Held {
    /// What was found for edge `e` over `range` with `cap`, as `raw` has it now.
    fn found(&mut self, raw: &Raw, e: usize, range: Option<(f64, f64)>, cap: f64) -> &mut Found {
        let edge = &raw.edges[e];
        let from = HeldFrom {
            curve: edge.curve.clone(),
            range,
            cap,
            ends: (raw.points[edge.start], raw.points[edge.end]),
            surfaces: edge
                .faces
                .iter()
                .map(|&f| raw.faces[f].surface.clone())
                .collect(),
        };
        let found = self.0.entry(e).or_default();
        let i = match found.iter().position(|f| f.from == from) {
            Some(i) => i,
            None => {
                found.push(Found {
                    from,
                    crosses: None,
                    held: None,
                });
                found.len() - 1
            }
        };
        &mut found[i]
    }

    /// [`crosses_near`], found once for each edge, curve, range, vertices and surfaces.
    fn crosses(&mut self, raw: &Raw, e: usize, range: Option<(f64, f64)>, cap: f64) -> bool {
        let found = self.found(raw, e, range, cap);
        *found
            .crosses
            .get_or_insert_with(|| crosses_near(raw, e, range))
    }

    /// [`held_edge`], found once for each edge, curve, range, cap, vertices and surfaces.
    fn held_edge(&mut self, raw: &Raw, e: usize, range: Option<(f64, f64)>, cap: f64) -> HeldEdge {
        let found = self.found(raw, e, range, cap);
        found
            .held
            .get_or_insert_with(|| held_edge(raw, e, range, cap))
            .clone()
    }
}

/// Whether the two faces of edge `e` over `range` cross near it, however shallow the angle, rather
/// than touch. At the feet of the edge's middle on the two surfaces, the sine s of the angle between
/// their normals and the second's offset d from the first put a crossing, to first order, |d|/s
/// across the edge; where that lies within what healing may move, the second sheet's side of the
/// first is compared twice as far out on either side, across the edge, along the first. Sheets
/// that cross lie on opposite sides there; sheets that touch, as a round meets the wall it is
/// tangent to, part only with the square of the distance and lie on the same side.
fn crosses_near(raw: &Raw, e: usize, range: Option<(f64, f64)>) -> bool {
    let edge = &raw.edges[e];
    let mut faces = edge.faces.clone();
    faces.sort_unstable();
    faces.dedup();
    let [fa, fb] = faces.as_slice() else {
        return false;
    };
    let (a, b) = (&raw.faces[*fa].surface, &raw.faces[*fb].surface);
    let Some(r) = range.or_else(|| file_range(raw, e)) else {
        return false;
    };
    let m = edge.curve.eval(0.5 * (r.0 + r.1));
    let (ua, ub) = (a.project(m), b.project(m));
    let (pa, na) = (a.eval(ua.x, ua.y), a.normal(ua.x, ua.y));
    let (pb, nb) = (b.eval(ub.x, ub.y), b.normal(ub.x, ub.y));
    let nb = if na.dot(nb) < 0.0 { -nb } else { nb };
    let sine = na.cross(nb).norm();
    if sine >= TOUCHING {
        return true;
    }
    let reach = 2.0 * nb.dot(pa - pb).abs() / sine.max(f64::MIN_POSITIVE) + 10.0 * tol::LINEAR;
    if reach > MAX_HEAL {
        return false;
    }
    // Across the edge along the first sheet, the way the second's normal leans from its.
    let Some(across) = (nb - na * na.dot(nb)).unit() else {
        return false;
    };
    let side = |sign: f64| {
        let ua = a.project_near(pa + across * (sign * reach), ua);
        let q = a.eval(ua.x, ua.y);
        let ub = b.project_near(q, ub);
        nb.dot(q - b.eval(ub.x, ub.y))
    };
    side(1.0) * side(-1.0) < 0.0
}

/// Edge `e` over `range` held with a tolerance where its two faces touch along it and no curve
/// lies on both within the kernel tolerance: the curve [`midway`] between them through its
/// vertices, and the widened largest gap from it to either face, if that is within `cap` and
/// a quarter of the edge; else that gap, where the faces touch. Faces that cross are left to the
/// surface step.
fn held_edge(
    raw: &Raw,
    e: usize,
    range: Option<(f64, f64)>,
    cap: f64,
) -> std::result::Result<(Curve, (f64, f64), f64), Option<f64>> {
    let edge = &raw.edges[e];
    let mut faces = edge.faces.clone();
    faces.sort_unstable();
    faces.dedup();
    let [fa, fb] = faces.as_slice() else {
        return Err(None);
    };
    let (a, b) = (&raw.faces[*fa].surface, &raw.faces[*fb].surface);
    let r = range.or_else(|| file_range(raw, e)).ok_or(None)?;
    let m = edge.curve.eval(0.5 * (r.0 + r.1));
    let (ua, ub) = (a.project(m), b.project(m));
    if a.normal(ua.x, ua.y).cross(b.normal(ub.x, ub.y)).norm() >= TOUCHING {
        return Err(None);
    }
    let (c, dom) = midway_by(&Ctx::NONE, raw, e, r, Some(2.0 * cap)).ok_or(None)?;
    let gap = curve_gap(&c, dom, a).max(curve_gap(&c, dom, b));
    let t = if gap <= tol::LINEAR {
        tol::LINEAR
    } else {
        GAP_MARGIN * gap
    };
    let length = edge_length(&c, dom);
    if t <= cap && (t <= tol::LINEAR || t <= MAX_SHARE * length) {
        Ok((c, dom, t))
    } else {
        Err(Some(gap))
    }
}

/// The parameter range of edge `e` between its vertices, however far they are from its curve.
fn curve_range(raw: &Raw, e: usize) -> (f64, f64) {
    if let Some(r) = range_of(raw, e) {
        return r;
    }
    let edge = &raw.edges[e];
    let c = &edge.curve;
    let (t0, t1) = (
        param_of(c, raw.points[edge.start]),
        param_of(c, raw.points[edge.end]),
    );
    match c.period() {
        Some(p) if edge.start == edge.end => (t0, t0 + p),
        Some(p) => (t0, t0 + (t1 - t0).rem_euclid(p)),
        None => (t0.min(t1), t0.max(t1)),
    }
}

/// Points along edge `e` strictly between its ends.
fn inner_samples(raw: &Raw, e: usize, count: usize) -> Vec<Point3> {
    let c = &raw.edges[e].curve;
    let r = curve_range(raw, e);
    (1..=count)
        .map(|i| c.eval(r.0 + (r.1 - r.0) * i as f64 / (count + 1) as f64))
        .collect()
}

/// `n + 1` points along curve `c` over `r`, its two ends moved to `ends` and the points between
/// moved by the blend of those two moves. A file's vertex can sit well off its edge's curve, to
/// the side where two faces touch; following the curve unbent would lead a refit, or the surface
/// step, to a second line where the faces meet beside the vertex's.
fn bent(c: &Curve, r: (f64, f64), n: usize, ends: (Point3, Point3)) -> Vec<Point3> {
    let (d0, d1) = (ends.0 - c.eval(r.0), ends.1 - c.eval(r.1));
    let mut pts: Vec<Point3> = (0..=n)
        .map(|i| {
            let s = i as f64 / n as f64;
            c.eval(r.0 + (r.1 - r.0) * s) + d0 * (1.0 - s) + d1 * s
        })
        .collect();
    pts[0] = ends.0;
    pts[n] = ends.1;
    pts
}

/// The points the surface step moves: every vertex and edge on `faces`, more densely along the
/// edges that would not fit.
fn targets(
    raw: &Raw,
    faces: &BTreeSet<usize>,
    failing: &BTreeSet<usize>,
    start: &HashMap<usize, Point3>,
) -> Vec<Target> {
    let mut out = Vec::new();
    let mut vertices = BTreeSet::new();
    let mut at_vertex: HashMap<usize, Vec<usize>> = HashMap::default();
    for (e, edge) in raw.edges.iter().enumerate() {
        at_vertex.entry(edge.start).or_default().push(e);
        at_vertex.entry(edge.end).or_default().push(e);
        if !edge.faces.iter().any(|f| faces.contains(f)) {
            continue;
        }
        vertices.insert(edge.start);
        vertices.insert(edge.end);
        let mut fs = edge.faces.clone();
        fs.sort_unstable();
        fs.dedup();
        // Faces that touch meet only where the step puts a point, so a failing edge gets several
        // points per span of its curve: between them the moved surfaces could part again.
        let count = if failing.contains(&e) {
            let r = curve_range(raw, e);
            (4 * (edge.curve.breakpoints(r.0, r.1).len() + 1)).clamp(33, 96)
        } else {
            3
        };
        let at = |v: usize| start.get(&v).copied().unwrap_or(raw.points[v]);
        let pts = bent(
            &edge.curve,
            curve_range(raw, e),
            count + 1,
            (at(edge.start), at(edge.end)),
        );
        for i in 1..=count {
            out.push(Target::sample(
                raw,
                pts[i],
                fs.clone(),
                e,
                pts[i + 1] - pts[i - 1],
            ));
        }
    }
    for v in vertices {
        let mut fs: Vec<usize> = at_vertex[&v]
            .iter()
            .flat_map(|&e| raw.edges[e].faces.iter().copied())
            .collect();
        fs.sort_unstable();
        fs.dedup();
        out.push(Target::vertex(
            raw,
            start.get(&v).copied().unwrap_or(raw.points[v]),
            fs,
            v,
        ));
    }
    out
}

/// The largest distance between `file`'s geometry and `healed`'s: vertices, the surfaces of
/// `faces` along their edges, and edges given new curves.
fn movement(file: &Raw, healed: &Raw, faces: &BTreeSet<usize>) -> Option<Healed> {
    let mut best: Option<Healed> = None;
    let mut surfaces: f64 = 0.0;
    let mut note = |moved: f64, at: Point3, what: String| {
        if moved > best.as_ref().map_or(0.0, |b| b.moved) {
            best = Some(Healed {
                moved,
                at,
                what,
                surfaces: 0.0,
            });
        }
    };
    for (v, (&a, &b)) in file.points.iter().zip(&healed.points).enumerate() {
        note(a.dist(b), b, format!("vertex #{}", file.vertex_ids[v]));
    }
    for &f in faces {
        let (s0, s1) = (&file.faces[f].surface, &healed.faces[f].surface);
        let track_nurbs = s0 != s1 && matches!((s0, s1), (Surface::Nurbs(_), Surface::Nurbs(_)));
        let (mut u_lo, mut u_hi) = (f64::INFINITY, f64::NEG_INFINITY);
        let (mut v_lo, mut v_hi) = (f64::INFINITY, f64::NEG_INFINITY);
        let mut record_uv = |uv: Vec2| {
            u_lo = u_lo.min(uv.x);
            u_hi = u_hi.max(uv.x);
            v_lo = v_lo.min(uv.y);
            v_hi = v_hi.max(uv.y);
        };
        for (e, edge) in file.edges.iter().enumerate() {
            if !edge.faces.contains(&f) {
                continue;
            }
            if track_nurbs {
                record_uv(s0.project(file.points[edge.start]));
                record_uv(s0.project(file.points[edge.end]));
            }
            for p in inner_samples(file, e, 5) {
                let uv = s0.project(p);
                if track_nurbs {
                    record_uv(uv);
                }
                let a = s0.eval(uv.x, uv.y);
                let uv = s1.project_near(a, uv);
                let b = s1.eval(uv.x, uv.y);
                surfaces = surfaces.max(a.dist(b));
                note(
                    a.dist(b),
                    b,
                    format!("the surface of face #{}", file.faces[f].id),
                );
            }
        }
        if track_nurbs && let Surface::Nurbs(n0) = s0 {
            let ((du0, du1), (dv0, dv1)) = n0.domain();
            let span = |lo: f64, hi: f64, dom: (f64, f64), period: Option<f64>| {
                let ok = lo.is_finite()
                    && hi.is_finite()
                    && hi - lo > 1e-9 * (dom.1 - dom.0)
                    && period.is_none_or(|p| hi - lo < 0.5 * p);
                if ok { (lo, hi) } else { dom }
            };
            let (u0, u1) = span(u_lo, u_hi, (du0, du1), s0.u_period());
            let (v0, v1) = span(v_lo, v_hi, (dv0, dv1), s0.v_period());
            for iu in 1..8 {
                let u = u0 + (u1 - u0) * iu as f64 / 8.0;
                for iv in 1..8 {
                    let v = v0 + (v1 - v0) * iv as f64 / 8.0;
                    let a = s0.eval(u, v);
                    let uv = s1.project_near(a, Vec2::new(u, v));
                    let b = s1.eval(uv.x, uv.y);
                    surfaces = surfaces.max(a.dist(b));
                    note(
                        a.dist(b),
                        b,
                        format!("the surface of face #{}", file.faces[f].id),
                    );
                }
            }
        }
    }
    for (e, (a, b)) in file.edges.iter().zip(&healed.edges).enumerate() {
        if a.curve == b.curve {
            continue;
        }
        for p in inner_samples(healed, e, 7) {
            let q = a.curve.eval(param_of(&a.curve, p));
            note(p.dist(q), p, format!("edge #{}", a.id));
        }
    }
    best.map(|b| Healed { surfaces, ..b })
}

/// Makes `raw` agree with itself within the kernel tolerance, and returns each edge's parameter
/// range and how far its geometry moved. A file that already agrees is left exactly as it is.
///
/// Vertices move onto their faces and edges are refitted onto theirs; where faces miss each
/// other so that cannot work, [`adjust`] moves the surfaces of the faces involved. A solid whose
/// geometry would move more than [`MAX_HEAL`] is an error naming the distance.
pub(super) fn heal(raw: &mut Raw) -> Result<Ranges> {
    heal_remembering(&Ctx::NONE, raw, &mut Held::default())
}

/// [`heal`], keeping in `memo` what it found where faces touch along an edge. In a file that
/// states an uncertainty, faces that touch are held within it ([`attempt`]); where a heal that
/// held something would move the geometry further than a hold may, the stated uncertainty or
/// [`MAX_HEAL`], or fails, it is set aside and healing runs again holding nothing, moving surfaces
/// where faces touch as for a file that states none.
pub(super) fn heal_remembering(ctx: &Ctx, raw: &mut Raw, memo: &mut Held) -> Result<Ranges> {
    match heal_holding(ctx, raw, raw.stated, memo)? {
        Some(healed) => Ok(healed),
        None => heal_holding(ctx, raw, None, memo)
            .map(|healed| healed.expect("a heal that holds nothing is not set aside")),
    }
}

/// [`heal`], holding faces that touch within `hold`; `None` where it held some and then would
/// move the geometry further than `hold` or [`MAX_HEAL`], or failed. Polls `ctx` once a round.
fn heal_holding(
    ctx: &Ctx,
    raw: &mut Raw,
    hold: Option<f64>,
    memo: &mut Held,
) -> Result<Option<Ranges>> {
    let ranges: Vec<Option<(f64, f64)>> = (0..raw.edges.len()).map(|e| range_of(raw, e)).collect();
    if (0..raw.edges.len()).all(|e| edge_fits(raw, e, ranges[e])) {
        let ranges = ranges
            .into_iter()
            .map(|r| r.unwrap_or((0.0, 0.0)))
            .collect();
        return Ok(Some((ranges, None)));
    }
    let file = raw.clone();
    let mut surfaces: Vec<Surface> = file.faces.iter().map(|f| f.surface.clone()).collect();
    let mut chosen = BTreeSet::new();
    let mut failing = BTreeSet::new();
    let mut start = HashMap::default();
    let mut samples: HashMap<usize, Vec<Point3>> = HashMap::default();
    let mut settled = true;
    let mut failed_before = usize::MAX;
    let with_surfaces = |surfaces: &[Surface]| {
        let mut r = file.clone();
        for (f, s) in r.faces.iter_mut().zip(surfaces) {
            f.surface = s.clone();
        }
        r
    };
    // Faces that touch are held within the file's stated uncertainty rather than moved: moving
    // their surfaces cannot make nearly parallel sheets meet without moving them by their gap. A
    // file that states none is healed as before.
    // Whether any attempt held something: its failure, or a heal past what a hold may move, is
    // then set aside for a heal that holds nothing, which is healing as for a file that states no
    // uncertainty.
    let mut held = false;
    for round in 0..=ADJUST_ROUNDS {
        ctx.poll()?;
        let mut work = with_surfaces(&surfaces);
        let tried = attempt(ctx, &mut work, &start, &samples, (false, hold), memo)?;
        held |= hold.is_some() && work.holds > 0;
        let failures = match tried {
            Ok(ranges) => {
                let healed = movement(&file, &work, &chosen);
                if let Some(cap) = hold
                    && held
                    && healed.as_ref().is_some_and(|h| h.moved > cap.min(MAX_HEAL))
                {
                    return Ok(None);
                }
                if let Some(h) = healed.as_ref().filter(|h| h.moved > MAX_HEAL) {
                    return fail(
                        file.edges.first().map_or(0, |e| e.id),
                        &format!(
                            "healing would move {} {:.1e} mm, more than the {MAX_HEAL} mm allowed",
                            h.what, h.moved
                        ),
                    );
                }
                *raw = work;
                return Ok(Some((ranges, healed)));
            }
            Err(f) => f,
        };
        let before = chosen.len();
        for f in &failures {
            match f {
                Failure::Vertex(v, _) => {
                    for edge in file.edges.iter().filter(|e| e.start == *v || e.end == *v) {
                        chosen.extend(edge.faces.iter().copied());
                    }
                }
                Failure::Edge(e, _) => {
                    failing.insert(*e);
                    chosen.extend(file.edges[*e].faces.iter().copied());
                }
            }
        }
        // Moving the surfaces again helps only where the last move closed every gap or the
        // failures reached new faces, and only from a start no worse than the last one: a move
        // that missed its targets and left more failing than before only spreads to more faces.
        let worse = round > 0 && !settled && failures.len() > failed_before;
        failed_before = failures.len();
        let stuck = round > 0 && chosen.len() == before && !settled;
        if round == ADJUST_ROUNDS || stuck || worse {
            if held {
                return Ok(None);
            }
            let (id, why) = first_failure(&file, &failures);
            return fail(id, &why);
        }
        let mut shaped = with_surfaces(&surfaces);
        let mut pts = targets(&file, &chosen, &failing, &start);
        let faces: Vec<usize> = chosen.iter().copied().collect();
        let (at, met) = adjust(ctx, &mut shaped, &faces, &mut pts);
        settled = met;
        surfaces = shaped.faces.into_iter().map(|f| f.surface).collect();
        start = at;
        samples.clear();
        for t in &pts {
            if let Some(e) = t.edge.filter(|e| failing.contains(e)) {
                samples.entry(e).or_default().push(t.at);
            }
        }
    }
    unreachable!("the last round returns")
}

/// The STEP id an error names for the first of `failures`, and why it failed.
fn first_failure(file: &Raw, failures: &[Failure]) -> (u64, String) {
    match &failures[0] {
        Failure::Vertex(v, why) => (
            file.edges
                .iter()
                .find(|e| e.start == *v || e.end == *v)
                .map_or(0, |e| e.id),
            why.clone(),
        ),
        Failure::Edge(e, why) => (file.edges[*e].id, why.clone()),
    }
}

/// Moves each vertex of `raw` onto its faces and refits each edge onto its faces wherever that
/// works, leaving the rest as the file has it and every surface where it is, for [`tolerate`] to
/// hold what is left: where faces meet nowhere exactly, as four faces at a corner can miss each
/// other by far less than the file's uncertainty, healing fails, but an edge elsewhere may still
/// be further off than the file promises until it is refitted. Returns how far it moved.
///
/// A hold that fails is left as the file has it ([`attempt`]), and as [`heal_remembering`] does, a
/// loose heal that held something and would then move the geometry further than a hold may, the
/// stated uncertainty or [`MAX_HEAL`], is set aside, and the loose heal runs again holding nothing.
pub(super) fn heal_loosely(ctx: &Ctx, raw: &mut Raw, memo: &mut Held) -> Result<Option<Healed>> {
    let file = raw.clone();
    let loosely = |raw: &mut Raw, hold: Option<f64>, memo: &mut Held| {
        // What would not fit is left as the file has it.
        let _ = attempt(
            ctx,
            raw,
            &HashMap::default(),
            &HashMap::default(),
            (true, hold),
            memo,
        )?;
        Ok(movement(&file, raw, &BTreeSet::new()))
    };
    let healed = loosely(raw, raw.stated, memo)?;
    match raw.stated {
        Some(cap)
            if raw.holds > 0 && healed.as_ref().is_some_and(|h| h.moved > cap.min(MAX_HEAL)) =>
        {
            *raw = file.clone();
            loosely(raw, None, memo)
        }
        _ => Ok(healed),
    }
}

/// What [`tolerate`] gives a solid it keeps as the file has it: each edge's range, each vertex's
/// and edge's tolerance (at least [`tol::LINEAR`]), and how far the curves it put [`midway`]
/// between their faces moved those edges.
pub(super) struct Tolerated {
    pub ranges: Vec<(f64, f64)>,
    pub vertices: Vec<f64>,
    pub edges: Vec<f64>,
    /// Raw edge indices whose 3-D curve was replaced, since two halves can share a file id.
    pub replaced: Vec<usize>,
    /// Specific file pcurves dropped as `(raw_edge_index, pcurve_index)` where keeping them
    /// would require a tolerance wider than a short neighbour edge can hold.
    pub dropped_pcurves: Vec<(usize, usize)>,
    pub moved: Option<Healed>,
}

/// How much wider than the largest gap sampled along an edge its tolerance is: the gap between
/// samples can be larger than at them.
pub(super) const GAP_MARGIN: f64 = 1.5;

/// The range of edge `e` between its vertices as the file places them, which may lie off its
/// curve; `None` where they give no stretch of it.
fn file_range(raw: &Raw, e: usize) -> Option<(f64, f64)> {
    let edge = &raw.edges[e];
    let c = &edge.curve;
    if let Some(r) = range_of(raw, e) {
        return Some(r);
    }
    let (t0, t1) = (
        param_of(c, raw.points[edge.start]),
        param_of(c, raw.points[edge.end]),
    );
    let r = match c.period() {
        Some(p) if edge.start == edge.end => (t0, t0 + p),
        Some(p) => (t0, t0 + (t1 - t0).rem_euclid(p)),
        None if edge.start == edge.end => c.domain(),
        None => (t0.min(t1), t0.max(t1)),
    };
    (r.0.is_finite() && r.1.is_finite() && r.1 > r.0).then_some(r)
}

/// The largest distance from curve `c` over `r` to surface `s`, sampled densely.
fn curve_gap(c: &Curve, r: (f64, f64), s: &Surface) -> f64 {
    curve_gap_with(c, r, s, |_| f64::INFINITY)
}

/// A projection that stalls beside a fold may be farther away than the
/// place the file gives the curve at the same parameter.
fn curve_gap_with(c: &Curve, r: (f64, f64), s: &Surface, file: impl Fn(f64) -> f64) -> f64 {
    let mut ts = sample_params(c, r, 8);
    ts.extend((1..64).map(|k| r.0 + (r.1 - r.0) * k as f64 / 64.0));
    ts.sort_by(f64::total_cmp);
    ts.dedup();
    // The walk starts in the middle: an edge's end may sit at a pole of the surface, where the
    // point nearest it is found only by arriving from along the edge.
    let mid = ts.len() / 2;
    let start = s.project(c.eval(ts[mid]));
    let mut worst: f64 = 0.0;
    for half in [&ts[mid..], &ts[..=mid]] {
        let mut hint = start;
        let walk: Vec<f64> = if std::ptr::eq(half.as_ptr(), ts[mid..].as_ptr()) {
            half.to_vec()
        } else {
            half.iter().rev().copied().collect()
        };
        for t in walk {
            let p = c.eval(t);
            hint = s.project_near(p, hint);
            let d = s.eval(hint.x, hint.y).dist(p);
            // A projection that stalls short of the nearest point is tried again from scratch,
            // where that could change the largest: from scratch it can only come nearer.
            let d = if d > tol::LINEAR && d > worst {
                let gap = d.min(surface_gap(s, p));
                if gap > tol::LINEAR {
                    gap.min(file(t))
                } else {
                    gap
                }
            } else {
                d
            };
            worst = worst.max(d);
        }
    }
    worst
}

fn file_uv(pc: &PCurve, t: f64) -> Option<Vec2> {
    match pc {
        PCurve::Affine { origin, dir } => Some(*origin + *dir * t),
        PCurve::Spline { uv } => Some(crate::topo::pcurve::spline_uv(uv, t)),
        PCurve::Projected { .. } => None,
    }
}

/// An upper bound on the distance to this face from a point of the file
/// curve, ignoring any pcurve index listed in `dropped`. An extrapolated image
/// is not a point of the bounded patch.
fn file_distance(raw: &Raw, e: usize, f: usize, t: f64, dropped: &[usize]) -> Option<f64> {
    let face = &raw.faces[f];
    let Surface::Nurbs(n) = &face.surface else {
        return None;
    };
    let id = raw.surface_ids.get(&face.id)?;
    let edge = &raw.edges[e];
    let given = raw.pcurves.get(&edge.id)?;
    let ((u0, u1), (v0, v1)) = n.domain();
    let p = edge.curve.eval(t);
    given
        .iter()
        .enumerate()
        .filter(|(idx, (key, _))| key == id && !dropped.contains(idx))
        .filter_map(|(_, (_, pc))| file_uv(pc, t))
        .map(|uv| {
            let u = if n.u_period().is_some() {
                uv.x
            } else {
                uv.x.clamp(u0, u1)
            };
            let v = if n.v_period().is_some() {
                uv.y
            } else {
                uv.y.clamp(v0, v1)
            };
            n.eval(u, v).dist(p)
        })
        .min_by(f64::total_cmp)
}

/// How far the pcurves the file gives edge `e` on the spline surfaces of `faces` leave its curve
/// over `r`, the surface at each pcurve's point against the curve's at the same parameter, as
/// the file pairs them. Returns:
/// - the largest gap among pcurves within `stated` that are not `too_wide`, which the edge's
///   tolerance will widen to hold;
/// - the indices of pcurves that are non-finite or `too_wide`, dropped up front so neither
///   [`file_distance`] nor the builder uses them;
/// - `(index, gap)` for every remaining spline-face pcurve, so the caller can drop any that
///   misses past the edge's own tolerance while keeping accurate ones that lie above a tight
///   `stated` uncertainty yet still within the edge's local tolerance.
///
/// Near a fold of a spline, where its map nearly drops rank, the surface passes within a fraction
/// of a tolerance of a point at parameters far apart along the map's kernel, and the nearest one
/// is no function of the point: a projection there lands on either. The file's pcurve says which,
/// to the file's own accuracy, and keeping it whenever it fits the edge's tolerance preserves that
/// branch.
fn pcurve_gaps(
    raw: &Raw,
    e: usize,
    faces: &[usize],
    r: (f64, f64),
    stated: Option<f64>,
    too_wide: impl Fn(f64) -> bool,
) -> (f64, Vec<usize>, Vec<(usize, f64)>) {
    let edge = &raw.edges[e];
    let Some(given) = raw.pcurves.get(&edge.id) else {
        return (0.0, Vec::new(), Vec::new());
    };
    let mut ts = sample_params(&edge.curve, r, 8);
    ts.extend((1..64).map(|k| r.0 + (r.1 - r.0) * k as f64 / 64.0));
    let mut worst: f64 = 0.0;
    let mut dropped = Vec::new();
    let mut measured = Vec::new();
    for (idx, (id, pc)) in given.iter().enumerate() {
        let mut pc_worst: Option<f64> = None;
        for &f in faces {
            let face = &raw.faces[f];
            if !matches!(face.surface, Surface::Nurbs(_)) {
                continue;
            }
            if raw.surface_ids.get(&face.id) != Some(id) {
                continue;
            }
            let gap = ts
                .iter()
                .map(|&t| {
                    file_uv(pc, t).map_or(f64::INFINITY, |uv| {
                        face.surface.eval(uv.x, uv.y).dist(edge.curve.eval(t))
                    })
                })
                .fold(0.0, f64::max);
            pc_worst = Some(pc_worst.map_or(gap, |w| w.max(gap)));
        }
        let Some(gap) = pc_worst else {
            continue;
        };
        if !gap.is_finite() || too_wide(gap) {
            dropped.push(idx);
        } else {
            measured.push((idx, gap));
            if stated.is_some_and(|s| gap <= s) {
                worst = worst.max(gap);
            }
        }
    }
    (worst, dropped, measured)
}

/// A curve for edge `e` over its file range `r` halfway between its two faces, through its
/// vertices as they are: where the faces lie apart along it rather than crossing, the file's curve
/// on one of them misses the other by the whole gap, and this one by half.
///
/// `gap` is how far the edge misses its faces: a point midway lies about that far from each, so a
/// walk to its feet that ends within twice that has found them, as [`held_edge`] walks within
/// twice its hold. Polls `ctx` at each point, and gives up at a cancel.
fn midway(ctx: &Ctx, raw: &Raw, e: usize, r: (f64, f64), gap: f64) -> Option<(Curve, (f64, f64))> {
    midway_by(ctx, raw, e, r, Some(2.0 * gap.max(tol::LINEAR)))
}

/// [`midway`], with each sample's feet found by walking where `walk` is given: from the last
/// sample's feet, and through a sample's steps from its own last ones, since the point moves by
/// little each time and a projection onto a spline from scratch searches the whole surface. A
/// walk that ends further than `walk` from a sample's point, where no edge held within it lies, is
/// done again from scratch.
///
/// Returns the curve with its range. Where both faces are carried onto themselves along the edge,
/// it is the file's line or circle through a point midway ([`symmetric_midway`]); else a B-spline
/// through points midway.
fn midway_by(
    ctx: &Ctx,
    raw: &Raw,
    e: usize,
    r: (f64, f64),
    walk: Option<f64>,
) -> Option<(Curve, (f64, f64))> {
    let edge = &raw.edges[e];
    let mut faces = edge.faces.clone();
    faces.sort_unstable();
    faces.dedup();
    let [fa, fb] = faces.as_slice() else {
        return None;
    };
    let (a, b) = (&raw.faces[*fa].surface, &raw.faces[*fb].surface);
    let closed = edge.start == edge.end;
    let mut ts = sample_params(&edge.curve, r, 8);
    ts.sort_by(f64::total_cmp);
    ts.dedup_by(|x, y| (*x - *y).abs() <= 1e-9 * (r.1 - r.0));
    if ts.len() < 2 {
        return None;
    }
    let last = ts.len() - 1;
    let mut feet: Option<(Vec2, Vec2)> = None;
    let mut canceled = false;
    let mut pts: Vec<Point3> = ts
        .iter()
        .enumerate()
        .map(|(i, &t)| match i {
            0 => raw.points[edge.start],
            i if i == last => raw.points[edge.end],
            _ if canceled || ctx.poll().is_err() => {
                canceled = true;
                raw.points[edge.start]
            }
            _ => {
                let mut p = edge.curve.eval(t);
                let foot = |s: &Surface, p: Point3, hint: Option<Vec2>| match (walk, hint) {
                    (Some(far), Some(h)) => {
                        let uv = s.project_near(p, h);
                        if s.eval(uv.x, uv.y).dist(p) <= far {
                            uv
                        } else {
                            s.project(p)
                        }
                    }
                    _ => s.project(p),
                };
                let (mut ua, mut ub) =
                    (foot(a, p, feet.map(|f| f.0)), foot(b, p, feet.map(|f| f.1)));
                for k in 0..50 {
                    if k > 0 {
                        (ua, ub) = (foot(a, p, Some(ua)), foot(b, p, Some(ub)));
                    }
                    let (qa, qb) = (a.eval(ua.x, ua.y), b.eval(ub.x, ub.y));
                    let next = qa + (qb - qa) * 0.5;
                    // A walk's feet settle only to the projection's own precision, short of
                    // 1e-12 on a spline: there a step below a thousandth of the tolerance ends it.
                    let settled = if walk.is_some() {
                        1e-3 * tol::LINEAR
                    } else {
                        1e-12
                    };
                    let done = next.dist(p) <= settled;
                    p = next;
                    if done {
                        break;
                    }
                }
                feet = Some((ua, ub));
                p
            }
        })
        .collect();
    if canceled {
        return None;
    }
    let ends = (raw.points[edge.start], raw.points[edge.end]);
    if let Some(c) = symmetric_midway(a, b, &edge.curve, &pts)
        && let Some(r) = edge_range(&c, ends.0, ends.1, closed)
    {
        return Some((c, r));
    }
    let spline = if closed {
        pts.pop();
        BSpline::interpolate_periodic(&pts)
    } else {
        BSpline::interpolate(&pts)
    };
    let c = Curve::BSpline(spline.ok()?);
    let r = c.domain();
    Some((c, r))
}

/// How far a surface may be from carried onto itself, as a sine or in mm, for [`symmetric_midway`]
/// to take it as carried exactly; the curve it gives is kept only where it holds every point
/// midway as well.
const SYMMETRIC: f64 = 1e-12;

/// The curve midway between surfaces `a` and `b` along `c`, a line or a circle, where both
/// surfaces are carried onto themselves by every translation along the line or every rotation
/// about the circle's axis: that motion, an isometry, carries a point's feet on them to the feet
/// of the moved point, and so a point midway to points midway, and the curve midway is the line or
/// circle through one of them, `points[mid]`. A plane, or a cylinder whose axis lies along the
/// line, is carried along it, which covers parallel planes, a round against a wall and rounds side
/// by side; a plane square to the axis, or a cylinder, cone, sphere or torus about it, is carried
/// round it, which covers coaxial sheets at a circle. The curve keeps `c`'s direction, or its
/// circle's frame, and is kept only where every one of `points`, the edge's ends among them, lies
/// within a thousandth of the tolerance of it; else `None`, for the B-spline through them.
fn symmetric_midway(a: &Surface, b: &Surface, c: &Curve, points: &[Point3]) -> Option<Curve> {
    if points.len() < 3 {
        return None;
    }
    let p = points[points.len() / 2];
    let parallel = |u: Vec3, v: Vec3| u.cross(v).norm() <= SYMMETRIC * u.norm() * v.norm();
    let curve = match c {
        Curve::Line(l) => {
            let along = |s: &Surface| match s {
                Surface::Plane(pl) => pl.frame.z.dot(l.dir).abs() <= SYMMETRIC * l.dir.norm(),
                Surface::Cylinder(cy) => parallel(cy.frame.z, l.dir),
                _ => false,
            };
            if !(along(a) && along(b)) {
                return None;
            }
            Curve::Line(Line {
                origin: p,
                dir: l.dir,
            })
        }
        Curve::Circle(ci) => {
            let (o, z) = (ci.frame.origin, ci.frame.z);
            let on_axis =
                |f: &Frame| parallel(f.z, z) && (f.origin - o).cross(z).norm() <= SYMMETRIC;
            let round = |s: &Surface| match s {
                Surface::Plane(pl) => parallel(pl.frame.z, z),
                Surface::Cylinder(x) => on_axis(&x.frame),
                Surface::Cone(x) => on_axis(&x.frame),
                Surface::Torus(x) => on_axis(&x.frame),
                Surface::Sphere(x) => (x.frame.origin - o).cross(z).norm() <= SYMMETRIC,
                _ => false,
            };
            if !(round(a) && round(b)) {
                return None;
            }
            let centre = o + z * (p - o).dot(z);
            let radius = p.dist(centre);
            if radius <= tol::LINEAR {
                return None;
            }
            Curve::Circle(Circle {
                frame: Frame {
                    origin: centre,
                    ..ci.frame
                },
                radius,
            })
        }
        _ => return None,
    };
    points
        .iter()
        .all(|&q| curve.eval(param_of(&curve, q)).dist(q) <= 1e-3 * tol::LINEAR)
        .then_some(curve)
}

/// The share of an edge's length that its tolerance, or that of a vertex it ends at, may reach:
/// the spheres of its two ends then cover at most half of it. Past that the ends cannot be told
/// apart, and the solid has no definite shape.
pub(super) const MAX_SHARE: f64 = 0.25;

/// An edge's length over `r`, near enough to judge a tolerance against.
pub(super) fn edge_length(c: &Curve, r: (f64, f64)) -> f64 {
    let at = |k: usize| c.eval(r.0 + (r.1 - r.0) * k as f64 / 32.0);
    (0..32).map(|k| at(k).dist(at(k + 1))).sum()
}

/// The parameter on `c` inside `(r.0, r.1)` at arc length `target` from `r.0` (`from_start`) or
/// `r.1` (`!from_start`), marching across `c`'s knot spans and bisecting on `edge_length`.
fn split_param_at_length(c: &Curve, r: (f64, f64), from_start: bool, target: f64) -> Option<f64> {
    if !(target > 0.0 && r.1 > r.0) {
        return None;
    }
    let mut knots = vec![r.0];
    for t in c.breakpoints(r.0, r.1) {
        if t > r.0 && t < r.1 {
            knots.push(t);
        }
    }
    knots.push(r.1);
    knots.sort_by(f64::total_cmp);
    knots.dedup_by(|a, b| (*a - *b).abs() <= 1e-12 * (r.1 - r.0));
    let spans = knots.len().saturating_sub(1).max(1);
    let per_span = 128usize.div_ceil(spans).max(4);
    let mut params = Vec::with_capacity(spans * per_span + 1);
    params.push(knots[0]);
    for w in knots.windows(2) {
        for k in 1..=per_span {
            params.push(w[0] + (w[1] - w[0]) * (k as f64 / per_span as f64));
        }
    }
    if !from_start {
        params.reverse();
    }
    let mut acc = 0.0;
    let mut prev_t = params[0];
    let mut prev_p = c.eval(prev_t);
    let mut bracket = None;
    for &cur_t in &params[1..] {
        let cur_p = c.eval(cur_t);
        let seg = prev_p.dist(cur_p);
        if acc + seg >= target && seg > 0.0 {
            bracket = Some((prev_t, cur_t));
            break;
        }
        acc += seg;
        prev_t = cur_t;
        prev_p = cur_p;
    }
    let (mut lo, mut hi) = bracket?;
    for _ in 0..24 {
        let mid = 0.5 * (lo + hi);
        let sub = if from_start { (r.0, mid) } else { (mid, r.1) };
        if edge_length(c, sub) < target {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let t = 0.5 * (lo + hi);
    (t > r.0 && t < r.1).then_some(t)
}

/// The gap of edge `e` over sub-range `sub` together with `(index, gap)` for every non-dropped
/// file pcurve on a spline face of `faces`, keeping the curve choice `is_replaced` and excluding
/// `dropped_for_e`.
fn sub_edge_gap(
    raw: &Raw,
    e: usize,
    faces: &[usize],
    sub: (f64, f64),
    stated: Option<f64>,
    is_replaced: bool,
    dropped_for_e: &[usize],
) -> (f64, Vec<(usize, f64)>) {
    let edge = &raw.edges[e];
    if is_replaced {
        let gap = faces
            .iter()
            .map(|&f| curve_gap(&edge.curve, sub, &raw.faces[f].surface))
            .fold(0.0, f64::max);
        return (gap, Vec::new());
    }
    let curve_g = faces
        .iter()
        .map(|&f| {
            curve_gap_with(&edge.curve, sub, &raw.faces[f].surface, |t| {
                file_distance(raw, e, f, t, dropped_for_e).unwrap_or(f64::INFINITY)
            })
        })
        .fold(0.0, f64::max);
    let mut kept_pg: f64 = 0.0;
    let mut measured = Vec::new();
    if let Some(given) = raw.pcurves.get(&edge.id) {
        let mut ts = sample_params(&edge.curve, sub, 8);
        ts.extend((1..64).map(|k| sub.0 + (sub.1 - sub.0) * k as f64 / 64.0));
        for (idx, (id, pc)) in given.iter().enumerate() {
            if dropped_for_e.contains(&idx) {
                continue;
            }
            let mut pc_worst: Option<f64> = None;
            for &f in faces {
                let face = &raw.faces[f];
                if !matches!(face.surface, Surface::Nurbs(_)) {
                    continue;
                }
                if raw.surface_ids.get(&face.id) != Some(id) {
                    continue;
                }
                let g = ts
                    .iter()
                    .map(|&t| {
                        file_uv(pc, t).map_or(f64::INFINITY, |uv| {
                            face.surface.eval(uv.x, uv.y).dist(edge.curve.eval(t))
                        })
                    })
                    .fold(0.0, f64::max);
                pc_worst = Some(pc_worst.map_or(g, |w| w.max(g)));
            }
            if let Some(g) = pc_worst {
                measured.push((idx, g));
                if stated.is_some_and(|s| g <= s) {
                    kept_pg = kept_pg.max(g);
                }
            }
        }
    }
    (curve_g.max(kept_pg), measured)
}

/// Splits long incident edges of vertex `v` near `v` where `v` itself meets its faces and edge
/// ends within `MAX_SHARE * shortest[v]`, so a wider interior gap further along a long edge does
/// not inflate `v`'s tolerance past `MAX_SHARE` of a short edge ending at `v`. Every split piece
/// keeps the whole edge's curve and file edge sources, drops any file pcurve across both pieces
/// whose sub-range gap exceeds either piece's tolerance, and is accepted only when every piece and
/// the new split vertex satisfy `MAX_SHARE`.
#[allow(clippy::too_many_arguments)]
fn try_split_for_vertex(
    raw: &mut Raw,
    v: usize,
    stated: Option<f64>,
    ranges: &mut Vec<(f64, f64)>,
    edges: &mut Vec<f64>,
    replaced: &mut Vec<usize>,
    dropped_pcurves: &mut Vec<(usize, usize)>,
    shortest: &[f64],
) -> bool {
    let widened = |gap: f64| {
        if gap <= tol::LINEAR {
            tol::LINEAR
        } else {
            GAP_MARGIN * gap
        }
    };
    let budget = MAX_SHARE * shortest[v];
    let p = raw.points[v];
    let mut offending = Vec::new();
    for e in 0..raw.edges.len() {
        let edge = &raw.edges[e];
        if edge.start != v && edge.end != v {
            continue;
        }
        let r = ranges[e];
        let at = if edge.start == v { r.0 } else { r.1 };
        let mut faces = edge.faces.clone();
        faces.sort_unstable();
        faces.dedup();
        let own = faces
            .iter()
            .map(|&f| surface_gap(&raw.faces[f].surface, p))
            .fold(edge.curve.eval(at).dist(p), f64::max);
        if widened(own) > budget {
            return false;
        }
        if edges[e] > budget {
            offending.push(e);
        }
    }
    if offending.is_empty() {
        return false;
    }

    struct SplitPlan {
        edge: usize,
        t_split: f64,
        t_first: f64,
        t_second: f64,
        is_replaced: bool,
        dropped_for_e: Vec<usize>,
    }

    let mut plans: Vec<SplitPlan> = Vec::new();
    for &e in &offending {
        let edge = &raw.edges[e];
        if edge.start == edge.end {
            return false;
        }
        let r = ranges[e];
        let len = edge_length(&edge.curve, r);
        // Each half at the new split vertex must be long enough to carry `edges[e]`.
        let min_d = (edges[e] / MAX_SHARE) * 1.05;
        if len < 2.0 * min_d {
            return false;
        }
        let from_start = edge.start == v;
        let mut faces = edge.faces.clone();
        faces.sort_unstable();
        faces.dedup();
        let is_replaced = replaced.contains(&e);
        let dropped_for_e: Vec<usize> = dropped_pcurves
            .iter()
            .filter(|&&(ei, _)| ei == e)
            .map(|&(_, idx)| idx)
            .collect();
        let mut chosen = None;
        for factor in [1.06, 1.15, 1.25] {
            let target = edges[e] / MAX_SHARE * factor;
            if target < min_d || len - target < min_d {
                continue;
            }
            let Some(t_split) = split_param_at_length(&edge.curve, r, from_start, target) else {
                continue;
            };
            let sub_first = (r.0, t_split);
            let sub_second = (t_split, r.1);
            let len_first = edge_length(&edge.curve, sub_first);
            let len_second = edge_length(&edge.curve, sub_second);
            let mut split_dropped = dropped_for_e.clone();
            let (t_first, t_second) = loop {
                let (gap_first, pg_first) = sub_edge_gap(
                    raw,
                    e,
                    &faces,
                    sub_first,
                    stated,
                    is_replaced,
                    &split_dropped,
                );
                let (gap_second, pg_second) = sub_edge_gap(
                    raw,
                    e,
                    &faces,
                    sub_second,
                    stated,
                    is_replaced,
                    &split_dropped,
                );
                let t_first = widened(gap_first);
                let t_second = widened(gap_second);
                let mut newly_dropped = false;
                for &(idx, pc_gap) in &pg_first {
                    if !split_dropped.contains(&idx) && (!pc_gap.is_finite() || pc_gap > t_first) {
                        split_dropped.push(idx);
                        newly_dropped = true;
                    }
                }
                for &(idx, pc_gap) in &pg_second {
                    if !split_dropped.contains(&idx) && (!pc_gap.is_finite() || pc_gap > t_second) {
                        split_dropped.push(idx);
                        newly_dropped = true;
                    }
                }
                if !newly_dropped {
                    break (t_first, t_second);
                }
            };
            let (t_near, len_near, t_far, len_far) = if from_start {
                (t_first, len_first, t_second, len_second)
            } else {
                (t_second, len_second, t_first, len_first)
            };
            let p_split = edge.curve.eval(t_split);
            let split_face_gap = faces
                .iter()
                .map(|&f| surface_gap(&raw.faces[f].surface, p_split))
                .fold(0.0, f64::max);
            let t_vsplit = t_first.max(t_second).max(widened(split_face_gap));
            let ok_near = len_near >= shortest[v]
                && t_near <= budget
                && (t_near <= tol::LINEAR || t_near <= MAX_SHARE * len_near);
            let ok_far = t_far <= tol::LINEAR || t_far <= MAX_SHARE * len_far;
            let ok_vsplit =
                t_vsplit <= tol::LINEAR || t_vsplit <= MAX_SHARE * len_near.min(len_far);
            if ok_near && ok_far && ok_vsplit {
                chosen = Some(SplitPlan {
                    edge: e,
                    t_split,
                    t_first,
                    t_second,
                    is_replaced,
                    dropped_for_e: split_dropped,
                });
                break;
            }
        }
        let Some(plan) = chosen else {
            return false;
        };
        plans.push(plan);
    }

    for plan in plans {
        let r = ranges[plan.edge];
        let (_, half) = super::topology::split_read_edge(raw, plan.edge, plan.t_split);
        if let Some(&h) = raw.held_edges.get(&plan.edge) {
            raw.held_edges.insert(half, h);
        }
        ranges[plan.edge] = (r.0, plan.t_split);
        ranges.push((plan.t_split, r.1));
        edges[plan.edge] = plan.t_first;
        edges.push(plan.t_second);
        if plan.is_replaced {
            replaced.push(half);
        }
        for idx in plan.dropped_for_e {
            if !dropped_pcurves.contains(&(plan.edge, idx)) {
                dropped_pcurves.push((plan.edge, idx));
            }
            dropped_pcurves.push((half, idx));
        }
    }
    true
}

/// Recomputes each vertex's tolerance and shortest incident edge from the current `raw`, `ranges`,
/// and `edges`.
fn recompute_vertices(raw: &Raw, ranges: &[(f64, f64)], edges: &[f64]) -> (Vec<f64>, Vec<f64>) {
    let widened = |gap: f64| {
        if gap <= tol::LINEAR {
            tol::LINEAR
        } else {
            GAP_MARGIN * gap
        }
    };
    let mut vertices = vec![tol::LINEAR; raw.points.len()];
    let mut shortest = vec![f64::INFINITY; raw.points.len()];
    for (e, edge) in raw.edges.iter().enumerate() {
        let r = ranges[e];
        let length = edge_length(&edge.curve, r);
        let t = edges[e];
        let mut faces = edge.faces.clone();
        faces.sort_unstable();
        faces.dedup();
        for (v, at) in [(edge.start, r.0), (edge.end, r.1)] {
            let p = raw.points[v];
            let far = faces
                .iter()
                .map(|&f| surface_gap(&raw.faces[f].surface, p))
                .fold(edge.curve.eval(at).dist(p), f64::max);
            vertices[v] = vertices[v].max(t).max(widened(far));
            shortest[v] = shortest[v].min(length);
        }
    }
    (vertices, shortest)
}

/// Keeps a solid's geometry as the file has it where healing could not make it meet within
/// [`tol::LINEAR`]: each edge and vertex that misses its faces by more gets a local tolerance that
/// holds the gap it measures, as the exporting system's own does. What the file states as its
/// uncertainty does not bound that: exporters write gaps wider than they state. An edge that
/// misses by more than `stated`, or too far for a short edge meeting it to hold, takes a curve
/// [`midway`] between its faces where that one misses by less; a file pcurve looser than a short
/// edge at its ends can hold is dropped so the builder projects the 3-D curve instead. A tolerance
/// past [`MAX_SHARE`] of an edge it holds is an error.
///
/// Polls `ctx` at each edge and vertex, and gives up at a cancel, which its caller's next poll
/// reports.
pub(super) fn tolerate(
    ctx: &Ctx,
    raw: &mut Raw,
    stated: Option<f64>,
) -> std::result::Result<Tolerated, String> {
    let file = raw.clone();
    let mut ranges = Vec::with_capacity(raw.edges.len());
    let mut replaced = Vec::new();
    let mut dropped_pcurves = Vec::new();
    let mut edges = Vec::with_capacity(raw.edges.len());
    let mut vertices = vec![tol::LINEAR; raw.points.len()];
    // Each edge's file range and length, and the shortest file edge ending at each vertex, so an
    // edge whose curve or pcurve stays within `stated` but misses too far for a short edge beside
    // it can still take a midway curve or drop its loose pcurves.
    let mut file_ranges = Vec::with_capacity(raw.edges.len());
    let mut file_shortest = vec![f64::INFINITY; raw.points.len()];
    for e in 0..raw.edges.len() {
        if ctx.poll().is_err() {
            return Err(CANCELED.into());
        }
        let Some(r) = file_range(raw, e) else {
            return Err(format!(
                "edge #{} has no stretch between its vertices",
                raw.edges[e].id
            ));
        };
        let length = edge_length(&raw.edges[e].curve, r);
        let edge = &raw.edges[e];
        file_shortest[edge.start] = file_shortest[edge.start].min(length);
        file_shortest[edge.end] = file_shortest[edge.end].min(length);
        file_ranges.push((r, length));
    }
    // The shortest final edge ending at each vertex.
    let mut shortest = vec![f64::INFINITY; raw.points.len()];
    let widened = |gap: f64| {
        if gap <= tol::LINEAR {
            tol::LINEAR
        } else {
            GAP_MARGIN * gap
        }
    };
    for e in 0..raw.edges.len() {
        if ctx.poll().is_err() {
            return Err(CANCELED.into());
        }
        let (base_r, base_length) = file_ranges[e];
        let mut faces = raw.edges[e].faces.clone();
        faces.sort_unstable();
        faces.dedup();
        let limit = base_length
            .min(file_shortest[raw.edges[e].start])
            .min(file_shortest[raw.edges[e].end]);
        let too_wide = |g: f64| {
            let t = widened(g);
            t > tol::LINEAR && t > MAX_SHARE * limit
        };
        // Evaluate file pcurves first so any pcurve dropped as non-finite or too wide for a short
        // neighbour is excluded from `file_distance` when measuring the 3-D curve's gap onto its
        // faces. Re-measure whenever a pcurve is dropped for missing past `t`, so no dropped
        // pcurve ever supplies `file_distance`.
        let (kept_pg, mut dropped, pcurve_measured) =
            pcurve_gaps(raw, e, &faces, base_r, stated, too_wide);
        let (r, length, gap, t, is_replaced) = loop {
            let mut r = base_r;
            let mut length = base_length;
            let mut gap = faces
                .iter()
                .map(|&f| {
                    curve_gap_with(&raw.edges[e].curve, r, &raw.faces[f].surface, |t| {
                        file_distance(raw, e, f, t, &dropped).unwrap_or(f64::INFINITY)
                    })
                })
                .fold(0.0, f64::max);
            let mut replaced_curve = None;
            if (gap > stated.unwrap_or(tol::LINEAR) || too_wide(gap))
                && let Some((c, rm)) = midway(ctx, raw, e, r, gap)
            {
                let gm = faces
                    .iter()
                    .map(|&f| curve_gap(&c, rm, &raw.faces[f].surface))
                    .fold(0.0, f64::max);
                if gm < gap {
                    (r, gap) = (rm, gm);
                    length = edge_length(&c, rm);
                    // The new curve has its own parameter. A widened tolerance
                    // can hide the old pcurve falling short of the next use.
                    replaced_curve = Some(c);
                }
            }
            if let Some(c) = replaced_curve {
                replaced.push(e);
                raw.edges[e].curve = c;
                break (r, length, gap, widened(gap), true);
            }
            // File pcurves within `stated` widen the edge's tolerance to hold them; file pcurves
            // above a tight `stated` (or when `stated` is absent) do not widen the edge, yet are
            // still kept whenever they fit within the edge's own tolerance `t` and every incident
            // edge's share.
            gap = gap.max(kept_pg);
            let t = widened(gap);
            let mut newly_dropped = false;
            for &(idx, pc_gap) in &pcurve_measured {
                if !dropped.contains(&idx) && (!pc_gap.is_finite() || pc_gap > t) {
                    dropped.push(idx);
                    newly_dropped = true;
                }
            }
            if !newly_dropped {
                break (r, length, gap, t, false);
            }
        };
        if !is_replaced {
            dropped_pcurves.extend(dropped.into_iter().map(|idx| (e, idx)));
        }
        let edge = &raw.edges[e];
        if t > tol::LINEAR && t > MAX_SHARE * length {
            return Err(format!(
                "edge #{} misses its faces by {gap:.1e} mm, too far for an edge {length:.1e} mm long",
                edge.id
            ));
        }
        for (v, at) in [(edge.start, r.0), (edge.end, r.1)] {
            let p = raw.points[v];
            let far = faces
                .iter()
                .map(|&f| surface_gap(&raw.faces[f].surface, p))
                .fold(edge.curve.eval(at).dist(p), f64::max);
            vertices[v] = vertices[v].max(t).max(widened(far));
            shortest[v] = shortest[v].min(length);
        }
        ranges.push(r);
        edges.push(t);
    }
    // Measure movement before any edge split so replaced curves are sampled over their full span.
    let moved = movement(&file, raw, &BTreeSet::new());
    let orig_vertices = vertices.len();
    for v in 0..orig_vertices {
        if ctx.poll().is_err() {
            return Err(CANCELED.into());
        }
        if vertices[v] > tol::LINEAR
            && vertices[v] > MAX_SHARE * shortest[v]
            && try_split_for_vertex(
                raw,
                v,
                stated,
                &mut ranges,
                &mut edges,
                &mut replaced,
                &mut dropped_pcurves,
                &shortest,
            )
        {
            (vertices, shortest) = recompute_vertices(raw, &ranges, &edges);
        }
    }
    for (v, &t) in vertices.iter().enumerate() {
        if ctx.poll().is_err() {
            return Err(CANCELED.into());
        }
        if t > tol::LINEAR && t > MAX_SHARE * shortest[v] {
            return Err(format!(
                "vertex #{} lies {:.1e} mm off its edges and faces, too far for an edge {:.1e} mm \
                 long that ends at it",
                raw.vertex_ids[v],
                t / GAP_MARGIN,
                shortest[v]
            ));
        }
    }
    Ok(Tolerated {
        ranges,
        replaced,
        dropped_pcurves,
        vertices,
        edges,
        moved,
    })
}

/// Where `raw` first disagrees with itself by more than [`tol::LINEAR`]: an edge that does not end
/// at its vertices or does not lie on one of its faces, sampled as [`heal`] samples it to decide
/// whether a file needs healing at all. `None` where the file agrees with itself.
pub(super) fn misfit(raw: &Raw) -> Option<String> {
    for e in 0..raw.edges.len() {
        let edge = &raw.edges[e];
        let Some(r) = range_of(raw, e) else {
            return Some(format!(
                "edge #{} does not run between its vertices",
                edge.id
            ));
        };
        if edge_fits(raw, e, Some(r)) {
            continue;
        }
        let c = &edge.curve;
        let ends = [(r.0, edge.start), (r.1, edge.end)]
            .iter()
            .map(|&(t, v)| (c.eval(t).dist(raw.points[v]), raw.vertex_ids[v]))
            .fold((0.0, 0), |a, b| if b.0 > a.0 { b } else { a });
        if ends.0 > tol::LINEAR {
            return Some(format!(
                "edge #{} ends {:.1e} mm from vertex #{}",
                edge.id, ends.0, ends.1
            ));
        }
        let (gap, f) = edge
            .faces
            .iter()
            .map(|&f| (curve_gap(c, r, &raw.faces[f].surface), raw.faces[f].id))
            .fold((0.0, 0), |a, b| if b.0 > a.0 { b } else { a });
        return Some(format!("edge #{} lies {gap:.1e} mm off face #{f}", edge.id));
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geom::Plane;
    use std::f64::consts::TAU;

    fn plane(o: Point3, n: Vec3) -> Surface {
        Surface::Plane(Plane {
            frame: Frame::from_axis(o, n).unwrap(),
        })
    }

    #[test]
    fn the_file_image_places_a_ruling_beside_a_fold() {
        use crate::geom::NurbsSurface;
        use crate::step::topology::{RawEdge, RawFace};
        // S(u,v) = (10000(u+v), 1e-4 v², 2e-4 v³). Its ruling at
        // v = -0.1 is the line (t, 1e-6, -2e-7) at u = 0.1 + t/10000.
        let third = 1.0 / 3.0;
        let row = |u: f64| {
            [
                (-1., 1., -1.),
                (-third, -third, 1.),
                (third, -third, -1.),
                (1., 1., 1.),
            ]
            .map(|(v, q, c)| Vec3::new(10000. * (u + v), 1e-4 * q, 2e-4 * c))
        };
        let knots = (vec![-1., -1., 1., 1.], [[-1.; 4], [1.; 4]].concat());
        let net = [row(-1.), row(1.)].concat();
        let n = NurbsSurface::new((1, 3), knots, (2, 4), net, None).unwrap();
        let curve = Curve::Line(Line {
            origin: Vec3::new(0., 1e-6, -2e-7),
            dir: Vec3::X,
        });
        let mut raw = Raw {
            points: vec![curve.eval(0.), curve.eval(0.02)],
            vertex_ids: vec![1, 2],
            ..Raw::default()
        };
        raw.edges.push(RawEdge {
            id: 3,
            curve,
            start: 0,
            end: 1,
            faces: vec![0],
            sources: vec![],
        });
        raw.faces.push(RawFace {
            id: 4,
            name: String::new(),
            surface: Surface::Nurbs(Box::new(n)),
            reversed: false,
            bounds: vec![],
            points: vec![],
        });
        raw.surface_ids.insert(4, 5);
        let pc = PCurve::Affine {
            origin: Vec2::new(0.1, -0.1),
            dir: Vec2::new(1e-4, 0.),
        };
        raw.pcurves.insert(3, vec![(5, pc)]);
        let t = tolerate(&Ctx::NONE, &mut raw, Some(tol::LINEAR)).unwrap();
        assert_eq!(t.edges, [tol::LINEAR]);

        // A line just outside the unit square is on the extrapolated
        // plane, but the patch still ends 1e-5 mm short of the line.
        let knots = vec![0., 0., 1., 1.];
        let net = vec![Vec3::ZERO, Vec3::Y, Vec3::X, Vec3::X + Vec3::Y];
        let square = NurbsSurface::new((1, 1), (knots.clone(), knots), (2, 2), net, None).unwrap();
        raw.faces[0].surface = Surface::Nurbs(Box::new(square));
        let y = 1.0 + 1e-5;
        raw.edges[0].curve = Curve::Line(Line {
            origin: Vec3::Y * y,
            dir: Vec3::X,
        });
        raw.points = vec![Vec3::Y * y, Vec3::Y * y + Vec3::X];
        let outside = PCurve::Affine {
            origin: Vec2::new(0., y),
            dir: Vec2::new(1., 0.),
        };
        raw.pcurves.insert(3, vec![(5, outside)]);
        let t = tolerate(&Ctx::NONE, &mut raw, Some(tol::LINEAR)).unwrap();
        assert!(t.edges[0] >= 1e-5);
    }

    // From any hint, near or across the torus, the walk's gap is the nearest point's where it is
    // above the threshold, and where it is not, it is the gap to a point of the torus within the
    // threshold, no less than the nearest's: comparing it with the threshold is comparing the gap.
    #[test]
    fn a_gap_found_from_a_hint_compares_with_its_threshold_as_the_nearest_point_s() {
        let s = Surface::Torus(crate::geom::Torus {
            frame: Frame::from_axis(Point3::new(0.5, -1.0, 2.0), Vec3::new(0.3, 0.4, 1.0)).unwrap(),
            major: 6.0,
            minor: 2.0,
        });
        let small = 1e-3;
        let mut near = 0;
        for i in 0..12 {
            for j in 0..12 {
                let (u, v) = (TAU * (i as f64 + 0.3) / 12.0, TAU * (j as f64 + 0.7) / 12.0);
                let (q, su, sv) = s.d1(u, v);
                let off = su.cross(sv).unit().unwrap() * [0.0, 2e-4, 5e-3, 1.5][(i + j) % 4];
                let p = q + off;
                let nearest = surface_gap(&s, p);
                for hint in [Vec2::new(u + 0.01, v - 0.02), Vec2::new(u + 3.0, v + 3.0)] {
                    let (d, uv) = Projecting::new(&s).gap_near(p, hint, small);
                    assert_eq!(s.eval(uv.x, uv.y).dist(p), d, "{u} {v} {hint:?}");
                    if d > small {
                        assert_eq!(d, nearest, "{u} {v} {hint:?}");
                    } else {
                        near += 1;
                        assert!(nearest <= small && d >= nearest - 1e-12, "{u} {v} {hint:?}");
                    }
                }
            }
        }
        assert!(near >= 100, "{near}");
    }

    #[test]
    fn touching_sheets_fix_a_point_midway_between_them_and_crossing_faces_fix_it_exactly() {
        // Planes z = 0 and z = d (one facing down) touch; x = 0.5 crosses them. The point is
        // midway between the sheets on the crossing plane, the least move from p0, d/2 from both.
        let d = 1e-7;
        let a = plane(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
        let b = plane(Point3::new(0.0, 0.0, d), Vec3::new(0.0, 0.0, -1.0));
        let c = plane(Point3::new(0.5, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0));
        let p0 = Point3::new(0.5 + 3e-8, 0.2, 0.9 * d);
        let (x, r) = touching_centre(p0, &[&a, &b, &c]).unwrap();
        assert!(x.dist(Point3::new(0.5, 0.2, 0.5 * d)) <= 1e-15, "{x:?}");
        assert!((r - 0.5 * d).abs() <= 1e-15, "{r}");
        // Three crossing planes are not touching faces: the solver of crossing faces finds them.
        let e = plane(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0));
        assert!(touching_centre(p0, &[&a, &c, &e]).is_none());
        // Four stacks overdetermine the point.
        let f = plane(Point3::new(0.0, 0.0, 0.0), Vec3::new(1.0, 1.0, 1.0));
        assert!(touching_centre(p0, &[&a, &b, &c, &e, &f]).is_none());
    }
    #[test]
    fn a_vertex_held_too_wide_by_an_edge_beside_it_names_that_edge_s_tolerance() {
        // Its own ends meet (far ≈ 0), and an edge held beside it carries 1.5e-3 mm: past a
        // quarter of a 4e-3 mm edge there, the message names the held edge's tolerance.
        let why = held_too_wide(1e-12, tol::LINEAR, 1.5e-3, 1e-2, 4e-3);
        assert_eq!(
            why,
            "the faces at an end of this edge touch there, and an edge held beside it where its \
             faces touch has a tolerance of 1.5e-3 mm, which the vertex would need too, more than \
             a quarter of its shortest edge, 4.0e-3 mm long"
        );
        // Past what a hold may, it says so.
        let why = held_too_wide(1e-12, tol::LINEAR, 1.5e-3, 1e-3, 1.0);
        assert!(
            why.ends_with(
                "1.5e-3 mm, which the vertex would need too, more than the 1.0e-3 mm a hold may"
            ),
            "{why}"
        );
        // Where its own ends are further apart, they give its tolerance, as before.
        let why = held_too_wide(2e-3, 3e-3, 1.5e-3, 1e-3, 1.0);
        assert_eq!(
            why,
            "the faces at an end of this edge touch there, and its edges end 2.0e-3 mm apart on \
             them, which needs a tolerance of 3.0e-3 mm, more than the 1.0e-3 mm a hold may"
        );
    }
    #[test]
    fn faces_carried_onto_themselves_along_an_edge_hold_it_midway_on_its_line_or_circle() {
        use crate::geom::Cylinder;
        let g = 1e-4;
        let cyl = |r: f64, z: Vec3| {
            Surface::Cylinder(Cylinder {
                frame: Frame::from_axis(Point3::new(0.0, 0.0, 0.0), z).unwrap(),
                radius: r,
            })
        };
        let along = |o: Point3| {
            let pts: Vec<Point3> = (0..5).map(|k| o + Vec3::new(k as f64, 0.0, 0.0)).collect();
            pts
        };
        let x = Curve::Line(Line {
            origin: Point3::new(0.0, 1.0, 0.0),
            dir: Vec3::new(1.0, 0.0, 0.0),
        });
        let line_at = |c: Option<Curve>| match c {
            Some(Curve::Line(l)) => (l.origin, l.dir),
            c => panic!("{c:?}"),
        };
        // Parallel planes y = 1 and y = 1 + g: the line midway, y = 1 + g/2.
        let (a, b) = (
            plane(Point3::new(0.0, 1.0, 0.0), Vec3::new(0.0, 1.0, 0.0)),
            plane(Point3::new(0.0, 1.0 + g, 0.0), Vec3::new(0.0, -1.0, 0.0)),
        );
        let mid = Point3::new(0.0, 1.0 + 0.5 * g, 0.0);
        let (o, d) = line_at(symmetric_midway(&a, &b, &x, &along(mid)));
        assert_eq!(
            (o, d),
            (
                Point3::new(2.0, 1.0 + 0.5 * g, 0.0),
                Vec3::new(1.0, 0.0, 0.0)
            )
        );
        // A round of radius 1 along x against the wall y = 1 + g it is tangent to: the same line.
        let round = cyl(1.0, Vec3::new(1.0, 0.0, 0.0));
        let (o, _) = line_at(symmetric_midway(&round, &b, &x, &along(mid)));
        assert_eq!(o, Point3::new(2.0, 1.0 + 0.5 * g, 0.0));
        // Points off the line, as where a vertex is held elsewhere, keep the B-spline.
        let mut off = along(mid);
        off[4].z += 1e-6;
        assert!(symmetric_midway(&round, &b, &x, &off).is_none());
        // A wall that tilts along the edge is not carried along it.
        let tilted = plane(Point3::new(0.0, 1.0 + g, 0.0), Vec3::new(1e-3, -1.0, 0.0));
        assert!(symmetric_midway(&round, &tilted, &x, &along(mid)).is_none());
        // Coaxial cylinders of radii 1 and 1 + g about z, at a circle about z: the circle of
        // radius 1 + g/2, in the file's circle's frame.
        let frame = Frame::from_axis(Point3::new(0.0, 0.0, 2.0), Vec3::new(0.0, 0.0, 1.0)).unwrap();
        let c = Curve::Circle(Circle { frame, radius: 1.0 });
        let r = 1.0 + 0.5 * g;
        let pts: Vec<Point3> = (0..5)
            .map(|k| {
                let t = k as f64;
                Point3::new(r * t.cos(), r * t.sin(), 2.0)
            })
            .collect();
        let (z, z2) = (
            cyl(1.0, Vec3::new(0.0, 0.0, 1.0)),
            cyl(1.0 + g, Vec3::new(0.0, 0.0, 1.0)),
        );
        match symmetric_midway(&z, &z2, &c, &pts) {
            Some(Curve::Circle(ci)) => {
                assert!((ci.radius - r).abs() <= 1e-15, "{ci:?}");
                assert_eq!((ci.frame.origin, ci.frame.z), (frame.origin, frame.z));
            }
            c => panic!("{c:?}"),
        }
        // Cylinders whose axes are parallel but apart are not carried round a circle.
        let apart = Surface::Cylinder(Cylinder {
            frame: Frame::from_axis(Point3::new(1e-3, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0)).unwrap(),
            radius: 1.0 + g,
        });
        assert!(symmetric_midway(&z, &apart, &c, &pts).is_none());
    }

    #[test]
    fn a_curve_within_stated_but_too_wide_for_a_short_neighbour_takes_midway() {
        use crate::step::topology::{RawEdge, RawFace};

        // Two planes z = 0 and y = 0 meet along the x axis. Edge #10 bows 6e-3 mm in z — well
        // within the stated uncertainty of 2e-2 mm, yet wider than a quarter of the 2e-2 mm edge
        // #11 ending at vertex #1.
        let knots = vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
        let bowed = Curve::BSpline(
            BSpline::new(
                2,
                knots,
                vec![
                    Point3::new(0.0, 0.0, 0.0),
                    Point3::new(5.0, 0.0, 0.012),
                    Point3::new(10.0, 0.0, 0.0),
                ],
            )
            .unwrap(),
        );
        let short = Curve::Line(Line {
            origin: Point3::ZERO,
            dir: Vec3::Y,
        });
        let mut raw = Raw {
            points: vec![
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(10.0, 0.0, 0.0),
                Point3::new(0.0, 0.02, 0.0),
            ],
            vertex_ids: vec![1, 2, 3],
            ..Raw::default()
        };
        raw.faces.push(RawFace {
            id: 4,
            name: String::new(),
            surface: plane(Point3::ZERO, Vec3::Z),
            reversed: false,
            bounds: vec![],
            points: vec![],
        });
        raw.faces.push(RawFace {
            id: 5,
            name: String::new(),
            surface: plane(Point3::ZERO, Vec3::Y),
            reversed: false,
            bounds: vec![],
            points: vec![],
        });
        raw.edges.push(RawEdge {
            id: 10,
            curve: bowed,
            start: 0,
            end: 1,
            faces: vec![0, 1],
            sources: vec![],
        });
        raw.edges.push(RawEdge {
            id: 11,
            curve: short,
            start: 0,
            end: 2,
            faces: vec![0],
            sources: vec![],
        });

        let t = tolerate(&Ctx::NONE, &mut raw, Some(0.02)).unwrap();
        assert_eq!(t.replaced, [0]);
        assert_eq!(t.edges, [tol::LINEAR, tol::LINEAR]);
        assert_eq!(t.vertices[0], tol::LINEAR);
    }

    #[test]
    fn a_pcurve_within_stated_but_too_wide_for_a_short_neighbour_is_dropped() {
        use crate::geom::NurbsSurface;
        use crate::step::topology::{RawEdge, RawFace};

        // Planar NURBS patch [0, 10] x [0, 10] at z = 0. Edge #10 lies exactly along y = 0, while
        // its file pcurve sits 6e-3 mm off in y — within stated = 2e-2 mm.
        let knots = vec![0.0, 0.0, 1.0, 1.0];
        let net = vec![
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(0.0, 10.0, 0.0),
            Point3::new(10.0, 0.0, 0.0),
            Point3::new(10.0, 10.0, 0.0),
        ];
        let patch = NurbsSurface::new((1, 1), (knots.clone(), knots), (2, 2), net, None).unwrap();
        let make_raw = |neighbour_len: f64| {
            let mut raw = Raw {
                points: vec![
                    Point3::new(0.0, 0.0, 0.0),
                    Point3::new(10.0, 0.0, 0.0),
                    Point3::new(0.0, neighbour_len, 0.0),
                ],
                vertex_ids: vec![1, 2, 3],
                ..Raw::default()
            };
            raw.faces.push(RawFace {
                id: 4,
                name: String::new(),
                surface: Surface::Nurbs(Box::new(patch.clone())),
                reversed: false,
                bounds: vec![],
                points: vec![],
            });
            raw.surface_ids.insert(4, 5);
            raw.edges.push(RawEdge {
                id: 10,
                curve: Curve::Line(Line {
                    origin: Point3::ZERO,
                    dir: Vec3::X,
                }),
                start: 0,
                end: 1,
                faces: vec![0],
                sources: vec![],
            });
            raw.edges.push(RawEdge {
                id: 11,
                curve: Curve::Line(Line {
                    origin: Point3::ZERO,
                    dir: Vec3::Y,
                }),
                start: 0,
                end: 2,
                faces: vec![0],
                sources: vec![],
            });
            let loose_pc = PCurve::Affine {
                origin: Vec2::new(0.0, 6e-4),
                dir: Vec2::new(0.1, 0.0),
            };
            raw.pcurves.insert(10, vec![(5, loose_pc)]);
            raw
        };

        // Beside a 2e-2 mm neighbour, the 6e-3 mm pcurve gap (9e-3 mm widened) exceeds a quarter of
        // the neighbour, so only that loose file pcurve is dropped and the exact 3-D curve keeps
        // LINEAR.
        let mut short = make_raw(0.02);
        let t = tolerate(&Ctx::NONE, &mut short, Some(0.02)).unwrap();
        assert!(t.replaced.is_empty());
        assert_eq!(t.dropped_pcurves, [(0, 0)]);
        assert_eq!(t.edges, [tol::LINEAR, tol::LINEAR]);
        assert_eq!(t.vertices[0], tol::LINEAR);

        // Beside a 1 mm neighbour, the pcurve gap fits within a quarter of every incident edge, so
        // the file pcurve is kept and held by its widened tolerance.
        let mut long = make_raw(1.0);
        let t = tolerate(&Ctx::NONE, &mut long, Some(0.02)).unwrap();
        assert!(t.replaced.is_empty());
        assert!(t.dropped_pcurves.is_empty());
        assert!(
            (t.edges[0] - GAP_MARGIN * 6e-3).abs() < 1e-6,
            "{:?}",
            t.edges
        );
    }

    #[test]
    fn dropping_a_loose_pcurve_keeps_a_tight_pcurve_on_the_other_face() {
        use crate::geom::NurbsSurface;
        use crate::step::topology::{RawEdge, RawFace};

        // Face #4 is a folded NURBS patch whose ruling at v = -0.1 is the line (t, 1e-6, -2e-7)
        // at u = 0.1 + t/10000 (as in `the_file_image_places_a_ruling_beside_a_fold`), with an
        // exact pcurve. Face #6 is a planar NURBS patch holding the same line, with a loose
        // pcurve 6e-3 mm off — within stated = 2e-2 mm, yet too wide for the 2e-2 mm neighbour #11.
        let third = 1.0 / 3.0;
        let row = |u: f64| {
            [
                (-1., 1., -1.),
                (-third, -third, 1.),
                (third, -third, -1.),
                (1., 1., 1.),
            ]
            .map(|(v, q, c)| Vec3::new(10000. * (u + v), 1e-4 * q, 2e-4 * c))
        };
        let folded = NurbsSurface::new(
            (1, 3),
            (vec![-1., -1., 1., 1.], [[-1.; 4], [1.; 4]].concat()),
            (2, 4),
            [row(-1.), row(1.)].concat(),
            None,
        )
        .unwrap();
        let knots = vec![0., 0., 1., 1.];
        let planar = NurbsSurface::new(
            (1, 1),
            (knots.clone(), knots),
            (2, 2),
            vec![
                Point3::new(-1.0, -1.0, -2e-7),
                Point3::new(-1.0, 1.0, -2e-7),
                Point3::new(1.0, -1.0, -2e-7),
                Point3::new(1.0, 1.0, -2e-7),
            ],
            None,
        )
        .unwrap();
        let curve = Curve::Line(Line {
            origin: Point3::new(0., 1e-6, -2e-7),
            dir: Vec3::X,
        });
        let mut raw = Raw {
            points: vec![
                curve.eval(0.0),
                curve.eval(0.2),
                Point3::new(0.0, 1e-6 + 0.02, -2e-7),
            ],
            vertex_ids: vec![1, 2, 3],
            ..Raw::default()
        };
        raw.faces.push(RawFace {
            id: 4,
            name: String::new(),
            surface: Surface::Nurbs(Box::new(folded)),
            reversed: false,
            bounds: vec![],
            points: vec![],
        });
        raw.faces.push(RawFace {
            id: 6,
            name: String::new(),
            surface: Surface::Nurbs(Box::new(planar)),
            reversed: false,
            bounds: vec![],
            points: vec![],
        });
        raw.surface_ids.insert(4, 5);
        raw.surface_ids.insert(6, 7);
        raw.edges.push(RawEdge {
            id: 10,
            curve,
            start: 0,
            end: 1,
            faces: vec![0, 1],
            sources: vec![],
        });
        raw.edges.push(RawEdge {
            id: 11,
            curve: Curve::Line(Line {
                origin: Point3::new(0.0, 1e-6, -2e-7),
                dir: Vec3::Y,
            }),
            start: 0,
            end: 2,
            faces: vec![1],
            sources: vec![],
        });
        let tight_pc = PCurve::Affine {
            origin: Vec2::new(0.1, -0.1),
            dir: Vec2::new(1e-4, 0.0),
        };
        // On the [-1, 1] x [-1, 1] planar patch, v = 0.5 + (y/2); shifting v by +3e-3 shifts y by
        // +6e-3 mm.
        let loose_pc = PCurve::Affine {
            origin: Vec2::new(0.5, 0.5 + 0.5 * 1e-6 + 3e-3),
            dir: Vec2::new(0.5, 0.0),
        };
        raw.pcurves.insert(10, vec![(5, tight_pc), (7, loose_pc)]);

        let t = tolerate(&Ctx::NONE, &mut raw, Some(0.02)).unwrap();
        assert!(t.replaced.is_empty());
        assert_eq!(t.dropped_pcurves, [(0, 1)]);
        assert_eq!(t.edges, [tol::LINEAR, tol::LINEAR]);
        assert_eq!(t.vertices[0], tol::LINEAR);
    }

    #[test]
    fn a_dropped_pcurve_does_not_supply_file_distance() {
        use crate::geom::NurbsSurface;
        use crate::step::topology::{RawEdge, RawFace};

        // Same folded patch as above, with its pcurve tilted so it is loose (6e-3 mm off at
        // t = 0.02) and therefore dropped beside a 2e-2 mm neighbour. Once dropped, `file_distance` must
        // ignore it so `tolerate` measures the face purely by projection rather than borrowing the
        // dropped pcurve's smaller distance at t = 0.
        let third = 1.0 / 3.0;
        let row = |u: f64| {
            [
                (-1., 1., -1.),
                (-third, -third, 1.),
                (third, -third, -1.),
                (1., 1., 1.),
            ]
            .map(|(v, q, c)| Vec3::new(10000. * (u + v), 1e-4 * q, 2e-4 * c))
        };
        let folded = NurbsSurface::new(
            (1, 3),
            (vec![-1., -1., 1., 1.], [[-1.; 4], [1.; 4]].concat()),
            (2, 4),
            [row(-1.), row(1.)].concat(),
            None,
        )
        .unwrap();
        let curve = Curve::Line(Line {
            origin: Point3::new(0., 1e-6, -2e-7),
            dir: Vec3::X,
        });
        let make_raw = |with_loose_pc: bool| {
            let mut raw = Raw {
                points: vec![
                    curve.eval(0.0),
                    curve.eval(0.02),
                    Point3::new(0.0, 1e-6 + 0.02, -2e-7),
                ],
                vertex_ids: vec![1, 2, 3],
                ..Raw::default()
            };
            raw.faces.push(RawFace {
                id: 4,
                name: String::new(),
                surface: Surface::Nurbs(Box::new(folded.clone())),
                reversed: false,
                bounds: vec![],
                points: vec![],
            });
            raw.faces.push(RawFace {
                id: 6,
                name: String::new(),
                surface: plane(Point3::new(0.0, 1e-6, -2e-7), Vec3::Z),
                reversed: false,
                bounds: vec![],
                points: vec![],
            });
            raw.surface_ids.insert(4, 5);
            raw.edges.push(RawEdge {
                id: 10,
                curve: curve.clone(),
                start: 0,
                end: 1,
                faces: vec![0],
                sources: vec![],
            });
            raw.edges.push(RawEdge {
                id: 11,
                curve: Curve::Line(Line {
                    origin: Point3::new(0.0, 1e-6, -2e-7),
                    dir: Vec3::Y,
                }),
                start: 0,
                end: 2,
                faces: vec![1],
                sources: vec![],
            });
            if with_loose_pc {
                // Exact at t = 0, but shifts u by +6e-7 (6e-3 mm in x) by t = 0.02.
                let tilted = PCurve::Affine {
                    origin: Vec2::new(0.1, -0.1),
                    dir: Vec2::new(1e-4 + 3e-5, 0.0),
                };
                raw.pcurves.insert(10, vec![(5, tilted)]);
            }
            raw
        };

        let mut without_pc = make_raw(false);
        let mut with_dropped_pc = make_raw(true);
        let a = tolerate(&Ctx::NONE, &mut without_pc, Some(0.02)).unwrap();
        let b = tolerate(&Ctx::NONE, &mut with_dropped_pc, Some(0.02)).unwrap();
        assert_eq!(b.dropped_pcurves, [(0, 0)]);
        assert_eq!(a.edges, b.edges);
        assert_eq!(a.vertices, b.vertices);
    }

    fn bowed_nurbs_patch(x_len: f64, bow_at_mid: f64, bow_at_ends: f64) -> Surface {
        use crate::geom::NurbsSurface;

        let z_of = |u: f64| bow_at_ends + (bow_at_mid - bow_at_ends) * 4.0 * u * (1.0 - u);
        let us = [0.0, 1.0 / 3.0, 2.0 / 3.0, 1.0];
        let mut net = Vec::new();
        for &u in &us {
            let x = x_len * u;
            let z = z_of(u);
            net.push(Vec3::new(x, -1.0, z));
            net.push(Vec3::new(x, 1.0, z));
        }
        Surface::Nurbs(Box::new(
            NurbsSurface::new(
                (3, 1),
                (vec![0., 0., 0., 0., 1., 1., 1., 1.], vec![0., 0., 1., 1.]),
                (4, 2),
                net,
                None,
            )
            .unwrap(),
        ))
    }

    #[test]
    fn a_long_edge_with_an_interior_gap_splits_near_a_short_neighbour_vertex() {
        use crate::step::read::EdgeSource;
        use crate::step::topology::{RawEdge, RawFace, Use};

        // Plane z = 0 and a cubic NURBS patch that meets z = 0 at x = 0 and x = 10, while bowing
        // to z = 4e-3 mm at x = 5. A 4e-3 mm neighbour edge ends at x = 0.
        let mut raw = Raw {
            points: vec![
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(10.0, 0.0, 0.0),
                Point3::new(0.0, 4e-3, 0.0),
            ],
            vertex_ids: vec![1, 2, 3],
            vertex_sources: vec![vec![1], vec![2], vec![3]],
            ..Raw::default()
        };
        raw.faces.push(RawFace {
            id: 10,
            name: String::new(),
            surface: plane(Point3::ZERO, Vec3::Z),
            reversed: false,
            bounds: vec![(
                true,
                vec![Use {
                    edge: 0,
                    reversed: false,
                }],
            )],
            points: vec![],
        });
        raw.faces.push(RawFace {
            id: 11,
            name: String::new(),
            surface: bowed_nurbs_patch(10.0, 4e-3, 0.0),
            reversed: false,
            bounds: vec![(
                true,
                vec![Use {
                    edge: 0,
                    reversed: true,
                }],
            )],
            points: vec![],
        });
        let src = EdgeSource {
            step_id: 20,
            reversed: false,
        };
        raw.edges.push(RawEdge {
            id: 20,
            curve: Curve::Line(Line {
                origin: Point3::ZERO,
                dir: Vec3::X,
            }),
            start: 0,
            end: 1,
            faces: vec![0, 1],
            sources: vec![src],
        });
        raw.edges.push(RawEdge {
            id: 21,
            curve: Curve::Line(Line {
                origin: Point3::ZERO,
                dir: Vec3::Y,
            }),
            start: 0,
            end: 2,
            faces: vec![0],
            sources: vec![EdgeSource {
                step_id: 21,
                reversed: false,
            }],
        });

        let t = tolerate(&Ctx::NONE, &mut raw, Some(0.01)).unwrap();
        assert_eq!(raw.edges.len(), 3, "long edge should split near vertex 0");
        assert!(
            t.vertices[0] <= MAX_SHARE * 4e-3,
            "v0 tol={}",
            t.vertices[0]
        );
        // Both split pieces preserve the original file edge source and midway curve choice.
        assert_eq!(raw.edges[0].sources, vec![src]);
        assert_eq!(raw.edges[2].sources, vec![src]);
        assert!(t.replaced.contains(&0) && t.replaced.contains(&2));
    }

    #[test]
    fn a_long_edge_with_an_interior_gap_splits_at_both_ends_for_two_short_neighbours() {
        use crate::step::read::EdgeSource;
        use crate::step::topology::{RawEdge, RawFace, Use};

        // Same bowed patch over x in [0, 10], with 4e-3 mm short neighbour edges at BOTH x = 0
        // and x = 10. Splitting near both ends produces 3 pieces (tight start, loose middle,
        // tight end), each keeping the original file edge source.
        let mut raw = Raw {
            points: vec![
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(10.0, 0.0, 0.0),
                Point3::new(0.0, 4e-3, 0.0),
                Point3::new(10.0, 4e-3, 0.0),
            ],
            vertex_ids: vec![1, 2, 3, 4],
            vertex_sources: vec![vec![1], vec![2], vec![3], vec![4]],
            ..Raw::default()
        };
        raw.faces.push(RawFace {
            id: 10,
            name: String::new(),
            surface: plane(Point3::ZERO, Vec3::Z),
            reversed: false,
            bounds: vec![(
                true,
                vec![Use {
                    edge: 0,
                    reversed: false,
                }],
            )],
            points: vec![],
        });
        raw.faces.push(RawFace {
            id: 11,
            name: String::new(),
            surface: bowed_nurbs_patch(10.0, 4e-3, 0.0),
            reversed: false,
            bounds: vec![(
                true,
                vec![Use {
                    edge: 0,
                    reversed: true,
                }],
            )],
            points: vec![],
        });
        let src = EdgeSource {
            step_id: 20,
            reversed: false,
        };
        raw.edges.push(RawEdge {
            id: 20,
            curve: Curve::Line(Line {
                origin: Point3::ZERO,
                dir: Vec3::X,
            }),
            start: 0,
            end: 1,
            faces: vec![0, 1],
            sources: vec![src],
        });
        raw.edges.push(RawEdge {
            id: 21,
            curve: Curve::Line(Line {
                origin: Point3::ZERO,
                dir: Vec3::Y,
            }),
            start: 0,
            end: 2,
            faces: vec![0],
            sources: vec![EdgeSource {
                step_id: 21,
                reversed: false,
            }],
        });
        raw.edges.push(RawEdge {
            id: 22,
            curve: Curve::Line(Line {
                origin: Point3::new(10.0, 0.0, 0.0),
                dir: Vec3::Y,
            }),
            start: 1,
            end: 3,
            faces: vec![0],
            sources: vec![EdgeSource {
                step_id: 22,
                reversed: false,
            }],
        });

        let t = tolerate(&Ctx::NONE, &mut raw, Some(0.01)).unwrap();
        assert_eq!(raw.edges.len(), 5, "long edge should split into 3 pieces");
        assert!(t.vertices[0] <= MAX_SHARE * 4e-3, "v0={}", t.vertices[0]);
        assert!(t.vertices[1] <= MAX_SHARE * 4e-3, "v1={}", t.vertices[1]);
        for piece in [0usize, 3, 4] {
            assert_eq!(raw.edges[piece].sources, vec![src]);
            assert!(t.replaced.contains(&piece));
        }
    }

    #[test]
    fn an_edge_that_cannot_be_split_is_refused() {
        use crate::step::topology::{RawEdge, RawFace, Use};

        // 1. Gap reaches the vertex itself (z = 3e-3 mm at x = 0 beside a 4e-3 mm short edge):
        //    splitting cannot reduce vertex 0's own face gap, so tolerate must refuse it.
        {
            let mut raw = Raw {
                points: vec![
                    Point3::new(0.0, 0.0, 0.0),
                    Point3::new(10.0, 0.0, 0.0),
                    Point3::new(0.0, 4e-3, 0.0),
                ],
                vertex_ids: vec![1, 2, 3],
                ..Raw::default()
            };
            raw.faces.push(RawFace {
                id: 10,
                name: String::new(),
                surface: plane(Point3::ZERO, Vec3::Z),
                reversed: false,
                bounds: vec![(
                    true,
                    vec![Use {
                        edge: 0,
                        reversed: false,
                    }],
                )],
                points: vec![],
            });
            raw.faces.push(RawFace {
                id: 11,
                name: String::new(),
                surface: bowed_nurbs_patch(10.0, 4e-3, 3e-3),
                reversed: false,
                bounds: vec![(
                    true,
                    vec![Use {
                        edge: 0,
                        reversed: true,
                    }],
                )],
                points: vec![],
            });
            raw.edges.push(RawEdge {
                id: 20,
                curve: Curve::Line(Line {
                    origin: Point3::ZERO,
                    dir: Vec3::X,
                }),
                start: 0,
                end: 1,
                faces: vec![0, 1],
                sources: vec![],
            });
            raw.edges.push(RawEdge {
                id: 21,
                curve: Curve::Line(Line {
                    origin: Point3::ZERO,
                    dir: Vec3::Y,
                }),
                start: 0,
                end: 2,
                faces: vec![0],
                sources: vec![],
            });
            assert!(tolerate(&Ctx::NONE, &mut raw, Some(0.01)).is_err());
        }

        // 2. Edge too short to fit two halves carrying the interior gap (0.02 mm long with 4e-3 mm
        //    mid-span bow, where each half would need > 0.012 mm): must be refused.
        {
            let mut raw = Raw {
                points: vec![
                    Point3::new(0.0, 0.0, 0.0),
                    Point3::new(0.02, 0.0, 0.0),
                    Point3::new(0.0, 4e-3, 0.0),
                ],
                vertex_ids: vec![1, 2, 3],
                ..Raw::default()
            };
            raw.faces.push(RawFace {
                id: 10,
                name: String::new(),
                surface: plane(Point3::ZERO, Vec3::Z),
                reversed: false,
                bounds: vec![(
                    true,
                    vec![Use {
                        edge: 0,
                        reversed: false,
                    }],
                )],
                points: vec![],
            });
            raw.faces.push(RawFace {
                id: 11,
                name: String::new(),
                surface: bowed_nurbs_patch(0.02, 4e-3, 0.0),
                reversed: false,
                bounds: vec![(
                    true,
                    vec![Use {
                        edge: 0,
                        reversed: true,
                    }],
                )],
                points: vec![],
            });
            raw.edges.push(RawEdge {
                id: 20,
                curve: Curve::Line(Line {
                    origin: Point3::ZERO,
                    dir: Vec3::X,
                }),
                start: 0,
                end: 1,
                faces: vec![0, 1],
                sources: vec![],
            });
            raw.edges.push(RawEdge {
                id: 21,
                curve: Curve::Line(Line {
                    origin: Point3::ZERO,
                    dir: Vec3::Y,
                }),
                start: 0,
                end: 2,
                faces: vec![0],
                sources: vec![],
            });
            assert!(tolerate(&Ctx::NONE, &mut raw, Some(0.01)).is_err());
        }
    }

    #[test]
    fn a_split_edge_keeps_its_file_pcurve_choices_on_every_piece() {
        use crate::step::topology::{RawEdge, RawFace, Use};
        use crate::topo::PCurve;

        // Two symmetrically bowed NURBS patches (±2e-3 mm at x = 5, meeting at x = 0 and x = 10),
        // so the file line z = 0 is already midway (not replaced by `midway()`), plus a planar
        // NURBS patch at z = 0 (surface #102). Surface #102 carries a tight pcurve, surface #101
        // carries a loose pcurve shifted 6e-3 mm in y (dropped as too wide for the short
        // neighbour), and surface #100 carries a pcurve shifted 15e-3 mm in y (above `stated =
        // 0.01`, dropped on the whole edge so it cannot resurrect on a split piece).
        let mut raw = Raw {
            points: vec![
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(10.0, 0.0, 0.0),
                Point3::new(0.0, 4e-3, 0.0),
            ],
            vertex_ids: vec![1, 2, 3],
            ..Raw::default()
        };
        raw.faces.push(RawFace {
            id: 10,
            name: String::new(),
            surface: bowed_nurbs_patch(10.0, -2e-3, 0.0),
            reversed: false,
            bounds: vec![(
                true,
                vec![Use {
                    edge: 0,
                    reversed: false,
                }],
            )],
            points: vec![],
        });
        raw.faces.push(RawFace {
            id: 11,
            name: String::new(),
            surface: bowed_nurbs_patch(10.0, 2e-3, 0.0),
            reversed: false,
            bounds: vec![(
                true,
                vec![Use {
                    edge: 0,
                    reversed: true,
                }],
            )],
            points: vec![],
        });
        raw.faces.push(RawFace {
            id: 12,
            name: String::new(),
            surface: bowed_nurbs_patch(10.0, 0.0, 0.0),
            reversed: false,
            bounds: vec![],
            points: vec![],
        });
        raw.surface_ids.insert(10, 100);
        raw.surface_ids.insert(11, 101);
        raw.surface_ids.insert(12, 102);
        raw.edges.push(RawEdge {
            id: 20,
            curve: Curve::Line(Line {
                origin: Point3::ZERO,
                dir: Vec3::X,
            }),
            start: 0,
            end: 1,
            faces: vec![0, 1, 2],
            sources: vec![],
        });
        raw.edges.push(RawEdge {
            id: 21,
            curve: Curve::Line(Line {
                origin: Point3::ZERO,
                dir: Vec3::Y,
            }),
            start: 0,
            end: 2,
            faces: vec![0],
            sources: vec![],
        });
        raw.pcurves.insert(
            20,
            vec![
                (
                    102,
                    PCurve::Affine {
                        origin: Vec2::new(0.0, 0.5),
                        dir: Vec2::new(0.1, 0.0),
                    },
                ),
                (
                    101,
                    PCurve::Affine {
                        origin: Vec2::new(0.0, 0.5 + 3e-3),
                        dir: Vec2::new(0.1, 0.0),
                    },
                ),
                (
                    100,
                    PCurve::Affine {
                        origin: Vec2::new(0.0, 0.5),
                        dir: Vec2::new(0.1, 7.5e-4),
                    },
                ),
            ],
        );

        let t = tolerate(&Ctx::NONE, &mut raw, Some(0.01)).unwrap();
        assert_eq!(raw.edges.len(), 3, "edge should split near vertex 0");
        assert!(
            !t.replaced.contains(&0) && !t.replaced.contains(&2),
            "already-midway file curve should not be replaced"
        );
        for piece in [0usize, 2] {
            assert!(
                !t.dropped_pcurves.contains(&(piece, 0)),
                "piece {piece} must keep tight pcurve 0: {:?}",
                t.dropped_pcurves
            );
            assert!(
                t.dropped_pcurves.contains(&(piece, 1)),
                "piece {piece} must drop loose pcurve 1: {:?}",
                t.dropped_pcurves
            );
            assert!(
                t.dropped_pcurves.contains(&(piece, 2)),
                "piece {piece} must drop over-stated pcurve 2: {:?}",
                t.dropped_pcurves
            );
        }
    }

    #[test]
    fn nurbs_surface_movement_detects_interior_deformation() {
        use crate::{
            geom::NurbsSurface,
            step::topology::{RawEdge, RawFace},
        };
        let knots = vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
        let mut net0 = Vec::with_capacity(9);
        let mut net1 = Vec::with_capacity(9);
        for iu in 0..3 {
            for iv in 0..3 {
                let p = Point3::new(iu as f64 * 5.0, iv as f64 * 5.0, 0.0);
                net0.push(p);
                let dz = if iu == 1 && iv == 1 { 0.04 } else { 0.0 };
                net1.push(Point3::new(p.x, p.y, dz));
            }
        }
        let s0 = Surface::Nurbs(Box::new(
            NurbsSurface::new((2, 2), (knots.clone(), knots.clone()), (3, 3), net0, None).unwrap(),
        ));
        let s1 = Surface::Nurbs(Box::new(
            NurbsSurface::new((2, 2), (knots.clone(), knots), (3, 3), net1, None).unwrap(),
        ));
        let make = |surface: Surface| {
            let mut raw = Raw {
                points: vec![Point3::new(0.0, 0.0, 0.0), Point3::new(10.0, 0.0, 0.0)],
                vertex_ids: vec![1, 2],
                vertex_sources: vec![vec![1], vec![2]],
                ..Raw::default()
            };
            raw.faces.push(RawFace {
                id: 3,
                name: String::new(),
                surface,
                reversed: false,
                bounds: vec![],
                points: vec![],
            });
            raw.edges.push(RawEdge {
                id: 10,
                curve: Curve::Line(Line {
                    origin: Point3::new(0.0, 0.0, 0.0),
                    dir: Vec3::X,
                }),
                start: 0,
                end: 1,
                faces: vec![0],
                sources: vec![],
            });
            raw
        };
        let file = make(s0.clone());
        let healed = make(s1.clone());
        let faces = BTreeSet::from([0]);
        let h = movement(&file, &healed, &faces).expect("interior NURBS deformation reported");
        // At (u, v) = (0.5, 0.5), B_1^2(0.5)^2 = 0.25, so a 0.04 mm centre pole shift moves
        // the interior by 0.01 mm while every boundary edge stays exact (0.0 mm).
        assert!(
            (h.surfaces - 0.01).abs() < 1e-6 && (h.moved - 0.01).abs() < 1e-6,
            "got {h:?}"
        );

        // Also check a small trimmed face `[0, 0.1] x [0, 0.1]` on a `[0, 1] x [0, 1]` spline
        // patch with double interior knots at `0.1` (Greville abscissae `[0, 0.05, 0.1, 0.55, 1]`).
        // 1. Shifting pole `(1, 1)` by `0.04` moves `(0.05, 0.05)` by `0.01 mm` while all 4 edges
        //    of `[0, 0.1]^2` and every untrimmed `1..8` sample on `[0, 1]^2` (`>= 0.125`) stay at
        //    exact `0.0` — proving the trimmed grid samples inside `[0, 0.1]^2`.
        // 2. Shifting pole `(3, 3)` by `0.5` (support `[0.1, 1.0]^2`, outside the trimmed face)
        //    reports `None` (`0.0` movement inside `[0, 0.1]^2`) — proving trimmed-away flaps are
        //    ignored.
        let tknots = vec![0.0, 0.0, 0.0, 0.1, 0.1, 1.0, 1.0, 1.0];
        let greville = [0.0, 0.05, 0.1, 0.55, 1.0];
        let build_trimmed = |shift: Option<(usize, usize, f64)>| {
            let mut net = Vec::with_capacity(25);
            for (iu, &gu) in greville.iter().enumerate() {
                for (iv, &gv) in greville.iter().enumerate() {
                    let dz = match shift {
                        Some((su, sv, d)) if iu == su && iv == sv => d,
                        _ => 0.0,
                    };
                    net.push(Point3::new(10.0 * gu, 10.0 * gv, dz));
                }
            }
            let surf = Surface::Nurbs(Box::new(
                NurbsSurface::new((2, 2), (tknots.clone(), tknots.clone()), (5, 5), net, None)
                    .unwrap(),
            ));
            let mut r = Raw {
                points: vec![
                    Point3::new(0.0, 0.0, 0.0),
                    Point3::new(1.0, 0.0, 0.0),
                    Point3::new(1.0, 1.0, 0.0),
                    Point3::new(0.0, 1.0, 0.0),
                ],
                vertex_ids: vec![1, 2, 3, 4],
                vertex_sources: vec![vec![1], vec![2], vec![3], vec![4]],
                ..Raw::default()
            };
            r.faces.push(RawFace {
                id: 3,
                name: String::new(),
                surface: surf,
                reversed: false,
                bounds: vec![],
                points: vec![],
            });
            for (id, (a, b, orig, dir)) in [
                (10, (0, 1, Point3::new(0.0, 0.0, 0.0), Vec3::X)),
                (11, (1, 2, Point3::new(1.0, 0.0, 0.0), Vec3::Y)),
                (12, (2, 3, Point3::new(1.0, 1.0, 0.0), -Vec3::X)),
                (13, (3, 0, Point3::new(0.0, 1.0, 0.0), -Vec3::Y)),
            ] {
                r.edges.push(RawEdge {
                    id,
                    curve: Curve::Line(Line { origin: orig, dir }),
                    start: a,
                    end: b,
                    faces: vec![0],
                    sources: vec![],
                });
            }
            r
        };
        let t_file = build_trimmed(None);
        let t_inside = build_trimmed(Some((1, 1, 0.04)));
        let h_in = movement(&t_file, &t_inside, &faces).expect("trimmed interior shift detected");
        assert!(
            (h_in.surfaces - 0.01).abs() < 1e-6 && (h_in.moved - 0.01).abs() < 1e-6,
            "expected exact 0.01 mm inside [0, 0.1]^2, got {h_in:?}"
        );
        let t_outside = build_trimmed(Some((3, 3, 0.5)));
        let h_out = movement(&t_file, &t_outside, &faces);
        assert!(
            h_out
                .as_ref()
                .is_none_or(|h| h.surfaces < 1e-12 && h.moved < 1e-12),
            "trimmed-away flap outside [0, 0.1]^2 should report zero movement, got {h_out:?}"
        );
    }

    #[test]
    fn tolerant_pcurve_between_stated_and_edge_tol_is_kept() {
        use crate::step::topology::{RawEdge, RawFace};

        // Planar NURBS patch shifted +1e-3 mm in z from the 3-D edge along the x-axis.
        // With a tight stated uncertainty of 1e-4 mm, the edge takes tolerance 1.5e-3 mm:
        // pcurve 0 tracks the exact foot (gap = 1e-3 <= 1.5e-3) and must be kept;
        // pcurve 1 is shifted 3e-3 mm in y (gap > 3e-3 > 1.5e-3) and must be dropped.
        let make_raw = || {
            let mut raw = Raw {
                points: vec![Point3::ZERO, Point3::new(10.0, 0.0, 0.0)],
                vertex_ids: vec![1, 2],
                ..Raw::default()
            };
            raw.faces.push(RawFace {
                id: 10,
                name: String::new(),
                surface: bowed_nurbs_patch(10.0, 1e-3, 1e-3),
                reversed: false,
                bounds: vec![],
                points: vec![],
            });
            raw.surface_ids.insert(10, 100);
            raw.edges.push(RawEdge {
                id: 20,
                curve: Curve::Line(Line {
                    origin: Point3::ZERO,
                    dir: Vec3::X,
                }),
                start: 0,
                end: 1,
                faces: vec![0],
                sources: vec![],
            });
            // On bowed_nurbs_patch(10, ..), v spans [-1, 1] in y (unit v step = 2 mm),
            // so v = 0.5 is y = 0 and v = 0.5 + 1.5e-3 is y = 3e-3 mm.
            let foot_pc = PCurve::Affine {
                origin: Vec2::new(0.0, 0.5),
                dir: Vec2::new(0.1, 0.0),
            };
            let loose_pc = PCurve::Affine {
                origin: Vec2::new(0.0, 0.5 + 1.5e-3),
                dir: Vec2::new(0.1, 0.0),
            };
            raw.pcurves
                .insert(20, vec![(100, foot_pc), (100, loose_pc)]);
            raw
        };

        for stated in [Some(1e-4), None] {
            let mut raw = make_raw();
            let t = tolerate(&Ctx::NONE, &mut raw, stated).unwrap();
            assert!(t.replaced.is_empty());
            assert_eq!(
                t.dropped_pcurves,
                [(0, 1)],
                "stated={stated:?}: foot pcurve 0 must be kept, loose pcurve 1 dropped"
            );
            assert!(
                (t.edges[0] - GAP_MARGIN * 1e-3).abs() < 1e-6,
                "stated={stated:?}: edge tol {:?} should reflect 1e-3 mm curve gap",
                t.edges
            );
        }
    }

    #[test]
    fn dropped_pcurve_over_edge_tol_does_not_supply_file_distance() {
        use crate::geom::NurbsSurface;
        use crate::step::topology::{RawEdge, RawFace};

        // Folded NURBS patch where projection stalls near the fold at t = 0. A tilted pcurve
        // is exact at t = 0 but drifts 6e-3 mm off by t = 1.0: NOT `too_wide` for the 1.0 mm
        // edge/neighbour, yet above the edge's own tolerance `t`. Dropping it must re-measure
        // the face without borrowing its zero distance at t = 0, both with a tight `stated`
        // and with `stated = None`.
        let third = 1.0 / 3.0;
        let row = |u: f64| {
            [
                (-1., 1., -1.),
                (-third, -third, 1.),
                (third, -third, -1.),
                (1., 1., 1.),
            ]
            .map(|(v, q, c)| Vec3::new(10000. * (u + v), 1e-4 * q, 2e-4 * c))
        };
        let folded = NurbsSurface::new(
            (1, 3),
            (vec![-1., -1., 1., 1.], [[-1.; 4], [1.; 4]].concat()),
            (2, 4),
            [row(-1.), row(1.)].concat(),
            None,
        )
        .unwrap();
        let curve = Curve::Line(Line {
            origin: Point3::new(0., 1e-6, -2e-7),
            dir: Vec3::X,
        });
        let make_raw = |edge_len: f64, with_loose_pc: bool| {
            let mut raw = Raw {
                points: vec![
                    curve.eval(0.0),
                    curve.eval(edge_len),
                    Point3::new(0.0, 1e-6 + edge_len, -2e-7),
                ],
                vertex_ids: vec![1, 2, 3],
                ..Raw::default()
            };
            raw.faces.push(RawFace {
                id: 4,
                name: String::new(),
                surface: Surface::Nurbs(Box::new(folded.clone())),
                reversed: false,
                bounds: vec![],
                points: vec![],
            });
            raw.faces.push(RawFace {
                id: 6,
                name: String::new(),
                surface: plane(Point3::new(0.0, 1e-6, -2e-7), Vec3::Z),
                reversed: false,
                bounds: vec![],
                points: vec![],
            });
            raw.surface_ids.insert(4, 5);
            raw.edges.push(RawEdge {
                id: 10,
                curve: curve.clone(),
                start: 0,
                end: 1,
                faces: vec![0],
                sources: vec![],
            });
            raw.edges.push(RawEdge {
                id: 11,
                curve: Curve::Line(Line {
                    origin: Point3::new(0.0, 1e-6, -2e-7),
                    dir: Vec3::Y,
                }),
                start: 0,
                end: 2,
                faces: vec![1],
                sources: vec![],
            });
            if with_loose_pc {
                // Exact at t = 0, drifts 6e-3 mm in x by t = edge_len (du = 6e-7 / edge_len).
                let tilted = PCurve::Affine {
                    origin: Vec2::new(0.1, -0.1),
                    dir: Vec2::new(1e-4 + 6e-7 / edge_len, 0.0),
                };
                raw.pcurves.insert(10, vec![(5, tilted)]);
            }
            raw
        };

        // Case 1: edge_len = 0.02 (dropped up front by `too_wide`), Case 2: edge_len = 1.0
        // (not `too_wide`, dropped only after `t` is computed and then re-measured).
        for edge_len in [0.02, 1.0] {
            for stated in [Some(1e-3), None] {
                let mut without_pc = make_raw(edge_len, false);
                let mut with_dropped_pc = make_raw(edge_len, true);
                let a = tolerate(&Ctx::NONE, &mut without_pc, stated).unwrap();
                let b = tolerate(&Ctx::NONE, &mut with_dropped_pc, stated).unwrap();
                assert_eq!(
                    b.dropped_pcurves,
                    [(0, 0)],
                    "edge_len={edge_len}, stated={stated:?}"
                );
                assert_eq!(
                    a.edges, b.edges,
                    "edge_len={edge_len}, stated={stated:?}: dropped pcurve leaked into file_distance"
                );
                assert_eq!(a.vertices, b.vertices);
            }
        }
    }

    #[test]
    fn splitting_tolerant_edge_drops_pcurve_that_exceeds_piece_tolerance() {
        use crate::step::topology::{RawEdge, RawFace, Use};

        // Edge 0 (length 10 mm) lies midway between two NURBS faces bowed +/-2e-3 mm at the
        // middle and 0 at the ends (whole-edge t = 3e-3 mm), beside a 6e-3 mm neighbour at
        // vertex 0 (budget = 1.5e-3 mm) so `try_split_for_vertex` splits edge 0 near vertex 0.
        // Face 2 is flat at z = 0, carrying three pcurves with stated = Some(1e-4):
        //   0: exact (gap = 0) -> kept on both pieces.
        //   1: constant 8e-4 mm y-offset (above stated 1e-4, not too_wide since 1.2e-3 <= 1.5e-3,
        //      and <= whole-edge 3e-3, but above the tight near piece's tolerance) -> dropped on
        //      BOTH split pieces so the builder does not accept it on one piece and project on
        //      the other.
        //   2: linear ramp from 0 at t = 0 to 8e-4 mm at t = 10 (fits both pieces' tolerances,
        //      while exceeding stated 1e-4 on the far piece) -> kept on both pieces.
        let mut raw = Raw {
            points: vec![
                Point3::ZERO,
                Point3::new(10.0, 0.0, 0.0),
                Point3::new(0.0, 6e-3, 0.0),
            ],
            vertex_ids: vec![1, 2, 3],
            ..Raw::default()
        };
        raw.faces.push(RawFace {
            id: 10,
            name: String::new(),
            surface: bowed_nurbs_patch(10.0, -2e-3, 0.0),
            reversed: false,
            bounds: vec![(
                true,
                vec![Use {
                    edge: 0,
                    reversed: false,
                }],
            )],
            points: vec![],
        });
        raw.faces.push(RawFace {
            id: 11,
            name: String::new(),
            surface: bowed_nurbs_patch(10.0, 2e-3, 0.0),
            reversed: false,
            bounds: vec![(
                true,
                vec![Use {
                    edge: 0,
                    reversed: true,
                }],
            )],
            points: vec![],
        });
        raw.faces.push(RawFace {
            id: 12,
            name: String::new(),
            surface: bowed_nurbs_patch(10.0, 0.0, 0.0),
            reversed: false,
            bounds: vec![],
            points: vec![],
        });
        raw.surface_ids.insert(10, 100);
        raw.surface_ids.insert(11, 101);
        raw.surface_ids.insert(12, 102);
        raw.edges.push(RawEdge {
            id: 20,
            curve: Curve::Line(Line {
                origin: Point3::ZERO,
                dir: Vec3::X,
            }),
            start: 0,
            end: 1,
            faces: vec![0, 1, 2],
            sources: vec![],
        });
        raw.edges.push(RawEdge {
            id: 21,
            curve: Curve::Line(Line {
                origin: Point3::ZERO,
                dir: Vec3::Y,
            }),
            start: 0,
            end: 2,
            faces: vec![0],
            sources: vec![],
        });
        // On bowed_nurbs_patch(10, ..), v spans [-1, 1] in y (dv = 4e-4 shifts y by 8e-4 mm).
        raw.pcurves.insert(
            20,
            vec![
                (
                    102,
                    PCurve::Affine {
                        origin: Vec2::new(0.0, 0.5),
                        dir: Vec2::new(0.1, 0.0),
                    },
                ),
                (
                    102,
                    PCurve::Affine {
                        origin: Vec2::new(0.0, 0.5 + 4e-4),
                        dir: Vec2::new(0.1, 0.0),
                    },
                ),
                (
                    102,
                    PCurve::Affine {
                        origin: Vec2::new(0.0, 0.5),
                        dir: Vec2::new(0.1, 4e-5),
                    },
                ),
            ],
        );

        let t = tolerate(&Ctx::NONE, &mut raw, Some(1e-4)).unwrap();
        assert_eq!(raw.edges.len(), 3, "edge 0 should split near vertex 0");
        assert!(
            !t.replaced.contains(&0) && !t.replaced.contains(&2),
            "already-midway file curve should not be replaced"
        );
        assert!(
            t.edges[0] < 8e-4 && t.edges[2] > 8e-4,
            "near piece tol ({}) should be < 8e-4 and far piece tol ({}) > 8e-4",
            t.edges[0],
            t.edges[2]
        );
        for piece in [0usize, 2] {
            assert!(
                !t.dropped_pcurves.contains(&(piece, 0)),
                "piece {piece} must keep exact pcurve 0: {:?}",
                t.dropped_pcurves
            );
            assert!(
                t.dropped_pcurves.contains(&(piece, 1)),
                "piece {piece} must drop pcurve 1 (exceeds near piece tol): {:?}",
                t.dropped_pcurves
            );
            assert!(
                !t.dropped_pcurves.contains(&(piece, 2)),
                "piece {piece} must keep ramped pcurve 2 (fits both pieces): {:?}",
                t.dropped_pcurves
            );
        }
    }
}
