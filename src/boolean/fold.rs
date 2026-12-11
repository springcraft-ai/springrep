//! Whether a spline surface crosses itself over a region of its parameters: two places of the
//! region, apart in the parameters, at one point of space. The boolean places points on a face, and
//! overlays faces that lie on one surface, by the parameters a point projects to; where the surface
//! crosses itself there the point has two, one on each sheet, and the face's other sheet is missed.
//!
//! The region's Bézier patches are compared pair by pair, each pair split until their control
//! boxes part, or until the two lie on one piece of surface whose normals all keep within a right
//! angle of one direction, which turns back on itself nowhere (Sederberg and Meyers, "Loop
//! detection in surface patch intersections", CAGD 5, 1988, use the same cone of normals). Its
//! normals are combinations with weights of no sign of the crosses of the control net's steps
//! across u and across v, so the cone of those crosses holds them. A pair still meeting when split
//! to the limit is settled by Newton's method on the two places at once, from their middles.

use std::rc::Rc;

pub(crate) use crate::geom::Bezier;
use crate::{
    geom::{
        Curve, NurbsSurface,
        nets::{cut as net_cut, partial},
    },
    math::{Aabb, Point3, Vec2, Vec3},
    tol,
};

/// How many times a pair is split before Newton's method tries to settle it, and at most, past
/// which a pair still meeting and not settled leaves the question open.
const DEPTH: usize = 16;
const MAX_DEPTH: usize = 32;

/// How many times a pair that lies close in the parameters, or one patch with itself, is split at
/// most. About a fold or a point where the parameters run together the normals turn back and
/// never lie on one side of a plane; such a pair is split on until it lies within the tolerance of
/// one point, where a crossing of its sheets is that point, or else leaves the question open.
const NEAR_DEPTH: usize = 128;

/// How many pairs are compared at most: past it the question is left open.
const BUDGET: usize = 50_000;

/// Where the search could not decide whether the surface crosses itself: a point of the pair of
/// patches it stopped at.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Undecided {
    pub at: Point3,
}

/// A part of a surface's parameters: whether a patch may hold any of it, and whether it holds a
/// parameter; or, for an edge lying on the surface, the edge's curve and range, on which a
/// meeting is then settled, and where known its curve in the surface's parameters (a curve of
/// points `(u, v, 0)`), on which a pair meeting nowhere is proved so.
pub(crate) struct Part<'a> {
    pub patch: &'a dyn Fn(&Bezier) -> bool,
    pub at: &'a dyn Fn(Vec2) -> bool,
    pub curve: Option<(&'a Curve, (f64, f64))>,
    pub plane: Option<(&'a Curve, (f64, f64))>,
}

/// What the caller knows of a pair of patches the search cannot settle.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) enum Known {
    /// Any meeting of the two is one the caller has traced: the pair holds no other.
    Traced,
    /// The two lie about a point where the surface's derivative drops rank, where its sheets
    /// keep near each other over a neighborhood: split on, to [`NEAR_DEPTH`], before leaving it.
    Deeper,
    /// Nothing.
    Open,
}

/// A point where a surface meets itself, and its parameter there on the second part's sheet.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Crossing {
    pub p: Point3,
    pub second: Vec2,
}

/// A point where `s` crosses itself, one sheet at parameters of `first` and the other at
/// parameters of `second`; `None` where it crosses itself nowhere there.
pub(crate) fn crossing(
    s: &NurbsSurface,
    first: &Part,
    second: &Part,
) -> Result<Option<Crossing>, Undecided> {
    crossings(s, first, second, false, &|_, _| Known::Open).map(|out| out.into_iter().next())
}

/// Every point where `s` crosses itself, one sheet at parameters of `first` and the other at
/// parameters of `second`, where those points are isolated, as an edge on one sheet passes
/// through another; with `all` false, the first found. [`Undecided`] where the search cannot tell,
/// none being found: past [`BUDGET`], at a fold, or where Newton's method does not settle.
pub(crate) fn crossings(
    s: &NurbsSurface,
    first: &Part,
    second: &Part,
    all: bool,
    known: &dyn Fn(&Bezier, &Bezier) -> Known,
) -> Result<Vec<Crossing>, Undecided> {
    let pair = |p: &Node, q: &Node| {
        overlap(&p.bbox, &q.bbox)
            && (((first.patch)(&p.bez) && (second.patch)(&q.bez))
                || ((first.patch)(&q.bez) && (second.patch)(&p.bez)))
    };
    let patches: Vec<Rc<Node>> = s
        .beziers()
        .iter()
        .filter(|b| (first.patch)(b) || (second.patch)(b))
        .map(|b| Node::new(b.clone()))
        .collect();
    let mut stack: Vec<(Rc<Node>, Rc<Node>, bool, usize)> = Vec::new();
    for (i, p) in patches.iter().enumerate() {
        if pair(p, p) {
            stack.push((p.clone(), p.clone(), true, 0));
        }
        for q in &patches[i + 1..] {
            if pair(p, q) {
                stack.push((p.clone(), q.clone(), false, 0));
            }
        }
    }
    let periods = (s.u_period(), s.v_period());
    let pole = Poles::of(s);
    let mut out: Vec<Crossing> = Vec::new();
    let mut open: Option<Undecided> = None;
    let mut count = 0;
    while let Some((p, q, same, depth)) = stack.pop() {
        count += 1;
        if count > BUDGET {
            eprintln!(
                "DBG budget depth={depth} p=({:?},{:?}) q=({:?},{:?})",
                p.bez.lo, p.bez.hi, q.bez.lo, q.bez.hi
            );
            open.get_or_insert(Undecided {
                at: p.bbox.center(),
            });
            break;
        }
        if !same && separated(&p.bez, &q.bez) {
            continue;
        }
        // An edge's patch holds more than the edge: its arc there, clipped from its curve, may
        // keep clear of the other patch where the whole patch does not; where the edge's image in
        // the plane is not excluded, its test names the way to split.
        let mut hint = None;
        if !same && first.curve.is_some() && depth >= DEPTH {
            if let Some((c, range)) = first.curve
                && arc_clear(c, range, &p, &q, first, second)
            {
                continue;
            }
            let r = rootless(s, &p, &q, first, second, periods);
            if (p.bez.hi.x - p.bez.lo.x).min(q.bez.hi.x - q.bez.lo.x) < 1e-4 {
                let pe = ((first.patch)(&p.bez), (second.patch)(&p.bez));
                let qe = ((first.patch)(&q.bez), (second.patch)(&q.bez));
                eprintln!(
                    "DBG RL depth={depth} r={:?} p=({:?},{:?}) pe={pe:?} q=({:?},{:?}) qe={qe:?}",
                    r.as_ref()
                        .map_err(|h| h.as_ref().map(|h| (h.first, h.in_u))),
                    p.bez.lo,
                    p.bez.hi,
                    q.bez.lo,
                    q.bez.hi
                );
            }
            match r {
                Ok(()) => continue,
                Err(h) => hint = h,
            }
        }
        let near = same || close(&p.bez, &q.bez, periods) || pole.meets(&p.bez, &q.bez);
        if near && flat(&[&p.bez, &q.bez]) {
            continue;
        }
        // Where the sheet is one-to-one over both, two places on it meet only where they are one.
        // Where it is not, the way it fails is the way to split.
        let mut way = None;
        // Across a seam the pair's box in the parameters is not the one between them.
        if near && close(&p.bez, &q.bez, (None, None)) {
            let lo = Vec2::new(p.bez.lo.x.min(q.bez.lo.x), p.bez.lo.y.min(q.bez.lo.y));
            let hi = Vec2::new(p.bez.hi.x.max(q.bez.hi.x), p.bez.hi.y.max(q.bez.hi.y));
            match injective(s, lo, hi) {
                Ok(()) => continue,
                Err(w) => way = w,
            }
        }
        // Both within the tolerance of one point: a crossing there is that point, which the
        // places the two sheets meet beyond it, a split away, stand for.
        let mut both = p.bbox;
        both.union(&q.bbox);
        if both.diagonal() <= tol::LINEAR {
            continue;
        }
        if near && depth >= NEAR_DEPTH {
            // A pair the caller has traced the crossing of holds no other it could tell apart.
            if known(&p.bez, &q.bez) == Known::Traced {
                continue;
            }
            if open.is_none() {
                eprintln!(
                    "DBG neardepth p=({:?},{:?}) q=({:?},{:?})",
                    p.bez.lo, p.bez.hi, q.bez.lo, q.bez.hi
                );
            }
            open.get_or_insert(Undecided {
                at: p.bbox.center(),
            });
            continue;
        }
        if depth >= DEPTH && !same {
            // An edge's part is settled on its curve, against the other part's patch.
            let along = |e: &Node, o: &Node| {
                let (c, range) = first.curve?;
                ((first.patch)(&e.bez) && (second.patch)(&o.bez))
                    .then(|| settle_on(s, c, range, &e.bez, &o.bez, periods))
            };
            let settled = match first.curve {
                Some(_) => along(&p, &q)
                    .into_iter()
                    .chain(along(&q, &p))
                    .find(|x| matches!(x, Settled::Met(..)))
                    .unwrap_or(Settled::Unsettled),
                None => settle(s, &p.bez, &q.bez, periods),
            };
            match settled {
                Settled::Met(a, b, x) => {
                    let second = if (first.at)(a) && (second.at)(b) {
                        Some(b)
                    } else if (first.at)(b) && (second.at)(a) {
                        Some(a)
                    } else {
                        None
                    };
                    if let Some(second) = second
                        && out.iter().all(|o| o.p.dist(x) > tol::LINEAR)
                    {
                        out.push(Crossing { p: x, second });
                        if !all {
                            break;
                        }
                    }
                    continue;
                }
                Settled::Unsettled if depth >= MAX_DEPTH => match known(&p.bez, &q.bez) {
                    Known::Traced => continue,
                    Known::Deeper if depth < NEAR_DEPTH => {}
                    // Near, or where Krawczyk's test names a way to split, the pair is split on.
                    _ if (near || hint.is_some()) && depth < NEAR_DEPTH => {}
                    _ => {
                        if open.is_none() {
                            eprintln!(
                                "DBG max near={near} p=({:?},{:?}) q=({:?},{:?})",
                                p.bez.lo, p.bez.hi, q.bez.lo, q.bez.hi
                            );
                        }
                        open.get_or_insert(Undecided {
                            at: p.bbox.center(),
                        });
                        continue;
                    }
                },
                Settled::Unsettled => {}
            }
        }
        if same {
            let [a, b] = p.bez.halves(steer(s, &p.bez, way)).map(Node::new);
            for (x, y, one) in [(&a, &a, true), (&b, &b, true), (&a, &b, false)] {
                if pair(x, y) {
                    stack.push((x.clone(), y.clone(), one, depth + 1));
                }
            }
            continue;
        }
        // Krawczyk's test on the edge's image names the way whose split shrinks its spread most.
        let (big, small, in_u) = match hint {
            Some(Split { first: true, in_u }) => {
                let w = steer(s, &p.bez, in_u);
                (p, q, w)
            }
            Some(Split { first: false, in_u }) => {
                let w = steer(s, &q.bez, in_u);
                (q, p, w)
            }
            None if p.bbox.diagonal() >= q.bbox.diagonal() => {
                let w = steer(s, &p.bez, way);
                (p, q, w)
            }
            None => {
                let w = steer(s, &q.bez, way);
                (q, p, w)
            }
        };
        for half in big.bez.halves(in_u).map(Node::new) {
            if pair(&half, &small) {
                stack.push((half, small.clone(), false, depth + 1));
            }
        }
    }
    if out.is_empty()
        && let Some(u) = open
    {
        return Err(u);
    }
    Ok(out)
}

/// Which sides of a surface's parameters it closes on a point.
struct Poles {
    lo: Vec2,
    hi: Vec2,
    /// At u's least and greatest, then v's.
    at: [bool; 4],
}

impl Poles {
    fn of(s: &NurbsSurface) -> Poles {
        let ((u0, u1), (v0, v1)) = s.domain();
        Poles {
            lo: Vec2::new(u0, v0),
            hi: Vec2::new(u1, v1),
            at: [
                s.line_is_point(true, u0),
                s.line_is_point(true, u1),
                s.line_is_point(false, v0),
                s.line_is_point(false, v1),
            ],
        }
    }

    /// Whether two patches both reach a side the surface closes on a point there, so meet at it:
    /// they lie next to each other on the surface, as patches that touch in the parameters do.
    fn meets(&self, p: &Bezier, q: &Bezier) -> bool {
        let reach = |b: &Bezier, k: usize| match k {
            0 => b.lo.x <= self.lo.x,
            1 => b.hi.x >= self.hi.x,
            2 => b.lo.y <= self.lo.y,
            _ => b.hi.y >= self.hi.y,
        };
        (0..4).any(|k| self.at[k] && reach(p, k) && reach(q, k))
    }
}

/// A patch and the box of its control points.
struct Node {
    bez: Bezier,
    bbox: Aabb,
}

impl Node {
    fn new(bez: Bezier) -> Rc<Node> {
        let bbox = bez.bbox();
        Rc::new(Node { bez, bbox })
    }
}

fn overlap(a: &Aabb, b: &Aabb) -> bool {
    let pad = tol::LINEAR;
    (0..3).all(|k| a.min[k] <= b.max[k] + pad && b.min[k] <= a.max[k] + pad)
}

/// The distance between two parameters along one with period `per`, the shorter way round.
fn apart(x: f64, y: f64, per: Option<f64>) -> f64 {
    let d = (x - y).abs();
    per.map_or(d, |p| d.rem_euclid(p).min(p - d.rem_euclid(p)))
}

/// Whether two patches' parameter rectangles lie within the larger one's size of each other,
/// across a periodic seam too: a crossing of the surface over the two is a fold's, its two places
/// no farther apart than the patches are across, which [`settle`] does not take.
fn close(p: &Bezier, q: &Bezier, (pu, pv): (Option<f64>, Option<f64>)) -> bool {
    let size = (p.hi - p.lo).norm().max((q.hi - q.lo).norm());
    let near = |lo1: f64, hi1: f64, lo2: f64, hi2: f64, per: Option<f64>| {
        let (c1, c2) = (0.5 * (lo1 + hi1), 0.5 * (lo2 + hi2));
        let reach = 0.5 * (hi1 - lo1) + 0.5 * (hi2 - lo2) + size;
        apart(c1, c2, per) <= reach
    };
    near(p.lo.x, p.hi.x, q.lo.x, q.hi.x, pu) && near(p.lo.y, p.hi.y, q.lo.y, q.hi.y, pv)
}

/// Whether every normal of the patches keeps within a right angle of one direction: the crosses of
/// each patch's steps across u with its steps across v, which hold its normals, all on one side of
/// a plane through the origin.
fn flat(patches: &[&Bezier]) -> bool {
    let mut crosses: Vec<Vec3> = Vec::new();
    for b in patches {
        let (rows, cols) = b.shape();
        let pt = |i: usize, j: usize| {
            let q = b.points()[i * cols + j];
            Vec3::new(q[0] / q[3], q[1] / q[3], q[2] / q[3])
        };
        let du: Vec<Vec3> = (0..rows - 1)
            .flat_map(|i| (0..cols).map(move |j| (i, j)))
            .map(|(i, j)| pt(i + 1, j) - pt(i, j))
            .collect();
        let dv: Vec<Vec3> = (0..rows)
            .flat_map(|i| (0..cols - 1).map(move |j| (i, j)))
            .map(|(i, j)| pt(i, j + 1) - pt(i, j))
            .collect();
        for a in &du {
            for c in &dv {
                crosses.push(a.cross(*c));
            }
        }
    }
    // A cross of steps that vanish, as along a row of control points a patch closes on at a pole,
    // adds nothing to any normal.
    let most = crosses.iter().map(|w| w.norm()).fold(0.0, f64::max);
    crosses.retain(|w| w.norm() > 1e-12 * most);
    let axis = crosses
        .iter()
        .filter_map(|w| w.unit())
        .fold(Vec3::ZERO, |s, w| s + w);
    let Some(axis) = axis.unit() else {
        return false;
    };
    crosses.iter().all(|w| w.dot(axis) > 1e-3 * w.norm())
}

/// Whether two patches' control nets lie apart across a plane: along the normal of either, or
/// along the cross of the two, the nets' extents part by more than the tolerance. Each patch lies
/// in its net's hull, so then the patches share no point.
fn separated(p: &Bezier, q: &Bezier) -> bool {
    let pts = |b: &Bezier| -> Vec<Vec3> {
        b.points()
            .iter()
            .map(|h| Vec3::new(h[0] / h[3], h[1] / h[3], h[2] / h[3]))
            .collect()
    };
    let (a, b) = (pts(p), pts(q));
    let normal = |x: &[Vec3], b: &Bezier| {
        let (rows, cols) = b.shape();
        let (c00, c10, c01) = (x[0], x[(rows - 1) * cols], x[cols - 1]);
        (c10 - c00).cross(c01 - c00).unit()
    };
    let (na, nb) = (normal(&a, p), normal(&b, q));
    let axes = [na, nb, na.zip(nb).and_then(|(x, y)| x.cross(y).unit())];
    axes.into_iter().flatten().any(|d| {
        let span = |x: &[Vec3]| {
            x.iter()
                .map(|v| v.dot(d))
                .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), t| {
                    (lo.min(t), hi.max(t))
                })
        };
        let ((lo1, hi1), (lo2, hi2)) = (span(&a), span(&b));
        lo1 > hi2 + tol::LINEAR || lo2 > hi1 + tol::LINEAR
    })
}

/// Whether, in each order the pair is an edge's patch and the other part's, the edge's arc inside
/// its patch's box keeps apart from the other patch along that patch's normal.
fn arc_clear(
    c: &Curve,
    range: (f64, f64),
    p: &Node,
    q: &Node,
    first: &Part,
    second: &Part,
) -> bool {
    let mut any = false;
    for (e, o) in [(p, q), (q, p)] {
        if !((first.patch)(&e.bez) && (second.patch)(&o.bez)) {
            continue;
        }
        any = true;
        match arc_in(c, range, &e.bbox) {
            Some(arc) if off_patch(&arc, &o.bez) => {}
            _ => return false,
        }
    }
    any
}

/// Control points whose hulls hold every point of `c` over `range` within the tolerance of the
/// box `b`: each polynomial span cut to the parameters where its hull meets the box (Sederberg and
/// Nishita, "Curve intersection using Bézier clipping", CAD 22, 1990). `None` for a curve not
/// polynomial and open.
fn arc_in(c: &Curve, (t0, t1): (f64, f64), b: &Aabb) -> Option<Vec<Vec3>> {
    let pad = Vec3::new(tol::LINEAR, tol::LINEAR, tol::LINEAR);
    let (lo, hi) = (b.min - pad, b.max + pad);
    let (a, z) = (t0.min(t1), t0.max(t1));
    let spans: Vec<Vec<Vec3>> = match c {
        Curve::Line(_) => vec![vec![c.eval(a), c.eval(z)]],
        Curve::BSpline(s) if !s.is_periodic() => {
            let mut ks = vec![a];
            ks.extend(s.breakpoints(a, z));
            ks.push(z);
            ks.windows(2)
                .map(|w| {
                    s.segment(w[0], w[1])
                        .ok()
                        .map(|x| x.control_points().to_vec())
                })
                .collect::<Option<_>>()?
        }
        _ => return None,
    };
    let mut out = Vec::new();
    for pts in spans {
        if let Some((c0, c1)) = clip(&pts, lo, hi) {
            out.extend(cut(&pts, c0, c1));
        }
    }
    Some(out)
}

/// The parameters of a Bézier curve with control points `pts` over which the hull of its graph
/// against each coordinate meets the slab from `lo` to `hi` in it: the extent of that hull's part
/// in all three slabs, from the hull's corners in it and its sides' crossings of the slabs' faces.
fn clip(pts: &[Vec3], lo: Vec3, hi: Vec3) -> Option<(f64, f64)> {
    let d = (pts.len() - 1).max(1) as f64;
    let mut range = (0.0_f64, 1.0_f64);
    for axis in 0..3 {
        let x = |k: usize| [pts[k].x, pts[k].y, pts[k].z][axis];
        let (l, h) = ([lo.x, lo.y, lo.z][axis], [hi.x, hi.y, hi.z][axis]);
        let mut span = (f64::INFINITY, f64::NEG_INFINITY);
        let mut take = |t: f64| span = (span.0.min(t), span.1.max(t));
        for i in 0..pts.len() {
            if (l..=h).contains(&x(i)) {
                take(i as f64 / d);
            }
            for j in i + 1..pts.len() {
                for face in [l, h] {
                    if (x(i) - face) * (x(j) - face) < 0.0 {
                        let f = (face - x(i)) / (x(j) - x(i));
                        take((i as f64 + f * (j - i) as f64) / d);
                    }
                }
            }
        }
        range = (range.0.max(span.0), range.1.min(span.1));
        if range.0 > range.1 {
            return None;
        }
    }
    Some(range)
}

/// A Bézier curve's control points cut to `[a, b]` of its parameter (de Casteljau).
fn cut(pts: &[Vec3], a: f64, b: f64) -> Vec<Vec3> {
    let split = |line: &[Vec3], x: f64| -> (Vec<Vec3>, Vec<Vec3>) {
        let mut level = line.to_vec();
        let (mut left, mut right) = (Vec::new(), Vec::new());
        while !level.is_empty() {
            left.push(level[0]);
            right.push(level[level.len() - 1]);
            level = level
                .windows(2)
                .map(|p| p[0] * (1.0 - x) + p[1] * x)
                .collect();
        }
        right.reverse();
        (left, right)
    };
    let left = split(pts, b).0;
    if b > 0.0 { split(&left, a / b).1 } else { left }
}

/// Whether the points `arc` lie apart from the patch `o`, by more than the tolerance, along its
/// normal at its corners.
fn off_patch(arc: &[Vec3], o: &Bezier) -> bool {
    let pts: Vec<Vec3> = o
        .points()
        .iter()
        .map(|h| Vec3::new(h[0] / h[3], h[1] / h[3], h[2] / h[3]))
        .collect();
    let (rows, cols) = o.shape();
    let (c00, c10, c01) = (pts[0], pts[(rows - 1) * cols], pts[cols - 1]);
    let Some(d) = (c10 - c00).cross(c01 - c00).unit() else {
        return false;
    };
    let span = |x: &[Vec3]| {
        x.iter()
            .map(|v| v.dot(d))
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), t| {
                (lo.min(t), hi.max(t))
            })
    };
    let ((lo1, hi1), (lo2, hi2)) = (span(arc), span(&pts));
    arc.is_empty() || lo1 > hi2 + tol::LINEAR || lo2 > hi1 + tol::LINEAR
}

/// Whether, in each order the pair is an edge's patch and the other part's, the edge meets the
/// other patch nowhere: for each stretch of its curve in the parameters inside its patch,
/// Krawczyk's operator for `F(t, u, v) = S(γ(t)) − S(u, v)` over that stretch and the other patch
/// leaves the box (Krawczyk, "Newton-Algorithmen zur Bestimmung von Nullstellen mit
/// Fehlerschranken", Computing 4, 1969; Moore, "A test for existence of solutions to nonlinear
/// systems", SIAM J. Numer. Anal. 14, 1977): every root in a box lies in its image, so a box its
/// image misses holds none, however near the two come.
fn rootless(
    s: &NurbsSurface,
    p: &Node,
    q: &Node,
    first: &Part,
    second: &Part,
    periods: (Option<f64>, Option<f64>),
) -> std::result::Result<(), Option<Split>> {
    let Some((c, range)) = first.plane else {
        return Err(None);
    };
    if s.weights().is_some() {
        return Err(None);
    }
    let mut any = false;
    for (e, o, e_first) in [(p, q, true), (q, p, false)] {
        if !((first.patch)(&e.bez) && (second.patch)(&o.bez)) {
            continue;
        }
        any = true;
        let lo = Vec3::new(e.bez.lo.x, e.bez.lo.y, -1.0);
        let hi = Vec3::new(e.bez.hi.x, e.bez.hi.y, 1.0);
        let Some(stretches) = stretches_in(c, range, lo, hi) else {
            return Err(None);
        };
        for (pts, ts) in &stretches {
            // The edge lies on its own sheet, so a patch reaching it holds the edge's own points
            // as roots; where the sheet is one-to-one over both, those are all it holds.
            let gb = boxed(std::iter::once(pts.as_slice()));
            let lo = Vec2::new(gb[0].0.min(o.bez.lo.x), gb[1].0.min(o.bez.lo.y));
            let hi = Vec2::new(gb[0].1.max(o.bez.hi.x), gb[1].1.max(o.bez.hi.y));
            // Only a patch near the edge's can hold the edge's own points.
            let way = if close(&e.bez, &o.bez, periods) && close(&e.bez, &o.bez, (None, None)) {
                match injective(s, lo, hi) {
                    Ok(()) => continue,
                    Err(way) => way,
                }
            } else {
                None
            };
            let k = krawczyk(s, pts, *ts, &o.bez);
            // Not one-to-one over both: the edge's patch, the larger, is split first, so the
            // pair's box comes clear of where the sheet folds rather than the other is shaved.
            let size = |b: &Bezier| (b.hi.x - b.lo.x).hypot(b.hi.y - b.lo.y);
            if !matches!(k, Krawczyk::Missed) && size(&e.bez) > size(&o.bez) {
                return Err(Some(Split {
                    first: e_first,
                    in_u: way,
                }));
            }
            match k {
                Krawczyk::Missed => {}
                Krawczyk::Split(None) => return Err(None),
                // Along the edge, its own patch is split the way the stretch runs; across the
                // other, that patch that way.
                Krawczyk::Split(Some(0)) => {
                    let (lo, hi) = pts.iter().fold(
                        (Vec2::new(f64::MAX, f64::MAX), Vec2::new(f64::MIN, f64::MIN)),
                        |(lo, hi), x| {
                            (
                                Vec2::new(lo.x.min(x.x), lo.y.min(x.y)),
                                Vec2::new(hi.x.max(x.x), hi.y.max(x.y)),
                            )
                        },
                    );
                    return Err(Some(Split {
                        first: e_first,
                        in_u: Some(hi.x - lo.x >= hi.y - lo.y),
                    }));
                }
                Krawczyk::Split(Some(axis)) => {
                    return Err(Some(Split {
                        first: !e_first,
                        in_u: Some(axis == 1),
                    }));
                }
            }
        }
    }
    if any { Ok(()) } else { Err(None) }
}

/// Which of a pair to split, the first or the second, and which way; `None` leaves the way to
/// the patch's length.
struct Split {
    first: bool,
    in_u: Option<bool>,
}

/// The polynomial stretches of `c` over `range` whose hulls meet the box from `lo` to `hi`, each
/// cut to where its hull does: its control points and its parameters. `None` for a curve not
/// polynomial and open.
fn stretches_in(
    c: &Curve,
    (t0, t1): (f64, f64),
    lo: Vec3,
    hi: Vec3,
) -> Option<Vec<(Vec<Vec3>, (f64, f64))>> {
    let (a, z) = (t0.min(t1), t0.max(t1));
    let spans: Vec<(Vec<Vec3>, (f64, f64))> = match c {
        Curve::Line(_) => vec![(vec![c.eval(a), c.eval(z)], (a, z))],
        Curve::BSpline(sp) if !sp.is_periodic() => {
            let mut ks = vec![a];
            ks.extend(sp.breakpoints(a, z));
            ks.push(z);
            ks.windows(2)
                .map(|w| {
                    sp.segment(w[0], w[1])
                        .ok()
                        .map(|x| (x.control_points().to_vec(), (w[0], w[1])))
                })
                .collect::<Option<_>>()?
        }
        _ => return None,
    };
    Some(
        spans
            .into_iter()
            .filter_map(|(pts, (ta, tb))| {
                let (c0, c1) = clip(&pts, lo, hi)?;
                Some((
                    cut(&pts, c0, c1),
                    (ta + c0 * (tb - ta), ta + c1 * (tb - ta)),
                ))
            })
            .collect(),
    )
}

/// An interval of reals.
#[derive(Clone, Copy)]
struct Iv(f64, f64);

impl Iv {
    fn hull(xs: impl Iterator<Item = f64>) -> Iv {
        xs.fold(Iv(f64::INFINITY, f64::NEG_INFINITY), |a, x| {
            Iv(a.0.min(x), a.1.max(x))
        })
    }
    fn mul(self, o: Iv) -> Iv {
        Iv::hull([self.0 * o.0, self.0 * o.1, self.1 * o.0, self.1 * o.1].into_iter())
    }
    fn add(self, o: Iv) -> Iv {
        Iv(self.0 + o.0, self.1 + o.1)
    }
    fn mid(self) -> f64 {
        0.5 * (self.0 + self.1)
    }
    fn rad(self) -> f64 {
        0.5 * (self.1 - self.0)
    }
}

/// Each coordinate's interval over the points of nets.
fn boxed<'a>(nets: impl Iterator<Item = &'a [Vec3]> + Clone) -> [Iv; 3] {
    let of = |f: fn(&Vec3) -> f64| Iv::hull(nets.clone().flat_map(|n| n.iter().map(f)));
    [of(|v| v.x), of(|v| v.y), of(|v| v.z)]
}

/// The nets of `S_u` and `S_v` over the parameter box from `lo` to `hi`, from every patch of `s`
/// it meets cut to it; `None` where it meets none.
fn derivative_nets(s: &NurbsSurface, lo: Vec2, hi: Vec2) -> Option<[Vec<Vec<Vec3>>; 2]> {
    let mut nets = [Vec::new(), Vec::new()];
    for b in s
        .beziers()
        .iter()
        .filter(|b| b.lo.x <= hi.x && lo.x <= b.hi.x && b.lo.y <= hi.y && lo.y <= b.hi.y)
    {
        let local = |x: f64, a: f64, z: f64| ((x - a) / (z - a)).clamp(0.0, 1.0);
        let su = (local(lo.x, b.lo.x, b.hi.x), local(hi.x, b.lo.x, b.hi.x));
        let sv = (local(lo.y, b.lo.y, b.hi.y), local(hi.y, b.lo.y, b.hi.y));
        for (w, (i, j)) in [(1, 0), (0, 1)].into_iter().enumerate() {
            let (rows, cols, net) = partial(b, i, j);
            nets[w].push(net_cut(rows, cols, &net, su, sv));
        }
    }
    (!nets[0].is_empty()).then_some(nets)
}

/// Bounds on `S_u` and `S_v` over the parameter box from `lo` to `hi`, coordinate by coordinate.
fn derivatives(s: &NurbsSurface, lo: Vec2, hi: Vec2) -> Option<([Iv; 3], [Iv; 3])> {
    let [nu, nv] = derivative_nets(s, lo, hi)?;
    Some((
        boxed(nu.iter().map(|n| n.as_slice())),
        boxed(nv.iter().map(|n| n.as_slice())),
    ))
}

/// Whether `s` is one-to-one on the parameter box from `lo` to `hi`: for `a`, `b` in it,
/// `S(a) − S(b) = M·(a − b)` with `M` the mean of `DS` between them, in the hull of its nets
/// over the box. `Y` the least-squares inverse of `DS` at the middle, each entry of `Y·DS` is
/// bounded by `Y`'s row against each control point, so near-parallel partials keep their
/// cancellation; where those bounds `R` on `|I − Y·M|` have spectral radius below one, every
/// such `M` has rank two, so `S(a) = S(b)` only at `a = b` (A. Neumaier, "Interval Methods for
/// Systems of Equations", 1990, sections 3.2 and 4.1).
/// `Err` names the way to split where it is not: `u` (`true`) where `u`'s diagonal entry is the
/// worse.
fn injective(s: &NurbsSurface, lo: Vec2, hi: Vec2) -> std::result::Result<(), Option<bool>> {
    if s.weights().is_some() {
        return Err(None);
    }
    let Some(nets) = derivative_nets(s, lo, hi) else {
        return Err(None);
    };
    let (_, pu, pv) = s.d1(0.5 * (lo.x + hi.x), 0.5 * (lo.y + hi.y));
    let (a, b, c) = (pu.dot(pu), pu.dot(pv), pv.dot(pv));
    let det = a * c - b * b;
    if !(det > 0.0) {
        return Err(None);
    }
    let y = [
        (pu * c - pv * b) * (1.0 / det),
        (pv * a - pu * b) * (1.0 / det),
    ];
    let r: [[f64; 2]; 2] = std::array::from_fn(|i| {
        std::array::from_fn(|j| {
            let range = Iv::hull(nets[j].iter().flatten().map(|x| y[i].dot(*x)));
            let delta = if i == j { 1.0 } else { 0.0 };
            (delta - range.0).abs().max((delta - range.1).abs())
        })
    });
    if (lo.y - 2.9087).abs() < 3e-3 && (lo.x - 0.4488).abs() < 1e-3 {
        eprintln!(
            "DBG INJ r={:.3e} {:.3e} {:.3e} {:.3e} sin={:.3e} |su|={:.3e} |sv|={:.3e} lo=({:.9},{:.9}) hi=({:.9},{:.9})",
            r[0][0],
            r[0][1],
            r[1][0],
            r[1][1],
            pu.cross(pv).norm() / (pu.norm() * pv.norm()),
            pu.norm(),
            pv.norm(),
            lo.x,
            lo.y,
            hi.x,
            hi.y
        );
    }
    if r[0][0] < 1.0 && r[1][1] < 1.0 && (1.0 - r[0][0]) * (1.0 - r[1][1]) > r[0][1] * r[1][0] {
        return Ok(());
    }
    Err(Some(r[0][0] >= r[1][1]))
}

/// The way to halve the patch `b` of `s`: `way` where the patch is not already the narrower that
/// way in its share of the domain, else its longer way, so no split shaves it to a sliver.
fn steer(s: &NurbsSurface, b: &Bezier, way: Option<bool>) -> bool {
    let ((u0, u1), (v0, v1)) = s.domain();
    let wider_u = (b.hi.x - b.lo.x) / (u1 - u0) >= (b.hi.y - b.lo.y) / (v1 - v0);
    match way {
        Some(w) if w == wider_u => w,
        _ => b.longer_in_u(),
    }
}

/// Whether the stretch of the parameter curve with control points `pts` over `(ta, tb)` meets the
/// patch `o` of `s` nowhere: Krawczyk's operator `x₀ − Y·F(x₀) + (I − Y·J(X))·(X − x₀)`, `Y` the
/// inverse of `F`'s derivative at the box's middle and `J(X)` its derivative's bounds over the box
/// from the nets, misses the box in some coordinate; else which way to split.
fn krawczyk(s: &NurbsSurface, pts: &[Vec3], (ta, tb): (f64, f64), o: &Bezier) -> Krawczyk {
    let deg = pts.len() - 1;
    if deg == 0 || tb <= ta {
        return if point_missed(s, pts[0], o) {
            Krawczyk::Missed
        } else {
            Krawczyk::Split(None)
        };
    }
    // The stretch's derivative along `t`, its bounds from its hodograph, and its parameter box.
    let steps: Vec<Vec3> = pts
        .windows(2)
        .map(|w| (w[1] - w[0]) * (deg as f64 / (tb - ta)))
        .collect();
    let dg = boxed(std::iter::once(steps.as_slice()));
    let gb = boxed(std::iter::once(pts));
    let (glo, ghi) = (Vec2::new(gb[0].0, gb[1].0), Vec2::new(gb[0].1, gb[1].1));
    let Some((gu, gv)) = derivatives(s, glo, ghi) else {
        return Krawczyk::Split(None);
    };
    let (r1, c1, ou) = partial(o, 1, 0);
    let (r2, c2, ov) = partial(o, 0, 1);
    if r1 * c1 == 0 || r2 * c2 == 0 {
        return Krawczyk::Split(None);
    }
    let (qu, qv) = (
        boxed(std::iter::once(ou.as_slice())),
        boxed(std::iter::once(ov.as_slice())),
    );
    // J(X), column by column: d/dt S(γ(t)), then −S_u and −S_v over the patch.
    let neg = |x: Iv| Iv(-x.1, -x.0);
    let jx: [[Iv; 3]; 3] = std::array::from_fn(|r| {
        [
            gu[r].mul(dg[0]).add(gv[r].mul(dg[1])),
            neg(qu[r]),
            neg(qv[r]),
        ]
    });
    // The box's middle, its half-widths, F there and F's derivative there.
    let x0 = [
        0.5 * (ta + tb),
        0.5 * (o.lo.x + o.hi.x),
        0.5 * (o.lo.y + o.hi.y),
    ];
    let rad = [
        0.5 * (tb - ta),
        0.5 * (o.hi.x - o.lo.x),
        0.5 * (o.hi.y - o.lo.y),
    ];
    let mid = cut(pts, 0.5, 0.5)[0];
    let tangent = steps_at(&steps, 0.5);
    let (ga, gau, gav) = s.d1(mid.x, mid.y);
    let (pb, pbu, pbv) = s.d1(x0[1], x0[2]);
    let f0 = ga - pb;
    let col0 = gau * tangent.x + gav * tangent.y;
    let j0 = [
        [col0.x, -pbu.x, -pbv.x],
        [col0.y, -pbu.y, -pbv.y],
        [col0.z, -pbu.z, -pbv.z],
    ];
    let Some(y) = inverse(j0) else {
        return Krawczyk::Split(None);
    };
    let f = [f0.x, f0.y, f0.z];
    // Each way's share of the row nearest excluding, its own width counted in: the way to split
    // to bring that row to exclude soonest (R. B. Kearfott, "Rigorous Global Search", 1996,
    // chapter 5). A way already within the tolerance in space is not split, so the halving ends.
    let mut share = [0.0f64; 3];
    let mut nearest = f64::INFINITY;
    let mut inside = true;
    for i in 0..3 {
        let shift: f64 = (0..3).map(|k| y[i][k] * f[k]).sum();
        let mut parts = [0.0f64; 3];
        for j in 0..3 {
            let m: f64 = (0..3).map(|k| y[i][k] * jx[k][j].mid()).sum();
            let r: f64 = (0..3).map(|k| y[i][k].abs() * jx[k][j].rad()).sum();
            let delta = if i == j { 1.0 } else { 0.0 };
            parts[j] = ((delta - m).abs() + r) * rad[j];
        }
        let spread: f64 = parts.iter().sum();
        if shift.abs() > spread + rad[i] {
            return Krawczyk::Missed;
        }
        inside &= shift.abs() + spread < rad[i];
        let ratio = (spread + rad[i]) / shift.abs();
        if ratio < nearest {
            nearest = ratio;
            parts[i] += rad[i];
            share = parts;
        }
    }
    // The operator inside the box: the box holds a root (R. E. Moore, 1977), and no split
    // excludes it.
    if inside {
        return Krawczyk::Split(None);
    }
    let extent = |j: usize| {
        let most = (0..3)
            .map(|r| jx[r][j].0.abs().max(jx[r][j].1.abs()).powi(2))
            .sum::<f64>()
            .sqrt();
        2.0 * rad[j] * most
    };
    let axis = (0..3)
        .filter(|&j| extent(j) > tol::LINEAR)
        .max_by(|&a, &b| share[a].total_cmp(&share[b]));
    Krawczyk::Split(axis)
}

/// Whether the point of the parameters `at` is one of the patch `o` of `s` at no parameter of it:
/// Krawczyk's operator for `Y·F`, `F(u, v) = S(at) − S(u, v)` and `Y` the least-squares inverse
/// of its derivative at the patch's middle, every root of `F` one of `Y·F`.
fn point_missed(s: &NurbsSurface, at: Vec3, o: &Bezier) -> bool {
    let (r1, c1, ou) = partial(o, 1, 0);
    let (r2, c2, ov) = partial(o, 0, 1);
    if r1 * c1 == 0 || r2 * c2 == 0 {
        return false;
    }
    let (qu, qv) = (
        boxed(std::iter::once(ou.as_slice())),
        boxed(std::iter::once(ov.as_slice())),
    );
    let x0 = [0.5 * (o.lo.x + o.hi.x), 0.5 * (o.lo.y + o.hi.y)];
    let rad = [0.5 * (o.hi.x - o.lo.x), 0.5 * (o.hi.y - o.lo.y)];
    let (pb, pu, pv) = s.d1(x0[0], x0[1]);
    let f0 = s.eval(at.x, at.y) - pb;
    // Y = (JᵀJ)⁻¹Jᵀ for J = [−S_u −S_v].
    let (a, b, c) = (pu.dot(pu), pu.dot(pv), pv.dot(pv));
    let det = a * c - b * b;
    if !(det > 0.0) {
        return false;
    }
    let y = [
        (pu * c - pv * b) * (-1.0 / det),
        (pv * a - pu * b) * (-1.0 / det),
    ];
    let f = [f0.x, f0.y, f0.z];
    let jx = |k: usize, j: usize| {
        let x = if j == 0 { qu[k] } else { qv[k] };
        Iv(-x.1, -x.0)
    };
    let yk = |i: usize, k: usize| [y[i].x, y[i].y, y[i].z][k];
    (0..2).any(|i| {
        let shift: f64 = (0..3).map(|k| yk(i, k) * f[k]).sum();
        let spread: f64 = (0..2)
            .map(|j| {
                let m: f64 = (0..3).map(|k| yk(i, k) * jx(k, j).mid()).sum();
                let r: f64 = (0..3).map(|k| yk(i, k).abs() * jx(k, j).rad()).sum();
                let delta = if i == j { 1.0 } else { 0.0 };
                ((delta - m).abs() + r) * rad[j]
            })
            .sum();
        shift.abs() > spread + rad[i]
    })
}

/// What Krawczyk's test makes of a stretch of an edge against a patch.
enum Krawczyk {
    /// The operator misses the box: no root there.
    Missed,
    /// Not missed: the way to split, the stretch's parameter (0) or the patch's u (1) or v (2),
    /// `None` where none is worth splitting or the test does not apply.
    Split(Option<usize>),
}

/// A Bézier curve's hodograph points `steps` at `x` of its parameter (de Casteljau).
fn steps_at(steps: &[Vec3], x: f64) -> Vec3 {
    cut(steps, x, x)[0]
}

/// The inverse of a 3 × 3 matrix by cofactors; `None` where it is singular.
fn inverse(m: [[f64; 3]; 3]) -> Option<[[f64; 3]; 3]> {
    let c = |r: usize, k: usize| {
        let (r1, r2) = ((r + 1) % 3, (r + 2) % 3);
        let (k1, k2) = ((k + 1) % 3, (k + 2) % 3);
        m[r1][k1] * m[r2][k2] - m[r1][k2] * m[r2][k1]
    };
    let det = m[0][0] * c(0, 0) + m[0][1] * c(0, 1) + m[0][2] * c(0, 2);
    if det == 0.0 || !det.is_finite() {
        return None;
    }
    Some(std::array::from_fn(|i| {
        std::array::from_fn(|j| c(j, i) / det)
    }))
}

/// What Newton's method makes of a pair of patches at the deepest split.
enum Settled {
    /// The two places, and the point, where the surface over one meets itself over the other.
    Met(Vec2, Vec2, Point3),
    /// The steps did not settle.
    Unsettled,
}

/// Where the surface over `p` meets itself over `q`, by Newton's method on the two places from the
/// patches' middles, each held to its patch: the step the least that closes the gap to first
/// order. Their nets' hulls meet, as [`separated`] found, and at this depth each patch is all but
/// flat: one that does not settle on a meeting leaves the question open.
fn settle(
    s: &NurbsSurface,
    p: &Bezier,
    q: &Bezier,
    (pu, pv): (Option<f64>, Option<f64>),
) -> Settled {
    let hold =
        |r: &Bezier, w: Vec2| Vec2::new(w.x.clamp(r.lo.x, r.hi.x), w.y.clamp(r.lo.y, r.hi.y));
    let (mut a, mut b) = ((p.lo + p.hi) * 0.5, (q.lo + q.hi) * 0.5);
    let size = (p.hi - p.lo).norm() + (q.hi - q.lo).norm();
    for _ in 0..60 {
        let (pa, au, av) = s.d1(a.x, a.y);
        let (pb, bu, bv) = s.d1(b.x, b.y);
        let f = pa - pb;
        if f.norm() <= 1e-3 * tol::LINEAR {
            break;
        }
        // J = [au av −bu −bv]; the least step δ with J·δ = −f is Jᵀ(JJᵀ)⁻¹(−f).
        let cols = [au, av, -bu, -bv];
        let m: [[f64; 3]; 3] = std::array::from_fn(|r| {
            std::array::from_fn(|c| cols.iter().map(|x| x[r] * x[c]).sum())
        });
        let Some(y) = solve3(m, [-f.x, -f.y, -f.z]) else {
            return Settled::Unsettled;
        };
        let y = Vec3::new(y[0], y[1], y[2]);
        let d: [f64; 4] = std::array::from_fn(|k| cols[k].dot(y));
        let (na, nb) = (
            hold(p, a + Vec2::new(d[0], d[1])),
            hold(q, b + Vec2::new(d[2], d[3])),
        );
        let still = (na - a).norm() + (nb - b).norm() <= 1e-12 * size;
        (a, b) = (na, nb);
        if still {
            break;
        }
    }
    let x = s.eval(a.x, a.y);
    let gap = x.dist(s.eval(b.x, b.y));
    let far = apart(a.x, b.x, pu).hypot(apart(a.y, b.y, pv)) > 0.5 * size;
    if gap <= tol::LINEAR && far {
        Settled::Met(a, b, x)
    } else {
        Settled::Unsettled
    }
}

/// Where `curve`, an edge lying on the surface over patch `e`, passes through the surface over
/// patch `o`, by Newton's method on the curve's parameter and the place on `o` at once, held to
/// `o` and to the curve's range: the curve's own place on `e`, the curve's point's, and `o`'s.
fn settle_on(
    s: &NurbsSurface,
    curve: &Curve,
    range: (f64, f64),
    e: &Bezier,
    o: &Bezier,
    (pu, pv): (Option<f64>, Option<f64>),
) -> Settled {
    let middle = |b: &Bezier| (b.lo + b.hi) * 0.5;
    let start = s.eval(middle(e).x, middle(e).y);
    let mut t = curve.project(start, range.0, range.1);
    let mut b = middle(o);
    let hold = |w: Vec2| Vec2::new(w.x.clamp(o.lo.x, o.hi.x), w.y.clamp(o.lo.y, o.hi.y));
    for _ in 0..60 {
        let (c, ct) = curve.d1(t);
        let (q, su, sv) = s.d1(b.x, b.y);
        let f = c - q;
        if f.norm() <= 1e-3 * tol::LINEAR {
            break;
        }
        let m = [
            [ct.x, -su.x, -sv.x],
            [ct.y, -su.y, -sv.y],
            [ct.z, -su.z, -sv.z],
        ];
        let Some(d) = solve3(m, [-f.x, -f.y, -f.z]) else {
            return Settled::Unsettled;
        };
        let (nt, nb) = (
            (t + d[0]).clamp(range.0, range.1),
            hold(b + Vec2::new(d[1], d[2])),
        );
        let still = (nt - t).abs() + (nb - b).norm() <= 1e-14 * (1.0 + t.abs() + b.norm());
        (t, b) = (nt, nb);
        if still {
            break;
        }
    }
    let x = curve.eval(t);
    if x.dist(s.eval(b.x, b.y)) > tol::LINEAR {
        return Settled::Unsettled;
    }
    // The curve's own place, a hair from its point on `o`, is the same place, not a crossing.
    let own = s.project_near(x, middle(e));
    let size = (e.hi - e.lo).norm() + (o.hi - o.lo).norm();
    if apart(own.x, b.x, pu).hypot(apart(own.y, b.y, pv)) <= 0.5 * size {
        return Settled::Unsettled;
    }
    Settled::Met(own, b, x)
}

fn solve3(m: [[f64; 3]; 3], r: [f64; 3]) -> Option<[f64; 3]> {
    let det = |m: [[f64; 3]; 3]| {
        m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
            - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
            + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0])
    };
    let d = det(m);
    let scale: f64 = m.iter().flatten().map(|x| x.abs()).fold(0.0, f64::max);
    if d.abs() <= 1e-14 * scale.powi(3) {
        return None;
    }
    Some(std::array::from_fn(|k| {
        let mut mk = m;
        for (row, &rv) in mk.iter_mut().zip(&r) {
            row[k] = rv;
        }
        det(mk) / d
    }))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The cubic `(x, y) = (t² − 1, t³ − t)` for `t` in `[a, b]`, drawn up z from 0 to 1: a Bézier
    /// patch of degree 3 by 1. The curve crosses itself at the origin, where `t` is ±1.
    fn nodal(a: f64, b: f64) -> NurbsSurface {
        // The curve's Bézier points over [a, b], from its value and derivatives at the ends.
        let f = |t: f64| Vec2::new(t * t - 1.0, t * t * t - t);
        let df = |t: f64| Vec2::new(2.0 * t, 3.0 * t * t - 1.0);
        let h = (b - a) / 3.0;
        let pts = [f(a), f(a) + df(a) * h, f(b) - df(b) * h, f(b)];
        let mut ctrl = Vec::new();
        for q in pts {
            for z in [0.0, 1.0] {
                ctrl.push(Point3::new(q.x, q.y, z));
            }
        }
        let knots = (vec![a, a, a, a, b, b, b, b], vec![0.0, 0.0, 1.0, 1.0]);
        NurbsSurface::new((3, 1), knots, (4, 2), ctrl, None).unwrap()
    }

    fn everywhere(n: &NurbsSurface) -> Option<Crossing> {
        let all = Part {
            patch: &|_: &Bezier| true,
            at: &|_: Vec2| true,
            curve: None,
            plane: None,
        };
        crossings(n, &all, &all, false, &|_, _| Known::Open)
            .unwrap()
            .into_iter()
            .next()
    }

    #[test]
    fn a_nodal_cubic_drawn_up_crosses_itself_along_its_node() {
        let n = nodal(-2.0, 2.0);
        let x = everywhere(&n).expect("a crossing");
        assert!(
            x.p.x.abs() <= tol::LINEAR && x.p.y.abs() <= tol::LINEAR,
            "{:?}",
            x.p
        );
        assert!((x.second.x.abs() - 1.0).abs() <= 1e-6, "{:?}", x.second);
        // Short of t = −1 the loop is open, and the surface crosses itself nowhere.
        assert!(everywhere(&nodal(-0.9, 2.0)).is_none());
    }
}
