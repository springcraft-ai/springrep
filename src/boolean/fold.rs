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
    geom::{Curve, NurbsSurface},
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
/// meeting is then settled.
pub(crate) struct Part<'a> {
    pub patch: &'a dyn Fn(&Bezier) -> bool,
    pub at: &'a dyn Fn(Vec2) -> bool,
    pub curve: Option<(&'a Curve, (f64, f64))>,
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
    crossings(s, first, second, false).map(|out| out.into_iter().next())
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
            open.get_or_insert(Undecided {
                at: p.bbox.center(),
            });
            break;
        }
        if !same && separated(&p.bez, &q.bez) {
            continue;
        }
        let near = same || close(&p.bez, &q.bez, periods) || pole.meets(&p.bez, &q.bez);
        if near && flat(&[&p.bez, &q.bez]) {
            continue;
        }
        // Both within the tolerance of one point: a crossing there is that point, which the
        // places the two sheets meet beyond it, a split away, stand for.
        let mut both = p.bbox;
        both.union(&q.bbox);
        if both.diagonal() <= tol::LINEAR {
            continue;
        }
        if near && depth >= NEAR_DEPTH {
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
                Settled::Unsettled if depth >= MAX_DEPTH => {
                    open.get_or_insert(Undecided {
                        at: p.bbox.center(),
                    });
                    continue;
                }
                Settled::Unsettled => {}
            }
        }
        if same {
            let [a, b] = p.bez.halves(p.bez.longer_in_u()).map(Node::new);
            for (x, y, one) in [(&a, &a, true), (&b, &b, true), (&a, &b, false)] {
                if pair(x, y) {
                    stack.push((x.clone(), y.clone(), one, depth + 1));
                }
            }
            continue;
        }
        let (big, small) = if p.bbox.diagonal() >= q.bbox.diagonal() {
            (p, q)
        } else {
            (q, p)
        };
        for half in big.bez.halves(big.bez.longer_in_u()).map(Node::new) {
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

/// A Bézier curve's control points cut to `[a, b]` of its parameter (de Casteljau).
pub(super) fn cut(pts: &[Vec3], a: f64, b: f64) -> Vec<Vec3> {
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

/// An interval of reals.
#[derive(Clone, Copy)]
pub(super) struct Iv(pub f64, pub f64);

impl Iv {
    fn hull(xs: impl Iterator<Item = f64>) -> Iv {
        xs.fold(Iv(f64::INFINITY, f64::NEG_INFINITY), |a, x| {
            Iv(a.0.min(x), a.1.max(x))
        })
    }
    pub(super) fn mid(self) -> f64 {
        0.5 * (self.0 + self.1)
    }
    pub(super) fn rad(self) -> f64 {
        0.5 * (self.1 - self.0)
    }
}

/// Each coordinate's interval over the points of nets.
pub(super) fn boxed<'a>(nets: impl Iterator<Item = &'a [Vec3]> + Clone) -> [Iv; 3] {
    let of = |f: fn(&Vec3) -> f64| Iv::hull(nets.clone().flat_map(|n| n.iter().map(f)));
    [of(|v| v.x), of(|v| v.y), of(|v| v.z)]
}

/// The inverse of a 3 × 3 matrix by cofactors; `None` where it is singular.
pub(super) fn inverse(m: [[f64; 3]; 3]) -> Option<[[f64; 3]; 3]> {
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
        };
        crossings(n, &all, &all, false).unwrap().into_iter().next()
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
