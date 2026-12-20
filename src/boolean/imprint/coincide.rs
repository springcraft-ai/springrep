//! Whether a contact face lies on its mate's surface, proven rather than sampled.
//!
//! Two ways, tried in turn:
//!
//! - Where both surfaces are splines, or sweeps with an exact spline form, that may be one surface
//!   written with other parameters (shifted or scaled, reversed, u and v swapped, other knots),
//!   both are cut into Bézier patches at the knots of either over the face's window and each pair
//!   of patches is compared by its control points ([`same_spline`]). This is exact and costs a
//!   few knot insertions.
//! - Otherwise the face's own Bézier patches are halved until each is proven within the
//!   tolerance of the mate's surface by a bound over the whole patch, or one patch's middle, in
//!   the face, is found off it, or a fixed amount of work runs out ([`certify`]).
//!
//! Neither accepts on samples: a sample can only prove two surfaces apart.

use super::super::domain::{Domain, Trim, UvMap};
use crate::{
    Result,
    ctx::Ctx,
    geom::{Bezier, Curve, Surface, bernstein::Net, bezier_runs},
    math::{Point3, Vec2, Vec3},
    tol,
};

/// Homogeneous coordinates: the point times the weight, then the weight.
type H = [f64; 4];

/// What [`lies_on`] proved of a face and a surface.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) enum Verdict {
    /// Every point of the face lies within [`tol::LINEAR`] of the surface.
    On,
    /// The face's point at these parameters, inside the face, lies farther than that from it.
    Off(Vec2),
    /// Neither, within the work allowed.
    Open,
}

/// Parameter `i` of `v`: 0 for u, 1 for v.
fn get(v: Vec2, i: usize) -> f64 {
    if i == 0 { v.x } else { v.y }
}

/// How many patches [`certify`] looks at before it gives up.
const CAP: usize = 1 << 13;

/// How far the window grows past the face's box each way, as a share of the box: the trims are
/// known by their polylines, which a curved trim bulges past between samples.
const MARGIN: f64 = 1.0 / 16.0;

/// Parameters within this share of a window's width are taken as one, where one of them is a
/// knot: a knot of one surface carried onto the other by a fitted map lands this near its twin.
const SNAP: f64 = 1e-9;

/// A face as [`lies_on`] reads it: its surface and trims, and its [`Domain`], built only where
/// the trims alone do not answer.
pub(super) struct Face<'a> {
    surface: &'a Surface,
    reversed: bool,
    loops: &'a [Vec<Trim>],
    dom: std::cell::OnceCell<Domain>,
}

/// An outline in the parameter plane: a box that holds it, and points of it to fit a map by.
struct Outline {
    lo: Vec2,
    hi: Vec2,
    points: Vec<Vec2>,
}

impl<'a> Face<'a> {
    pub(super) fn new(surface: &'a Surface, reversed: bool, loops: &'a [Vec<Trim>]) -> Face<'a> {
        Face {
            surface,
            reversed,
            loops,
            dom: std::cell::OnceCell::new(),
        }
    }

    pub(super) fn dom(&self) -> &Domain {
        self.dom
            .get_or_init(|| Domain::new(self.surface.clone(), self.reversed, self.loops.to_vec()))
    }

    /// The outline's box and points on it. Where every trim runs straight in the parameter
    /// plane, or along a spline there, the box is exact and the points are the vertices;
    /// otherwise both come from the domain's polylines.
    fn outline(&self) -> Outline {
        let mut lo = Vec2::new(f64::INFINITY, f64::INFINITY);
        let mut hi = -lo;
        let mut add = |p: Vec2| {
            lo = Vec2::new(lo.x.min(p.x), lo.y.min(p.y));
            hi = Vec2::new(hi.x.max(p.x), hi.y.max(p.y));
        };
        let mut vertices = Vec::new();
        let mut plain = true;
        for tr in self.loops.iter().flatten() {
            add(tr.uv0);
            add(tr.uv1);
            vertices.push(tr.uv0);
            match &tr.map {
                UvMap::Affine { .. } => {}
                UvMap::Spline(sp) => {
                    let bb = sp.bbox(tr.t0.min(tr.t1), tr.t0.max(tr.t1));
                    add(Vec2::new(bb.min.x, bb.min.y));
                    add(Vec2::new(bb.max.x, bb.max.y));
                }
                UvMap::Projected => plain = false,
            }
        }
        let corners = extremes(&vertices);
        if plain && corners.len() >= 3 {
            return Outline {
                lo,
                hi,
                points: corners,
            };
        }
        let dom = self.dom();
        let samples: Vec<Vec2> = dom.samples().iter().flatten().flatten().copied().collect();
        Outline {
            lo: dom.lo,
            hi: dom.hi,
            points: extremes(&samples),
        }
    }
}

/// The points of `pts` farthest out along u, v and the two diagonals, each once.
fn extremes(pts: &[Vec2]) -> Vec<Vec2> {
    let pick = |key: &dyn Fn(Vec2) -> f64| {
        pts.iter()
            .copied()
            .min_by(|&p, &q| key(p).total_cmp(&key(q)))
    };
    let mut out: Vec<Vec2> = Vec::new();
    for p in [
        pick(&|p| p.x),
        pick(&|p| -p.x),
        pick(&|p| p.y),
        pick(&|p| -p.y),
        pick(&|p| p.x + p.y),
        pick(&|p| p.x - p.y),
        pick(&|p| -p.x - p.y),
        pick(&|p| p.y - p.x),
    ]
    .into_iter()
    .flatten()
    {
        if !out.iter().any(|q| q.x == p.x && q.y == p.y) {
            out.push(p);
        }
    }
    out
}

/// Whether `face` lies on `b`.
pub(super) fn lies_on(ctx: &Ctx, face: &Face, b: &Surface) -> Result<Verdict> {
    let outline = face.outline();
    let Some(window) = window(face.surface, &outline) else {
        return Ok(Verdict::Open);
    };
    if same_spline(face.surface, &outline, window, b) {
        return Ok(Verdict::On);
    }
    certify(ctx, face, window, b)
}

/// The face's parameter box, grown by [`MARGIN`] and cut to its surface's domain, where the
/// surface has a spline form.
fn window(surface: &Surface, outline: &Outline) -> Option<(Vec2, Vec2)> {
    let (lo, hi) = (outline.lo, outline.hi);
    if !(lo.x <= hi.x && lo.y <= hi.y) {
        return None;
    }
    let pad = (hi - lo) * MARGIN;
    let grown = (lo - pad, hi + pad);
    let s = Spline::of(surface, grown)?;
    let (u, v) = (s.domain(0), s.domain(1));
    let clamped = (
        Vec2::new(grown.0.x.max(u.0), grown.0.y.max(v.0)),
        Vec2::new(grown.1.x.min(u.1), grown.1.y.min(v.1)),
    );
    // The face lies in its surface's domain, to the rounding of its polylines.
    let slack = |a: (f64, f64)| SNAP * (a.1 - a.0).abs().max(1.0);
    (lo.x >= u.0 - slack(u)
        && hi.x <= u.1 + slack(u)
        && lo.y >= v.0 - slack(v)
        && hi.y <= v.1 + slack(v)
        && clamped.0.x < clamped.1.x
        && clamped.0.y < clamped.1.y)
        .then_some(clamped)
}

/// A rational tensor-product B-spline in homogeneous coordinates, rows along u.
struct Spline {
    deg: [usize; 2],
    knots: [Vec<f64>; 2],
    n: [usize; 2],
    net: Vec<H>,
    /// How many rounded steps of convex combination made the net from the surface's own.
    steps: usize,
}

impl Spline {
    /// The surface as a rational B-spline with its own parameters over `window`, where it has
    /// one: a spline surface as it is, and a spline's extrusion with its line of degree one along
    /// v from the window's ends.
    fn of(s: &Surface, window: (Vec2, Vec2)) -> Option<Spline> {
        let hom = |p: Point3, w: f64| [p.x * w, p.y * w, p.z * w, w];
        match s {
            Surface::Nurbs(n) => {
                let (du, dv) = n.degrees();
                let (ku, kv) = n.knots();
                let (nu, nv) = n.counts();
                let w = n.weights();
                let net = n
                    .control_points()
                    .iter()
                    .enumerate()
                    .map(|(i, &p)| hom(p, w.map_or(1.0, |w| w[i])))
                    .collect();
                Some(Spline {
                    deg: [du, dv],
                    knots: [ku.to_vec(), kv.to_vec()],
                    n: [nu, nv],
                    net,
                    steps: 0,
                })
            }
            Surface::Extrusion(e) => {
                let (p, knots, ctrl, weights): (usize, &[f64], &[Point3], Option<&[f64]>) =
                    match &e.curve {
                        Curve::Nurbs(c) => (c.degree(), c.knots(), c.control_points(), c.weights()),
                        Curve::BSpline(c) if !c.is_periodic() => {
                            (c.degree(), c.knots(), c.control_points(), None)
                        }
                        _ => return None,
                    };
                let (v0, v1) = (window.0.y, window.1.y);
                if !(v0 < v1 && v0.is_finite() && v1.is_finite()) {
                    return None;
                }
                let net = ctrl
                    .iter()
                    .enumerate()
                    .flat_map(|(i, &c)| {
                        let w = weights.map_or(1.0, |w| w[i]);
                        [v0, v1].map(|v| hom(c + e.dir * v, w))
                    })
                    .collect();
                Some(Spline {
                    deg: [p, 1],
                    knots: [knots.to_vec(), vec![v0, v0, v1, v1]],
                    n: [ctrl.len(), 2],
                    net,
                    steps: 1,
                })
            }
            _ => None,
        }
    }

    fn domain(&self, axis: usize) -> (f64, f64) {
        let (k, p) = (&self.knots[axis], self.deg[axis]);
        (k[p], k[k.len() - 1 - p])
    }

    /// The knots strictly between `lo` and `hi`, each once.
    fn knots_inside(&self, axis: usize, lo: f64, hi: f64) -> Vec<f64> {
        let mut out: Vec<f64> = self.knots[axis]
            .iter()
            .copied()
            .filter(|&k| k > lo && k < hi)
            .collect();
        out.dedup();
        out
    }

    /// The Bézier patches between the splits along u, `us`, and along v, `vs`, which hold every
    /// knot strictly inside their range: rows along u of `deg[1] + 1` points, by u run then v
    /// run. Also the most knots inserted along one line, each a rounded step.
    fn patches(&self, us: &[f64], vs: &[f64]) -> Option<(Vec<Vec<H>>, usize)> {
        let [du, dv] = self.deg;
        let [nu, nv] = self.n;
        let mut steps = 0;
        // Along u in each column, then along v in each row of each run.
        let mut columns = Vec::with_capacity(nv);
        for j in 0..nv {
            let col: Vec<H> = (0..nu).map(|i| self.net[i * nv + j]).collect();
            let (runs, k) = bezier_runs(du, &self.knots[0], &col, us)?;
            steps = steps.max(k);
            columns.push(runs);
        }
        let mut out = vec![vec![[0.0; 4]; (du + 1) * (dv + 1)]; (us.len() - 1) * (vs.len() - 1)];
        let mut across = 0;
        for a in 0..us.len() - 1 {
            for r in 0..=du {
                let row: Vec<H> = columns.iter().map(|c| c[a][r]).collect();
                let (runs, k) = bezier_runs(dv, &self.knots[1], &row, vs)?;
                across = across.max(k);
                for (b, run) in runs.into_iter().enumerate() {
                    out[a * (vs.len() - 1) + b][r * (dv + 1)..(r + 1) * (dv + 1)]
                        .copy_from_slice(&run);
                }
            }
        }
        Some((out, self.steps + steps + across))
    }
}

/// How `b`'s parameters follow `a`'s: for each of `a`'s, the one of `b`'s it gives and the map
/// `b = offset + scale · a`.
#[derive(Clone, Copy, Debug)]
struct Map {
    ax: [(usize, f64, f64); 2],
}

impl Map {
    const SAME: Map = Map {
        ax: [(0, 0.0, 1.0), (1, 0.0, 1.0)],
    };

    fn b_of(self, i: usize, a: f64) -> f64 {
        let (_, off, scale) = self.ax[i];
        if scale == 1.0 && off == 0.0 {
            a
        } else {
            off + scale * a
        }
    }

    fn a_of(self, i: usize, b: f64) -> f64 {
        let (_, off, scale) = self.ax[i];
        if scale == 1.0 && off == 0.0 {
            b
        } else {
            (b - off) / scale
        }
    }
}

/// The affine map from the face's parameters to `b`'s that puts its points on `b`, where one
/// fits: its own parameters where they do, and otherwise a fit to the feet on `b` of the points
/// of its outline. Only a guess: [`same_spline`] proves what it finds.
fn fit(a: &Surface, outline: &Outline, b: &Surface) -> Option<Map> {
    let uvs = &outline.points;
    let near = |p: Point3, q: Point3| p.dist(q) <= 1e-6 * (1.0 + p.max_abs());
    let points: Vec<(Vec2, Point3)> = uvs.iter().map(|&uv| (uv, a.eval(uv.x, uv.y))).collect();
    if points.iter().all(|&(uv, p)| near(p, b.eval(uv.x, uv.y))) {
        return Some(Map::SAME);
    }
    let pairs: Vec<(Vec2, Vec2)> = points
        .iter()
        .filter_map(|&(uv, p)| {
            let q = b.point_within(p, 1e-6 * (1.0 + p.max_abs()))?;
            near(p, b.eval(q.x, q.y)).then_some((uv, q))
        })
        .collect();
    if pairs.len() < 3 {
        return None;
    }
    // Least squares for b = M a + t, one row of M at a time, by the normal equations about the
    // centroid.
    let n = pairs.len() as f64;
    let ca = pairs.iter().fold(Vec2::ZERO, |s, p| s + p.0) * (1.0 / n);
    let cb = pairs.iter().fold(Vec2::ZERO, |s, p| s + p.1) * (1.0 / n);
    let (mut sxx, mut sxy, mut syy) = (0.0, 0.0, 0.0);
    let mut sb = [[0.0; 2]; 2];
    for &(pa, pb) in &pairs {
        let (x, y) = (pa.x - ca.x, pa.y - ca.y);
        sxx += x * x;
        sxy += x * y;
        syy += y * y;
        for (j, d) in [pb.x - cb.x, pb.y - cb.y].into_iter().enumerate() {
            sb[j][0] += x * d;
            sb[j][1] += y * d;
        }
    }
    let det = sxx * syy - sxy * sxy;
    if det.is_nan() || det.abs() <= 1e-24 * (sxx * syy).max(f64::MIN_POSITIVE) {
        return None;
    }
    let m: [[f64; 2]; 2] = std::array::from_fn(|j| {
        [
            (sb[j][0] * syy - sb[j][1] * sxy) / det,
            (sb[j][1] * sxx - sb[j][0] * sxy) / det,
        ]
    });
    let swap = m[0][1].abs() + m[1][0].abs() > m[0][0].abs() + m[1][1].abs();
    let mut ax = [(0, 0.0, 0.0); 2];
    for (i, slot) in ax.iter_mut().enumerate() {
        let j = if swap { 1 - i } else { i };
        let scale = m[j][i];
        if !(scale.is_finite() && scale != 0.0) {
            return None;
        }
        let off = pairs
            .iter()
            .map(|&(pa, pb)| get(pb, j) - scale * get(pa, i))
            .sum::<f64>()
            / n;
        *slot = (j, off, scale);
    }
    Some(Map { ax })
}

/// One split of a window along one of `a`'s parameters and its twin along `b`'s, each marked
/// where it is a knot (or domain end) of its own surface.
#[derive(Clone, Copy, Debug)]
struct Split {
    a: f64,
    b: f64,
    a_own: bool,
    b_own: bool,
}

/// The splits along `a`'s parameter `i` over `a_win`: its ends, `a`'s knots inside, and `b`'s
/// knots inside its image, each with its twin, merged where [`SNAP`] takes two as one. `None`
/// where they do not run the same order on both.
fn splits(sa: &Spline, sb: &Spline, map: &Map, i: usize, a_win: (f64, f64)) -> Option<Vec<Split>> {
    let j = map.ax[i].0;
    let b_ends = (map.b_of(i, a_win.0), map.b_of(i, a_win.1));
    let b_win = (b_ends.0.min(b_ends.1), b_ends.0.max(b_ends.1));
    let snap_a = SNAP * (a_win.1 - a_win.0);
    let snap_b = SNAP * (b_win.1 - b_win.0);
    let mut own_a = sa.knots_inside(i, a_win.0 - snap_a, a_win.1 + snap_a);
    own_a.extend([sa.domain(i).0, sa.domain(i).1]);
    let mut own_b = sb.knots_inside(j, b_win.0 - snap_b, b_win.1 + snap_b);
    own_b.extend([sb.domain(j).0, sb.domain(j).1]);
    let nearest = |x: f64, own: &[f64], snap: f64| {
        own.iter()
            .copied()
            .filter(|&k| (k - x).abs() <= snap)
            .min_by(|p, q| (p - x).abs().total_cmp(&(q - x).abs()))
    };
    let mut all: Vec<Split> = Vec::new();
    let mut add = |a: f64, b: f64, a_own: bool, b_own: bool| {
        let (a, a_own) = match nearest(a, &own_a, snap_a) {
            Some(k) if !a_own => (k, true),
            _ => (a, a_own),
        };
        let (b, b_own) = match nearest(b, &own_b, snap_b) {
            Some(k) if !b_own => (k, true),
            _ => (b, b_own),
        };
        all.push(Split { a, b, a_own, b_own });
    };
    add(a_win.0, b_ends.0, false, false);
    add(a_win.1, b_ends.1, false, false);
    for k in sa.knots_inside(i, a_win.0, a_win.1) {
        add(k, map.b_of(i, k), true, false);
    }
    for k in sb.knots_inside(j, b_win.0, b_win.1) {
        add(map.a_of(i, k), k, false, true);
    }
    all.sort_by(|p, q| p.a.total_cmp(&q.a));
    let mut out: Vec<Split> = Vec::with_capacity(all.len());
    for s in all {
        if let Some(last) = out.last_mut()
            && (last.a == s.a || last.b == s.b)
        {
            // One split seen from both sides: keep each surface's own value.
            if (last.a_own && s.a_own && last.a != s.a) || (last.b_own && s.b_own && last.b != s.b)
            {
                return None;
            }
            if s.a_own {
                last.a = s.a;
                last.a_own = true;
            }
            if s.b_own {
                last.b = s.b;
                last.b_own = true;
            }
            continue;
        }
        out.push(s);
    }
    let rising = map.ax[i].2 > 0.0;
    let ordered = out.windows(2).all(|w| {
        w[0].a < w[1].a
            && if rising {
                w[0].b < w[1].b
            } else {
                w[0].b > w[1].b
            }
    });
    let (da, db) = (sa.domain(i), sb.domain(j));
    let inside = out
        .iter()
        .all(|s| s.a >= da.0 && s.a <= da.1 && s.b >= db.0 && s.b <= db.1);
    (ordered && inside && out.len() >= 2).then_some(out)
}

/// Whether the face lies on `b` because both are one spline surface over the face's window,
/// written perhaps with other knots and with parameters mapped affinely, reversed or swapped.
///
/// Both are cut into Bézier patches at the knots of either and at the window's ends, each by
/// knot insertion (W. Boehm, "Inserting new knots into B-spline curves", CAD 12, 1980; Piegl and
/// Tiller, §5.2), and the patches of `b` turned to `a`'s parameters and raised to `a`'s degrees
/// where theirs are lower (Piegl and Tiller, §5.5). A pair of patches over the same unit square
/// whose control points lie within `d` of each other, and whose weights are in ratios within
/// `1 + ρ` of one another, lie within `d + ρ·r` of each other at every parameter, `r` the
/// reach of `a`'s control points from their box's centre: both patches are convex combinations
/// of their control points by the Bernstein functions times the weights, and those two sets of
/// coefficients differ by `ρ` in all. The rounding of every step is added to `d` and `ρ`.
fn same_spline(a: &Surface, outline: &Outline, window: (Vec2, Vec2), b: &Surface) -> bool {
    let Some(sa) = Spline::of(a, window) else {
        return false;
    };
    if !matches!(b, Surface::Nurbs(_) | Surface::Extrusion(_)) {
        return false;
    }
    let Some(map) = fit(a, outline, b) else {
        return false;
    };
    // `b`'s window, cut to its domain, and `a`'s window cut to what that maps back from.
    let mut b_lo = [0.0; 2];
    let mut b_hi = [0.0; 2];
    for i in 0..2 {
        let (j, _, _) = map.ax[i];
        let (p, q) = (map.b_of(i, get(window.0, i)), map.b_of(i, get(window.1, i)));
        b_lo[j] = p.min(q);
        b_hi[j] = p.max(q);
    }
    let b_box = (Vec2::new(b_lo[0], b_lo[1]), Vec2::new(b_hi[0], b_hi[1]));
    let Some(sb) = Spline::of(b, b_box) else {
        return false;
    };
    let mut a_win = [(0.0, 0.0); 2];
    for (i, w) in a_win.iter_mut().enumerate() {
        let j = map.ax[i].0;
        let (d0, d1) = sb.domain(j);
        let (p, q) = (map.a_of(i, b_lo[j].max(d0)), map.a_of(i, b_hi[j].min(d1)));
        let (lo, hi) = (
            p.min(q).max(get(window.0, i)),
            p.max(q).min(get(window.1, i)),
        );
        // The face itself must lie inside what both surfaces cover.
        let (f0, f1) = (get(outline.lo, i), get(outline.hi, i));
        let slack = SNAP * (get(window.1, i) - get(window.0, i));
        if !(lo <= f0 + slack && hi >= f1 - slack && lo < hi) {
            return false;
        }
        *w = (lo, hi);
    }
    let (Some(su), Some(sv)) = (
        splits(&sa, &sb, &map, 0, a_win[0]),
        splits(&sa, &sb, &map, 1, a_win[1]),
    ) else {
        return false;
    };
    let cuts = |s: &[Split], on_a: bool| -> Vec<f64> {
        let mut v: Vec<f64> = s.iter().map(|s| if on_a { s.a } else { s.b }).collect();
        v.sort_by(f64::total_cmp);
        v
    };
    let (Some((pa, steps_a)), Some((pb, steps_b))) =
        (sa.patches(&cuts(&su, true), &cuts(&sv, true)), {
            // `b`'s own splits by its own parameter.
            let mut by_b: [Vec<f64>; 2] = [Vec::new(), Vec::new()];
            by_b[map.ax[0].0] = cuts(&su, false);
            by_b[map.ax[1].0] = cuts(&sv, false);
            sb.patches(&by_b[0], &by_b[1])
        })
    else {
        return false;
    };
    let (nu, nv) = (su.len() - 1, sv.len() - 1);
    let b_runs = |j: usize| if map.ax[0].0 == j { nu } else { nv };
    let [bdu, bdv] = sb.deg;
    let (b_rows, b_cols) = (bdu + 1, bdv + 1);
    for iu in 0..nu {
        for iv in 0..nv {
            // The patch of `b` over the same piece, by `b`'s own run along each of its parameters.
            let idx =
                |i: usize, run: usize, n: usize| if map.ax[i].2 > 0.0 { run } else { n - 1 - run };
            let mut at = [0; 2];
            at[map.ax[0].0] = idx(0, iu, nu);
            at[map.ax[1].0] = idx(1, iv, nv);
            let bnet = &pb[at[0] * b_runs(1) + at[1]];
            // Turned to `a`'s parameters: `a`'s u along `b`'s parameter `map.ax[0].0`.
            let len = [sb.deg[map.ax[0].0] + 1, sb.deg[map.ax[1].0] + 1];
            let turned: Vec<H> = (0..len[0])
                .flat_map(|r| (0..len[1]).map(move |c| (r, c)))
                .map(|(r, c)| {
                    let k0 = if map.ax[0].2 > 0.0 { r } else { len[0] - 1 - r };
                    let k1 = if map.ax[1].2 > 0.0 { c } else { len[1] - 1 - c };
                    let mut k = [0; 2];
                    k[map.ax[0].0] = k0;
                    k[map.ax[1].0] = k1;
                    bnet[k[0] * b_cols + k[1]]
                })
                .collect();
            debug_assert_eq!(turned.len(), b_rows * b_cols);
            let anet = &pa[iu * nv + iv];
            let shape = [sa.deg[0] + 1, sa.deg[1] + 1];
            let (anet, ra) = raised(anet.clone(), shape, len);
            let (bnet, rb) = raised(turned, len, shape);
            let steps = steps_a.max(steps_b) + ra.max(rb);
            let d = gap(&anet, &bnet, steps);
            if d.is_nan() || d > tol::LINEAR {
                return false;
            }
        }
    }
    true
}

/// A Bézier net of `shape` control points along u and v, raised in degree along each to at least
/// `other`'s, and how many raisings it took (Piegl and Tiller, eq. 5.36).
fn raised(mut net: Vec<H>, shape: [usize; 2], other: [usize; 2]) -> (Vec<H>, usize) {
    let [mut rows, mut cols] = shape;
    let mut steps = 0;
    while rows < other[0] {
        let p = rows - 1;
        let mut out = vec![[0.0; 4]; (rows + 1) * cols];
        for c in 0..cols {
            for i in 0..=rows {
                let a = i as f64 / (p + 1) as f64;
                let prev = if i > 0 {
                    net[(i - 1) * cols + c]
                } else {
                    [0.0; 4]
                };
                let here = if i <= p { net[i * cols + c] } else { [0.0; 4] };
                out[i * cols + c] = std::array::from_fn(|k| a * prev[k] + (1.0 - a) * here[k]);
            }
        }
        net = out;
        rows += 1;
        steps += 1;
    }
    while cols < other[1] {
        let q = cols - 1;
        let mut out = vec![[0.0; 4]; rows * (cols + 1)];
        for r in 0..rows {
            for j in 0..=cols {
                let a = j as f64 / (q + 1) as f64;
                let prev = if j > 0 {
                    net[r * cols + j - 1]
                } else {
                    [0.0; 4]
                };
                let here = if j <= q { net[r * cols + j] } else { [0.0; 4] };
                out[r * (cols + 1) + j] =
                    std::array::from_fn(|k| a * prev[k] + (1.0 - a) * here[k]);
            }
        }
        net = out;
        cols += 1;
        steps += 1;
    }
    (net, steps)
}

/// A bound on how far apart two Bézier patches of the same degrees lie at equal parameters, from
/// their homogeneous control points, each made from exact ones by at most `steps` rounded convex
/// combinations; infinite where they differ in shape or a weight is not positive. See
/// [`same_spline`].
fn gap(a: &[H], b: &[H], steps: usize) -> f64 {
    if a.len() != b.len() {
        return f64::INFINITY;
    }
    let eps = f64::EPSILON;
    let (mut big, mut w_min, mut p_max) = (0.0f64, f64::INFINITY, 0.0f64);
    let (mut r_min, mut r_max, mut d) = (f64::INFINITY, 0.0f64, 0.0f64);
    let point = |h: &H| Vec3::new(h[0] / h[3], h[1] / h[3], h[2] / h[3]);
    let mut box_lo = Vec3::new(f64::INFINITY, f64::INFINITY, f64::INFINITY);
    let mut box_hi = -box_lo;
    for (x, y) in a.iter().zip(b) {
        if !(x[3] > 0.0 && y[3] > 0.0) {
            return f64::INFINITY;
        }
        for k in 0..4 {
            big = big.max(x[k].abs()).max(y[k].abs());
        }
        w_min = w_min.min(x[3]).min(y[3]);
        let r = x[3] / y[3];
        r_min = r_min.min(r);
        r_max = r_max.max(r);
        let (p, q) = (point(x), point(y));
        p_max = p_max.max(p.max_abs()).max(q.max_abs());
        d = d.max(p.dist(q));
        box_lo = Vec3::new(box_lo.x.min(p.x), box_lo.y.min(p.y), box_lo.z.min(p.z));
        box_hi = Vec3::new(box_hi.x.max(p.x), box_hi.y.max(p.y), box_hi.z.max(p.z));
    }
    let centre = (box_lo + box_hi) * 0.5;
    let reach = a.iter().map(|x| point(x).dist(centre)).fold(0.0, f64::max);
    // Each rounded convex combination moves a coordinate by at most a few units of the last
    // place of the largest; a weight's error shifts the point by that over the weight.
    let e_h = 8.0 * eps * big * (steps + 2) as f64;
    let eta = e_h / w_min;
    if eta >= 0.25 {
        return f64::INFINITY;
    }
    let e_p = e_h * (1.0 + p_max) / w_min + 4.0 * eps * p_max;
    let rho = r_max / r_min * ((1.0 + eta) / (1.0 - eta)).powi(2) - 1.0;
    let rho = rho.max(0.0) * (1.0 + 8.0 * eps);
    (d + 2.0 * e_p + rho * (reach + e_p) + 16.0 * eps * (d + reach + p_max)) * (1.0 + 8.0 * eps)
}

/// How a patch is bounded against the mate's surface.
enum Bound<'a> {
    /// The signed distance to a plane, which is linear in the point.
    Plane { origin: Point3, normal: Vec3 },
    /// The distance to a sphere, or to a cylinder about `axis`, through the square of the
    /// distance from the centre or the axis, which is quadratic in the point.
    Round {
        origin: Point3,
        axis: Option<Vec3>,
        radius: f64,
    },
    /// Any other surface, through a ball about the patch's middle and a point of the surface
    /// near that middle.
    Ball(&'a Surface),
}

impl Bound<'_> {
    fn of(b: &Surface) -> Bound<'_> {
        match b {
            Surface::Plane(p) => Bound::Plane {
                origin: p.frame.origin,
                normal: p.frame.z,
            },
            Surface::Sphere(s) if s.radius > 0.0 => Bound::Round {
                origin: s.frame.origin,
                axis: None,
                radius: s.radius,
            },
            Surface::Cylinder(c) if c.radius > 0.0 => Bound::Round {
                origin: c.frame.origin,
                axis: Some(c.frame.z),
                radius: c.radius,
            },
            other => Bound::Ball(other),
        }
    }

    /// Whether every point of the patch lies within `limit` of the surface, its net made from
    /// exact ones by at most `steps` rounded convex combinations.
    fn holds(&self, bz: &Bezier, steps: usize, limit: f64) -> bool {
        let net = bz.points();
        if net.iter().any(|h| h[3].is_nan() || h[3] <= 0.0) {
            return false;
        }
        let eps = f64::EPSILON;
        let big = net
            .iter()
            .flat_map(|h| h.iter().map(|x| x.abs()))
            .fold(0.0, f64::max);
        let w_min = net.iter().map(|h| h[3]).fold(f64::INFINITY, f64::min);
        let point = |h: &H| Vec3::new(h[0] / h[3], h[1] / h[3], h[2] / h[3]);
        let p_max = net.iter().map(|h| point(h).max_abs()).fold(0.0, f64::max);
        let e_h = 8.0 * eps * big * (steps + 2) as f64;
        // How far a point of the exact net may lie from the computed one.
        let e_p = e_h * (1.0 + p_max) / w_min + 4.0 * eps * p_max;
        match *self {
            Bound::Plane { origin, normal } => {
                // The patch lies in the hull of its control points, and the distance to the
                // plane is linear, so it is greatest at one of them.
                let far = net
                    .iter()
                    .map(|h| (point(h) - origin).dot(normal).abs())
                    .fold(0.0, f64::max);
                far + e_p + 8.0 * eps * (p_max + origin.max_abs()) <= limit
            }
            Bound::Round {
                origin,
                axis,
                radius,
            } => {
                // `n = |X − o·w|² − ((X − o·w)·axis)² − r²·w²`, a polynomial in Bernstein form
                // over the patch: the squared distance from the centre or the axis, less r²,
                // times w². With ρ that distance, |ρ − r| = |ρ² − r²| / (ρ + r) ≤ |n| / (w²·r).
                let (rows, cols) = bz.shape();
                let comp = |f: &dyn Fn(&H) -> f64| Net {
                    rows,
                    cols,
                    c: net.iter().map(f).collect(),
                };
                let x: [Net; 3] = std::array::from_fn(|k| comp(&|h| h[k] - origin[k] * h[3]));
                let w = comp(&|h| h[3]);
                let ww = w.times(&w);
                let mut n = x[0]
                    .times(&x[0])
                    .plus(&x[1].times(&x[1]))
                    .plus(&x[2].times(&x[2]))
                    .minus(&ww.scaled(radius * radius));
                if let Some(a) = axis {
                    let along = x[0]
                        .scaled(a.x)
                        .plus(&x[1].scaled(a.y))
                        .plus(&x[2].scaled(a.z));
                    n = n.minus(&along.times(&along));
                }
                let (lo, hi) = n.range();
                let (w2_min, _) = ww.range();
                if w2_min.is_nan() || w2_min <= 0.0 {
                    return false;
                }
                // The products' rounding, and the effect of the net's own error, on `n`.
                let s = net
                    .iter()
                    .map(|h| (point(h) - origin).norm() * h[3] + radius * h[3])
                    .fold(0.0, f64::max);
                let terms = (rows * cols) as f64;
                let err = 64.0 * eps * s * s * terms
                    + 4.0 * s * (e_h * (1.0 + origin.max_abs() + radius));
                let bound = (lo.abs().max(hi.abs()) + err) / (w2_min * radius) * (1.0 + 16.0 * eps);
                bound <= limit
            }
            Bound::Ball(b) => {
                let [mid, _, _] = bz.at(0.5, 0.5);
                if mid[3].is_nan() || mid[3] <= 0.0 {
                    return false;
                }
                let c = point(&mid);
                let reach = net.iter().map(|h| point(h).dist(c)).fold(0.0, f64::max) + e_p;
                if reach >= limit {
                    return false;
                }
                let Some(uv) = b.point_within(c, limit - reach) else {
                    return false;
                };
                let d = b.eval(uv.x, uv.y).dist(c);
                (d + reach + 16.0 * eps * (p_max + d)) * (1.0 + 8.0 * eps) <= limit
            }
        }
    }
}

/// Whether the face lies on `b`, by halving its Bézier patches over the window until each is
/// bounded within the tolerance of `b` ([`Bound`]), set aside as clear of the face, or has its
/// middle inside the face and off `b`; [`Verdict::Open`] once [`CAP`] patches have been looked at.
fn certify(ctx: &Ctx, face: &Face, window: (Vec2, Vec2), b: &Surface) -> Result<Verdict> {
    let dom = face.dom();
    let Some(sa) = Spline::of(&dom.surface, window) else {
        return Ok(Verdict::Open);
    };
    let cuts = |i: usize| {
        let mut v = vec![get(window.0, i)];
        v.extend(sa.knots_inside(i, get(window.0, i), get(window.1, i)));
        v.push(get(window.1, i));
        v
    };
    let (us, vs) = (cuts(0), cuts(1));
    let Some((nets, steps)) = sa.patches(&us, &vs) else {
        return Ok(Verdict::Open);
    };
    let (rows, cols) = (sa.deg[0] + 1, sa.deg[1] + 1);
    // Widest first, so that a middle inside the face and off `b` is found before the work
    // goes into the thin patches along the face's outline.
    let mut queue: std::collections::VecDeque<(Bezier, usize)> = Default::default();
    for (k, net) in nets.into_iter().enumerate() {
        let (iu, iv) = (k / (vs.len() - 1), k % (vs.len() - 1));
        let lo = Vec2::new(us[iu], vs[iv]);
        let hi = Vec2::new(us[iu + 1], vs[iv + 1]);
        queue.push_back((Bezier::from_net(lo, hi, rows, cols, net), steps));
    }
    let bound = Bound::of(b);
    let mut looked = 0;
    while let Some((bz, depth)) = queue.pop_front() {
        looked += 1;
        if looked > CAP {
            return Ok(Verdict::Open);
        }
        if looked % 64 == 0 {
            ctx.poll()?;
        }
        let mid = (bz.lo + bz.hi) * 0.5;
        let (winding, clear) = dom.winding_clear(mid);
        if winding == 0 && clear >= (bz.hi - bz.lo).norm() * 0.5 {
            continue;
        }
        if bound.holds(&bz, depth, tol::LINEAR) {
            continue;
        }
        if winding != 0 {
            let p = dom.surface.eval(mid.x, mid.y);
            if b.point_within(p, tol::LINEAR).is_none() {
                return Ok(Verdict::Off(mid));
            }
        }
        let [first, second] = bz.halves(bz.longer_in_u());
        queue.push_back((first, depth + 1));
        queue.push_back((second, depth + 1));
    }
    Ok(Verdict::On)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        boolean::domain::{Trim, UvMap},
        geom::{Cylinder, NurbsSurface, Plane, Sphere, octant},
        math::Frame,
    };
    use std::f64::consts::FRAC_1_SQRT_2;

    /// A face's surface and trims.
    struct Owned {
        surface: Surface,
        loops: Vec<Vec<Trim>>,
    }

    impl Owned {
        fn face(&self) -> Face<'_> {
            Face::new(&self.surface, false, &self.loops)
        }
    }

    /// The rectangle `lo..hi` of `surface`'s parameters as a face, its trims drawn in the
    /// parameter plane alone.
    fn rect(surface: &Surface, lo: Vec2, hi: Vec2) -> Owned {
        let corners = [lo, Vec2::new(hi.x, lo.y), hi, Vec2::new(lo.x, hi.y)];
        let trims = (0..4)
            .map(|i| {
                let (a, b) = (corners[i], corners[(i + 1) % 4]);
                Trim {
                    piece: i,
                    forward: true,
                    curve: None,
                    pole: Vec3::new(0.0, 0.0, -100.0),
                    t0: 0.0,
                    t1: 1.0,
                    map: UvMap::Affine {
                        origin: a,
                        dir: b - a,
                    },
                    uv0: a,
                    uv1: b,
                    v0: i,
                    v1: (i + 1) % 4,
                }
            })
            .collect();
        Owned {
            surface: surface.clone(),
            loops: vec![trims],
        }
    }

    /// A surface's parts: degrees, knots, control points row by row along u, and weights.
    #[derive(Clone)]
    struct Parts {
        deg: (usize, usize),
        ku: Vec<f64>,
        kv: Vec<f64>,
        n: (usize, usize),
        ctrl: Vec<Point3>,
        w: Vec<f64>,
    }

    impl Parts {
        fn surface(&self) -> Surface {
            let s = NurbsSurface::new(
                self.deg,
                (self.ku.clone(), self.kv.clone()),
                self.n,
                self.ctrl.clone(),
                Some(self.w.clone()),
            )
            .unwrap();
            Surface::Nurbs(Box::new(s))
        }

        /// The same surface with u and v swapped.
        fn swapped(&self) -> Parts {
            let (nu, nv) = self.n;
            let at = |i: usize, j: usize| i * nv + j;
            Parts {
                deg: (self.deg.1, self.deg.0),
                ku: self.kv.clone(),
                kv: self.ku.clone(),
                n: (nv, nu),
                ctrl: (0..nv)
                    .flat_map(|j| (0..nu).map(move |i| (i, j)))
                    .map(|(i, j)| self.ctrl[at(i, j)])
                    .collect(),
                w: (0..nv)
                    .flat_map(|j| (0..nu).map(move |i| (i, j)))
                    .map(|(i, j)| self.w[at(i, j)])
                    .collect(),
            }
        }

        /// The same surface with u run backwards over `a + b − u`, its domain `a..b`.
        fn reversed(&self) -> Parts {
            let (nu, nv) = self.n;
            let (a, b) = (self.ku[0], self.ku[self.ku.len() - 1]);
            let mut out = self.clone();
            out.ku = self.ku.iter().rev().map(|&k| a + b - k).collect();
            for i in 0..nu {
                for j in 0..nv {
                    out.ctrl[i * nv + j] = self.ctrl[(nu - 1 - i) * nv + j];
                    out.w[i * nv + j] = self.w[(nu - 1 - i) * nv + j];
                }
            }
            out
        }

        /// The same surface over `offset + scale·u`.
        fn mapped(&self, offset: f64, scale: f64) -> Parts {
            let mut out = self.clone();
            out.ku = self.ku.iter().map(|&k| offset + scale * k).collect();
            out
        }

        /// The same surface with knot `t` inserted along u (Boehm, 1980), in homogeneous
        /// coordinates column by column.
        fn refined(&self, t: f64) -> Parts {
            let (nu, nv) = self.n;
            let p = self.deg.0;
            let k = (p..nu).rfind(|&k| self.ku[k] <= t).unwrap();
            let h = |i: usize, j: usize| {
                let (q, w) = (self.ctrl[i * nv + j], self.w[i * nv + j]);
                [q.x * w, q.y * w, q.z * w, w]
            };
            let mut ctrl = Vec::new();
            let mut w = Vec::new();
            for i in 0..=nu {
                for j in 0..nv {
                    let x: [f64; 4] = if i <= k - p {
                        h(i, j)
                    } else if i > k {
                        h(i - 1, j)
                    } else {
                        let a = (t - self.ku[i]) / (self.ku[i + p] - self.ku[i]);
                        let (q, r) = (h(i, j), h(i - 1, j));
                        std::array::from_fn(|c| a * q[c] + (1.0 - a) * r[c])
                    };
                    ctrl.push(Vec3::new(x[0] / x[3], x[1] / x[3], x[2] / x[3]));
                    w.push(x[3]);
                }
            }
            let mut ku = self.ku.clone();
            ku.insert(k + 1, t);
            Parts {
                ku,
                n: (nu + 1, nv),
                ctrl,
                w,
                ..self.clone()
            }
        }
    }

    /// A rational patch, quadratic along u and cubic along v, with a knot inside each.
    fn patch() -> Parts {
        let (nu, nv) = (4, 5);
        let ctrl = (0..nu)
            .flat_map(|i| (0..nv).map(move |j| (i, j)))
            .map(|(i, j)| {
                let (x, y) = (i as f64, j as f64);
                Vec3::new(x + 0.2 * y, y, 0.3 * x * x - 0.2 * x * y + 0.1 * y * y)
            })
            .collect();
        let w = (0..nu * nv).map(|k| 1.0 + 0.25 * (k % 3) as f64).collect();
        Parts {
            deg: (2, 3),
            ku: vec![0.0, 0.0, 0.0, 0.4, 1.0, 1.0, 1.0],
            kv: vec![0.0, 0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0, 1.0],
            n: (nu, nv),
            ctrl,
            w,
        }
    }

    fn on(face: &Owned, b: &Surface) -> Verdict {
        lies_on(&Ctx::NONE, &face.face(), b).unwrap()
    }

    fn exact(face: &Owned, b: &Surface) -> bool {
        let outline = face.face().outline();
        let window = window(&face.surface, &outline).unwrap();
        same_spline(&face.surface, &outline, window, b)
    }

    #[test]
    fn one_spline_written_differently_is_proven_by_its_patches() {
        let a = patch();
        let face = (Vec2::new(0.1, 0.2), Vec2::new(0.8, 0.9));
        let dom = rect(&a.surface(), face.0, face.1);
        // Another refinement, staggered windows, a reversal, a shift and scale, and a swap.
        let variants = [
            a.refined(0.7),
            a.refined(0.05).refined(0.05).refined(0.05),
            a.reversed(),
            a.mapped(3.0, 2.0),
            a.swapped(),
            a.refined(0.25).reversed().mapped(-1.0, 0.5).swapped(),
        ];
        for b in &variants {
            assert!(exact(&dom, &b.surface()));
            assert_eq!(on(&dom, &b.surface()), Verdict::On);
        }
        // From the other side, each window in its own parameters.
        let back = rect(
            &variants[3].surface(),
            Vec2::new(3.2, 0.2),
            Vec2::new(4.6, 0.9),
        );
        assert!(exact(&back, &a.surface()));
    }

    #[test]
    fn a_spline_moved_past_the_tolerance_is_not_the_same_one() {
        let a = patch();
        let dom = rect(&a.surface(), Vec2::new(0.1, 0.2), Vec2::new(0.8, 0.9));
        let mut b = a.reversed();
        // The control point shapes the middle of the face; its weight is at least 1, and those
        // of its neighbours at most 1.5, so the surface moves there by a good share of it.
        b.ctrl[2 * 5 + 2].z += 1e-5;
        assert!(!exact(&dom, &b.surface()));
        assert_ne!(on(&dom, &b.surface()), Verdict::On);
        // Rounding is not a difference.
        let mut c = a.swapped();
        c.ctrl[7].x += 1e-13;
        assert!(exact(&dom, &c.surface()));
    }

    #[test]
    fn patches_on_a_plane_cylinder_and_sphere_are_bounded_on_them() {
        let w = FRAC_1_SQRT_2;
        let r = 3.0;
        // A quarter of the cylinder of radius r round z, from z = −1 to 2: the rational
        // quadratic arc along u, a line along v.
        let arc = [(r, 0.0, 1.0), (r, r, w), (0.0, r, 1.0)];
        let quarter = Parts {
            deg: (2, 1),
            ku: vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            kv: vec![0.0, 0.0, 1.0, 1.0],
            n: (3, 2),
            ctrl: arc
                .iter()
                .flat_map(|&(x, y, _)| [Vec3::new(x, y, -1.0), Vec3::new(x, y, 2.0)])
                .collect(),
            w: arc.iter().flat_map(|&(_, _, w)| [w, w]).collect(),
        };
        let unit = (Vec2::new(0.0, 0.0), Vec2::new(1.0, 1.0));
        let inside = (Vec2::new(0.2, 0.1), Vec2::new(0.7, 0.8));
        let cylinder = Surface::Cylinder(Cylinder {
            frame: Frame::WORLD,
            radius: r,
        });
        for (lo, hi) in [unit, inside] {
            let dom = rect(&quarter.surface(), lo, hi);
            assert!(!exact(&dom, &cylinder));
            assert_eq!(on(&dom, &cylinder), Verdict::On);
            let wider = Surface::Cylinder(Cylinder {
                frame: Frame::WORLD,
                radius: r + 1e-6,
            });
            assert!(matches!(on(&dom, &wider), Verdict::Off(_)));
        }
        let ball = Surface::Sphere(Sphere {
            frame: Frame::WORLD,
            radius: 2.0,
        });
        let dom = rect(&octant(2.0), unit.0, unit.1);
        assert_eq!(on(&dom, &ball), Verdict::On);
        // A flat spline with knots inside, on the plane z = 1 and off one a hair above.
        let mut flat = patch().refined(0.7);
        for q in &mut flat.ctrl {
            q.z = 1.0;
        }
        let dom = rect(&flat.surface(), inside.0, inside.1);
        let plane = |z: f64| {
            Surface::Plane(Plane {
                frame: Frame::new(Vec3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap(),
            })
        };
        assert_eq!(on(&dom, &plane(1.0)), Verdict::On);
        assert!(matches!(on(&dom, &plane(1.0 + 2e-7)), Verdict::Off(_)));
    }
}
