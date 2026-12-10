//! How far about a pinch of a swept sheet an edge through it meets the sheet nowhere else.
//!
//! At a pinch the sheet's derivative drops to rank one and the sheet is a cross-cap (Whitney,
//! "The singularities of a smooth n-manifold in (2n−1)-space", Ann. of Math. 45, 1944): its two
//! branches leave along the kernel `k` and lie within the tolerance of each other over a
//! neighborhood, not a point, so a search that tells meetings apart by distance cannot settle
//! there. The neighborhood is cleared instead. Two parameters `a ≠ b` near the pinch `w` with one
//! point, their middle `w + μ` and `a − b = h·d`, satisfy, by Taylor's theorem along the segment
//! and from `w`,
//!
//! `S'(w)·d + S''(w)[μ, d] = O(|D³S|·r²)`,  r = max(|a − w|, |b − w|),
//!
//! whose left side, with `d = cos θ·k + sin θ·n`, is `[B C e]·(cos θ·μ, sin θ) + …` for
//! `B = S''[n, k]`, `C = S''[k, k]`, `e = S'·n`: invertible exactly when the pinch is a cross-cap.
//! So `sin θ` and `μ` are `O(r²)`, and both parameters lie in a cusp `|xₙ| ≤ c·|x|²` about the
//! kernel line. An edge leaving the pinch across that line meets it again nowhere within the
//! radius where its own bend keeps it out; nearer the pinch than where the sheet moves by the
//! tolerance, a meeting is the pinch itself. Norms of the symmetric derivatives are those of
//! their values on one vector (Banach, "Über homogene Polynome in (L²)", Studia Math. 7, 1938),
//! bounded over a region by the patches' difference nets.

use crate::{
    geom::{Bezier, NurbsSurface},
    math::{Point3, Vec2, Vec3},
    tol,
};

/// An edge of a face on the sheet, from the pinch: its parameters there, its first derivative
/// there along its own parameter, a bound on its second derivative, and how far from `end` the
/// edge lies once that derivative may have turned it back.
pub(super) struct Edge {
    pub end: Vec2,
    pub tangent: Vec2,
    pub bend: f64,
    pub clear: f64,
}

/// The pinch of `n` nearest `guess`, solved, and the radius about it in the parameters within
/// which `edge` meets no other sheet of `n`: a pair of places there, one on the edge, with one
/// point, is the pinch, within the tolerance of `vertex`. `None` where that is not proved.
pub(super) fn reach(
    n: &NurbsSurface,
    guess: Vec2,
    vertex: Point3,
    edge: &Edge,
) -> Option<(Vec2, f64, f64)> {
    if n.weights().is_some() {
        return None;
    }
    let w = solve(n, guess)?;
    let (at, su, sv) = n.d1(w.x, w.y);
    let [suu, suv, svv] = second(n, w)?;
    let k = kernel(su, sv)?;
    let nn = Vec2::new(-k.y, k.x);
    let d1 = |x: Vec2| su * x.x + sv * x.y;
    let d2 =
        |x: Vec2, y: Vec2| suu * (x.x * y.x) + suv * (x.x * y.y + x.y * y.x) + svv * (x.y * y.y);
    let (e, eps) = (d1(nn), d1(k).norm());
    let (b, c) = (d2(nn, k), d2(k, k));
    let k2 = (suu.norm2() + 2.0 * suv.norm2() + svv.norm2()).sqrt();
    let k2n = (d2(nn, nn).norm2() + d2(nn, k).norm2()).sqrt();
    let lam = least_singular([b, c, e]);
    if !(lam > 0.0) {
        return None;
    }
    let ((u0, u1), (v0, v1)) = n.domain();
    let span = (u1 - u0).hypot(v1 - v0);
    let off = at.dist(vertex);
    let w_end = edge.end.dist(w);
    let clear = edge.clear - w_end;
    let tau = edge.tangent.norm();
    if off >= tol::LINEAR || !(tau > 0.0) || !(clear > 0.0) {
        return None;
    }
    let sin = edge.tangent.dot(nn).abs() / tau;
    let bend = 4.0 * edge.bend / (tau * tau);
    // The edge's distance from the kernel line at |a − w| = x, from below: a place on it `t` from
    // its end, `x − |end − w| ≤ t ≤ x + |end − w|`, lies `t·sin` across from the end, which lies
    // `|(end − w)·n|` across from the line.
    let across = (edge.end - w).dot(nn).abs();
    let side = |x: f64| sin * (x - w_end) - across - bend * (x + w_end) * (x + w_end);
    let x0 =
        |rho: f64, k3: f64| (tol::LINEAR - off) / (e.norm() + eps + 0.5 * (k2 + k3 * rho) * rho);
    // The pairs are taken within `far` of the pinch, and the edge's place within `near` of it;
    // the far radius trades room for the pairs against the cusp's width, so each of a few is
    // proved and the one leaving the edge the most room kept.
    let mut best: Option<(f64, f64)> = None;
    let widest = (lam / k2n.max(f64::MIN_POSITIVE)).min(span);
    let top = lam / (0.5 * third(n, w, widest) + k2n);
    for j in 1..=6 {
        let far = (1.0 - 0.5_f64.powi(j)) * top.min(widest);
        let k3 = third(n, w, far);
        let Some(cusp) = Cusp::new(lam, eps, k2n, k3, far) else {
            continue;
        };
        let lo = x0(far, k3).min(far);
        // An edge place within `reach` of the pinch: inside, the far place of a pair is solved
        // from the near one, and either may be the edge's, `2|μ|` farther.
        let reach = [
            0.125 / cusp.bq - 2.0 * cusp.aq,
            sin / (2.0 * (bend + 4.0 * (cusp.bq + far * cusp.bs))),
            clear * (1.0 - f64::EPSILON),
            far,
        ]
        .into_iter()
        .fold(f64::INFINITY, f64::min);
        let near = reach - 2.0 * (cusp.aq + cusp.bq * far * far);
        let f = |x: f64| side(x) - cusp.at(cusp.far(x));
        let ok = near > 0.0 && lo < reach && f(lo) > 0.0 && f(reach) > 0.0;
        if ok && best.is_none_or(|(n0, _)| near > n0) {
            best = Some((near, far));
        }
    }
    best.map(|(near, far)| (w, near, far))
}

/// Where the two places of a pair within `rho` of the pinch with one point can lie: their middle
/// within `aq + bq·r²` of the pinch and their direction within `asn + bs·r²` of the kernel, both
/// a second pass that puts the first's bound on the middle back into its own terms.
struct Cusp {
    aq: f64,
    bq: f64,
    asn: f64,
    bs: f64,
    rho: f64,
}

impl Cusp {
    fn new(lam: f64, eps: f64, k2n: f64, k3: f64, rho: f64) -> Option<Cusp> {
        // [B C e + S''[μ, n]]·z = −cos θ·S'k − E with |E| ≤ K₃h²/24 + K₃|μ|²/2, h ≤ 2r, and
        // z = (cos θ·μ, sin θ); its least singular value is at least λ − K₂ₙ|μ| (Weyl), so
        // (λ − K₂ₙ|μ|)·max(cos θ·|μ|, |sin θ|) ≤ ε + K₃r²/6 + K₃|μ|²/2.
        let rhs = |m2: (f64, f64)| (eps + 0.5 * k3 * m2.0, k3 / 6.0 + 0.5 * k3 * m2.1);
        // First with |μ| ≤ r ≤ ρ for the angle; then |μ| ≤ ρ lies below the greater root of
        // (K₃/2 + K₂ₙ cos θ)|μ|² − λ cos θ·|μ| + C ≥ 0, so below the lesser.
        let l = lam - k2n * rho;
        let s1 = (eps + 2.0 / 3.0 * k3 * rho * rho) / l;
        if !(l > 0.0 && s1 < 1.0) {
            return None;
        }
        let c1 = (1.0 - s1 * s1).sqrt();
        let (qa, beta) = (0.5 * k3 + c1 * k2n, c1 * lam);
        let top_c = eps + k3 * rho * rho / 6.0;
        let disc = beta * beta - 4.0 * qa * top_c;
        if !(disc >= 0.0) || 2.0 * qa * rho >= beta + disc.sqrt() {
            return None;
        }
        let den = beta + disc.sqrt();
        let mut mu = (2.0 * eps / den, k3 / (3.0 * den));
        let mut best: Option<Cusp> = None;
        for _ in 0..64 {
            let (a, b) = mu;
            let top = a + b * rho * rho;
            let d = lam - k2n * top;
            if !(d > 0.0) {
                break;
            }
            // |μ|² ≤ a² + (2ab + b²ρ²)·r² for r ≤ ρ.
            let (ra, rb) = rhs((a * a, 2.0 * a * b + b * b * rho * rho));
            let (asn, bs) = (ra / d, rb / d);
            let s2 = asn + bs * rho * rho;
            if !(s2 < 1.0) {
                break;
            }
            let c2 = (1.0 - s2 * s2).sqrt();
            let (aq, bq) = (asn / c2, bs / c2);
            if best.as_ref().is_some_and(|c| bq >= c.bq) {
                break;
            }
            mu = (aq, bq);
            best = Some(Cusp {
                aq,
                bq,
                asn,
                bs,
                rho,
            });
        }
        best
    }

    /// How far from the kernel line either place lies, for pairs within `r` of the pinch:
    /// `|μ| + (h/2)·|sin θ|`.
    fn at(&self, r: f64) -> f64 {
        self.aq + self.bq * r * r + r * (self.asn + self.bs * r * r)
    }

    /// How far from the pinch the farther place lies when the nearer is `x` from it: `r ≤ x +
    /// 2|μ|`, solved for `r`, valid while `8·bq·(x + 2·aq) ≤ 1`.
    fn far(&self, x: f64) -> f64 {
        let y = x + 2.0 * self.aq;
        if self.bq == 0.0 {
            return y.min(self.rho);
        }
        let g = 2.0 * self.bq;
        (2.0 * y / (1.0 + (1.0 - 4.0 * g * y).max(0.0).sqrt())).min(self.rho)
    }
}

/// The least singular value of the 3 × 3 matrix with columns `m`: the root of the least
/// eigenvalue of `mᵀm`, by the cubic's trigonometric solution (Smith, "Eigenvalues of a symmetric
/// 3 × 3 matrix", Comm. ACM 4, 1961).
fn least_singular(m: [Vec3; 3]) -> f64 {
    let g = |i: usize, j: usize| m[i].dot(m[j]);
    let (a, b, c, d, e, f) = (g(0, 0), g(1, 1), g(2, 2), g(0, 1), g(0, 2), g(1, 2));
    let p1 = d * d + e * e + f * f;
    let q = (a + b + c) / 3.0;
    let p2 = (a - q).powi(2) + (b - q).powi(2) + (c - q).powi(2) + 2.0 * p1;
    let p = (p2 / 6.0).sqrt();
    if p == 0.0 {
        return q.max(0.0).sqrt();
    }
    let (ba, bb, bc) = ((a - q) / p, (b - q) / p, (c - q) / p);
    let (bd, be, bf) = (d / p, e / p, f / p);
    let det = ba * (bb * bc - bf * bf) - bd * (bd * bc - bf * be) + be * (bd * bf - bb * be);
    let phi = (0.5 * det).clamp(-1.0, 1.0).acos() / 3.0;
    let least = q + 2.0 * p * (phi + 2.0 * std::f64::consts::PI / 3.0).cos();
    least.max(0.0).sqrt()
}

/// The parameter where `n`'s derivative drops rank near `w`: where `S_u × S_v` vanishes, by
/// Newton's method on its two components across the direction the sheet moves along there.
fn solve(n: &NurbsSurface, mut w: Vec2) -> Option<Vec2> {
    let (_, su, sv) = n.d1(w.x, w.y);
    let e = (if su.norm2() >= sv.norm2() { su } else { sv }).unit()?;
    let p1 = e
        .cross(if e.x.abs() < 0.9 { Vec3::X } else { Vec3::Y })
        .unit()?;
    let p2 = e.cross(p1);
    let ((u0, u1), (v0, v1)) = n.domain();
    for _ in 0..40 {
        let (_, su, sv) = n.d1(w.x, w.y);
        let [suu, suv, svv] = second(n, w)?;
        let c = su.cross(sv);
        let cu = suu.cross(sv) + su.cross(suv);
        let cv = suv.cross(sv) + su.cross(svv);
        let (a, b, cc, d) = (cu.dot(p1), cv.dot(p1), cu.dot(p2), cv.dot(p2));
        let det = a * d - b * cc;
        if det == 0.0 {
            return None;
        }
        let (f1, f2) = (c.dot(p1), c.dot(p2));
        let step = Vec2::new((d * f1 - b * f2) / det, (a * f2 - cc * f1) / det);
        w = Vec2::new((w.x - step.x).clamp(u0, u1), (w.y - step.y).clamp(v0, v1));
        if step.norm() <= 1e-15 * (1.0 + w.norm()) {
            break;
        }
    }
    Some(w)
}

/// The lesser right singular vector of `[su sv]`.
fn kernel(su: Vec3, sv: Vec3) -> Option<Vec2> {
    let (a, b, c) = (su.dot(su), su.dot(sv), sv.dot(sv));
    let least = 0.5 * (a + c) - (0.25 * (a - c) * (a - c) + b * b).sqrt();
    let k = if (a - least).abs() >= (c - least).abs() {
        Vec2::new(-b, a - least)
    } else {
        Vec2::new(c - least, -b)
    };
    let len = k.norm();
    (len > 0.0).then(|| k * (1.0 / len))
}

/// The second partials `S_uu, S_uv, S_vv` of `n` at `w`, from the patch holding it.
fn second(n: &NurbsSurface, w: Vec2) -> Option<[Vec3; 3]> {
    let b = n
        .beziers()
        .iter()
        .find(|b| b.lo.x <= w.x && w.x <= b.hi.x && b.lo.y <= w.y && w.y <= b.hi.y)?;
    let s = (w.x - b.lo.x) / (b.hi.x - b.lo.x);
    let t = (w.y - b.lo.y) / (b.hi.y - b.lo.y);
    Some([(2, 0), (1, 1), (0, 2)].map(|(i, j)| {
        let (rows, cols, net) = partial(b, i, j);
        at(rows, cols, &net, s, t)
    }))
}

/// A bound on `|D³S[x, x, x]|` over unit `x`, over the square of half-side `r` about `w`: by
/// Cauchy–Schwarz against the binomial weights of `(x² + y²)³ = 1`, the root of the weighted
/// squares of the third partials' bounds, each the largest point of its net cut to the square.
fn third(n: &NurbsSurface, w: Vec2, r: f64) -> f64 {
    n.beziers()
        .iter()
        .filter(|b| {
            b.lo.x <= w.x + r && w.x - r <= b.hi.x && b.lo.y <= w.y + r && w.y - r <= b.hi.y
        })
        .map(|b| {
            let local = |x: f64, lo: f64, hi: f64| ((x - lo) / (hi - lo)).clamp(0.0, 1.0);
            let s = (
                local(w.x - r, b.lo.x, b.hi.x),
                local(w.x + r, b.lo.x, b.hi.x),
            );
            let t = (
                local(w.y - r, b.lo.y, b.hi.y),
                local(w.y + r, b.lo.y, b.hi.y),
            );
            let m = [(3, 0), (2, 1), (1, 2), (0, 3)].map(|(i, j)| {
                let (rows, cols, net) = partial(b, i, j);
                cut(rows, cols, &net, s, t)
                    .iter()
                    .map(|p| p.norm())
                    .fold(0.0, f64::max)
            });
            (m[0] * m[0] + 3.0 * m[1] * m[1] + 3.0 * m[2] * m[2] + m[3] * m[3]).sqrt()
        })
        .fold(0.0, f64::max)
}

/// A tensor Bézier net cut to `[s.0, s.1] × [t.0, t.1]` of its unit square (de Casteljau).
pub(super) fn cut(
    rows: usize,
    cols: usize,
    net: &[Vec3],
    s: (f64, f64),
    t: (f64, f64),
) -> Vec<Vec3> {
    if rows == 0 || cols == 0 {
        return Vec::new();
    }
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
    let span = |line: &[Vec3], (a, b): (f64, f64)| -> Vec<Vec3> {
        let left = split(line, b).0;
        if b > 0.0 { split(&left, a / b).1 } else { left }
    };
    let rows_cut: Vec<Vec<Vec3>> = (0..rows)
        .map(|r| span(&net[r * cols..(r + 1) * cols], t))
        .collect();
    let mut out = vec![Vec3::ZERO; rows * cols];
    for c in 0..cols {
        let column: Vec<Vec3> = rows_cut.iter().map(|row| row[c]).collect();
        for (r, p) in span(&column, s).into_iter().enumerate() {
            out[r * cols + c] = p;
        }
    }
    out
}

/// The net of `∂ᵢ_u ∂ⱼ_v` of a polynomial patch, per unit of the surface's parameters: its steps
/// scaled by the degree over the patch's side, `i` times across u and `j` times across v.
pub(super) fn partial(b: &Bezier, i: usize, j: usize) -> (usize, usize, Vec<Vec3>) {
    let (mut rows, mut cols) = b.shape();
    let mut net: Vec<Vec3> = b
        .points()
        .iter()
        .map(|q| Vec3::new(q[0] / q[3], q[1] / q[3], q[2] / q[3]))
        .collect();
    let (lu, lv) = (b.hi.x - b.lo.x, b.hi.y - b.lo.y);
    for _ in 0..i {
        if rows < 2 {
            return (0, 0, Vec::new());
        }
        let f = (rows - 1) as f64 / lu;
        net = (0..rows - 1)
            .flat_map(|r| (0..cols).map(move |c| (r, c)))
            .map(|(r, c)| (net[(r + 1) * cols + c] - net[r * cols + c]) * f)
            .collect();
        rows -= 1;
    }
    for _ in 0..j {
        if cols < 2 {
            return (0, 0, Vec::new());
        }
        let f = (cols - 1) as f64 / lv;
        net = (0..rows)
            .flat_map(|r| (0..cols - 1).map(move |c| (r, c)))
            .map(|(r, c)| (net[r * cols + c + 1] - net[r * cols + c]) * f)
            .collect();
        cols -= 1;
    }
    (rows, cols, net)
}

/// A tensor Bézier net at `(s, t)` of its unit square (de Casteljau).
pub(super) fn at(rows: usize, cols: usize, net: &[Vec3], s: f64, t: f64) -> Vec3 {
    if rows == 0 || cols == 0 {
        return Vec3::ZERO;
    }
    let reduce = |mut level: Vec<Vec3>, x: f64| {
        while level.len() > 1 {
            level = level
                .windows(2)
                .map(|p| p[0] * (1.0 - x) + p[1] * x)
                .collect();
        }
        level[0]
    };
    let along: Vec<Vec3> = (0..rows)
        .map(|r| reduce(net[r * cols..(r + 1) * cols].to_vec(), t))
        .collect();
    reduce(along, s)
}
