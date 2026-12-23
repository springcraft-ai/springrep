//! A Coons patch lifted along its loop's mean normal to pass through points: the lift is the
//! tensor cubic spline of least bending energy that is zero on the loop and takes each point's
//! height above the patch at the point's foot (doc/design.md, "Sheets").

use crate::{
    Error, Result,
    error::invalid,
    geom::{Curve, NurbsSurface, Surface, basis_derivatives},
    loft::rail::basis,
    math::{Point3, Vec2, Vec3},
    numeric::{BandLu, SparseRow, gauss, solve_banded},
    sew::Span,
    tol,
};

/// The spans of the lift each way, doubled from the first up to the last until no two feet are
/// nearer than a span.
const SPANS: (usize, usize) = (8, 32);

/// A point whose height differs from what the others already give by less than this share of its
/// own effect can't be told apart from them.
const APART: f64 = 1e-10;

/// `base`, the patch in the loop `spans`, lifted to pass through `points`, or `None` where it
/// passes through them already.
pub(super) fn through(
    base: &NurbsSurface,
    spans: &[Span],
    points: &[Point3],
) -> Result<Option<NurbsSurface>> {
    if points.iter().any(|p| !p.norm().is_finite()) {
        return invalid("a fill's point is not finite");
    }
    let ring: Vec<Point3> = spans
        .iter()
        .flat_map(|s| {
            let mut run = s.samples(16);
            run.pop();
            run
        })
        .collect();
    let origin = ring[0];
    let area = (0..ring.len()).fold(Vec3::ZERO, |sum, i| {
        sum + (ring[i] - origin).cross(ring[(i + 1) % ring.len()] - origin)
    });
    let Some(up) = area.unit() else {
        return Err(Error::Unsupported(
            "a fill through points in a loop with no mean normal".into(),
        ));
    };
    let flatten = |p: Point3| p - up * (p - origin).dot(up);
    let flat =
        base.with_control_points(base.control_points().iter().map(|&p| flatten(p)).collect())?;
    if folds(&flat, up) {
        return Err(Error::Unsupported(
            "a fill through points whose patch folds over, seen along its loop's mean normal"
                .into(),
        ));
    }

    let outline: Vec<Curve> = [(false, 0.0), (false, 1.0), (true, 0.0), (true, 1.0)]
        .into_iter()
        .map(|(along_v, at)| Curve::Nurbs(Box::new(flat.iso_curve(along_v, at))))
        .collect();
    let on = Surface::Nurbs(Box::new(flat.clone()));
    let mut feet: Vec<(Vec2, f64)> = Vec::with_capacity(points.len());
    for (i, &p) in points.iter().enumerate() {
        let seen = flatten(p);
        let on_outline = outline
            .iter()
            .any(|c| c.eval(c.project(seen, 0.0, 1.0)).dist(seen) <= tol::LINEAR);
        let uv = foot(&flat, seen, on.project(seen));
        if on_outline || flat.eval(uv.x, uv.y).dist(seen) > 0.1 * tol::LINEAR {
            return invalid(format!(
                "a fill's point {i} is not inside its loop, seen along the loop's mean normal"
            ));
        }
        let height = (p - base.eval(uv.x, uv.y)).dot(up);
        match feet
            .iter()
            .find(|(q, _)| flat.eval(q.x, q.y).dist(seen) <= tol::LINEAR)
        {
            Some((_, h)) if (h - height).abs() > tol::LINEAR => {
                return invalid(format!(
                    "a fill's point {i} is above or below another, seen along the loop's mean normal"
                ));
            }
            Some(_) => {}
            None => feet.push((uv, height)),
        }
    }
    if feet.iter().all(|(_, h)| h.abs() <= tol::LINEAR) {
        return Ok(None);
    }

    let nearest = feet
        .iter()
        .enumerate()
        .flat_map(|(i, (a, _))| {
            feet[..i]
                .iter()
                .map(move |(b, _)| (a.x - b.x).abs().max((a.y - b.y).abs()))
        })
        .fold(1.0, f64::min);
    let mut count = SPANS.0;
    while count < SPANS.1 && nearest * (count as f64) < 1.0 {
        count *= 2;
    }
    // A side that is a point is a corner where two spans meet and fix the tangent plane: the lift
    // leaves it level there.
    let level = |along_v: bool, at: f64| base.line_is_point(along_v, at);
    let breaks = (base.u_breakpoints(0.0, 1.0), base.v_breakpoints(0.0, 1.0));
    let across = [
        Basis::new(even(count, &breaks.0), [level(true, 0.0), level(true, 1.0)]),
        Basis::new(
            even(count, &breaks.1),
            [level(false, 0.0), level(false, 1.0)],
        ),
    ];
    let length = |along_v: bool| {
        let at = |i: usize| {
            let t = i as f64 / 16.0;
            if along_v {
                base.eval(0.5, t)
            } else {
                base.eval(t, 0.5)
            }
        };
        (0..16).map(|i| at(i).dist(at(i + 1))).sum::<f64>()
    };
    let heights = least_bending(&across, length(true) / length(false), &feet)?;
    let lifted = raised(base, &across, &heights, up)?;
    for &p in points {
        let uv = foot(&flat, flatten(p), on.project(flatten(p)));
        let gap = lifted.eval(uv.x, uv.y).dist(p);
        if !gap.is_finite() || gap > tol::LINEAR {
            return Err(Error::Numerical(format!(
                "a fill passes {gap:.1e} mm from one of its points"
            )));
        }
    }
    Ok(Some(lifted))
}

/// Whether a flat patch turns back on itself inside: its partials must turn the way of `up` at
/// points of every knot span.
fn folds(flat: &NurbsSurface, up: Vec3) -> bool {
    let inside = |breaks: Vec<f64>| -> Vec<f64> {
        let mut ends = vec![0.0];
        ends.extend(breaks.into_iter().filter(|&t| t > 0.0 && t < 1.0));
        ends.push(1.0);
        ends.windows(2)
            .flat_map(|w| (0..8).map(move |i| w[0] + (w[1] - w[0]) * (i as f64 + 0.5) / 8.0))
            .collect()
    };
    let vs = inside(flat.v_breakpoints(0.0, 1.0));
    inside(flat.u_breakpoints(0.0, 1.0)).into_iter().any(|u| {
        vs.iter().any(|&v| {
            let (_, du, dv) = flat.d1(u, v);
            du.cross(dv).dot(up) <= 0.0
        })
    })
}

/// The parameters of the flat patch at `p`, by Newton's method from `uv`.
fn foot(flat: &NurbsSurface, p: Point3, mut uv: Vec2) -> Vec2 {
    let mut best = flat.eval(uv.x, uv.y).dist(p);
    for _ in 0..8 {
        let (q, du, dv) = flat.d1(uv.x, uv.y);
        let n = du.cross(dv);
        let d = n.dot(n);
        if d == 0.0 {
            break;
        }
        let r = p - q;
        let next = Vec2::new(
            (uv.x + r.cross(dv).dot(n) / d).clamp(0.0, 1.0),
            (uv.y + du.cross(r).dot(n) / d).clamp(0.0, 1.0),
        );
        let gap = flat.eval(next.x, next.y).dist(p);
        if gap >= best {
            break;
        }
        (uv, best) = (next, gap);
    }
    uv
}

/// The knots of a clamped cubic on `count` even spans, each inner one moved onto the nearest of
/// the patch's own `breaks` within a quarter of a span, so none is left beside another.
fn even(count: usize, breaks: &[f64]) -> Vec<f64> {
    let mut knots = vec![0.0; 4];
    for i in 1..count {
        let t = i as f64 / count as f64;
        let near = breaks
            .iter()
            .copied()
            .min_by(|a, b| (a - t).abs().total_cmp(&(b - t).abs()))
            .filter(|b| (b - t).abs() * (count as f64) < 0.25);
        knots.push(near.unwrap_or(t));
    }
    knots.extend([1.0; 4]);
    knots
}

/// The cubic B-spline functions on given knots that are zero at both ends, and flat at a `level`
/// one.
struct Basis {
    count: usize,
    knots: Vec<f64>,
    /// The functions left in, by their place among all `count + 3`.
    kept: std::ops::Range<usize>,
    /// The integrals of the products of two functions `i` and `i + d`, `d ≤ 3`, both
    /// differentiated `order` times, as `gram[order][i][d]`.
    gram: [Vec<[f64; 4]>; 3],
}

impl Basis {
    fn new(knots: Vec<f64>, level: [bool; 2]) -> Basis {
        let count = knots.len() - 7;
        let mut gram = [(); 3].map(|()| vec![[0.0; 4]; count + 3]);
        for span in 0..count {
            let (a, b) = (knots[span + 3], knots[span + 4]);
            for &(x, w) in gauss(8) {
                let t = 0.5 * (a + b) + 0.5 * (b - a) * x;
                let ders = basis_derivatives::<4>(3, &knots, span + 3, t, 2);
                for (order, g) in gram.iter_mut().enumerate() {
                    for i in 0..4 {
                        for d in 0..4 - i {
                            g[span + i][d] +=
                                0.5 * (b - a) * w * ders[order][i] * ders[order][i + d];
                        }
                    }
                }
            }
        }
        let drop = level.map(|l| if l { 2 } else { 1 });
        Basis {
            count,
            knots,
            kept: drop[0]..count + 3 - drop[1],
            gram,
        }
    }

    /// The integral of the product of functions `i` and `k`, both differentiated `order` times.
    fn product(&self, order: usize, i: usize, k: usize) -> f64 {
        let d = i.abs_diff(k);
        if d > 3 {
            0.0
        } else {
            self.gram[order][i.min(k)][d]
        }
    }

    /// The first of the four functions not zero at `t`, and their values.
    fn at(&self, t: f64) -> (usize, [f64; 4]) {
        let inner = &self.knots[4..self.count + 3];
        let span = inner.partition_point(|&k| k <= t);
        (
            span,
            basis_derivatives::<4>(3, &self.knots, span + 3, t, 0)[0],
        )
    }
}

/// The control heights, `count + 3` each way with v running fastest, of the lift of least bending
/// energy with the height of each foot. The energy `∫ h_xx² + 2·h_xy² + h_yy²` is that of a thin
/// plate as wide as the patch's middle is long each way, `aspect` its length along v over that
/// along u. With `K` its matrix and `B` the functions' values at the feet, the heights are
/// `K⁻¹Bᵀλ` where `B·K⁻¹Bᵀλ` is the feet's own heights (Lagrange).
fn least_bending([u, v]: &[Basis; 2], aspect: f64, feet: &[(Vec2, f64)]) -> Result<Vec<f64>> {
    let (nu, nv) = (u.kept.len(), v.kept.len());
    let weights = [aspect * aspect, 2.0, 1.0 / (aspect * aspect)];
    let mut rows: Vec<SparseRow> = Vec::with_capacity(nu * nv);
    for i in 0..nu {
        for j in 0..nv {
            let first = i.saturating_sub(3) * nv;
            let last = (i + 4).min(nu) * nv;
            let row = (first..last)
                .map(|c| {
                    let (a, b) = (u.kept.start + i, u.kept.start + c / nv);
                    let (c, d) = (v.kept.start + j, v.kept.start + c % nv);
                    (0..3)
                        .map(|k| weights[k] * u.product(2 - k, a, b) * v.product(k, c, d))
                        .sum()
                })
                .collect();
            rows.push((first, row));
        }
    }
    let energy = BandLu::factor(&rows)?;
    let values: Vec<Vec<(usize, f64)>> = feet
        .iter()
        .map(|(uv, _)| {
            let ((iu, bu), (iv, bv)) = (u.at(uv.x), v.at(uv.y));
            (0..16)
                .map(|k| (iu + k / 4, iv + k % 4, bu[k / 4] * bv[k % 4]))
                .filter(|(i, j, _)| u.kept.contains(i) && v.kept.contains(j))
                .map(|(i, j, b)| ((i - u.kept.start) * nv + j - v.kept.start, b))
                .collect()
        })
        .collect();
    let effects: Vec<Vec<[f64; 1]>> = values
        .iter()
        .map(|row| {
            let mut x = vec![[0.0]; nu * nv];
            for &(c, b) in row {
                x[c][0] = b;
            }
            energy.solve(&mut x);
            x
        })
        .collect();
    let forces = forces(&values, &effects, feet)?;
    let mut out = vec![0.0; (u.count + 3) * (v.count + 3)];
    for i in 0..nu {
        for j in 0..nv {
            out[(u.kept.start + i) * (v.count + 3) + v.kept.start + j] = effects
                .iter()
                .zip(&forces)
                .map(|(x, f)| x[i * nv + j][0] * f)
                .sum();
        }
    }
    Ok(out)
}

/// The force at each foot that gives every foot its height, by Cholesky's method.
fn forces(
    values: &[Vec<(usize, f64)>],
    effects: &[Vec<[f64; 1]>],
    feet: &[(Vec2, f64)],
) -> Result<Vec<f64>> {
    let n = feet.len();
    let mut l = vec![vec![0.0; n]; n];
    let mut x = vec![0.0; n];
    for i in 0..n {
        for j in 0..=i {
            let own: f64 = values[i].iter().map(|&(c, b)| b * effects[j][c][0]).sum();
            let rest = own - (0..j).map(|k| l[i][k] * l[j][k]).sum::<f64>();
            l[i][j] = if i > j {
                rest / l[j][j]
            } else if rest > APART * own {
                rest.sqrt()
            } else {
                return Err(Error::Unsupported(
                    "a fill through points too close together, or to its loop, to tell apart"
                        .into(),
                ));
            };
        }
        x[i] = (feet[i].1 - (0..i).map(|k| l[i][k] * x[k]).sum::<f64>()) / l[i][i];
    }
    for i in (0..n).rev() {
        x[i] = (x[i] - (i + 1..n).map(|k| l[k][i] * x[k]).sum::<f64>()) / l[i][i];
    }
    Ok(x)
}

/// A control net's degree and knots along one parameter.
type Along<'a> = (usize, &'a [f64]);

/// The least degree and knots that hold both a side of the patch and the lift: at each break, as
/// many knots as the less smooth of the two needs.
fn joint(patch: Along, lift: Along) -> (usize, Vec<f64>) {
    let degree = patch.0.max(lift.0);
    let mut breaks: Vec<f64> = [patch.1, lift.1].concat();
    breaks.sort_by(f64::total_cmp);
    breaks.dedup();
    let mut knots = Vec::new();
    for t in breaks {
        let needed = |(p, u): Along| match u.iter().filter(|&&k| k == t).count() {
            0 => 0,
            m => m + degree - p,
        };
        knots.extend(std::iter::repeat_n(t, needed(patch).max(needed(lift))));
    }
    (degree, knots)
}

/// The control points on `to` of the splines whose control points on `from` are the columns of
/// `net`, `k` numbers a row: their values at the Greville abscissae of `to`, which holds them,
/// fix them (de Boor 1978).
fn moved(net: &[f64], k: usize, from: Along, to: Along) -> Result<Vec<f64>> {
    let (degree, knots) = to;
    let n = knots.len() - degree - 1;
    let mut rows: Vec<SparseRow> = Vec::with_capacity(n);
    let mut values = vec![0.0; n * k];
    for i in 0..n {
        let t = (knots[i + 1..=i + degree].iter().sum::<f64>() / degree as f64).clamp(0.0, 1.0);
        let row = basis(degree, knots, t);
        let lo = row.iter().position(|&b| b != 0.0).unwrap_or(0);
        let hi = row.iter().rposition(|&b| b != 0.0).unwrap_or(0);
        rows.push((lo, row[lo..=hi].to_vec()));
        for (j, b) in basis(from.0, from.1, t).into_iter().enumerate() {
            if b != 0.0 {
                for c in 0..k {
                    values[i * k + c] += b * net[j * k + c];
                }
            }
        }
    }
    solve_banded(rows, values, k)
}

/// A net of `rows` rows with its rows and columns exchanged.
fn turned(net: &[Vec3], rows: usize) -> Vec<Vec3> {
    let cols = net.len() / rows;
    (0..cols)
        .flat_map(|j| (0..rows).map(move |i| net[i * cols + j]))
        .collect()
}

/// `base` plus the lift of these control heights along `up`.
fn raised(
    base: &NurbsSurface,
    [u, v]: &[Basis; 2],
    heights: &[f64],
    up: Vec3,
) -> Result<NurbsSurface> {
    let (ku, kv) = base.knots();
    let (du, dv) = base.degrees();
    let to_u = joint((du, ku), (3, &u.knots));
    let to_v = joint((dv, kv), (3, &v.knots));
    let onto = |net: &[Vec3], from_u: Along, from_v: Along| -> Result<Vec<Vec3>> {
        let one = |net: &[Vec3], from: Along, to: &(usize, Vec<f64>)| -> Result<Vec<Vec3>> {
            let rows = from.1.len() - from.0 - 1;
            let flat: Vec<f64> = net.iter().flat_map(|p| [p.x, p.y, p.z]).collect();
            let out = moved(&flat, 3 * net.len() / rows, from, (to.0, &to.1))?;
            Ok(out
                .as_chunks::<3>()
                .0
                .iter()
                .map(|&[x, y, z]| Vec3::new(x, y, z))
                .collect())
        };
        let along = one(net, from_u, &to_u)?;
        let rows = to_u.1.len() - to_u.0 - 1;
        let across = one(&turned(&along, rows), from_v, &to_v)?;
        Ok(turned(&across, to_v.1.len() - to_v.0 - 1))
    };
    let patch = onto(base.control_points(), (du, ku), (dv, kv))?;
    let lift: Vec<Vec3> = heights.iter().map(|&h| up * h).collect();
    let lift = onto(&lift, (3, &u.knots), (3, &v.knots))?;
    let counts = (to_u.1.len() - to_u.0 - 1, to_v.1.len() - to_v.0 - 1);
    let net = patch.iter().zip(&lift).map(|(&p, &q)| p + q).collect();
    NurbsSurface::new((to_u.0, to_v.0), (to_u.1, to_v.1), counts, net, None)
}
