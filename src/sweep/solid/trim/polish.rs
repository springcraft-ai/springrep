//! A crossing of two swept sheets, found on their fitted surfaces, placed on the sheets' own maps
//! over their planes of parameters; and the point where such a crossing meets a line along which
//! one of the sheets folds.
//!
//! The crossing is three equations, `A(qa) = B(qb)`, in the four plane coordinates of the pair.
//! The fourth equation, which says where along the crossing the point sits, holds one of those
//! coordinates where it starts: the one the crossing's own direction in the four leans on most.
//! A pin posed in space, a plane across the crossing's tangent there, fails where a sheet's rank
//! drops: on such a line the crossing's speed in space goes to zero and it has no tangent there.
//! Its direction in the coordinates goes on, and at the line it is the folding sheet's kernel,
//! so the pin is then that sheet's coordinate across its fold.

use crate::math::{Point3, Vec2, Vec3};

use super::crossed::solve4;

/// A sheet's point at plane coordinates `q`, with its derivatives along the two: `None` outside
/// its map.
pub(super) type Sheet<'e> = &'e dyn Fn(Vec2) -> Option<(Point3, Vec3, Vec3)>;

/// A function of a sheet's plane coordinates that is zero on a line where the sheet folds and
/// changes sign across it, with its gradient.
// The trim refuses a crossing that runs across a fold between its ends; splitting it there, at
// [`on_fold`], is to come.
#[allow(dead_code)]
pub(super) type Fold<'e> = &'e dyn Fn(Vec2) -> Option<(f64, Vec2)>;

/// A point where two sheets cross: the point, halfway between the two maps' points, and its plane
/// coordinates on each.
pub(super) type Placed = (Point3, (Vec2, Vec2));

/// Why a solve found no point.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Refused {
    /// It settled where the equations are near singular: what it settled on is not one point.
    NotOne,
    /// It did not settle: a step was singular or left a map, the steps went on, or it reached
    /// another root than the one its start was near.
    Unsettled,
}

fn four((qa, qb): (Vec2, Vec2)) -> [f64; 4] {
    [qa.x, qa.y, qb.x, qb.y]
}

fn pair(c: [f64; 4]) -> (Vec2, Vec2) {
    (Vec2::new(c[0], c[1]), Vec2::new(c[2], c[3]))
}

/// The gap `A(qa) - B(qb)`, its derivatives along the four coordinates, and the point halfway.
type Gap = ([f64; 3], [[f64; 4]; 3], Point3);

fn gap(a: Sheet, b: Sheet, c: [f64; 4]) -> Option<Gap> {
    let (qa, qb) = pair(c);
    let (pa, ax, ay) = a(qa)?;
    let (pb, bx, by) = b(qb)?;
    let r = pa - pb;
    let j = [
        [ax.x, ay.x, -bx.x, -by.x],
        [ax.y, ay.y, -bx.y, -by.y],
        [ax.z, ay.z, -bx.z, -by.z],
    ];
    Some(([r.x, r.y, r.z], j, pa.lerp(pb, 0.5)))
}

fn norm(f: &[f64]) -> f64 {
    f.iter().map(|x| x * x).sum::<f64>().sqrt()
}

/// The coordinate the crossing's direction in the four leans on most: that direction is the
/// Jacobian's null vector, whose entries are its signed 3×3 minors.
fn pin(j: &[[f64; 4]; 3]) -> usize {
    let minor = |k: usize| {
        let c: Vec<usize> = (0..4).filter(|&i| i != k).collect();
        let m = |r: usize, i: usize| j[r][c[i]];
        m(0, 0) * (m(1, 1) * m(2, 2) - m(1, 2) * m(2, 1))
            - m(0, 1) * (m(1, 0) * m(2, 2) - m(1, 2) * m(2, 0))
            + m(0, 2) * (m(1, 0) * m(2, 1) - m(1, 1) * m(2, 0))
    };
    (0..4)
        .max_by(|&x, &y| minor(x).abs().total_cmp(&minor(y).abs()))
        .expect("four coordinates")
}

/// Four equations' values at a point of the four coordinates, their Jacobian there, and the point
/// in space they stand for.
type Equations = ([f64; 4], [[f64; 4]; 4], Point3);

/// Newton's method on `equations`, four in the four coordinates from `start`, in full steps, until
/// `settled` says the residual is found and the root is [`isolated`]. Beside a line where a sheet
/// folds the residual hardly changes along the direction it nearly drops, and a step cut short
/// until the residual falls crawls there; Newton's full steps do not.
///
/// A root Newton's method reaches from `start` lies within twice its first step of it where
/// Kantorovich's condition holds (Ortega and Rheinboldt 1970, 12.6.2): one further away is
/// another root than the one the start was near, and is refused. Refused too where a step leaves
/// a map, or the steps do not settle.
fn newton(
    start: [f64; 4],
    equations: &dyn Fn([f64; 4]) -> Option<Equations>,
    settled: &dyn Fn(&[f64; 4]) -> bool,
) -> Result<(Point3, [f64; 4]), Refused> {
    let mut c = start;
    let (mut f, mut j, mut x) = equations(c).ok_or(Refused::Unsettled)?;
    let mut first: Option<f64> = None;
    for _ in 0..32 {
        if settled(&f) {
            let far = norm(&std::array::from_fn::<f64, 4, _>(|k| c[k] - start[k]));
            if far > 2.0 * first.unwrap_or(0.0) {
                return Err(Refused::Unsettled);
            }
            return if isolated(&j, &f, &c) {
                Ok((x, c))
            } else {
                Err(Refused::NotOne)
            };
        }
        let step = solve4(std::array::from_fn(|i| {
            std::array::from_fn(|k| if k < 4 { j[i][k] } else { -f[i] })
        }))
        .ok_or(Refused::NotOne)?;
        first.get_or_insert(norm(&step));
        c = std::array::from_fn(|k| c[k] + step[k]);
        (f, j, x) = equations(c).ok_or(Refused::Unsettled)?;
    }
    Err(Refused::Unsettled)
}

/// Whether the root a solve settled on at `c`, with residual `f` and Jacobian `j` there, is
/// near and alone, a check in floating point and not a proof. Alone: `J`'s smallest singular
/// value, which `1/‖J⁻¹‖` bounds below (the Frobenius norm bounds the spectral one above),
/// clears `√ε ‖J‖`, the rank a Jacobian worked out in floating point can be told to have (Golub
/// and Van Loan 2013, §5.4.1); a root where the equations are near singular is not one point.
/// Near: Newton's next step, which `‖J⁻¹‖ ‖f‖` bounds, is within `√ε` of the coordinates' size,
/// what a residual at rounding leaves of a root of the condition the first test allows.
fn isolated(j: &[[f64; 4]; 4], f: &[f64; 4], c: &[f64; 4]) -> bool {
    let mut inv: f64 = 0.0;
    for k in 0..4 {
        let Some(col) = solve4(std::array::from_fn(|i| {
            std::array::from_fn(|l| match l {
                4 => f64::from(u8::from(i == k)),
                l => j[i][l],
            })
        })) else {
            return false;
        };
        inv += col.iter().map(|x| x * x).sum::<f64>();
    }
    let inv = inv.sqrt();
    let size = norm(&j.iter().flatten().copied().collect::<Vec<_>>());
    inv * norm(f) <= f64::EPSILON.sqrt() * (1.0 + norm(c))
        && 1.0 / inv >= f64::EPSILON.sqrt() * size
}

/// The crossing of sheets `a` and `b` from `start`, their plane coordinates on a point of their
/// fitted surfaces' crossing, with the coordinate the crossing leans on most held there.
pub(super) fn crossing(a: Sheet, b: Sheet, start: (Vec2, Vec2)) -> Result<Placed, Refused> {
    let c0 = four(start);
    let (_, j0, x0) = gap(a, b, c0).ok_or(Refused::Unsettled)?;
    let k = pin(&j0);
    // The gap is found when it is at the rounding of the points' size.
    let settled = 1e-13 * (1.0 + x0.norm());
    let equations = |c: [f64; 4]| {
        let (f, j, x) = gap(a, b, c)?;
        let mut row = [0.0; 4];
        row[k] = 1.0;
        Some(([f[0], f[1], f[2], c[k] - c0[k]], [j[0], j[1], j[2], row], x))
    };
    newton(c0, &equations, &|f| norm(&f[..3]) <= settled).map(|(x, c)| (x, pair(c)))
}

/// The point where the crossing of sheets `a` and `b` meets the line where `b` folds, the zero of
/// `fold`: four equations, the gap and the fold, in the four coordinates, from `start`.
#[allow(dead_code)]
pub(super) fn on_fold(
    a: Sheet,
    b: Sheet,
    fold: Fold,
    start: (Vec2, Vec2),
) -> Result<Placed, Refused> {
    let c0 = four(start);
    let (_, _, x0) = gap(a, b, c0).ok_or(Refused::Unsettled)?;
    let (_, g0) = fold(start.1).ok_or(Refused::Unsettled)?;
    // The fold's value over its gradient is the distance to its zero in the plane: it is
    // settled when that is at rounding.
    let w = 1.0 / g0.norm();
    if !w.is_finite() {
        return Err(Refused::NotOne);
    }
    let settled = 1e-13 * (1.0 + x0.norm());
    let equations = |c: [f64; 4]| {
        let (f, j, x) = gap(a, b, c)?;
        let (g, dg) = fold(pair(c).1)?;
        Some((
            [f[0], f[1], f[2], g],
            [j[0], j[1], j[2], [0.0, 0.0, dg.x, dg.y]],
            x,
        ))
    };
    newton(c0, &equations, &|f| {
        norm(&f[..3]) <= settled && (f[3] * w).abs() <= settled
    })
    .map(|(x, c)| (x, pair(c)))
}

#[cfg(test)]
mod tests {
    use super::*;

    // B is a cuspidal edge along the x axis: (u, v², v³), whose rank drops at v = 0, with its
    // two fold sides v > 0 and v < 0. A is the plane z = M (y − Y0 − K x), which crosses B on
    // both sides where v³ = M (v² − Y0 − K u): at u = (v² − Y0 − v³/M) / K, and at A's
    // coordinates (u, v²). Both crossings reach the edge at v = 0, u = −Y0/K.
    const M: f64 = 2.0;
    const Y0: f64 = 0.04;
    const K: f64 = -0.1;

    fn cusp(q: Vec2) -> Option<(Point3, Vec3, Vec3)> {
        let (u, v) = (q.x, q.y);
        Some((
            Point3::new(u, v * v, v * v * v),
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 2.0 * v, 3.0 * v * v),
        ))
    }

    fn plane(q: Vec2) -> Option<(Point3, Vec3, Vec3)> {
        let (s, t) = (q.x, q.y);
        Some((
            Point3::new(s, t, M * (t - Y0 - K * s)),
            Vec3::new(1.0, 0.0, -M * K),
            Vec3::new(0.0, 1.0, M),
        ))
    }

    fn on_crossing(v: f64) -> (Vec2, Vec2) {
        let u = (v * v - Y0 - v * v * v / M) / K;
        (Vec2::new(u, v * v), Vec2::new(u, v))
    }

    #[test]
    fn a_crossing_far_from_a_fold_moves_by_rounding() {
        for v in [0.6, -0.6] {
            let (qa, qb) = on_crossing(v);
            let (x, (pa, pb)) = crossing(&plane, &cusp, (qa, qb)).expect("the crossing is placed");
            assert!(
                (pa - qa).norm() <= 1e-14 && (pb - qb).norm() <= 1e-14,
                "v = {v}"
            );
            assert!(x.dist(cusp(qb).unwrap().0) <= 1e-14, "v = {v}");
        }
    }

    #[test]
    fn a_crossing_beside_a_fold_is_placed_on_its_own_side() {
        for v in [
            0.2, 0.05, 0.01, 0.002, 2e-4, -2e-4, -0.002, -0.01, -0.05, -0.2,
        ] {
            // A start as a fit leaves it: a hair off across the crossing, and far along the
            // direction the folding sheet hardly moves in.
            let (qa, qb) = on_crossing(v);
            let start = (
                qa + Vec2::new(3e-7, -2e-7),
                Vec2::new(qb.x - 2e-7, qb.y * 1.1),
            );
            let (x, (pa, pb)) = crossing(&plane, &cusp, start).expect("the crossing is placed");
            let w = pb.y;
            assert!(w * v > 0.0, "v = {v}: placed on the other side, at {w}");
            assert!(
                (w - v).abs() <= 0.2 * v.abs(),
                "v = {v}: placed far along, at {w}"
            );
            let (ea, eb) = on_crossing(w);
            assert!(
                (pa - ea).norm() <= 1e-10 && (pb - eb).norm() <= 1e-10,
                "v = {v}"
            );
            assert!(x.dist(cusp(pb).unwrap().0) <= 1e-12, "v = {v}");
        }
    }

    // A seed whose coordinates on B lie across the fold from the crossing its point is near
    // settles on the crossing on the seed's side: the answer's coordinates say which side it is
    // on, for the caller to see that it is not the one the fitted point was taken to be on.
    #[test]
    fn a_seed_across_the_fold_settles_on_its_own_side_and_says_so() {
        for v in [0.01, -0.01, 0.002, -0.002] {
            let (qa, qb) = on_crossing(v);
            let start = (qa, Vec2::new(qb.x, -qb.y));
            let (x, (pa, pb)) = crossing(&plane, &cusp, start).expect("a crossing is placed");
            let w = pb.y;
            assert!(w * v < 0.0, "v = {v}: settled at {w}");
            let (ea, eb) = on_crossing(w);
            assert!(
                (pa - ea).norm() <= 1e-10 && (pb - eb).norm() <= 1e-10,
                "v = {v}"
            );
            assert!(x.dist(cusp(eb).unwrap().0) <= 1e-12, "v = {v}");
        }
    }

    #[test]
    fn a_crossing_meets_the_fold_where_both_sides_do() {
        let fold = |q: Vec2| Some((2.0 * q.y, Vec2::new(0.0, 2.0)));
        let at = Point3::new(-Y0 / K, 0.0, 0.0);
        for v in [0.01, -0.01, 0.05, -0.05] {
            let (qa, qb) = on_crossing(v);
            let start = (qa + Vec2::new(3e-7, -2e-7), qb + Vec2::new(-2e-7, 1e-7));
            let (x, (pa, pb)) = on_fold(&plane, &cusp, &fold, start).expect("the point is found");
            assert!(x.dist(at) <= 1e-12, "from v = {v}: {x:?}");
            assert!(pb.y.abs() <= 1e-13 && (pa - Vec2::new(-Y0 / K, 0.0)).norm() <= 1e-12);
        }
    }

    // Where the plane holds the fold line, it meets B along the whole line: the point where
    // the crossing meets the fold is not one point, and the solve refuses.
    #[test]
    fn a_crossing_along_the_fold_has_no_one_point_on_it() {
        let flat = |q: Vec2| {
            Some((
                Point3::new(q.x, q.y, M * q.y),
                Vec3::new(1.0, 0.0, 0.0),
                Vec3::new(0.0, 1.0, M),
            ))
        };
        let fold = |q: Vec2| Some((2.0 * q.y, Vec2::new(0.0, 2.0)));
        let start = (Vec2::new(0.3, 1e-6), Vec2::new(0.3, 1e-3));
        assert_eq!(on_fold(&flat, &cusp, &fold, start), Err(Refused::NotOne));
    }
}
