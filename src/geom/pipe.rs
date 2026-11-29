//! The pipe about a plane curve, the points at a fixed distance from it, and the B-spline surface
//! a pipe's face is stored as: exact round the pipe, fitted along it.

use std::f64::consts::FRAC_1_SQRT_2;

use super::{Curve, NurbsSurface};
use crate::{
    Result,
    math::{Point3, Vec3},
    tol,
};

/// How far a pipe's surface may stray from the true pipe: a tenth of the linear tolerance, so the
/// edges traced on it keep their own budget.
pub(crate) const PIPE_FIT: f64 = 0.1 * tol::LINEAR;

/// The most spans along the spine a pipe's surface is fitted with before it is refused.
const MOST_SPANS: usize = 1 << 13;

/// The points at `radius` from a plane curve, its spine, over the spine's parameters `range`:
/// `c(u) + r·(cos v·n + sin v·m(u))`, with `n` the unit normal of the spine's plane and `m(u) =
/// n × T(u)` square to the spine's unit tangent `T` in that plane. A pipe's points are the same
/// whatever frame turns about its spine, but its parameters are not: a frame got by integrating
/// along the spine, as one that turns as little as it can (Wang, Jüttler, Zheng and Liu,
/// *Computation of rotation minimizing frames*, ACM Transactions on Graphics 27(1), 2008), is
/// known only as nearly as the integration goes. A plane curve's frame is exact in closed form:
/// `n` is fixed and `m` is the tangent turned a quarter turn in the plane, defined wherever the
/// spine is regular. A spine off every plane has no such frame and is not made a pipe. The radial
/// direction `cos v·n + sin v·m` is the pipe's outward normal while the radius is less than the
/// spine's radius of curvature.
#[derive(Clone, Debug, PartialEq)]
pub(crate) struct Pipe {
    pub spine: Curve,
    pub range: (f64, f64),
    pub radius: f64,
    pub normal: Vec3,
}

impl Pipe {
    /// The pipe of `radius` about `spine` over `range`, if the spine lies in a plane: a line in
    /// every plane through it, a circle or an ellipse in its frame's, a spline in its control
    /// points' when they are coplanar (it lies in their hull). `None` for a spine off every plane
    /// or a radius not above the tolerance.
    pub(crate) fn new(spine: Curve, range: (f64, f64), radius: f64) -> Option<Pipe> {
        if !(radius > tol::LINEAR && radius.is_finite()) {
            return None;
        }
        let normal = plane_normal(&spine, range)?;
        Some(Pipe {
            spine,
            range,
            radius,
            normal,
        })
    }

    /// The spine's point and derivative at `u`, the unit vector `m(u)` and its derivative.
    pub(crate) fn frame(&self, u: f64) -> (Point3, Vec3, Vec3, Vec3) {
        let (c, d, dd) = self.spine.d2(u);
        let n = self.normal;
        let w = n.cross(d);
        let len = w.norm().max(1e-300);
        let m = w * (1.0 / len);
        let dw = n.cross(dd);
        let dm = dw * (1.0 / len) - w * (w.dot(dw) / (len * len * len));
        (c, d, m, dm)
    }

    /// The pipe's point at `(u, v)`, exactly.
    #[cfg(test)]
    pub(crate) fn at(&self, u: f64, v: f64) -> Point3 {
        let (c, _, m, _) = self.frame(u);
        let (sv, cv) = v.sin_cos();
        c + (self.normal * cv + m * sv) * self.radius
    }

    /// The B-spline surface of the pipe over its range, its circles exact and its run along the
    /// spine fitted to [`PIPE_FIT`]; each circle starts at the angle `start` and turns the way `v`
    /// does, so a face that keeps to one side of the pipe need not cross the surface's seam.
    ///
    /// Round the pipe each section is the circle of radius `r` about `c(u)` in the plane of `n` and
    /// `m(u)`, the rational quadratic of nine control points on the square about it, weights 1 and
    /// √2/2 by turns (Piegl and Tiller, *The NURBS Book*, 2nd ed., §7.5); its control points are
    /// `c + r·(α·n + β·m)` for the square's corners and sides `(α, β)`. Along the spine, `c` and `m`
    /// are each the C¹ cubic through their values and exact derivatives at the same nodes: the
    /// spine's breakpoints, four even steps between each, and the middles of the spans halved
    /// until they fit. Interpolation is linear, so every control column is `c̃ + r·(α·n + β·m̃)`
    /// and each section is exactly a circle about `c̃(u)` of radius `r·|m̃(u)|`, `m̃` keeping square
    /// to `n`. The surface then strays from the pipe by no more than `|c̃ − c| + r·|m̃ − m|`. That is
    /// read at every span's middle, where the error of the cubic through a smooth function's
    /// values and slopes at a span's ends, `f⁗(ξ)·(u − a)²(u − b)²/24`, peaks, and a span is halved
    /// until it is within [`PIPE_FIT`] there. `None` where that takes more than [`MOST_SPANS`]
    /// spans.
    pub(crate) fn fitted(&self, start: f64) -> Option<NurbsSurface> {
        let (t0, t1) = self.range;
        let mut cuts = vec![t0];
        cuts.extend(
            self.spine
                .breakpoints(t0, t1)
                .into_iter()
                .filter(|&k| k > t0 + 1e-12 && k < t1 - 1e-12),
        );
        cuts.push(t1);
        let cuts: Vec<f64> = cuts
            .windows(2)
            .flat_map(|w| (0..4).map(move |k| w[0] + (w[1] - w[0]) * k as f64 / 4.0))
            .chain([t1])
            .collect();
        // Each span's error is read at its middle, where the cubic through its ends' values and
        // slopes is `(f₀ + f₁)/2 + h·(f₀′ − f₁′)/8`; a span not within the fit is halved.
        let mut nodes: Vec<(f64, (Point3, Vec3, Vec3, Vec3))> =
            cuts.iter().map(|&u| (u, self.frame(u))).collect();
        loop {
            let mut next = vec![nodes[0]];
            let mut split = false;
            for w in nodes.windows(2) {
                let ((a, fa), (b, fb)) = (w[0], w[1]);
                let (h, u) = (b - a, 0.5 * (a + b));
                let f = self.frame(u);
                let c = (fa.0 + fb.0) * 0.5 + (fa.1 - fb.1) * (h / 8.0);
                let m = (fa.2 + fb.2) * 0.5 + (fa.3 - fb.3) * (h / 8.0);
                if (c - f.0).norm() + self.radius * (m - f.2).norm() > PIPE_FIT {
                    next.push((u, f));
                    split = true;
                }
                next.push(w[1]);
            }
            nodes = next;
            if !split {
                break;
            }
            if nodes.len() > MOST_SPANS {
                return None;
            }
        }
        // The cubics as one B-spline with every inner node a double knot: the two control points
        // beside a node carry its value, which lies between them in the ratio of the spans.
        let mut cs = vec![nodes[0].1.0];
        let mut ms = vec![nodes[0].1.2];
        let mut knots = vec![t0; 4];
        for (j, w) in nodes.windows(2).enumerate() {
            let ((a, fa), (b, fb)) = (w[0], w[1]);
            let h = b - a;
            cs.extend([fa.0 + fa.1 * (h / 3.0), fb.0 - fb.1 * (h / 3.0)]);
            ms.extend([fa.2 + fa.3 * (h / 3.0), fb.2 - fb.3 * (h / 3.0)]);
            if j + 2 < nodes.len() {
                knots.extend([b, b]);
            }
        }
        let last = nodes[nodes.len() - 1].1;
        cs.push(last.0);
        ms.push(last.2);
        knots.extend([t1; 4]);
        self.net(&knots, &cs, &ms, start).ok()
    }

    /// The surface of control columns `c + r·(α·n + β·m)` for the circle's nine points.
    fn net(&self, knots: &[f64], cs: &[Vec3], ms: &[Vec3], start: f64) -> Result<NurbsSurface> {
        let (s, c) = start.sin_cos();
        let w = FRAC_1_SQRT_2;
        // The square's corners and sides from the angle `start`, turned the way `v` runs.
        let square = [
            (1.0, 0.0, 1.0),
            (1.0, 1.0, w),
            (0.0, 1.0, 1.0),
            (-1.0, 1.0, w),
            (-1.0, 0.0, 1.0),
            (-1.0, -1.0, w),
            (0.0, -1.0, 1.0),
            (1.0, -1.0, w),
            (1.0, 0.0, 1.0),
        ]
        .map(|(x, y, wt)| (x * c - y * s, x * s + y * c, wt));
        let n = self.normal;
        let mut ctrl = Vec::with_capacity(cs.len() * 9);
        let mut weights = Vec::with_capacity(cs.len() * 9);
        for (cc, m) in cs.iter().zip(ms) {
            for &(a, b, wt) in &square {
                ctrl.push(*cc + (n * a + *m * b) * self.radius);
                weights.push(wt);
            }
        }
        let vknots = vec![
            0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
        ];
        NurbsSurface::new(
            (3, 2),
            (knots.to_vec(), vknots),
            (cs.len(), 9),
            ctrl,
            Some(weights),
        )
    }
}

/// The unit normal of a plane `c` lies in over `range`, exactly: the frame's for a conic, the
/// normal of its control points' plane for a spline, which lies in their hull; for a line, any
/// direction square to it. `None` where no plane holds it.
fn plane_normal(c: &Curve, (t0, t1): (f64, f64)) -> Option<Vec3> {
    let coplanar = |pts: &[Point3]| -> Option<Vec3> {
        let o = *pts.first()?;
        let size = pts.iter().map(|p| p.dist(o)).fold(0.0, f64::max).max(1.0);
        let n = pts.iter().find_map(|a| {
            pts.iter().find_map(|b| {
                let k = (*a - o).cross(*b - o);
                (k.norm() > 1e-9 * size * size).then(|| k.unit()).flatten()
            })
        })?;
        pts.iter()
            .all(|p| n.dot(*p - o).abs() <= tol::LINEAR)
            .then_some(n)
    };
    match c {
        Curve::Line(l) => {
            let hint = if l.dir.x.abs() < 0.9 {
                Vec3::X
            } else {
                Vec3::Y
            };
            l.dir.cross(hint).unit()
        }
        Curve::Circle(k) => Some(k.frame.z),
        Curve::Ellipse(k) => Some(k.frame.z),
        Curve::BSpline(s) => coplanar(s.control_points()),
        Curve::Intersection(x) => coplanar(x.approx.control_points()),
        Curve::Nurbs(s) => coplanar(s.control_points()),
    }
    .filter(|_| t1 > t0)
}
