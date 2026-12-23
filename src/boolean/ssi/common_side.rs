//! Transverse intersections that follow a common side of two spline patches.
use super::{Curve, Point3, SsiCurve, tol};
use crate::geom::{NurbsCurve, NurbsSurface};
use std::borrow::Cow;

fn sides(s: &NurbsSurface) -> [(bool, f64); 4] {
    let ((u, x), (v, y)) = s.domain();
    [(true, u), (true, x), (false, v), (false, y)]
}

// In the same polynomial basis the gap is a convex combination of the
// control point differences, including between knots.
fn together(a: &NurbsCurve, b: &NurbsCurve) -> bool {
    a.degree() == b.degree()
        && a.knots() == b.knots()
        && a.control_points()
            .iter()
            .zip(b.control_points())
            .all(|(p, q)| p.dist(*q) <= tol::LINEAR)
}

pub(super) fn take(
    a: &NurbsSurface,
    b: &NurbsSurface,
    seeds: &mut Cow<'_, [Point3]>,
) -> Vec<SsiCurve> {
    if seeds.is_empty()
        || [a, b]
            .iter()
            .any(|s| s.weights().is_some() || s.u_period().is_some() || s.v_period().is_some())
    {
        return vec![];
    }
    let mut arcs = Vec::new();
    for (along, at) in sides(a) {
        let side = a.iso_curve(along, at);
        let (lo, hi) = side.domain();
        for (other, fixed) in sides(b) {
            let uv = |v: bool, x: f64, t: f64| if v { (x, t) } else { (t, x) };
            let (u, v) = uv(other, fixed, lo);
            if (if other { b.domain().1 } else { b.domain().0 }) != (lo, hi)
                || side.eval(lo).dist(b.eval(u, v)) > tol::LINEAR
                || !together(&side, &b.iso_curve(other, fixed))
            {
                continue;
            }
            let curve = Curve::Nurbs(Box::new(side.clone()));
            // Only consume transverse seeds. At a tangency another branch
            // can pass through the very same point.
            let on = |p: &Point3| {
                let t = curve.project(*p, lo, hi);
                let normal = |s: &NurbsSurface, (u, v)| {
                    let (_, x, y) = s.d1(u, v);
                    x.cross(y).unit_or_zero()
                };
                curve.eval(t).dist(*p) <= tol::LINEAR
                    && normal(a, uv(along, at, t))
                        .cross(normal(b, uv(other, fixed, t)))
                        .norm()
                        > tol::TANGENT
            };
            if seeds.iter().any(on) {
                seeds.to_mut().retain(|p| !on(p));
                arcs.push(SsiCurve {
                    closed: curve.eval(lo).dist(curve.eval(hi)) <= tol::LINEAR,
                    curve,
                    range: (lo, hi),
                    tangent: false,
                });
                break;
            }
        }
    }
    arcs
}
