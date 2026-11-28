//! The slab of a sheet face on a surface whose slab is not built by sweeping a profile: a surface
//! of revolution, a ruled surface or a B-spline surface. It is sewn from the face, the face moved
//! along its normal and the walls its edges sweep.

use std::collections::HashMap;

use super::near::plane_fixed;
use crate::{
    edit::tweak::{face_box, fit_offset_curve, offset_fitted},
    error::{Error, Result},
    geom::{Curve, Line, Revolution, Ruled, Surface},
    math::{Point3, Vec3},
    sew::{Piece, Span, sew},
    tol,
    topo::{Brep, CoedgeId, EdgeId, FaceId},
};

fn unsupported<T>(why: &str) -> Result<T> {
    Err(Error::Unsupported(why.to_string()))
}

/// The solid sheet face `f` sweeps moving `d` along its outward normal, sewn from three kinds of
/// piece (Rossignac and Requicha 1986, the slab of a face):
///
/// - the face itself;
/// - the face moved `d`, on its surface's offset fitted over the face's parameter box to within a
///   tenth of the tolerance ([`offset_fitted`]), which refuses an offset past a radius of
///   curvature: none of these surfaces has an exact offset of its own kind;
/// - for each edge, the wall it sweeps, `c(t) + s·n(c(t))` for `s` from 0 to `d`: ruled between the
///   edge's curve and its offset curve, fitted alike ([`fit_offset_curve`]) and run in the edge's
///   own parameter so the rulings lie along the normals. A straight edge along which the surface
///   keeps its tangent plane ([`plane_fixed`]) moves along one normal to a straight edge, and its
///   wall is a flat rectangle.
///
/// A face with a seam or a pole is refused: its sewn slab would be bounded by a wall of no width.
/// So is a face of revolution whose turned curve leaves every plane through the axis
/// ([`in_meridian_plane`]), and a slab whose pieces do not sew into a valid solid.
pub(super) fn sewn_slab(sheet: &Brep, f: FaceId, d: f64, feature: &str) -> Result<Brep> {
    let face = sheet.face(f);
    let surface = &face.surface;
    let natural = if face.reversed { -d } else { d };
    if let Surface::Revolution(r) = surface
        && !in_meridian_plane(r)
    {
        return unsupported(
            "the slab of a face of revolution whose turned curve leaves every plane through its \
             axis",
        );
    }
    let moved = offset_fitted(surface, natural, face_box(sheet, f))?;
    let mut uses: HashMap<EdgeId, usize> = HashMap::new();
    for &lp in &face.loops {
        for &c in &sheet.lp(lp).coedges {
            *uses.entry(sheet.coedge(c).edge).or_default() += 1;
        }
    }
    if uses.values().any(|&n| n > 1) {
        return unsupported(&format!(
            "the slab of a {} face with a seam",
            surface.kind()
        ));
    }
    let mut base = Vec::new();
    let mut top = Vec::new();
    let mut walls = Vec::new();
    for &lp in &face.loops {
        let (mut below, mut above) = (Vec::new(), Vec::new());
        for &c in &sheet.lp(lp).coedges {
            let co = sheet.coedge(c);
            let x = sheet.edge(co.edge);
            let Some(curve) = &x.curve else {
                return unsupported(&format!(
                    "the slab of a {} face with a pole",
                    surface.kind()
                ));
            };
            let (lo, hi) = x.range;
            let moved_curve = offset_curve(sheet, c, curve, (lo, hi), d)?;
            let (t0, t1) = if co.reversed { (hi, lo) } else { (lo, hi) };
            let (a0, a1) = (curve.eval(t0), curve.eval(t1));
            let (b0, b1) = (moved_curve.eval(t0), moved_curve.eval(t1));
            let wall = vec![
                Span::new(curve.clone(), t0, t1),
                Span::line(a1, b1)?,
                Span::new(moved_curve.clone(), t1, t0),
                Span::line(b0, a0)?,
            ];
            walls.push(match &moved_curve {
                Curve::Line(_) => Piece::planar(vec![wall], "side")?,
                _ => Piece::bounded(
                    Surface::Ruled(Box::new(Ruled {
                        a: curve.clone(),
                        a_range: (lo, hi),
                        b: moved_curve.clone(),
                        b_range: (lo, hi),
                    })),
                    vec![wall],
                    "side",
                ),
            });
            below.push(Span::new(curve.clone(), t0, t1));
            above.push(Span::new(moved_curve, t0, t1));
        }
        base.push(below);
        top.push(above);
    }
    let mut pieces = vec![
        Piece::bounded(surface.clone(), base, "face"),
        Piece::bounded(moved, top, "moved"),
    ];
    pieces.extend(walls);
    // The pieces meet where they were built to; where they do not, the fit has failed them.
    sew(&pieces, tol::LINEAR, feature).map_err(|e| match e {
        Error::InvalidInput(_) | Error::InvalidResult(_) => Error::Unsupported(format!(
            "the slab of a {} face, whose sewn pieces do not close: {e}",
            surface.kind()
        )),
        e => e,
    })
}

/// Whether the curve `r` turns lies in one plane through its axis, decided on the points that
/// span it: a line's two, a conic's centre and axes, a spline's control points (it lies in their
/// hull). [`offset_fitted`] moves such a curve along its normal in that plane, which is the
/// surface's normal there; a curve off every such plane, as the skew line turned to a
/// hyperboloid, has a normal out of its own plane, and its offset is not built that way.
fn in_meridian_plane(r: &Revolution) -> bool {
    let Some(axis) = r.axis.unit() else {
        return false;
    };
    let points: Vec<Point3> = match &r.curve {
        Curve::Line(l) => vec![l.origin, l.origin + l.dir],
        Curve::Circle(c) => vec![
            c.frame.origin,
            c.frame.origin + c.frame.x,
            c.frame.origin + c.frame.y,
        ],
        Curve::Ellipse(e) => vec![
            e.frame.origin,
            e.frame.origin + e.frame.x,
            e.frame.origin + e.frame.y,
        ],
        Curve::BSpline(b) => b.control_points().to_vec(),
        Curve::Nurbs(n) => n.control_points().to_vec(),
        Curve::Intersection(_) => return false,
    };
    let radial = |p: Point3| {
        let q = p - r.origin;
        q - axis * q.dot(axis)
    };
    let Some(far) = points
        .iter()
        .map(|&p| radial(p))
        .max_by(|a, b| a.norm().total_cmp(&b.norm()))
    else {
        return false;
    };
    let Some(across) = axis.cross(far).unit() else {
        return false;
    };
    points
        .iter()
        .all(|&p| radial(p).dot(across).abs() <= tol::LINEAR)
}

/// Edge `curve` of coedge `c` over `range` moved `d` along its face's outward normal at each of
/// its points, the normal taken where the coedge lies in the face's parameters: a line moved along
/// its one normal where the face's surface keeps its tangent plane along it, otherwise the moved
/// points fitted by a cubic in the edge's own parameter.
fn offset_curve(
    sheet: &Brep,
    c: CoedgeId,
    curve: &Curve,
    range: (f64, f64),
    d: f64,
) -> Result<Curve> {
    let face = sheet.face(sheet.coedge_face(c));
    let surface = &face.surface;
    let outward = |t: f64| -> Vec3 {
        let uv = sheet.coedge_uvs(c, &[t])[0];
        let n = surface.normal(uv.x, uv.y);
        if face.reversed { -n } else { n }
    };
    let (p0, p1) = (curve.eval(range.0), curve.eval(range.1));
    if let Curve::Line(l) = curve {
        let n = outward(range.0);
        if plane_fixed(surface, p0, p1, n) {
            return Ok(Curve::Line(Line {
                origin: l.origin + n * d,
                dir: l.dir,
            }));
        }
    }
    let at = |t: f64| -> Point3 { curve.eval(t) + outward(t) * d };
    let fit = fit_offset_curve(
        &at,
        range,
        curve.period(),
        &curve.breakpoints(range.0, range.1),
    )?;
    Ok(Curve::BSpline(fit))
}
