//! The points on a sheet's front within a distance of it, as the union of a piece for each face,
//! crease and corner (Rossignac and Requicha 1986): the slab each face sweeps moving along its
//! normal, the sector of the tube about each crease the front turns convex at that lies between
//! its two faces' normals, and the part of the ball about each corner where such creases meet that
//! lies within the cone of its faces' normals. Where the front turns concave the slabs overlap, cut
//! at the plane bisecting the crease where it closes to an acute wedge, and where two faces meet
//! tangentially their slabs share a side. A convex round within tolerance of a mitre can also be
//! replaced by a shared plane where the neighboring pieces meet across it.

use crate::hash::HashMap;
use std::collections::BTreeSet;
use std::f64::consts::{PI, TAU};

use super::slab::{coedge_normal, offset_curve, offset_wall, sewn_slab};
use crate::{
    boolean,
    ctx::Ctx,
    edit::near::{ball, group_slab_of, slab_groups, slab_of},
    error::{Error, Result},
    geom::{Circle, Curve, Line, NurbsSurface, Surface},
    loft::rail::{Hom, hom, interpolation_pieces, point},
    math::{Frame, Point3, Vec2, Vec3},
    pick::{concave_edges, convex_edges},
    profile::{NamedSegment, Profile},
    sew::{Piece, Span, sew, simplest},
    sweep::{extrude, revolve},
    tol,
    topo::{Brep, CoedgeId, EdgeId, FaceId, FaceName, VertexId},
};

/// The feature of the names that mark, while a thicken runs, the faces lying on sheet face `i`: no
/// design's feature.
pub(super) const ON_SHEET: &str = "\u{1}sheet";

fn unsupported<T>(why: &str) -> Result<T> {
    Err(Error::Unsupported(why.to_string()))
}

/// The name marking a face that lies on face `f` of the sheet.
pub(super) fn on_sheet(f: FaceId) -> FaceName {
    FaceName::new(ON_SHEET, f.index().to_string())
}

/// Face `f`'s outward normal at the point of its surface nearest `p`.
fn outward(s: &Brep, f: FaceId, p: Point3) -> Vec3 {
    let face = s.face(f);
    let uv = crate::measure::face_params(s, f, p);
    let n = face.surface.normal(uv.x, uv.y);
    if face.reversed { -n } else { n }
}

/// The points within `d` of `sheet` on its front, as the union of its faces' slabs, its convex
/// creases' sectors and its corners' ball pieces. Each face lying on sheet face `f` is marked
/// [`on_sheet`]`(f)`, each face of a slab on the far side of `f` carries `f`'s names, its sides are
/// `<feature>.side` and the rest `<feature>.round`.
pub(super) fn front(sheet: &Brep, d: f64, feature: &str) -> Result<Brep> {
    let concave = concave_edges(sheet)?;
    let convex = convex_edges(sheet)?;
    if concave.is_empty()
        && let Some(mitres) = convex_mitres(sheet, &convex, d)
        && !mitres.creases.is_empty()
        && convex_planar_sheet(sheet)
    {
        let result = mitred_front(sheet, &convex, &mitres, d, feature);
        // A short face may run out before its moved walls meet. Keep the rounded construction
        // available in that case.
        if result.is_ok() {
            return result;
        }
        return rounded_front(sheet, d, feature, &concave, &convex).or(result);
    }
    rounded_front(sheet, d, feature, &concave, &convex)
}

fn rounded_front(
    sheet: &Brep,
    d: f64,
    feature: &str,
    concave: &[EdgeId],
    convex: &[EdgeId],
) -> Result<Brep> {
    let mut parts = Vec::new();
    // Faces on one closed extrusion that run round its whole curve between them take one slab,
    // trimmed as a whole past the curve's radius of curvature, as a solid's do: a part of the
    // curve alone may have its parallel cut away at its end.
    for group in slab_groups(sheet, sheet.face_ids()) {
        // Each slab with the faces it is of.
        let slabs: Vec<(Vec<FaceId>, Brep)> = match group[..] {
            [f] => vec![(vec![f], face_slab(sheet, f, d, feature)?)],
            _ => match group_slab(sheet, &group, d, feature) {
                Ok(slab) => vec![(group.clone(), slab)],
                // Faces that do not make one band round the curve take a slab each.
                Err(e) => {
                    let mut each = Vec::new();
                    for &f in &group {
                        let slab = face_slab(sheet, f, d, feature).map_err(|_| e.clone())?;
                        each.push((vec![f], slab));
                    }
                    each
                }
            },
        };
        for (of, mut slab) in slabs {
            for f in of {
                slab = mitred(sheet, f, slab, concave, d, feature)?;
            }
            parts.push(slab);
        }
    }
    let mitres = ConvexMitres::default();
    let mut fitted_ends = BTreeSet::new();
    for &e in convex {
        let (part, fitted) = sector(sheet, e, d, feature, &mitres)?;
        parts.push(part);
        if fitted {
            let edge = sheet.edge(e);
            fitted_ends.extend([edge.start, edge.end]);
        }
    }
    for v in corners(sheet, convex, &mitres)? {
        parts.push(corner(sheet, v, d, feature, fitted_ends.contains(&v))?);
    }
    let refs: Vec<&Brep> = parts.iter().collect();
    boolean::union_all(&refs)
}

/// On a convex planar sheet the slabs, sectors and ball pieces have disjoint interiors.
fn convex_planar_sheet(sheet: &Brep) -> bool {
    sheet.shell_ids().count() == 1
        && sheet.edge_ids().all(|e| straight_edge(sheet, e).is_some())
        && sheet.face_ids().all(|f| {
            let face = sheet.face(f);
            let Surface::Plane(p) = &face.surface else {
                return false;
            };
            let n = if face.reversed { -p.frame.z } else { p.frame.z };
            sheet
                .vertex_ids()
                .all(|v| (sheet.vertex(v).point - p.frame.origin).dot(n) <= tol::LINEAR)
        })
}

/// Sew the outside of the slab, sector and ball cells. Their shared walls and caps are internal
/// by construction, so the nearly tangent faces need no Boolean classification at the mitre.
fn mitred_front(
    sheet: &Brep,
    convex: &[EdgeId],
    mitres: &ConvexMitres,
    d: f64,
    feature: &str,
) -> Result<Brep> {
    let mut pieces = Vec::new();
    for f in sheet.face_ids() {
        mitred_slab_faces(sheet, f, mitres, d, &mut pieces)?;
    }
    let rounded: Vec<_> = convex
        .iter()
        .copied()
        .filter(|e| !mitres.creases.contains(e))
        .collect();
    let mut ends = HashMap::default();
    for &e in &rounded {
        let edge = sheet.edge(e);
        for v in [edge.start, edge.end] {
            *ends.entry(v).or_insert(0) += 1;
        }
    }
    for &e in &rounded {
        let (solid, _) = sector(sheet, e, d, feature, mitres)?;
        let line = straight_edge(sheet, e).expect("a convex planar sheet's edge is straight");
        let edge = sheet.edge(e);
        for f in solid.face_ids() {
            let keep = match &solid.face(f).surface {
                Surface::Cylinder(_) => true,
                Surface::Plane(p) => [edge.start, edge.end].into_iter().any(|v| {
                    ends[&v] == 1
                        && !mitres.planes.contains_key(&v)
                        && p.frame.z.cross(line.dir).norm() <= tol::ANGULAR
                        && (sheet.vertex(v).point - p.frame.origin)
                            .dot(p.frame.z)
                            .abs()
                            <= tol::LINEAR
                }),
                _ => false,
            };
            if keep {
                pieces.push(round_face(&solid, f));
            }
        }
    }
    for v in corners(sheet, &rounded, mitres)? {
        let solid = corner(sheet, v, d, feature, false)?;
        pieces.extend(
            solid
                .face_ids()
                .filter(|&f| matches!(solid.face(f).surface, Surface::Sphere(_)))
                .map(|f| round_face(&solid, f)),
        );
    }
    let mut out = sew(&pieces, tol::LINEAR, feature)?;
    for f in out.face_ids().collect::<Vec<_>>() {
        let name = &out
            .face(f)
            .names
            .iter()
            .next()
            .expect("a sewn face's name")
            .face;
        if let Some(index) = name.strip_prefix("base:") {
            out.set_face_names(f, [FaceName::new(ON_SHEET, index)].into_iter().collect());
        } else if let Some(index) = name.strip_prefix("top:") {
            let index = index.parse().expect("an offset face's sheet index");
            let source = sheet.face_ids().nth(index).expect("a face of the sheet");
            out.set_face_names(f, sheet.face(source).names.clone());
        }
    }
    Ok(out)
}

fn round_face(solid: &Brep, f: FaceId) -> Piece {
    let face = solid.face(f);
    let loops = face
        .loops
        .iter()
        .map(|&lp| {
            solid
                .lp(lp)
                .coedges
                .iter()
                .filter_map(|&c| {
                    let co = solid.coedge(c);
                    let edge = solid.edge(co.edge);
                    let (a, b) = edge.range;
                    let (a, b) = if co.reversed { (b, a) } else { (a, b) };
                    Some(Span::new(edge.curve.clone()?, a, b))
                })
                .collect()
        })
        .collect();
    Piece::bounded(face.surface.clone(), loops, "round")
}

#[derive(Default)]
struct ConvexMitres {
    creases: BTreeSet<EdgeId>,
    planes: HashMap<VertexId, Vec3>,
}

fn straight_edge(sheet: &Brep, e: EdgeId) -> Option<Line> {
    let x = sheet.edge(e);
    let span = simplest(Span::new(x.curve.clone()?, x.range.0, x.range.1));
    match span.curve {
        Curve::Line(l) => Some(l),
        _ => None,
    }
}

/// Replace a thin round by the two offset planes meeting on their bisector. At a vertex where
/// the bisectors agree and the remaining edges and normals reflect across the plane, the sector
/// caps on that plane coincide. They close the corner directly, with no ball piece between them.
fn convex_mitres(sheet: &Brep, convex: &[EdgeId], d: f64) -> Option<ConvexMitres> {
    let mut out = ConvexMitres::default();
    for e in sheet.edge_ids() {
        let &[cf, cg] = sheet.edge_uses(e) else {
            continue;
        };
        let (f, g) = (sheet.coedge_face(cf), sheet.coedge_face(cg));
        let normal = |f| {
            let face = sheet.face(f);
            let Surface::Plane(p) = &face.surface else {
                return None;
            };
            Some(if face.reversed { -p.frame.z } else { p.frame.z })
        };
        let (Some(a), Some(b)) = (normal(f), normal(g)) else {
            continue;
        };
        let turn = a.cross(b);
        if turn.norm() <= tol::ANGULAR {
            continue;
        }
        let cosine = (a + b).norm() * 0.5;
        // sec(θ/2) − 1 = sin²(θ/2) / (cos(θ/2) · (1 + cos(θ/2))).
        let sine2 = (a - b).norm2() * 0.25;
        if d * sine2 > tol::LINEAR * cosine * (1.0 + cosine) {
            continue;
        }
        let Some(line) = straight_edge(sheet, e) else {
            continue;
        };
        // Test the convex turn even below the angular cutoff used by convex_edges.
        let along = if sheet.coedge(cf).reversed {
            -line.dir
        } else {
            line.dir
        };
        if turn.dot(along) <= 0.0 {
            continue;
        }
        let plane = line.dir.cross(a + b).unit()?;
        let x = sheet.edge(e);
        for v in [x.start, x.end] {
            let shared = out.planes.entry(v).or_insert(plane);
            if shared.cross(plane).norm() > tol::ANGULAR {
                return None;
            }
        }
        out.creases.insert(e);
    }
    for (&v, &plane) in &out.planes {
        let p = sheet.vertex(v).point;
        let reflect = |n: Vec3| n - plane * (2.0 * n.dot(plane));
        let mut ends = Vec::new();
        for e in sheet.edge_ids() {
            let x = sheet.edge(e);
            if (x.start != v && x.end != v) || out.creases.contains(&e) {
                continue;
            }
            let line = straight_edge(sheet, e)?;
            let dir = if x.start == v { line.dir } else { -line.dir };
            if dir.dot(plane).abs() <= tol::ANGULAR
                || (sheet.edge_uses(e).len() != 1 && !convex.contains(&e))
            {
                return None;
            }
            let normals: Vec<_> = sheet
                .edge_uses(e)
                .iter()
                .map(|&c| {
                    let f = sheet.coedge_face(c);
                    matches!(sheet.face(f).surface, Surface::Plane(_)).then(|| outward(sheet, f, p))
                })
                .collect::<Option<_>>()?;
            ends.push((dir, normals));
        }
        while let Some((dir, normals)) = ends.pop() {
            let reflected = reflect(dir);
            let other = ends.iter().position(|(t, ns)| {
                t.dist(reflected) <= tol::ANGULAR
                    && ns.len() == normals.len()
                    && normals
                        .iter()
                        .all(|&n| ns.iter().any(|&m| m.dist(reflect(n)) <= tol::ANGULAR))
            })?;
            ends.swap_remove(other);
        }
    }
    Some(out)
}

fn mitred_slab_faces(
    sheet: &Brep,
    f: FaceId,
    mitres: &ConvexMitres,
    d: f64,
    pieces: &mut Vec<Piece>,
) -> Result<()> {
    let face = sheet.face(f);
    let mut base = Vec::new();
    let mut top = Vec::new();
    for &lp in &face.loops {
        let coedges = &sheet.lp(lp).coedges;
        let points: Vec<_> = coedges
            .iter()
            .map(|&c| sheet.vertex(sheet.coedge_start(c)).point)
            .collect();
        let n = outward(sheet, f, points[0]);
        let count = points.len();
        let walls: Vec<_> = coedges
            .iter()
            .enumerate()
            .map(|(i, &c)| {
                let e = sheet.coedge(c).edge;
                if mitres.creases.contains(&e) {
                    mitres.planes[&sheet.coedge_start(c)]
                } else {
                    (points[(i + 1) % count] - points[i])
                        .cross(n)
                        .unit_or_zero()
                }
            })
            .collect();
        let mut moved = Vec::new();
        for (i, &p) in points.iter().enumerate() {
            let along = walls[(i + count - 1) % count].cross(walls[i]);
            let height = along.dot(n);
            if height.abs() <= tol::ANGULAR {
                if !mitres.creases.contains(&sheet.coedge(coedges[i]).edge)
                    && !mitres
                        .creases
                        .contains(&sheet.coedge(coedges[(i + count - 1) % count]).edge)
                {
                    moved.push(p + n * d);
                    continue;
                }
                return unsupported("a mitred sheet slab with parallel walls at a vertex");
            }
            moved.push(p + along * (d / height));
        }
        let mut below = Vec::new();
        let mut above = Vec::new();
        for i in 0..count {
            let j = (i + 1) % count;
            below.push(Span::line(points[i], points[j])?);
            above.push(Span::line(moved[i], moved[j])?);
            if sheet.edge_uses(sheet.coedge(coedges[i]).edge).len() == 1 {
                let mut back = above[i].clone();
                std::mem::swap(&mut back.t0, &mut back.t1);
                pieces.push(Piece::planar(
                    vec![vec![
                        below[i].clone(),
                        Span::line(points[j], moved[j])?,
                        back,
                        Span::line(moved[i], points[i])?,
                    ]],
                    "side",
                )?);
            }
        }
        base.push(below);
        top.push(above);
    }
    pieces.push(Piece::bounded(
        face.surface.clone(),
        base,
        &format!("base:{}", f.index()),
    ));
    pieces.push(Piece::planar(top, &format!("top:{}", f.index()))?);
    Ok(())
}

/// The slab sheet face `f` sweeps moving `d` along its normal, its faces named as [`front`] says:
/// swept from a profile where the face's surface is a plane, an analytic surface of revolution or
/// an extrusion ([`slab_of`]), sewn from the face, its fitted offset and the walls its edges sweep
/// on a surface of revolution, a ruled surface or a B-spline surface ([`sewn_slab`]).
fn face_slab(sheet: &Brep, f: FaceId, d: f64, feature: &str) -> Result<Brep> {
    let mut out = match &sheet.face(f).surface {
        Surface::Revolution(_) | Surface::Ruled(_) | Surface::Nurbs(_) => {
            sewn_slab(sheet, f, d, feature)?
        }
        _ => slab_of(&Ctx::NONE, sheet, f, d, feature)?,
    };
    let surface = &sheet.face(f).surface;
    let side: BTreeSet<FaceName> = std::iter::once(FaceName::new(feature, "side")).collect();
    for g in out.face_ids().collect::<Vec<_>>() {
        let names = if boolean::same_domain(&out.face(g).surface, surface) {
            std::iter::once(on_sheet(f)).collect()
        } else if far_side(&out, g, sheet, f, d) {
            sheet.face(f).names.clone()
        } else {
            side.clone()
        };
        out.set_face_names(g, names);
    }
    Ok(out)
}

/// The one slab of sheet faces `group`, on one closed extrusion and run round its whole curve
/// between them ([`group_slab_of`]), its faces named as [`front`] says: each face lying on their
/// surface or on its offset after the sheet face it lies on or over, or after all of them where
/// its middle lies over none.
fn group_slab(sheet: &Brep, group: &[FaceId], d: f64, feature: &str) -> Result<Brep> {
    let mut out = group_slab_of(&Ctx::NONE, sheet, group, d, feature)?;
    let surface = &sheet.face(group[0]).surface;
    let side: BTreeSet<FaceName> = std::iter::once(FaceName::new(feature, "side")).collect();
    // The sheet face of `group` that the point of the surface nearest `p` lies in.
    let under = |p: Point3| {
        let uv = surface.project(p);
        let foot = surface.eval(uv.x, uv.y);
        group.iter().copied().find(|&f| {
            !matches!(
                boolean::face_domain(sheet, f).locate(foot),
                boolean::domain::Where::Outside
            )
        })
    };
    for g in out.face_ids().collect::<Vec<_>>() {
        let Some(uv) = boolean::face_domain(&out, g).interior_point() else {
            continue;
        };
        let p = out.face(g).surface.eval(uv.x, uv.y);
        let on = boolean::same_domain(&out.face(g).surface, surface);
        let names = if on || group.iter().any(|&f| far_side(&out, g, sheet, f, d)) {
            match under(p) {
                Some(f) if on => std::iter::once(on_sheet(f)).collect(),
                Some(f) => sheet.face(f).names.clone(),
                None if on => group.iter().map(|&f| on_sheet(f)).collect(),
                None => group
                    .iter()
                    .flat_map(|&f| sheet.face(f).names.clone())
                    .collect(),
            }
        } else {
            side.clone()
        };
        out.set_face_names(g, names);
    }
    Ok(out)
}

/// Whether face `g` of a slab lies `d` from sheet face `f`'s surface and parallel to it: the face
/// the slab's far side moved to.
fn far_side(slab: &Brep, g: FaceId, sheet: &Brep, f: FaceId, d: f64) -> bool {
    let Some(uv) = boolean::face_domain(slab, g).interior_point() else {
        return false;
    };
    let surface = &slab.face(g).surface;
    let p = surface.eval(uv.x, uv.y);
    let on = &sheet.face(f).surface;
    let st = on.project(p);
    let q = on.eval(st.x, st.y);
    let n = surface.normal(uv.x, uv.y);
    (p.dist(q) - d).abs() <= tol::LINEAR.max(1e-9 * d)
        && n.cross(on.normal(st.x, st.y)).norm() <= tol::ANGULAR
}

/// Slab `slab` of sheet face `f` less what it sweeps past the plane bisecting each crease of
/// `concave` beside `f` whose faces' normals are more than a right angle apart. There the front
/// closes to an acute wedge, and the slab's side at the crease, along `f`'s normal, would leave the
/// wedge across the other face; past the bisecting plane every point is nearer that face, whose
/// slab holds it. The slabs so cut meet in the plane, and their union is the wedge's points within
/// `d` of its faces, its faces on the sheet running all the way to the crease.
fn mitred(
    sheet: &Brep,
    f: FaceId,
    mut slab: Brep,
    concave: &[EdgeId],
    d: f64,
    feature: &str,
) -> Result<Brep> {
    for &e in concave {
        let Some((a, b)) = faces_of(sheet, e) else {
            continue;
        };
        let g = match (a == f, b == f) {
            (true, false) => b,
            (false, true) => a,
            _ => continue,
        };
        let x = sheet.edge(e);
        let acute = |p: Point3| outward(sheet, f, p).dot(outward(sheet, g, p)) < -tol::ANGULAR;
        let Some(Curve::Line(l)) = &x.curve else {
            if x.curve.as_ref().is_some_and(|c| acute(c.eval(x.range.0))) {
                return unsupported("a sheet creased to an acute wedge along a curve");
            }
            continue;
        };
        let (t0, t1) = x.range;
        let p0 = l.origin + l.dir * t0;
        if !acute(p0) {
            continue;
        }
        let Some((nf, ng)) = line_normals(sheet, l, (t0, t1), f, g) else {
            return unsupported("a sheet creased to an acute wedge whose faces' normals turn");
        };
        let Some(bis) = (nf + ng).unit() else {
            return unsupported("a sheet folded flat on itself");
        };
        // The slab past the bisecting plane lies within d / cos α of the crease, α the angle
        // from either normal to the bisector: the moved face crosses the plane that far out.
        let reach = 2.0 * d / nf.dot(bis);
        let fr = Frame::new(p0, l.dir, bis)?;
        let away = if nf.dot(l.dir.cross(bis)) > 0.0 {
            reach
        } else {
            -reach
        };
        let p = Vec2::new;
        let mut pts = [
            p(-reach, 0.0),
            p(reach, 0.0),
            p(reach, away),
            p(-reach, away),
        ];
        if away < 0.0 {
            pts.reverse();
        }
        let side = format!("{feature}.side");
        let past = extrude(
            &Profile::polygon(&pts, &[side.as_str(); 4]),
            &fr,
            t1 - t0,
            feature,
        )?;
        slab = boolean::difference(&slab, &past)?;
    }
    Ok(slab)
}

/// The outward normals of faces `f` and `g` along line `l` from `t0` to `t1`, if each keeps its
/// direction along it, as [`plane_fixed`] decides: then the plane bisecting an acute wedge
/// ([`mitred`]) and the sector about a convex crease ([`sector`]) are each one prism along it.
/// Otherwise none are given, and the crease is refused.
fn line_normals(
    sheet: &Brep,
    l: &Line,
    (t0, t1): (f64, f64),
    f: FaceId,
    g: FaceId,
) -> Option<(Vec3, Vec3)> {
    let p0 = l.origin + l.dir * t0;
    let p1 = l.origin + l.dir * t1;
    let (nf, ng) = (outward(sheet, f, p0), outward(sheet, g, p0));
    (plane_fixed(&sheet.face(f).surface, p0, p1, nf)
        && plane_fixed(&sheet.face(g).surface, p0, p1, ng))
    .then_some((nf, ng))
}

/// Whether `surface` keeps one tangent plane, normal to `n`, along the straight segment from `p0`
/// to `p1` on it, decided from the surface's definition rather than from points along the line.
///
/// - A plane always does; so do a cylinder, a cone and an extrusion, each of whose straight lines
///   is a ruling (or lies in a flat strip) along which the tangent plane is fixed.
/// - A surface of revolution does where the segment lies in a half plane bounded by the axis: it
///   is then part of a meridian, the profile straight there, and the normal lies in the meridian's
///   plane square to it. A line off every such plane (a hyperboloid's) turns the normal; one
///   crossing the axis passes from one meridian to the other through a point where the normal is
///   not defined. Both are refused, as is a line on a plane turned about its normal that misses
///   the axis, whose normal is in fact fixed: the decision reads only the line against the axis.
/// - A ruled surface does where the segment is a ruling and the surface is developable along it:
///   the ruling `b − a` and the two curves' derivatives `a′`, `b′` there lie in one plane, which
///   then holds the derivative across, `(1 − v)·a′ + v·b′`, all along the ruling.
/// - A B-spline surface does where the segment is an isoparametric line whose control points, and
///   those of the derivative across it, lie in the plane (`NurbsSurface::tangent_plane_fixed`).
///   A straight crease along no isoparametric line is refused.
/// - A sphere and a torus hold no straight line.
pub(super) fn plane_fixed(surface: &Surface, p0: Point3, p1: Point3, n: Vec3) -> bool {
    let Some(dir) = (p1 - p0).unit() else {
        return false;
    };
    match surface {
        Surface::Plane(_) | Surface::Cylinder(_) | Surface::Cone(_) | Surface::Extrusion(_) => true,
        Surface::Revolution(r) => {
            let Some(axis) = r.axis.unit() else {
                return false;
            };
            // Each end out from the axis; the segment lies in the half plane through the axis
            // and the end further out where the other end does, the plane's points being their
            // straight combinations.
            let radial = |p: Point3| {
                let q = p - r.origin;
                q - axis * q.dot(axis)
            };
            let (a, b) = (radial(p0), radial(p1));
            let (far, near) = if a.norm() >= b.norm() { (a, b) } else { (b, a) };
            let Some(out) = far.unit() else {
                return false;
            };
            near.dot(axis.cross(out)).abs() <= tol::LINEAR && near.dot(out) >= -tol::LINEAR
        }
        Surface::Ruled(r) => {
            let u = surface.project(p0.lerp(p1, 0.5)).x;
            let along = |c: &Curve, range: (f64, f64)| {
                let (q, d) = c.d1(range.0 + u * (range.1 - range.0));
                (q, d * (range.1 - range.0))
            };
            let ((a, da), (b, db)) = (along(&r.a, r.a_range), along(&r.b, r.b_range));
            let Some(rule) = (b - a).unit() else {
                return false;
            };
            let off = |p: Point3| (p - a) - rule * (p - a).dot(rule);
            off(p0).norm() <= tol::LINEAR
                && off(p1).norm() <= tol::LINEAR
                && rule.dot(da.cross(db)).abs() <= tol::ANGULAR * da.norm() * db.norm()
        }
        Surface::Nurbs(s) => {
            let (a, b) = (surface.project(p0), surface.project(p1));
            s.tangent_plane_fixed(true, (a.x + b.x) / 2.0, (a.y, b.y), p0, dir, n)
                || s.tangent_plane_fixed(false, (a.y + b.y) / 2.0, (a.x, b.x), p0, dir, n)
        }
        Surface::Sphere(_) | Surface::Torus(_) => false,
    }
}

/// The two faces using edge `e`.
fn faces_of(sheet: &Brep, e: EdgeId) -> Option<(FaceId, FaceId)> {
    match sheet.edge_uses(e) {
        [a, b] => Some((sheet.coedge_face(*a), sheet.coedge_face(*b))),
        _ => None,
    }
}

/// The profile of the sector of radius `d` about `center` from direction `a` to direction `b`, the
/// lesser way round, its sides named `<feature>.round`.
fn sector_profile(center: Vec2, a: Vec2, b: Vec2, d: f64, feature: &str) -> Profile {
    let (from, to) = (a.y.atan2(a.x), b.y.atan2(b.x));
    let sweep = (to - from + PI).rem_euclid(TAU) - PI;
    let (start, sweep) = if sweep >= 0.0 {
        (from, sweep)
    } else {
        (to, -sweep)
    };
    let polar = |t: f64| center + Vec2::new(t.cos(), t.sin()) * d;
    let name = format!("{feature}.round");
    Profile::outline(vec![
        NamedSegment::line(center, polar(start), &name),
        NamedSegment::arc(center, d, start, sweep, &name),
        NamedSegment::line(polar(start + sweep), center, &name),
    ])
}

/// Every face of `b` named `<feature>.round`.
fn rounded(mut b: Brep, feature: &str) -> Brep {
    let name: BTreeSet<FaceName> = std::iter::once(FaceName::new(feature, "round")).collect();
    for g in b.face_ids().collect::<Vec<_>>() {
        b.set_face_names(g, name.clone());
    }
    b
}

/// The sector of the tube of radius `d` about crease `e` between its two faces' normals: a straight
/// crease's whose normals keep their directions along it, extruded, and a circle's whose normals
/// turn with it about its axis, turned. Any other curve takes a fitted sector, which the returned
/// flag marks.
fn sector(
    sheet: &Brep,
    e: EdgeId,
    d: f64,
    feature: &str,
    mitres: &ConvexMitres,
) -> Result<(Brep, bool)> {
    let &[cf, cg] = sheet.edge_uses(e) else {
        return unsupported("a crease of a sheet used by other than two faces");
    };
    let (f, g) = (sheet.coedge_face(cf), sheet.coedge_face(cg));
    let x = sheet.edge(e);
    let Some(source) = &x.curve else {
        return unsupported("a rounded crease along a degenerate edge");
    };
    let Span { curve, t0, t1 } = simplest(Span::new(source.clone(), x.range.0, x.range.1));
    let at = |k: usize| t0 + (t1 - t0) * k as f64 / 4.0;
    let fixed = || unsupported("a rounded crease whose faces' normals turn along it");
    let solid = match &curve {
        Curve::Line(l) => {
            let p0 = l.origin + l.dir * t0;
            let Some((nf, ng)) = line_normals(sheet, l, (t0, t1), f, g) else {
                return fixed();
            };
            let fr = Frame::new(p0, l.dir, nf)?;
            let flat = |v: Vec3| {
                let l = fr.dir_to_local(v);
                Vec2::new(l.x, l.y)
            };
            let profile = sector_profile(Vec2::ZERO, flat(nf), flat(ng), d, feature);
            let cuts = [(x.start, t0, l.dir), (x.end, t1, -l.dir)];
            let mut extension = [0.0; 2];
            for (i, (v, _, into)) in cuts.iter().enumerate() {
                if let Some(n) = mitres.planes.get(v) {
                    // The oblique cut can lie past the original cap by the radius times its
                    // slope along the axis. Leave the temporary cap clear of the cut.
                    extension[i] = d * (1.0 + n.cross(*into).norm() / n.dot(*into).abs());
                }
            }
            let start = Frame {
                origin: p0 - l.dir * extension[0],
                ..fr
            };
            let mut solid = extrude(
                &profile,
                &start,
                t1 - t0 + extension[0] + extension[1],
                feature,
            )?;
            for (v, t, into) in cuts {
                if let Some(&n) = mitres.planes.get(&v) {
                    let keep = if n.dot(into) > 0.0 { n } else { -n };
                    let half = boolean::half_space(&solid, l.origin + l.dir * t, keep)?;
                    solid = boolean::intersection(&solid, &half)?;
                }
            }
            solid
        }
        Curve::Circle(c) => {
            let axis = c.frame.z;
            // A normal as (out from the axis, along it) at parameter t, if it has no part along
            // the circle.
            let meridian = |n: Vec3, t: f64| {
                let r = c.frame.radial(t);
                (n.dot(axis.cross(r)).abs() <= tol::ANGULAR)
                    .then(|| Vec2::new(n.dot(r), n.dot(axis)))
            };
            let normals = |t: f64| {
                let p = curve.eval(t);
                meridian(outward(sheet, f, p), t).zip(meridian(outward(sheet, g, p), t))
            };
            let Some((nf, ng)) = normals(t0) else {
                return fixed();
            };
            for k in 1..=4 {
                match normals(at(k)) {
                    Some((a, b)) if a.dist(nf) <= tol::ANGULAR && b.dist(ng) <= tol::ANGULAR => {}
                    _ => return fixed(),
                }
            }
            let center = Vec2::new(c.radius, 0.0);
            let profile = sector_profile(center, nf, ng, d, feature);
            let reach = (0..=64).any(|k| {
                let a = nf.y.atan2(nf.x);
                let b = ng.y.atan2(ng.x);
                let sweep = (b - a + PI).rem_euclid(TAU) - PI;
                let t = a + sweep * k as f64 / 64.0;
                center.x + d * t.cos() < tol::LINEAR
            });
            if reach {
                return unsupported("a rounded crease about a circle whose round reaches its axis");
            }
            let x0 = c.frame.radial(t0);
            let plane = Frame::new(c.frame.origin, -axis.cross(x0), x0)?;
            let turn = (t1 - t0).min(TAU);
            revolve(&profile, &plane, c.frame.origin, axis, turn, feature)?
        }
        _ => {
            if x.start == x.end {
                return unsupported("a rounded crease that closes on itself");
            }
            let solid = fitted_sector(sheet, [cf, cg], source, x.range, d, feature)?;
            return Ok((rounded(solid, feature), true));
        }
    };
    Ok((rounded(solid, feature), false))
}

const ROUND_FIT: f64 = tol::LINEAR / 10.0;
const MAX_ROUND_STATIONS: usize = 512;

fn arc_controls(c: Point3, a: Vec3, b: Vec3, d: f64) -> Result<[Hom; 3]> {
    let w = (0.5 * (1.0 + a.dot(b).clamp(-1.0, 1.0))).sqrt();
    if w <= tol::ANGULAR {
        return unsupported("a rounded crease whose faces fold back on each other");
    }
    // The end tangents meet at the middle control, weighted by the cosine of half the turn.
    let middle = c + (a + b) * (d / (2.0 * w * w));
    Ok([hom(c + a * d, 1.0), hom(middle, w), hom(c + b * d, 1.0)])
}

fn arc_middle(controls: [Hom; 3]) -> Point3 {
    point(std::array::from_fn(|i| {
        0.25 * controls[0][i] + 0.5 * controls[1][i] + 0.25 * controls[2][i]
    }))
}

fn fit_round(
    curve: &Curve,
    (t0, t1): (f64, f64),
    arc_at: impl Fn(f64) -> Result<[Hom; 3]>,
) -> Result<NurbsSurface> {
    let mut breaks = vec![t0];
    breaks.extend(curve.breakpoints(t0, t1));
    breaks.push(t1);
    let limit = (MAX_ROUND_STATIONS - 1) / (breaks.len() - 1);
    if limit < 3 {
        return Err(Error::Numerical(
            "a rounded crease with too many spans to fit its arcs".into(),
        ));
    }
    let mut per = 8.min(limit);
    loop {
        let fine: Vec<_> = breaks
            .windows(2)
            .flat_map(|b| {
                (0..2 * per).map(move |k| b[0] + (b[1] - b[0]) * k as f64 / (2 * per) as f64)
            })
            .chain([t1])
            .collect();
        let arcs: Vec<_> = fine.iter().map(|&t| arc_at(t)).collect::<Result<_>>()?;
        let stations: Vec<_> = fine.iter().step_by(2).copied().collect();
        let along = interpolation_pieces(&stations, per)?;
        let rows: [Vec<Hom>; 3] = std::array::from_fn(|k| {
            let data: Vec<_> = arcs.iter().step_by(2).map(|arc| arc[k]).collect();
            along.apply(&data)
        });
        let mut worst: f64 = 0.0;
        for i in (1..fine.len()).step_by(2) {
            let got = std::array::from_fn(|k| along.eval(&rows[k], fine[i]));
            for (control, target) in got.into_iter().zip(arcs[i]) {
                worst = worst.max(point(control).dist(point(target)));
            }
            worst = worst.max(arc_middle(got).dist(arc_middle(arcs[i])));
        }
        if worst <= ROUND_FIT || (per == limit && worst <= tol::LINEAR) {
            let count = rows[0].len();
            let (points, weights) = (0..count)
                .flat_map(|i| rows.iter().map(move |row| (point(row[i]), row[i][3])))
                .unzip();
            return NurbsSurface::new(
                (along.degree, 2),
                (along.knots, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]),
                (count, 3),
                points,
                Some(weights),
            );
        }
        if per == limit {
            return Err(Error::Numerical(format!(
                "a rounded crease whose round misses its arcs by {worst:e} mm at the fit limit"
            )));
        }
        per = (2 * per).min(limit);
    }
}

fn fitted_sector(
    sheet: &Brep,
    [cf, cg]: [CoedgeId; 2],
    curve: &Curve,
    range: (f64, f64),
    d: f64,
    feature: &str,
) -> Result<Brep> {
    let (t0, t1) = range;
    let nf = |t| coedge_normal(sheet, cf, t);
    let ng = |t| coedge_normal(sheet, cg, t);
    let round = fit_round(curve, range, |t| {
        arc_controls(curve.eval(t), nf(t), ng(t), d)
    })?;
    let far_f = offset_curve(sheet, cf, curve, range, d)?;
    let far_g = offset_curve(sheet, cg, curve, range, d)?;
    let end = |t| {
        let (c, a, b) = (curve.eval(t), nf(t), ng(t));
        let Some(axis) = a.cross(b).unit() else {
            return unsupported("a rounded crease whose faces' normals are parallel at an end");
        };
        let arc = Span::new(
            Curve::Circle(Circle {
                frame: Frame::new(c, axis, a)?,
                radius: d,
            }),
            0.0,
            a.dot(b).clamp(-1.0, 1.0).acos(),
        );
        let cap = Piece::planar(
            vec![vec![
                Span::line(c, c + a * d)?,
                arc.clone(),
                Span::line(c + b * d, c)?,
            ]],
            "end",
        )?;
        Ok((arc, cap))
    };
    let (arc0, cap0) = end(t0)?;
    let (arc1, cap1) = end(t1)?;
    sew(
        &[
            offset_wall(curve, &far_f, range, false)?,
            offset_wall(curve, &far_g, range, false)?,
            Piece::bounded(
                Surface::Nurbs(Box::new(round)),
                vec![vec![
                    Span::new(far_f, t0, t1),
                    arc1,
                    Span::new(far_g, t1, t0),
                    Span::new(arc0.curve, arc0.t1, arc0.t0),
                ]],
                "round",
            ),
            cap0,
            cap1,
        ],
        tol::LINEAR,
        feature,
    )
}

/// The vertices of `sheet` where two or more creases in `convex` meet other than running on into
/// each other tangentially: the corners whose ball pieces the sectors leave uncovered. An error
/// where such a vertex is on the sheet's boundary or on a crease turned the other way.
fn corners(sheet: &Brep, convex: &[EdgeId], mitres: &ConvexMitres) -> Result<Vec<VertexId>> {
    let mut leaving: HashMap<VertexId, Vec<Vec3>> = HashMap::default();
    for &e in convex {
        let x = sheet.edge(e);
        let Some(c) = &x.curve else { continue };
        let (_, d0) = c.d1(x.range.0);
        let (_, d1) = c.d1(x.range.1);
        leaving.entry(x.start).or_default().push(d0);
        leaving.entry(x.end).or_default().push(-d1);
    }
    let concave = concave_edges(sheet)?;
    let mut out = Vec::new();
    for (v, dirs) in leaving {
        let smooth = dirs.len() == 2
            && dirs[0]
                .unit()
                .zip(dirs[1].unit())
                .is_some_and(|(a, b)| a.dot(b) <= -1.0 + tol::ANGULAR);
        if dirs.len() < 2 || smooth || mitres.planes.contains_key(&v) {
            continue;
        }
        let touches = |e: EdgeId| {
            let x = sheet.edge(e);
            x.start == v || x.end == v
        };
        if sheet
            .edge_ids()
            .any(|e| touches(e) && (sheet.edge_uses(e).len() == 1 || concave.contains(&e)))
        {
            return unsupported(
                "a rounded corner of a sheet on its boundary or beside a crease turned the other way",
            );
        }
        out.push(v);
    }
    out.sort();
    Ok(out)
}

/// The part of the ball of radius `d` about corner `v` within the cone its faces' normals span:
/// the ball cut by each plane through `v` that two of the normals span and the rest lie on one side
/// of.
fn corner(sheet: &Brep, v: VertexId, d: f64, feature: &str, fitted: bool) -> Result<Brep> {
    let p = sheet.vertex(v).point;
    let mut normals: Vec<Vec3> = Vec::new();
    for c in sheet.coedge_ids() {
        let x = sheet.edge(sheet.coedge(c).edge);
        if x.start != v && x.end != v {
            continue;
        }
        let n = outward(sheet, sheet.coedge_face(c), p);
        if !normals
            .iter()
            .any(|m| m.cross(n).norm() <= tol::ANGULAR && m.dot(n) > 0.0)
        {
            if fitted && normals.iter().any(|m| m.dot(n).abs() > tol::ANGULAR) {
                return unsupported(
                    "a rounded corner of a curved crease whose normals are not square",
                );
            }
            normals.push(n);
        }
    }
    let mut piece = ball(p, d, feature)?;
    for i in 0..normals.len() {
        for j in i + 1..normals.len() {
            let Some(m) = normals[i].cross(normals[j]).unit() else {
                continue;
            };
            let sides: Vec<f64> = normals.iter().map(|n| n.dot(m)).collect();
            let m = if sides.iter().all(|&s| s >= -tol::ANGULAR) {
                m
            } else if sides.iter().all(|&s| s <= tol::ANGULAR) {
                -m
            } else {
                continue;
            };
            let outside = boolean::half_space(&piece, p, -m)?;
            piece = boolean::difference(&piece, &outside)?;
        }
    }
    Ok(piece)
}
