//! [`super::offset`] of a convex polyhedron built face by face in closed form.
//!
//! The points within `d` of a convex body `K` are its Minkowski sum with the ball of radius `d`
//! (Schneider, *Convex Bodies: The Brunn–Minkowski Theory*, 2nd ed., 2014, §4.2). For a convex
//! polyhedron its boundary is made of three kinds of piece: each face moved out by `d` along its
//! normal, a strip of the cylinder of radius `d` about each edge between the two moved faces, and
//! a patch of the sphere of radius `d` about each vertex between its edges' cylinders. These are
//! the faces the general offset makes by moving the faces and rounding the convex edges, so each
//! carries the names that one gives it.
//!
//! Shrinking a convex polyhedron moves each face in and leaves its edges sharp: the result is the
//! intersection of the faces' half-spaces moved in, with the topology kept while no edge closes.

use std::collections::HashMap;

use crate::{
    check,
    error::{Error, Result},
    geom::{Circle, Curve, Cylinder, Line, Plane, Sphere, Surface},
    math::{Frame, Point3, Vec2, Vec3},
    pick::convex_edges,
    tol,
    topo::{Brep, CoedgeSpec, EdgeId, FaceId, FaceName, PCurve, VertexId},
};

fn unsupported<T>(why: &str) -> Result<T> {
    Err(Error::Unsupported(why.into()))
}

/// A convex polyhedron read from a solid: every face a plane with one loop, every edge a line
/// between two faces, and three faces at every vertex.
struct Polytope {
    /// Each face's outward unit normal and its plane's offset `n · p`.
    normal: HashMap<FaceId, (Vec3, f64)>,
    /// Each edge's two coedges' faces: the face whose loop runs it from its start to its end, and
    /// the other.
    sides: HashMap<EdgeId, (FaceId, FaceId)>,
    /// Each vertex's three faces.
    corner: HashMap<VertexId, Vec<FaceId>>,
    /// The edges, in the order the general offset numbers its rounds.
    edges: Vec<EdgeId>,
}

/// The polyhedron `s` is, where it is a convex one this module builds: one solid of one shell,
/// planar faces each bounded by one loop of lines, three faces at each vertex, every edge convex
/// and every vertex on the inner side of every face's plane.
fn polytope(s: &Brep) -> Result<Polytope> {
    if s.solid_ids().count() != 1 || s.shell_ids().count() != 1 || s.has_tolerances() {
        return unsupported("not one solid of one shell held to the tolerance");
    }
    let mut normal = HashMap::new();
    let mut sides: HashMap<EdgeId, (Option<FaceId>, Option<FaceId>)> = HashMap::new();
    let mut corner: HashMap<VertexId, Vec<FaceId>> = HashMap::new();
    for f in s.face_ids() {
        let face = s.face(f);
        let Surface::Plane(p) = &face.surface else {
            return unsupported("a face is not a plane");
        };
        let [lp] = face.loops[..] else {
            return unsupported("a face has more than one loop");
        };
        let n = if face.reversed { -p.frame.z } else { p.frame.z };
        normal.insert(f, (n, n.dot(p.frame.origin)));
        for &c in &s.lp(lp).coedges {
            let co = s.coedge(c);
            if !matches!(s.edge(co.edge).curve, Some(Curve::Line(_))) {
                return unsupported("an edge is not a line");
            }
            let entry = sides.entry(co.edge).or_default();
            let slot = if co.reversed {
                &mut entry.1
            } else {
                &mut entry.0
            };
            if slot.replace(f).is_some() {
                return unsupported("an edge is run one way twice");
            }
            corner.entry(s.coedge_start(c)).or_default().push(f);
        }
    }
    let sides: HashMap<EdgeId, (FaceId, FaceId)> = sides
        .into_iter()
        .map(|(e, sd)| match sd {
            (Some(a), Some(b)) if a != b => Ok((e, (a, b))),
            _ => unsupported("an edge does not lie between two faces"),
        })
        .collect::<Result<_>>()?;
    if sides.len() != s.edge_ids().count() || corner.len() != s.vertex_ids().count() {
        return unsupported("an edge or vertex outside the faces' loops");
    }
    if corner.values().any(|fs| fs.len() != 3) {
        return unsupported("a vertex where other than three faces meet");
    }
    // Every vertex on the inner side of every face's plane: the solid is the intersection of its
    // faces' half-spaces, so convex.
    for &(n, h) in normal.values() {
        if s.vertex_ids()
            .any(|v| n.dot(s.vertex(v).point) - h > tol::LINEAR)
        {
            return unsupported("the solid is not convex");
        }
    }
    let edges = convex_edges(s)?;
    if edges.len() != sides.len() {
        return unsupported("an edge is not convex");
    }
    Ok(Polytope {
        normal,
        sides,
        corner,
        edges,
    })
}

/// The point on the planes of faces `fs` moved out by `d`.
fn meeting(p: &Polytope, fs: &[FaceId], d: f64) -> Option<Point3> {
    let rows: Vec<(Vec3, f64)> = fs
        .iter()
        .map(|f| {
            let (n, h) = p.normal[f];
            (n, h + d)
        })
        .collect();
    let [(a, ha), (b, hb), (c, hc)] = rows[..] else {
        return None;
    };
    // Cramer's rule: x = (ha (b × c) + hb (c × a) + hc (a × b)) / (a · (b × c)).
    let det = a.dot(b.cross(c));
    if det.abs() <= 1e-9 {
        return None;
    }
    Some((b.cross(c) * ha + c.cross(a) * hb + a.cross(b) * hc) * (1.0 / det))
}

/// Whether moving every face of `p` out by `d` moves each vertex, to where its three moved planes
/// meet, away from the far end of every edge at it, so that each edge grows at both ends. A vertex
/// moves along a straight line as the faces move, so then no edge or face closes on the way and
/// the moved faces keep the topology. It is also what rounding the moved edges needs at each
/// corner: the ball there, about the vertex where it was, stands back from the moved vertex along
/// every edge, and each round stops short of the corner by that much.
fn edges_grow(s: &Brep, p: &Polytope, d: f64) -> bool {
    let mut moved = HashMap::new();
    for (&v, fs) in &p.corner {
        let Some(x) = meeting(p, fs, d) else {
            return false;
        };
        moved.insert(v, x);
    }
    p.sides.keys().all(|&e| {
        let edge = s.edge(e);
        let (a, b) = (s.vertex(edge.start).point, s.vertex(edge.end).point);
        let along = (b - a) * (1.0 / a.dist(b));
        let back_a = (a - moved[&edge.start]).dot(along);
        let back_b = (moved[&edge.end] - b).dot(along);
        back_a > 10.0 * tol::LINEAR && back_b > 10.0 * tol::LINEAR
    })
}

/// An arc about a vertex as the sphere there runs it: along its parameter or against it, from
/// one vertex to the other.
#[derive(Clone, Copy)]
struct Arc {
    edge: EdgeId,
    reversed: bool,
    from: VertexId,
    to: VertexId,
}

fn spec(edge: EdgeId, reversed: bool, pcurve: PCurve) -> CoedgeSpec {
    CoedgeSpec {
        edge,
        reversed,
        pcurve,
    }
}

fn affine(origin: Vec2, dir: Vec2) -> PCurve {
    PCurve::Affine { origin, dir }
}

fn checked(out: Brep) -> Result<Brep> {
    let issues = check::check(&out);
    if issues.is_empty() {
        Ok(out)
    } else {
        Err(Error::InvalidResult(
            issues.into_iter().map(|i| i.to_string()).collect(),
        ))
    }
}

/// A line edge from `a` to `b`, by arc length.
fn line(out: &mut Brep, a: (VertexId, Point3), b: (VertexId, Point3)) -> Result<(EdgeId, f64)> {
    let len = a.1.dist(b.1);
    let Some(dir) = (b.1 - a.1).unit() else {
        return unsupported("an edge of no length");
    };
    let curve = Curve::Line(Line { origin: a.1, dir });
    Ok((out.add_edge(curve, (0.0, len), a.0, b.0), len))
}

/// The pcurve of the line from `origin` along unit `dir` on the plane of `frame`.
fn on_plane(frame: &Frame, origin: Point3, dir: Vec3) -> PCurve {
    let l = frame.to_local(origin);
    affine(
        Vec2::new(l.x, l.y),
        Vec2::new(dir.dot(frame.x), dir.dot(frame.y)),
    )
}

/// `s` grown by `d > 0` where it is a convex polyhedron whose edges all grow at both ends as its
/// faces move out by `d` ([`edges_grow`]), as the general offset builds it: each face moved out keeps its names, the cylinder
/// about the `i`th convex edge is `<feature>.round_<i>` and the sphere about each vertex
/// `<feature>.corner`. An error where `s` is not such a polyhedron or the result fails the checker.
pub(super) fn grown_polytope(s: &Brep, d: f64, feature: &str) -> Result<Brep> {
    let p = polytope(s)?;
    if !edges_grow(s, &p, d) {
        return unsupported("an edge of the moved faces does not grow at both ends");
    }
    let mut out = Brep::new();
    // The corner of each moved face at each of its vertices.
    let mut at: HashMap<(VertexId, FaceId), (VertexId, Point3)> = HashMap::new();
    for (&v, fs) in &p.corner {
        for &f in fs {
            let x = s.vertex(v).point + p.normal[&f].0 * d;
            at.insert((v, f), (out.add_vertex(x), x));
        }
    }
    // Each edge's copy on each moved face, run as that face's loop runs the edge.
    let mut lines: HashMap<(EdgeId, FaceId), (EdgeId, f64)> = HashMap::new();
    for (&e, &(fa, fb)) in &p.sides {
        let edge = s.edge(e);
        let (a, b) = (edge.start, edge.end);
        lines.insert((e, fa), line(&mut out, at[&(a, fa)], at[&(b, fa)])?);
        lines.insert((e, fb), line(&mut out, at[&(b, fb)], at[&(a, fb)])?);
    }

    let mut faces = Vec::new();
    for f in s.face_ids() {
        let face = s.face(f);
        let Surface::Plane(pl) = &face.surface else {
            unreachable!("a polytope's faces are planes");
        };
        let frame = pl.frame.translated(p.normal[&f].0 * d);
        let g = out.add_face(
            Surface::Plane(Plane { frame }),
            face.reversed,
            face.names.iter().cloned(),
        );
        let coedges = s
            .lp(face.loops[0])
            .coedges
            .iter()
            .map(|&c| {
                let e = s.coedge(c).edge;
                let (le, _) = lines[&(e, f)];
                let Some(Curve::Line(l)) = &out.edge(le).curve else {
                    unreachable!("the moved edges are lines");
                };
                spec(le, false, on_plane(&frame, l.origin, l.dir))
            })
            .collect();
        out.add_loop(g, coedges);
        faces.push(g);
    }

    // The cylinder about each edge, and its arc at each end. The edge runs from `a` to `b` in
    // face `fa`'s loop; the cylinder's frame is at `a` with `z` along the edge and `x` along
    // `fa`'s normal, so `fb`'s normal lies at the angle `turn` about `z`.
    // Each arc with the vertex it lies about, whether the sphere there runs it against its
    // parameter, and the vertices the sphere runs it from and to.
    let mut arcs: Vec<(VertexId, Arc)> = Vec::new();
    for (i, &e) in p.edges.iter().enumerate() {
        let (fa, fb) = p.sides[&e];
        let edge = s.edge(e);
        let (a, b) = (edge.start, edge.end);
        let (pa, pb) = (s.vertex(a).point, s.vertex(b).point);
        let (na, nb) = (p.normal[&fa].0, p.normal[&fb].0);
        let frame = Frame::new(pa, pb - pa, na)?;
        let turn = nb.dot(frame.y).atan2(nb.dot(frame.x));
        if !(turn > tol::ANGULAR && turn < std::f64::consts::PI) {
            return unsupported("an edge is not convex");
        }
        let mut arc = |v: VertexId, at_frame: Frame| {
            let c = Curve::Circle(Circle {
                frame: at_frame,
                radius: d,
            });
            out.add_edge(c, (0.0, turn), at[&(v, fa)].0, at[&(v, fb)].0)
        };
        let arc_a = arc(a, frame);
        let arc_b = arc(b, frame.translated(pb - pa));
        // The cylinder runs the arc at `a` along its parameter and the one at `b` against it;
        // the spheres run each the other way.
        arcs.push((
            a,
            Arc {
                edge: arc_a,
                reversed: true,
                from: at[&(a, fb)].0,
                to: at[&(a, fa)].0,
            },
        ));
        arcs.push((
            b,
            Arc {
                edge: arc_b,
                reversed: false,
                from: at[&(b, fa)].0,
                to: at[&(b, fb)].0,
            },
        ));
        let (la, len) = lines[&(e, fa)];
        let (lb, _) = lines[&(e, fb)];
        let g = out.add_face(
            Surface::Cylinder(Cylinder { frame, radius: d }),
            false,
            [FaceName::new(feature, format!("round_{i}"))],
        );
        out.add_loop(
            g,
            vec![
                spec(la, true, affine(Vec2::new(0.0, 0.0), Vec2::new(0.0, 1.0))),
                spec(
                    arc_a,
                    false,
                    affine(Vec2::new(0.0, 0.0), Vec2::new(1.0, 0.0)),
                ),
                spec(lb, true, affine(Vec2::new(turn, len), Vec2::new(0.0, -1.0))),
                spec(
                    arc_b,
                    true,
                    affine(Vec2::new(0.0, len), Vec2::new(1.0, 0.0)),
                ),
            ],
        );
        faces.push(g);
    }

    // The sphere about each vertex, its loop the arcs there run against the cylinders' way. Its
    // frame's `x` points from the solid's middle through the vertex, which every face there
    // faces, so the patch lies clear of its poles and its seam.
    let n = s.vertex_ids().count() as f64;
    let middle = s
        .vertex_ids()
        .fold(Vec3::ZERO, |acc, v| acc + s.vertex(v).point)
        * (1.0 / n);
    let mut by_vertex: HashMap<VertexId, Vec<Arc>> = HashMap::new();
    for (v, arc) in arcs {
        by_vertex.entry(v).or_default().push(arc);
    }
    for v in s.vertex_ids() {
        let o = s.vertex(v).point;
        let out_dir = o - middle;
        let frame = Frame::new(o, out_dir.any_perpendicular(), out_dir)?;
        let surface = Surface::Sphere(Sphere { frame, radius: d });
        let mut left = by_vertex.remove(&v).unwrap_or_default();
        let Some(first) = left.pop() else {
            return unsupported("a vertex without edges");
        };
        let mut chain = vec![first];
        while let Some(k) = left
            .iter()
            .position(|a| Some(a.from) == chain.last().map(|c| c.to))
        {
            chain.push(left.remove(k));
        }
        if !left.is_empty() || chain.last().map(|c| c.to) != Some(chain[0].from) {
            return unsupported("a corner's arcs do not close");
        }
        let g = out.add_face(surface.clone(), false, [FaceName::new(feature, "corner")]);
        let coedges = chain
            .iter()
            .map(|a| {
                // The patch lies within a quarter turn of `u = 0`, its seam at a half turn.
                let mut seed = surface.project(out.vertex(a.from).point);
                if seed.x > std::f64::consts::PI {
                    seed.x -= std::f64::consts::TAU;
                }
                spec(a.edge, a.reversed, PCurve::Projected { seed })
            })
            .collect();
        out.add_loop(g, coedges);
        faces.push(g);
    }
    let shell = out.add_shell(faces);
    out.add_solid(vec![shell]);
    checked(out)
}

#[cfg(test)]
mod tests {
    use std::collections::BTreeMap;

    use super::*;
    use crate::{
        boolean::intersection, math::Transform, measure, primitive, profile::Profile,
        sweep::extrude,
    };

    /// Each face's names with its surface's kind, counted.
    fn faces(b: &Brep) -> BTreeMap<(String, Vec<String>), usize> {
        let mut out = BTreeMap::new();
        for f in b.face_ids() {
            let face = b.face(f);
            let names = face.names.iter().map(|n| n.to_string()).collect();
            *out.entry((face.surface.kind().to_string(), names))
                .or_insert(0) += 1;
        }
        out
    }

    /// The closed-form offset agrees with moving the faces and rounding the edges: the same
    /// faces, named alike, and the same volume and area.
    fn same_as_general(s: &Brep, d: f64) {
        let fast = grown_polytope(s, d, "o").unwrap();
        let general = super::super::moved_and_rounded(s, d, "o").unwrap();
        assert_eq!(faces(&fast), faces(&general));
        let (vf, vg) = (measure::volume(&fast), measure::volume(&general));
        assert!((vf - vg).abs() <= 1e-9 * vg, "{vf} against {vg}");
        let (af, ag) = (measure::area(&fast), measure::area(&general));
        assert!((af - ag).abs() <= 1e-9 * ag, "{af} against {ag}");
    }

    fn prism() -> Brep {
        let tri = Profile::polygon(
            &[
                Vec2::new(0.0, 0.0),
                Vec2::new(5.0, 0.0),
                Vec2::new(1.0, 3.0),
            ],
            &["a", "b", "c"],
        );
        extrude(&tri, &Frame::WORLD, 2.5, "p").unwrap()
    }

    #[test]
    fn boxes_and_prisms_grow_as_the_general_offset_grows_them() {
        let mut b = primitive::block(&Frame::WORLD, Vec3::new(2.0, 3.0, 4.0), "b").unwrap();
        same_as_general(&b, 1.0);
        b.transform(&Transform::rotation(
            Vec3::new(1.0, 2.0, 3.0),
            Vec3::new(0.2, -0.5, 0.8),
            0.7,
        ));
        same_as_general(&b, 0.3);
        same_as_general(&prism(), 0.8);
    }

    #[test]
    fn a_solid_that_is_not_a_convex_polyhedron_is_left_to_the_general_offset() {
        let l = Profile::polygon(
            &[
                Vec2::new(0.0, 0.0),
                Vec2::new(4.0, 0.0),
                Vec2::new(4.0, 1.0),
                Vec2::new(1.0, 1.0),
                Vec2::new(1.0, 3.0),
                Vec2::new(0.0, 3.0),
            ],
            &["a", "b", "c", "d", "e", "f"],
        );
        let l = extrude(&l, &Frame::WORLD, 2.0, "l").unwrap();
        assert!(grown_polytope(&l, 0.5, "o").is_err());
        let cyl = primitive::cylinder(&Frame::WORLD, 1.0, 2.0, "c").unwrap();
        assert!(grown_polytope(&cyl, 0.5, "o").is_err());
        // Four faces at the apex.
        let pyramid = Profile::rect(Vec2::ZERO, 2.0, 2.0);
        let mut p = extrude(&pyramid, &Frame::WORLD, 1.0, "p").unwrap();
        for (side, tilt) in [
            (Vec3::X, 1.0),
            (-Vec3::X, 1.0),
            (Vec3::Y, 1.0),
            (-Vec3::Y, 1.0),
        ] {
            let n = (side + Vec3::Z * tilt).unit().unwrap();
            let fr = Frame::new(Vec3::Z * 0.5, n, Vec3::Z.cross(side)).unwrap();
            let origin = fr.origin - fr.x * 50.0 - fr.y * 50.0 - n * 100.0;
            let half =
                primitive::block(&Frame { origin, ..fr }, Vec3::new(100.0, 100.0, 100.0), "x")
                    .unwrap();
            p = intersection(&p, &half).unwrap();
        }
        assert!(grown_polytope(&p, 0.5, "o").is_err());
    }

    /// A hip roof on the `len × 2` rectangle about the origin, its long sides rising at `long` and
    /// its ends at `end` from the base.
    fn hip_roof(len: f64, long: f64, end: f64) -> Brep {
        let mut roof = primitive::block(
            &Frame::WORLD.translated(Vec3::new(-len, -2.0, 0.0)),
            Vec3::new(2.0 * len, 4.0, 10.0),
            "roof",
        )
        .unwrap();
        for (side, slope, reach) in [
            (Vec3::Y, long, 1.0),
            (-Vec3::Y, long, 1.0),
            (Vec3::X, end, len / 2.0),
            (-Vec3::X, end, len / 2.0),
        ] {
            let n = side * slope.sin() + Vec3::Z * slope.cos();
            let on = side * reach;
            let fr = Frame::new(on, n, Vec3::Z.cross(side)).unwrap();
            let origin = on - fr.x * 50.0 - fr.y * 50.0 - n * 100.0;
            let half =
                primitive::block(&Frame { origin, ..fr }, Vec3::new(100.0, 100.0, 100.0), "x")
                    .unwrap();
            roof = intersection(&roof, &half).unwrap();
        }
        roof
    }

    #[test]
    fn a_polyhedron_whose_moved_faces_shorten_an_edge_is_left_to_the_general_offset() {
        use std::f64::consts::PI;
        // Ends steeper than the sides: the ridge grows, and the offset is the closed form's.
        same_as_general(&hip_roof(4.0, PI / 6.0, PI / 3.0), 0.4);
        // Ends shallower than the sides: moving the faces out shortens the ridge, 2 long, by about
        // 2.9 per unit, and the round at its ends cannot stand back from the corner.
        let roof = hip_roof(8.0, PI / 3.0, PI / 6.0);
        for d in [0.1, 0.5, 1.0] {
            assert!(grown_polytope(&roof, d, "o").is_err());
        }
    }
}
