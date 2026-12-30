//! How deep a point lies in a solid of any shape: its distance from the solid's faces, read from
//! a mesh of them where the point is far from them and from the faces themselves where it is
//! near.
//!
//! The mesh stands within its deflection `δ` of the faces, each of its pieces a triangle of a
//! face or a chord of an edge. So with `m` the point's distance from the mesh and `d` its distance
//! from the faces, `m − δ ≤ d ≤ m + δ`. The depth's size is `min(d, max(m − δ, 2δ))`: both `d` and
//! `max(m − δ, 2δ)` change no faster than the point moves, so their lesser does not either; it is
//! never more than `d`; and it is `d` wherever `d ≤ 2δ`, so it is exact near the faces and zero
//! just on them. Where `m ≥ 3δ` it is `m − δ`, which `d` is no less than, and the faces are not
//! asked.
//!
//! Where they are asked, the nearest point of the faces lies within `δ` of a piece no farther from
//! the point than `m + 2δ`: on that piece's face it is a foot of the point on the face's surface
//! that falls in the face, found from the piece by Newton's steps, or else it lies on an edge,
//! which the edges' chords cover. A foot at a face's very boundary is the edge's nearest point
//! too, so the face's loops need only say which side of them a foot clear of them falls.

use std::cell::{Cell, OnceCell, RefCell};
use std::collections::VecDeque;
use std::sync::{Arc, OnceLock};

use crate::{
    boolean::domain::Chains,
    geom::{Curve, Surface, extrusion_near},
    hash::HashMap,
    math::{Aabb, Point3, Vec2, Vec3},
    mesh::{
        self,
        bvh::{Bvh, box_gap, on_segment, on_triangle},
    },
    rays::Rays,
    tol,
    topo::{Brep, EdgeId, FaceId},
};

/// A face or an edge of the solid.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Part {
    Face(FaceId),
    Edge(EdgeId),
}

/// The nearest point of the faces to a point.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Foot {
    pub at: Point3,
    pub part: Part,
    /// The way of length one the signed distance rises along there: from outside to the foot, from
    /// inside away from it. None beside an edge, within `tol::LINEAR` of it, where the way between
    /// the two is lost in rounding and two faces' ways meet.
    pub up: Option<Vec3>,
}

/// What [`Body::exact_foot`] finds.
struct Near {
    d: f64,
    /// Whether the point stands behind the face its nearest point lies in, where one does.
    behind: Option<bool>,
    foot: Option<(Point3, Part)>,
    /// That face's own normal at the foot, out of the solid.
    out: Option<Vec3>,
}

/// A piece of the mesh.
enum Piece {
    /// A triangle of a face.
    Tri(FaceId, [Point3; 3]),
    /// A chord of an edge.
    Chord(EdgeId, [Point3; 2]),
}

impl Piece {
    /// The face or the edge it is of.
    fn part(&self) -> Part {
        match *self {
            Piece::Chord(edge, _) => Part::Edge(edge),
            Piece::Tri(face, _) => Part::Face(face),
        }
    }

    fn nearest(&self, p: Point3) -> Point3 {
        match self {
            Piece::Tri(_, t) => on_triangle(p, t),
            Piece::Chord(_, s) => on_segment(p, s[0], s[1]),
        }
    }
}

/// The pieces of each face and of each edge by themselves, which stand together among a body's.
/// They are the mesh's alone, and every reader of it searches the same ones.
struct Runs {
    /// Over each one's box.
    tops: Bvh,
    /// Each one's first piece, and a tree over its pieces from there on.
    own: Vec<(usize, Bvh)>,
}

impl Runs {
    fn of(pieces: &[Piece], boxes: &[Aabb]) -> Runs {
        let (mut tops, mut own) = (Vec::new(), Vec::new());
        let mut first = 0;
        for run in pieces.chunk_by(|a, b| a.part() == b.part()) {
            let boxes = &boxes[first..first + run.len()];
            let mut all = Aabb::EMPTY;
            boxes.iter().for_each(|b| all.union(b));
            tops.push(all);
            own.push((first, Bvh::of_boxes(boxes.to_vec())));
            first += run.len();
        }
        Runs {
            tops: Bvh::of_boxes(tops),
            own,
        }
    }
}

/// The pieces of one solid and their search tree, shared by its depth readers.
struct SearchMesh {
    groups: OnceLock<Groups>,
    pieces: Vec<Piece>,
    /// The parameters each chord runs over on its edge, by piece past the triangles.
    spans: Vec<(f64, f64)>,
    /// Over each piece's box, in the pieces' order.
    tree: Bvh,
    /// The middle of each triangle in its face's parameters, by piece, the triangles the first: as it
    /// was meshed, not found on the surface, which may pass through its points a second time
    /// outside the face.
    middles: Vec<Vec2>,
    /// The most the mesh stands off the faces.
    deflection: f64,
    /// Each triangle side belongs to exactly two triangles.
    closed: bool,
    /// Its faces' and edges' own pieces, found when a reader first asks for them.
    runs: OnceLock<Runs>,
}

/// Each group's spatial box encloses all its pieces. Alongside it
/// are the face and bounds of their hints, or no face for chords.
struct Groups {
    tree: Bvh,
    hints: Vec<(Option<FaceId>, Vec2, Vec2)>,
}

/// A solid, ready to say how deep it holds each point.
pub(crate) struct Body<'a> {
    b: &'a Brep,
    mesh: Arc<SearchMesh>,
    /// The piece nearest the last point asked of, where the next is looked for first.
    last: Cell<usize>,
    /// Of each of the mesh's runs ([`Runs`]), its piece nearest the last point this reader asked
    /// of, where the next is looked for first.
    last_runs: OnceCell<Vec<Cell<usize>>>,
    rays: Rays<'a>,
    /// The last discs of each face's parameters found clear of its loops: the middle, the
    /// radius, and whether the face holds them.
    discs: RefCell<HashMap<FaceId, VecDeque<Disc>>>,
    /// By face index, the face's trims in a tree, made when its first winding is asked.
    chains: Vec<OnceCell<Chains>>,
}

// On each nonempty knot span evaluate the polar form at the ends of
// the trimmed interval, with every multiplicity. These are the Bézier
// controls of the restriction (Piegl and Tiller, The NURBS Book,
// ch. 5). Enclose the arithmetic as well as the resulting curve.
fn trim_hull(curve: &Curve, range: (f64, f64)) -> Option<Aabb> {
    use crate::numeric::iv::{Iv, Iv3};
    let (a, b) = range;
    let (p, k, pts, weights) = match curve {
        Curve::Nurbs(n) if n.period().is_none() => {
            (n.degree(), n.knots(), n.control_points(), n.weights())
        }
        _ => {
            let s = curve.spline()?;
            if s.is_periodic() {
                return None;
            }
            (s.degree(), s.knots(), s.control_points(), None)
        }
    };
    if !(k[p] <= a && a < b && b <= k[pts.len()]) {
        return None;
    }
    let mut bb = Aabb::EMPTY;
    let mut work = Vec::with_capacity(p + 1);
    let finite = |v: Iv| v.lo.is_finite() && v.hi.is_finite();
    for i in p..pts.len() {
        let (l, h) = (a.max(k[i]), b.min(k[i + 1]));
        if k[i] == k[i + 1] || l > h {
            continue;
        }
        for right in 0..=p {
            work.clear();
            // Interpolate homogeneous coordinates until the last
            // step, then divide each control by its positive weight.
            for j in i - p..=i {
                let weight = Iv::point(weights.map_or(1., |w| w[j]));
                let x = if weights.is_some() {
                    Iv3::along(pts[j], weight)
                } else {
                    Iv3::point(pts[j])
                };
                if !x.0.into_iter().all(finite) || !finite(weight) || weight.lo <= 0. {
                    return None;
                }
                work.push((x, weight));
            }
            for d in 1..=p {
                let t = Iv::point(if d <= p - right { l } else { h });
                for j in (d..=p).rev() {
                    let x = Iv::point(k[i - p + j]);
                    let y = Iv::point(k[i + j + 1 - d]);
                    let (num, den) = (t.sub(x), y.sub(x));
                    if !finite(num) || !finite(den) {
                        return None;
                    }
                    let w = num.div(den)?.meet(Iv::new(0., 1.))?;
                    let (x, u) = work[j - 1];
                    let (y, v) = work[j];
                    let (dx, dw) = (y.sub(x), v.sub(u));
                    if !dx.0.into_iter().all(finite) || !finite(dw) {
                        return None;
                    }
                    let (point, weight) = (x.add(dx.scale(w)), u.add(dw.mul(w)));
                    if !point.0.into_iter().all(finite) || !finite(weight) {
                        return None;
                    }
                    work[j] = (point, weight);
                }
            }
            let (x, w) = work[p];
            if w.lo <= 0. || !w.hi.is_finite() {
                return None;
            }
            let v = if weights.is_some() {
                x.scale(w.recip()?).0
            } else {
                x.0
            };
            let low = Vec3::from_array(v.map(|x| x.lo));
            let high = Vec3::from_array(v.map(|x| x.hi));
            if !low.is_finite() || !high.is_finite() {
                return None;
            }
            bb.add(low);
            bb.add(high);
        }
    }
    (!bb.is_empty()).then_some(bb)
}

#[test]
fn a_trim_hull_keeps_the_interior_bow_and_both_knot_spans() {
    let s = crate::geom::BSpline::new(
        2,
        vec![0., 0., 0., 1., 1., 2., 2., 2.],
        vec![
            -Vec3::X * 2.,
            Vec3::Y * 2.,
            Vec3::ZERO,
            -Vec3::Y * 2.,
            Vec3::X * 2.,
        ],
    )
    .unwrap();
    let s = Curve::BSpline(s);
    let bb = trim_hull(&s, (0.5, 1.5)).unwrap();
    assert!(bb.min.x <= -0.5 && bb.max.x >= 0.5);
    assert!(bb.min.x > -1. && bb.max.x < 1.);
    assert!(bb.max.y >= 1. && bb.min.y <= -1.);
    let middle = trim_hull(&s, (0.25, 0.75)).unwrap();
    assert!(middle.max.y >= 1. && middle.max.y < 2.);
    assert!(trim_hull(&s, (-tol::LINEAR, 1.)).is_none());
    assert!(trim_hull(&s, (1., 2. + tol::LINEAR)).is_none());
}

#[test]
fn a_trim_hull_uses_the_nonuniform_knots_at_both_cuts() {
    // (t, t²) has polar form ((a+b)/2, ab).
    let s = crate::geom::BSpline::new(
        2,
        vec![0., 0., 0., 1., 3., 3., 3.],
        vec![
            Vec3::ZERO,
            Vec3::X * 0.5,
            Vec3::new(2., 3., 0.),
            Vec3::new(3., 9., 0.),
        ],
    )
    .unwrap();
    let bb = trim_hull(&Curve::BSpline(s), (0.25, 2.)).unwrap();
    assert!(bb.min.x <= 0.25 && bb.min.y <= 0.0625);
    assert!(bb.max.x >= 2. && bb.max.y >= 4.);
    assert!(bb.min.dist(Vec3::new(0.25, 0.0625, 0.)) < tol::LINEAR);
    assert!(bb.max.dist(Vec3::new(2., 4., 0.)) < tol::LINEAR);
}

#[test]
fn a_trim_hull_divides_by_the_restricted_weight() {
    for weights in [None, Some(vec![1., 2., 1.])] {
        let top = if weights.is_some() { 4. / 3. } else { 1. };
        let curve = Curve::Nurbs(Box::new(
            crate::geom::NurbsCurve::new(
                2,
                vec![0., 0., 0., 1., 1., 1.],
                vec![Vec3::ZERO, Vec3::new(1., 2., 0.), Vec3::X * 2.],
                weights,
            )
            .unwrap(),
        ));
        let bb = trim_hull(&curve, (0.5, 0.75)).unwrap();
        assert!(bb.min.x <= 1. && bb.min.x >= 1. - tol::LINEAR);
        assert!(bb.max.y >= top && bb.max.y <= top + tol::LINEAR);
    }
}

// Every coordinate on a finite straight ruling lies between its
// values on the trims, or at the apex if the ruling stops there.
fn ruling_box(b: &Brep, f: FaceId) -> Option<Aabb> {
    let mut bb = Aabb::EMPTY;
    if let Surface::Cone(c) = &b.face(f).surface {
        bb.add(c.frame.origin - c.frame.z * (c.radius / c.half_angle.tan()));
    }
    for &lp in &b.face(f).loops {
        for &co in &b.lp(lp).coedges {
            let e = b.edge(b.coedge(co).edge);
            bb.add(b.vertex(e.start).point);
            bb.add(b.vertex(e.end).point);
            let Some(c) = &e.curve else { continue };
            let (a, z) = e.range;
            let (points, domain, period) = if let Some(s) = c.spline() {
                (s.control_points(), s.domain(), s.period())
            } else if let Curve::Nurbs(n) = c {
                (n.control_points(), n.domain(), n.period())
            } else {
                bb.union(&c.bbox(a.min(z), a.max(z)));
                continue;
            };
            // Periodic evaluation wraps into this same control hull.
            // Extrapolation of an open spline can leave it.
            if period.is_none() && (a.min(z) < domain.0 || a.max(z) > domain.1) {
                return None;
            }
            let range = (a.min(z), a.max(z));
            if range != domain
                && let Some(hull) = trim_hull(c, range)
            {
                bb.union(&hull);
                continue;
            }
            for &p in points {
                bb.add(p);
            }
        }
    }
    (!bb.is_empty() && bb.min.is_finite() && bb.max.is_finite()).then_some(bb)
}

fn patch_clear(b: &crate::geom::Bezier, point: &Aabb, radius: f64, u: bool) -> bool {
    let bb = b.bbox();
    if box_gap(point, &bb) > radius {
        return true;
    }
    let (lo, hi) = if u {
        (b.lo.x, b.hi.x)
    } else {
        (b.lo.y, b.hi.y)
    };
    let mid = (lo + hi) * 0.5;
    if mid <= lo || mid >= hi || bb.diagonal() <= tol::LINEAR {
        return false;
    }
    // A corner belongs to the patch. If it enters the ball, further
    // subdivision cannot prove separation.
    let [x, y, z, w] = b.points()[0];
    if Point3::new(x / w, y / w, z / w).dist(point.min) <= radius {
        return false;
    }
    b.halves(u)
        .iter()
        .all(|h| patch_clear(h, point, radius, !u))
}

#[test]
fn a_moved_body_checks_the_ball_against_its_moved_boundary() {
    use crate::math::{Frame, Transform};
    let b = crate::primitive::cylinder(&Frame::WORLD, 2., 4., "rod").unwrap();
    let p = Vec3::Z * 2.;
    let read = Body::of(&b).unwrap();
    assert!(read.contains_ball(p, 1.));
    assert!(!read.contains_ball(p, 2.));
    let mut copy = b.clone();
    let d = Vec3::X * 8.;
    copy.transform(&Transform::translation(d));
    let moved = Body::of(&copy).unwrap();
    assert!(!moved.contains_ball(p, 1.));
    assert!(moved.contains_ball(p + d, 1.));
    assert!(!moved.contains_ball(p + d + Vec3::Y * 1.5, 1.));
    assert!(!moved.contains_ball(p + d + Vec3::Z * 1.5, 1.));
    assert!(read.contains_ball(p, 1.));
}

#[test]
fn a_trim_box_can_clear_a_ball_beside_an_extruded_arc() {
    use crate::{
        math::Frame,
        profile::{NamedSegment as S, Profile, Segment},
        sweep::extrude,
    };
    let p = Vec2::new;
    let shape = Profile::outline(vec![
        S::line(p(0., 0.), p(2., 0.), "bottom"),
        S::new(
            Segment::Bezier {
                ctrl: vec![p(2., 0.), p(3., 1.), p(2., 2.)],
                weights: vec![1.; 3],
            },
            "arc",
        ),
        S::line(p(2., 2.), p(0., 2.), "top"),
        S::line(p(0., 2.), p(0., 0.), "left"),
    ]);
    let b = extrude(&shape, &Frame::WORLD, 2., "prism").unwrap();
    assert!(
        b.face_ids()
            .any(|id| matches!(&b.face(id).surface, Surface::Extrusion(_)))
    );
    let body = Body::of(&b).unwrap();
    assert!(body.contains_ball(Vec3::new(1., 1., 1.), 0.5));
    // The side reaches x=2.5 at y=1; this ball crosses the wall.
    assert!(!body.contains_ball(Vec3::new(2.25, 1., 1.), 0.3));
    assert!(!body.contains_ball(Vec3::new(1., 1., 3.), 0.5));
}

#[test]
fn a_rational_patch_can_clear_a_ball_inside_its_control_box() {
    // Quarter cylinder of unit radius. The origin lies in the box
    // but a concentric ball reaches the wall only at unit radius.
    let mut ctrl = Vec::new();
    for z in [-1., 1.] {
        for (x, y, w) in [
            (1., 0., 1.),
            (1., 1., std::f64::consts::FRAC_1_SQRT_2),
            (0., 1., 1.),
        ] {
            ctrl.push([x * w, y * w, z * w, w]);
        }
    }
    let patch = crate::geom::Bezier::from_net(Vec2::ZERO, Vec2::new(1., 1.), 2, 3, ctrl);
    let origin = Aabb {
        min: Vec3::ZERO,
        max: Vec3::ZERO,
    };
    assert_eq!(box_gap(&patch.bbox(), &origin), 0.);
    assert!(patch_clear(&patch, &origin, 0.9, true));
    assert!(!patch_clear(&patch, &origin, 1., true));
}

#[test]
fn depth_readers_share_the_mesh_and_search_it_independently() {
    let b = crate::primitive::block(&crate::math::Frame::WORLD, Vec3::new(2.0, 2.0, 2.0), "box")
        .unwrap();
    let read = Body::readers(&b).unwrap();
    let (a, b) = (read().unwrap(), read().unwrap());
    assert!(Arc::ptr_eq(&a.mesh, &b.mesh));
    let gap = a.mesh.deflection.min(0.5);
    let low = Point3::new(1.0, 1.0, gap);
    let high = Point3::new(1.0, 1.0, 2.0 + gap);
    assert!((a.depth(low) - gap).abs() <= tol::LINEAR);
    let last = a.last.get();
    assert!((b.depth(high) + gap).abs() <= tol::LINEAR);
    assert_eq!(a.last.get(), last);
    assert_ne!(b.last.get(), last);
    assert!((a.depth(high) + gap).abs() <= tol::LINEAR);
    assert!((b.depth(low) - gap).abs() <= tol::LINEAR);
}

// The runs of the mesh are found once, by the first reader that asks, and every reader finds the same
// pieces near a point through them with hints of its own; a sibling reads the same mesh, of its own
// solid alone.
#[test]
fn depth_readers_share_the_runs_and_keep_their_own_hints() {
    let frame = crate::math::Frame::WORLD;
    let b = crate::primitive::block(&frame, Vec3::new(2.0, 2.0, 2.0), "box").unwrap();
    let elsewhere = crate::primitive::block(&frame, Vec3::new(2.0, 2.0, 2.0), "box").unwrap();
    let read = Body::readers(&b).unwrap();
    let (a, c) = (read().unwrap(), read().unwrap());
    let reach = |d: f64| d + 1.0;
    let p = Point3::new(1.0, 1.0, 2.5);
    let near = a.meshed_near(p, a.coarse(p), &reach).near;
    assert!(!near.is_empty());
    assert!(c.mesh.runs.get().is_some());
    assert!(c.last_runs.get().is_none());
    assert_eq!(c.meshed_near(p, c.coarse(p), &reach).near, near);
    let q = Point3::new(-0.5, 1.0, 1.0);
    let other = a.meshed_near(q, a.coarse(q), &reach).near;
    assert_eq!(c.meshed_near(q, c.coarse(q), &reach).near, other);
    let s = a.sibling(&b).unwrap();
    assert!(Arc::ptr_eq(&s.mesh, &a.mesh));
    assert!(s.last_runs.get().is_none());
    assert_eq!(s.meshed_near(p, s.coarse(p), &reach).near, near);
    assert!(a.sibling(&elsewhere).is_none());
}

/// What of a body's mesh is near a point ([`Body::meshed_near`]): the nearest pieces with
/// their distances from it, each by its number and that of its face's or edge's among [`Runs`].
pub(crate) struct Meshed {
    near: Vec<(f64, usize, usize)>,
}

/// What [`Body::around`] finds.
pub(crate) type Around = (f64, Vec<(Part, f64, Vec2)>, Vec<(FaceId, f64, Vec2)>);

/// A disc of a face's parameters clear of its loops: its middle, its radius, and the winding of the
/// loops about it.
type Disc = (Vec2, f64, i64);

/// How many discs of a face [`Body::within`] keeps: more are found again more often and take
/// longer to look through. It changes no answer.
const DISCS: usize = 16;

/// The ways [`Body::meshed`] casts its ray, tried in turn: skew to each other and to the axes,
/// so a ray that grazes a side one way does not another.
const WAYS: [[f64; 3]; 3] = [
    [0.531, 0.297, 0.794],
    [-0.713, 0.642, 0.283],
    [0.229, -0.871, 0.434],
];

/// How near a triangle's side, as a share of the triangle, a ray's crossing counts as on it:
/// far above the rounding of the crossing's place, far below any triangle's width.
const GRAZE: f64 = 1e-9;

/// How the ray from a point meets a triangle.
enum Crossing {
    /// It crosses the triangle's plane within the triangle, clear of its sides: ahead of the
    /// point, or behind it.
    Clear(bool),
    /// It crosses the plane clear outside the triangle.
    Missed,
    /// It runs along the plane, or crosses it within rounding of a side.
    Doubtful,
}

/// How the ray from `p` along `d` meets triangle `t`.
fn crossing(p: Point3, d: Vec3, t: &[Point3; 3]) -> Crossing {
    let (side_b, side_c) = (t[1] - t[0], t[2] - t[0]);
    let normal = side_b.cross(side_c);
    let area = normal.dot(normal);
    let approach = d.dot(normal);
    if area == 0.0 {
        return Crossing::Missed;
    }
    if approach.abs() <= GRAZE * d.norm() * area.sqrt() {
        return Crossing::Doubtful;
    }
    let along = (t[0] - p).dot(normal) / approach;
    let from = p + d * along - t[0];
    let u = from.cross(side_c).dot(normal) / area;
    let v = side_b.cross(from).dot(normal) / area;
    let least = u.min(v).min(1.0 - u - v);
    if least > GRAZE {
        Crossing::Clear(along > 0.0)
    } else if least < -GRAZE {
        Crossing::Missed
    } else {
        Crossing::Doubtful
    }
}

/// Whether `pieces`' triangles close: each side of one, by its ends' very coordinates, is a
/// side of just one other.
fn closes(pieces: &[Piece]) -> bool {
    let key = |q: Point3| [q.x.to_bits(), q.y.to_bits(), q.z.to_bits()];
    let mut sides: HashMap<([u64; 3], [u64; 3]), usize> = HashMap::default();
    for piece in pieces {
        let Piece::Tri(_, t) = piece else { continue };
        let [p, q, r] = t.map(key);
        for (a, b) in [(p, q), (q, r), (r, p)] {
            *sides.entry((a.min(b), a.max(b))).or_default() += 1;
        }
    }
    !sides.is_empty() && sides.values().all(|&n| n == 2)
}

/// Whether `uv` stand at an end of the surface's parameters, where a projection is held: the nearest
/// point to one that stands past the end. The face ends there too, so its nearest point is one of
/// its edge's, and as at any edge the normal there does not tell the side: past an edge of less than
/// a right angle it says inside for points outside.
fn held_back(s: &Surface, uv: Vec2) -> bool {
    let at = |x: f64, (a, b): (f64, f64)| x <= a || x >= b;
    match s {
        Surface::Nurbs(n) => {
            let (us, vs) = n.domain();
            (n.u_period().is_none() && at(uv.x, us)) || (n.v_period().is_none() && at(uv.y, vs))
        }
        Surface::Extrusion(e) => e.curve.period().is_none() && at(uv.x, e.curve.domain()),
        Surface::Revolution(r) => r.curve.period().is_none() && at(uv.y, r.curve.domain()),
        _ => false,
    }
}

impl<'a> Body<'a> {
    /// `b` meshed, where it can be and rays can be cast at it; else `None`.
    pub(crate) fn of(b: &'a Brep) -> Option<Body<'a>> {
        let rays = Rays::new(b).ok()?;
        Some(Self::read(b, rays, Self::mesh(b)?))
    }

    /// Mesh `b` once for a group of searches. Each reader starts with
    /// its own rays, trim searches and hints for the next point.
    pub(crate) fn readers(b: &'a Brep) -> Option<impl Fn() -> Option<Body<'a>> + Sync> {
        let mesh = Self::mesh(b)?;
        Some(move || Some(Self::read(b, Rays::new(b).ok()?, Arc::clone(&mesh))))
    }

    fn mesh(b: &Brep) -> Option<Arc<SearchMesh>> {
        let seed = mesh::seed_mesh(b).ok()?;
        let (m, options) = (&seed.mesh, &seed.options);
        let (mut pieces, mut middles) = (Vec::new(), Vec::new());
        for (f, range) in &m.faces {
            for (t, uv) in m.triangles[range.clone()]
                .iter()
                .zip(&seed.placed[range.clone()])
            {
                pieces.push(Piece::Tri(*f, t.map(|i| m.positions[i as usize])));
                middles.push((uv[0] + uv[1] + uv[2]) * (1.0 / 3.0));
            }
        }
        let mut spans = Vec::new();
        for e in b.edge_ids() {
            let edge = b.edge(e);
            let Some(c) = &edge.curve else { continue };
            let ts = mesh::edge_params(c, edge.range.0, edge.range.1, options);
            for w in ts.windows(2) {
                pieces.push(Piece::Chord(e, [c.eval(w[0]), c.eval(w[1])]));
                spans.push((w[0], w[1]));
            }
        }
        if pieces.is_empty() {
            return None;
        }
        let boxes = pieces
            .iter()
            .map(|piece| {
                let mut bb = Aabb::EMPTY;
                match piece {
                    Piece::Tri(_, t) => t.iter().for_each(|&q| bb.add(q)),
                    Piece::Chord(_, s) => s.iter().for_each(|&q| bb.add(q)),
                }
                bb
            })
            .collect();
        Some(Arc::new(SearchMesh {
            groups: OnceLock::new(),
            middles,
            spans,
            closed: closes(&pieces),
            pieces,
            tree: Bvh::of_boxes(boxes),
            deflection: options.linear,
            runs: OnceLock::new(),
        }))
    }

    /// Another reader of the mesh of `b`, where this one reads `b`: with rays, trim searches and
    /// hints of its own, as [`Body::of`] would make it, but for the mesh, which is the same.
    pub(crate) fn sibling(&self, b: &'a Brep) -> Option<Body<'a>> {
        if !std::ptr::eq(self.b, b) {
            return None;
        }
        Some(Self::read(b, Rays::new(b).ok()?, Arc::clone(&self.mesh)))
    }

    fn read(b: &'a Brep, rays: Rays<'a>, mesh: Arc<SearchMesh>) -> Self {
        let faces = b.face_ids().map(|f| f.index() + 1).max().unwrap_or(0);
        Body {
            b,
            mesh,
            rays,
            chains: (0..faces).map(|_| OnceCell::new()).collect(),
            last_runs: OnceCell::new(),
            last: Cell::new(0),
            discs: RefCell::default(),
        }
    }

    /// Whether the mesh's triangles close, so that [`Body::meshed`] is asked.
    #[cfg(test)]
    pub(crate) fn closed(&self) -> bool {
        self.mesh.closed
    }

    /// How deep `p` lies in the solid, more than zero inside and less outside: no farther from
    /// zero than its distance from the faces, that distance within twice the mesh's deflection of
    /// them, and no faster to change than `p` moves. Within the linear tolerance of an edge, where
    /// neither a ray nor a face tells the side, it is zero.
    pub(crate) fn depth(&self, p: Point3) -> f64 {
        let mut bb = Aabb::EMPTY;
        bb.add(p);
        let coarse = self.coarse(p);
        let delta = self.mesh.deflection;
        let (size, apart, behind) = if coarse >= 3.0 * delta {
            (coarse - delta, coarse - delta, None)
        } else {
            let (d, behind) = self.exact(p, &bb, coarse);
            (d.min(2.0 * delta), d, behind)
        };
        match self.side(p, apart, behind) {
            Some(true) => size,
            Some(false) => -size,
            None => 0.0,
        }
    }

    /// The distance of the mesh from `p`.
    pub(crate) fn coarse(&self, p: Point3) -> f64 {
        let near = Cell::new((f64::INFINITY, 0));
        let away = |j: usize| {
            let d = p.dist(self.mesh.pieces[j].nearest(p));
            if d < near.get().0 {
                near.set((d, j));
            }
            d
        };
        // The piece nearest the last point is seldom far from this one's: nothing farther is looked at.
        let first = away(self.last.get());
        let d = self.mesh.tree.nearest_to(p, first, away);
        self.last.set(near.get().1);
        d
    }

    /// The most the mesh stands off the faces.
    pub(crate) fn deflection(&self) -> f64 {
        self.mesh.deflection
    }

    /// The parameter of a foot of `p` on the edge `e`, that near its chord `j`, `gap` from `p`, and how
    /// far it is. The edge has a point within the deflection of the chord's nearest, so a foot Newton's
    /// method comes to from there that is no farther than that is the chord's own; else the
    /// edge's nearest is searched for.
    fn on_chord(&self, p: Point3, j: usize, e: EdgeId, gap: f64) -> Option<(f64, f64)> {
        let edge = self.b.edge(e);
        let c = edge.curve.as_ref()?;
        let range = (
            edge.range.0.min(edge.range.1),
            edge.range.0.max(edge.range.1),
        );
        let far = |t: f64| (t, p.dist(c.eval(t)));
        if let (
            Curve::BSpline(_) | Curve::Intersection(_) | Curve::Nurbs(_),
            Piece::Chord(_, [a, b]),
        ) = (c, &self.mesh.pieces[j])
        {
            let (d, (t0, t1)) = (*b - *a, self.mesh.spans[j - self.mesh.middles.len()]);
            let share = ((p - *a).dot(d) / d.norm2()).clamp(0.0, 1.0);
            let share = if share.is_nan() { 0.0 } else { share };
            let foot = far(c.foot_from(p, t0 + (t1 - t0) * share, range));
            if foot.1 <= gap + self.mesh.deflection {
                return Some(foot);
            }
        }
        Some(far(c.project(p, range.0, range.1)))
    }

    /// Whether the solid holds `p`, which is no nearer the faces than `apart`; `behind` is the
    /// side its nearest face tells, where one does. Nothing where no way tells.
    ///
    /// A point whose nearest point of the faces lies within a face is on the side of that face it
    /// stands on: the way between the two crosses no face. A point farther from the faces than
    /// the mesh's deflection is asked of the mesh, where that is closed (see [`Body::meshed`]).
    /// Any other is asked of rays.
    fn side(&self, p: Point3, apart: f64, behind: Option<bool>) -> Option<bool> {
        if behind.is_some() {
            return behind;
        }
        if self.mesh.closed
            && apart > self.mesh.deflection
            && let Some(inside) = self.meshed(p)
        {
            return Some(inside);
        }
        self.rays.holds(p)
    }

    /// Whether the mesh holds `p`, a point farther from the faces than the mesh's deflection:
    /// whether the solid does.
    ///
    /// Each point of the mesh is a point of the faces moved by no more than the deflection, so
    /// sliding the faces onto the mesh along those moves never carries them through `p`, and a
    /// closed surface winds as often about a point it is slid without crossing. The mesh, closed,
    /// winds about `p` as the solid's surface does, and a ray from `p` crosses it an odd number
    /// of times just where it winds. A ray that passes within rounding of a triangle's side or
    /// runs along a triangle counts nothing: another is tried, and nothing is said where every
    /// one does.
    pub(crate) fn meshed(&self, p: Point3) -> Option<bool> {
        let mut bb = Aabb::EMPTY;
        bb.add(p);
        let mut along = Vec::new();
        'ways: for way in WAYS {
            let d = Vec3::new(way[0], way[1], way[2]);
            self.mesh.tree.along_line(&bb, d, &mut along);
            let mut crossings = 0;
            for &j in &along {
                let Piece::Tri(_, t) = &self.mesh.pieces[j] else {
                    continue;
                };
                match crossing(p, d, t) {
                    Crossing::Clear(ahead) => crossings += ahead as usize,
                    Crossing::Missed => {}
                    Crossing::Doubtful => continue 'ways,
                }
            }
            return Some(crossings % 2 == 1);
        }
        None
    }

    /// Whether the parameters `uv` of face `f`'s surface fall in the face: as
    /// [`DomainOf::inside_image`](crate::boolean::domain::DomainOf::inside_image) says, where the
    /// windings of its loops about all the images of them sum to other than zero.
    pub(crate) fn within(&self, f: FaceId, uv: Vec2) -> bool {
        let images = self.rays.domain(f).images(uv);
        images.into_iter().map(|q| self.winding(f, q)).sum::<i64>() != 0
    }

    /// The winding of face `f`'s loops about its parameters `q`. It comes with a disc about them no loop
    /// enters, where it is the same: the last few discs of each face are kept.
    fn winding(&self, f: FaceId, q: Vec2) -> i64 {
        let mut discs = self.discs.borrow_mut();
        let kept = discs.entry(f).or_default();
        if let Some(&(_, _, winding)) = kept.iter().find(|&&(c, r, _)| (q - c).norm() < r) {
            return winding;
        }
        let dom = self.rays.domain(f);
        let chains = self.chains[f.index()].get_or_init(|| dom.chains());
        let (winding, clear) = dom.winding_by(chains, q);
        if clear > 0.0 {
            if kept.len() == DISCS {
                kept.pop_front();
            }
            kept.push_back((q, clear, winding));
        }
        winding
    }

    /// Whether face `f` holds its surface's parameters `uv`, and a radius about them in the
    /// parameters within which no trim passes (none where they lie on one).
    pub(crate) fn within_clear(&self, f: FaceId, uv: Vec2) -> (bool, f64) {
        let dom = self.rays.domain(f);
        match dom.images(uv)[..] {
            [only] => {
                let (w, clear) = dom.winding_clear(only);
                (w != 0, clear)
            }
            _ => (dom.inside_image(uv).is_some(), 0.0),
        }
    }

    /// The distance `d` of `p` from the faces, and every face and edge within `reach(d)` of it, with
    /// its distance and its foot's parameters, an edge's as the first of two: a face by the nearest foot
    /// of `p` on its surface. Where that falls outside the face, the face is among the last list's, with
    /// the foot's distance and parameters: its nearest point is then on its edges, or at another foot.
    pub(crate) fn around(&self, p: Point3, reach: &dyn Fn(f64) -> f64) -> Around {
        self.around_from(p, self.meshed_near(p, self.coarse(p), reach), reach)
    }

    /// The nearest piece of the mesh of each face and each edge with one that may be within `reach(d)`
    /// of `p`, `d` the distance of `p` from the faces, the nearest first.
    /// `coarse` is the mesh's ([`Body::coarse`]).
    pub(crate) fn meshed_near(&self, p: Point3, coarse: f64, reach: &dyn Fn(f64) -> f64) -> Meshed {
        let mut bb = Aabb::EMPTY;
        bb.add(p);
        let most = self.reached(coarse, reach);
        let runs =
            (self.mesh.runs).get_or_init(|| Runs::of(&self.mesh.pieces, self.mesh.tree.boxes()));
        let last = (self.last_runs).get_or_init(|| runs.own.iter().map(|_| Cell::new(0)).collect());
        let mut some = Vec::new();
        runs.tops.within(&bb, most, &mut some);
        let mut near: Vec<(f64, usize, usize)> = (some.into_iter())
            .map(|k| {
                let (first, tree) = &runs.own[k];
                let mut best = (f64::INFINITY, 0, k);
                let mut away = |j: usize| {
                    let j = first + j;
                    let d = p.dist(self.mesh.pieces[j].nearest(p));
                    if d < best.0 || d == best.0 && j < best.1 {
                        best = (d, j, k);
                    }
                    d
                };
                let from = away(last[k].get()).min(most);
                tree.nearest_to(p, from, away);
                last[k].set(best.1 - first);
                best
            })
            .filter(|x| x.0 <= most)
            .collect();
        near.sort_by(|x, y| x.0.total_cmp(&y.0).then(x.1.cmp(&y.1)));
        Meshed { near }
    }

    /// How far from a point the mesh is `coarse` from a piece may be whose face or edge is within
    /// `reach(d)` of it, `d` that of the faces.
    fn reached(&self, coarse: f64, reach: &dyn Fn(f64) -> f64) -> f64 {
        reach(coarse + self.mesh.deflection) + self.mesh.deflection
    }

    /// The two edges `of` tells among `near` that the mesh has nearest the point `p` it is about, with
    /// their distances from it.
    pub(crate) fn edges_from(
        &self,
        p: Point3,
        near: &Meshed,
        of: &dyn Fn(EdgeId) -> bool,
    ) -> Vec<(EdgeId, f64)> {
        (near.near.iter())
            .filter_map(|x| match self.mesh.pieces[x.1].part() {
                Part::Edge(e) if of(e) => Some((e, self.on_run(p, e, x)?.1)),
                _ => None,
            })
            .take(2)
            .collect()
    }

    /// The parameter of the point of the edge `e` nearest `p`, and how far it is, from the nearest of
    /// its chords, as [`Meshed`] has it: every chord that may be as near is asked.
    fn on_run(
        &self,
        p: Point3,
        e: EdgeId,
        &(gap, j, k): &(f64, usize, usize),
    ) -> Option<(f64, f64)> {
        let mut best = self.on_chord(p, j, e, gap)?;
        let (first, tree) = &self.mesh.runs.get()?.own[k];
        let mut bb = Aabb::EMPTY;
        bb.add(p);
        let mut others = Vec::new();
        tree.within(&bb, best.1 + self.mesh.deflection, &mut others);
        for i in others.into_iter().map(|i| first + i).filter(|&i| i != j) {
            let gap = p.dist(self.mesh.pieces[i].nearest(p));
            if gap - self.mesh.deflection < best.1
                && let Some(x) = self.on_chord(p, i, e, gap)
                && x.1 < best.1
            {
                best = x;
            }
        }
        Some(best)
    }

    /// [`Body::around`], from what [`Body::meshed_near`] gives of the same point and reach.
    pub(crate) fn around_from(
        &self,
        p: Point3,
        Meshed { near }: Meshed,
        reach: &dyn Fn(f64) -> f64,
    ) -> Around {
        let delta = self.mesh.deflection;
        let mut all: Vec<(Part, f64, Vec2)> = Vec::new();
        let mut aside = Vec::new();
        for x in near {
            let (gap, j, _) = x;
            let part = self.mesh.pieces[j].part();
            match &self.mesh.pieces[j] {
                Piece::Tri(f, _) => {
                    let s = &self.b.face(*f).surface;
                    let hint = self.mesh.middles[j];
                    // From the face's nearest piece Newton's method comes to its nearest foot, no
                    // farther than the piece and the deflection; else that is searched for.
                    let quick = match s {
                        Surface::Nurbs(n) => Some(n.project_onward(p, hint)),
                        Surface::Extrusion(e) => extrusion_near(e, p, hint.x),
                        _ => None,
                    };
                    let far = |uv: Vec2| p.dist(s.eval(uv.x, uv.y));
                    let uv = quick
                        .filter(|&uv| far(uv) <= gap + delta)
                        .unwrap_or_else(|| s.project_near(p, hint));
                    if self.within(*f, uv) {
                        all.push((part, far(uv), uv));
                    } else {
                        aside.push((*f, far(uv), uv));
                    }
                }
                Piece::Chord(e, _) => {
                    let own = self.on_run(p, *e, &x);
                    all.extend(own.map(|(t, d)| (part, d, Vec2::new(t, 0.0))));
                }
            }
        }
        let d = all.iter().map(|x| x.1).fold(f64::INFINITY, f64::min);
        let within = reach(d);
        all.retain(|x| x.1 <= within);
        (d, all, aside)
    }

    /// The parameters of a foot of `p` on face `f`'s surface from the face's piece `j`, a
    /// triangle `gap` from `p`. The face has a point within the deflection of the piece's
    /// nearest, so a foot Newton's method settles on from the piece that is no farther than that
    /// is the piece's own; else the surface's nearest foot is searched for.
    fn foot_by(&self, p: Point3, j: usize, f: FaceId, gap: f64) -> Vec2 {
        let s = &self.b.face(f).surface;
        let hint = self.mesh.middles[j];
        let quick = match s {
            Surface::Nurbs(n) => n.foot_from(p, hint),
            Surface::Extrusion(e) => extrusion_near(e, p, hint.x),
            _ => None,
        };
        let uv = quick
            .filter(|uv| p.dist(s.eval(uv.x, uv.y)) <= gap + self.mesh.deflection)
            .unwrap_or_else(|| s.project_near(p, hint));
        if matches!(s, Surface::Revolution(_))
            && !self.within(f, uv)
            && let Some(local) = s.meridian_foot(p, hint)
            && p.dist(s.eval(local.x, local.y)) <= gap + self.mesh.deflection
        {
            return local;
        }
        uv
    }

    /// Every face and edge whose distance from `p` is within `within` of the nearest's, with its
    /// distance: an edge by its curve's nearest point, a face by a foot of `p` on its surface
    /// that falls in the face or within `within` of its trims in the parameters. Each is found
    /// from the mesh's pieces within `within` and twice the deflection of the nearest piece,
    /// which holds every face and edge that near (see [`Body::exact`]).
    pub(crate) fn near_parts(&self, p: Point3, within: f64) -> Vec<(Part, f64)> {
        let mut bb = Aabb::EMPTY;
        bb.add(p);
        let coarse = self.coarse(p);
        // The nearest first: a piece whose face or edge has a point found that is nearer than any the
        // piece stands for is not asked.
        let near = self.by_distance(p, &bb, coarse + 2.0 * self.mesh.deflection + within);
        // Each with its distance and a piece of it.
        let mut all: Vec<(Part, f64, usize)> = Vec::new();
        for (gap, j) in near {
            let part = self.mesh.pieces[j].part();
            let known = all.iter().position(|x| x.0 == part);
            if known.is_some_and(|k| all[k].1 <= gap - self.mesh.deflection) {
                continue;
            }
            let d = match self.mesh.pieces[j] {
                Piece::Tri(f, _) => {
                    let s = &self.b.face(f).surface;
                    let uv = s.project_near(p, self.mesh.middles[j]);
                    (self.holds_near(f, uv, within)).then(|| p.dist(s.eval(uv.x, uv.y)))
                }
                Piece::Chord(e, _) => self.on_chord(p, j, e, gap).map(|x| x.1),
            };
            match (known, d) {
                (Some(k), Some(d)) => all[k].1 = all[k].1.min(d),
                (None, Some(d)) => all.push((part, d, j)),
                (_, None) => {}
            }
        }
        let least = all.iter().map(|x| x.1).fold(f64::INFINITY, f64::min);
        all.retain(|x| x.1 <= least + within);
        // In the pieces' order, in which those of one face or edge stand together.
        all.sort_unstable_by_key(|x| x.2);
        all.into_iter().map(|x| (x.0, x.1)).collect()
    }

    /// Whether face `f` holds its surface's parameters `uv`, or a trim passes within `within` of them.
    fn holds_near(&self, f: FaceId, uv: Vec2, within: f64) -> bool {
        let dom = self.rays.domain(f);
        if let [only] = dom.images(uv)[..] {
            // The radius the tree gives is no more than the trims leave.
            let chains = self.chains[f.index()].get_or_init(|| dom.chains());
            let (winding, clear) = dom.winding_by(chains, only);
            if winding != 0 || clear > within {
                return winding != 0;
            }
        } else if within >= 0. {
            // With multiple images within_clear returns zero clearance
            // on either side, so the proximity test always accepts.
            return true;
        }
        let (inside, clear) = self.within_clear(f, uv);
        inside || clear <= within
    }

    /// The distance of `p` from the faces, where the mesh is `coarse` from it; and, where its
    /// nearest point is within a face and not `p` itself, whether `p` stands behind that face,
    /// on the solid's side of it.
    fn exact(&self, p: Point3, bb: &Aabb, coarse: f64) -> (f64, Option<bool>) {
        let near = self.exact_foot(p, bb, coarse);
        (near.d, near.behind)
    }

    /// Strict containment without using the search mesh's deflection.
    /// A ball clear of every face is on the same side as its center.
    pub(crate) fn contains_ball(&self, p: Point3, radius: f64) -> bool {
        if !p.is_finite() || !radius.is_finite() || radius < 0. {
            return false;
        }
        let Some((tree, owners)) = self.b.arena().clearance.get_or_init(|| {
            let mut boxes = Vec::new();
            let mut owners = Vec::new();
            for id in self.b.face_ids() {
                let around = |o: Point3, r: f64| {
                    let d = Vec3::new(r, r, r);
                    Aabb {
                        min: o - d,
                        max: o + d,
                    }
                };
                let bb = match &self.b.face(id).surface {
                    Surface::Nurbs(n) => {
                        for (i, patch) in n.patches().iter().enumerate() {
                            boxes.push(patch.bbox);
                            owners.push((id, Some(i)));
                        }
                        continue;
                    }
                    Surface::Sphere(a) => around(a.frame.origin, a.radius),
                    Surface::Torus(a) => around(a.frame.origin, a.major + a.minor),
                    Surface::Plane(_)
                    | Surface::Cylinder(_)
                    | Surface::Cone(_)
                    | Surface::Extrusion(_) => ruling_box(self.b, id)?,
                    _ => return None,
                };
                boxes.push(bb);
                owners.push((id, None));
            }
            Some((Bvh::of_boxes(boxes), owners))
        }) else {
            return false;
        };
        let point = Aabb { min: p, max: p };
        let mut near = Vec::new();
        tree.within(&point, radius, &mut near);
        near.into_iter().all(|i| {
            let (id, patch) = owners[i];
            let surface = &self.b.face(id).surface;
            // For a positive-weight spline use every polynomial piece,
            // including those outside the trim. A small box still in
            // doubt is a refusal, never evidence of clearance.
            if let (Surface::Nurbs(n), Some(i)) = (surface, patch) {
                return patch_clear(&n.beziers()[i], &point, radius, true);
            }
            let gap = match surface {
                Surface::Plane(a) => (p - a.frame.origin).dot(a.frame.z).abs(),
                Surface::Cylinder(a) => {
                    ((p - a.frame.origin).cross(a.frame.z).norm() - a.radius).abs()
                }
                Surface::Sphere(a) => return (p.dist(a.frame.origin) - a.radius).abs() > radius,
                Surface::Torus(a) if a.major > a.minor => {
                    let q = p - a.frame.origin;
                    return ((q.cross(a.frame.z).norm() - a.major).hypot(q.dot(a.frame.z))
                        - a.minor)
                        .abs()
                        > radius;
                }
                _ => return false,
            };
            gap > radius
        }) && self.rays.holds(p) == Some(true)
    }

    /// The signed distance of `p` from the faces, more than zero inside, and the nearest point
    /// of the faces and its part, where `p` lies within `radius` of the faces. Farther off, the
    /// mesh's bound `±(m − δ)` stands in, which is more than `radius` from zero, and no point is
    /// given. Within the linear tolerance of an edge, where no way tells the side, the distance
    /// is given as zero.
    pub(crate) fn nearest_within(&self, p: Point3, radius: f64) -> (f64, Option<(Point3, Part)>) {
        let (d, foot) = self.foot_within(p, radius);
        (d, foot.map(|f| (f.at, f.part)))
    }

    /// [`Body::nearest_within`], with the way the distance rises too.
    pub(crate) fn foot_within(&self, p: Point3, radius: f64) -> (f64, Option<Foot>) {
        self.foot_at_distance(p, radius, self.coarse(p))
    }

    /// Depths for one converging search. Once successive points are within a mesh
    /// deflection, collect the pieces near a box of that half-width. These choices
    /// affect only how often the box can be used.
    pub(crate) fn depths(&self, radius: f64) -> impl FnMut(Point3) -> f64 + '_ {
        let delta = self.mesh.deflection;
        let mut previous = None;
        let mut local = None;
        move |p: Point3| {
            if let Some(ref region) = local
                && let Some(near) = self.local_foot(p, region)
            {
                return self.signed_near(p, near).0;
            }
            let coarse = self.coarse(p);
            if local.is_none()
                && previous.replace(p).is_some_and(|q| p.dist(q) <= delta)
                && coarse < radius
            {
                let pad = Vec3::new(delta, delta, delta);
                let area = Aabb {
                    min: p - pad,
                    max: p + pad,
                };
                let upper = (coarse + delta).min(radius);
                let mut pieces = Vec::new();
                self.mesh
                    .tree
                    .within(&area, upper + 2. * delta, &mut pieces);
                local = Some(Region {
                    area,
                    upper,
                    seed: self.last.get(),
                    image: self.hints(&pieces),
                    pieces,
                });
            }
            self.foot_at_distance(p, radius, coarse).0
        }
    }

    /// Check the upper bound afresh against a real piece. Then `coarse <= upper <= radius`,
    /// so the exact search applies and every box it could visit lies within
    /// `upper + 2δ` of the region. Use the same point cutoffs and tie order as a fresh search.
    fn local_foot(&self, p: Point3, region: &Region) -> Option<Near> {
        let Region {
            area,
            upper,
            seed,
            pieces,
            image,
        } = region;
        if !(area.min.x <= p.x
            && p.x <= area.max.x
            && area.min.y <= p.y
            && p.y <= area.max.y
            && area.min.z <= p.z
            && p.z <= area.max.z)
        {
            return None;
        }
        let distance = |j: usize| p.dist(self.mesh.pieces[j].nearest(p));
        let mut coarse = distance(*seed);
        if coarse > *upper {
            return None;
        }
        if let Some((f, lo, hi)) = *image
            && let Some(uv) = Self::same_lift(&self.b.face(f).surface, p, lo, hi)
            && let Some(near) = self.image_foot(p, f, uv, f64::INFINITY)
        {
            return Some(near);
        }
        let point = Aabb { min: p, max: p };
        let gap = |j: usize| box_gap(&self.mesh.tree.boxes()[j], &point);
        for &j in pieces {
            if j != *seed && gap(j) <= coarse {
                coarse = coarse.min(distance(j));
            }
        }
        let reach = coarse + 2. * self.mesh.deflection;
        let found: Vec<_> = pieces
            .iter()
            .copied()
            .filter(|&j| gap(j) <= reach)
            .collect();
        Some(self.foot_from_pieces(p, coarse, found))
    }

    // In the independent witness no part names are prescribed. The
    // list of near parts is nonempty precisely when one candidate
    // succeeds: its least distance always survives the final filter.
    // A piece skipped by near_parts already has an accepted sibling.
    pub(crate) fn wall_distance(&self, p: Point3, radius: f64, within: f64) -> (f64, bool) {
        let coarse = self.coarse(p);
        let first = self.last.get();
        let d = self.foot_at_distance(p, radius, coarse).0.abs();
        let mut bb = Aabb::EMPTY;
        bb.add(p);
        let mut pieces = Vec::new();
        self.mesh.tree.within(
            &bb,
            coarse + 2. * self.mesh.deflection + within,
            &mut pieces,
        );
        if let Some(i) = pieces.iter().position(|&j| j == first) {
            pieces.swap(0, i)
        }
        let named = pieces.into_iter().any(|j| match self.mesh.pieces[j] {
            Piece::Tri(f, _) => {
                let s = &self.b.face(f).surface;
                let uv = s.project_near(p, self.mesh.middles[j]);
                self.holds_near(f, uv, within) && p.dist(s.eval(uv.x, uv.y)).is_finite()
            }
            Piece::Chord(e, _) => {
                let gap = p.dist(self.mesh.pieces[j].nearest(p));
                self.on_chord(p, j, e, gap).is_some_and(|x| x.1.is_finite())
            }
        });
        (d, named)
    }
    fn foot_at_distance(&self, p: Point3, radius: f64, coarse: f64) -> (f64, Option<Foot>) {
        let mut bb = Aabb::EMPTY;
        bb.add(p);
        let delta = self.mesh.deflection;
        let near = if coarse - delta > radius {
            Near {
                d: coarse - delta,
                behind: None,
                foot: None,
                out: None,
            }
        } else {
            self.exact_foot(p, &bb, coarse)
        };
        self.signed_near(p, near)
    }

    fn signed_near(&self, p: Point3, near: Near) -> (f64, Option<Foot>) {
        // On the faces there is no side to ask.
        let side = (near.d > 0.0).then(|| self.side(p, near.d, near.behind));
        let d = match side.flatten() {
            Some(true) => near.d,
            Some(false) => -near.d,
            None => 0.0,
        };
        let foot = near.foot.map(|(at, part)| Foot {
            at,
            part,
            up: match near.out {
                Some(out) => Some(-out),
                None => (d.abs() > tol::LINEAR).then(|| (p - at) / d),
            },
        });
        (d, foot)
    }

    /// [`Body::nearest_within`] at any distance, without its shortcuts: every face's nearest foot
    /// is asked, from each of its pieces that could hold the nearest point, with every one of its
    /// trims, and every edge's.
    #[cfg(test)]
    pub(super) fn nearest_of_all(&self, p: Point3) -> f64 {
        let away = |j: usize| p.dist(self.mesh.pieces[j].nearest(p));
        let coarse = (0..self.mesh.pieces.len())
            .map(away)
            .fold(f64::INFINITY, f64::min);
        let mut best = f64::INFINITY;
        for j in 0..self.mesh.pieces.len() {
            if away(j) > coarse + 2.0 * self.mesh.deflection {
                continue;
            }
            if let Piece::Tri(f, _) = &self.mesh.pieces[j] {
                let s = &self.b.face(*f).surface;
                let uv = s.project_near(p, self.mesh.middles[j]);
                let dom = self.rays.domain(*f);
                if dom.inside_image(uv).is_some() {
                    best = best.min(p.dist(s.eval(uv.x, uv.y)));
                }
            }
        }
        let edges = self.b.edge_ids().filter_map(|e| self.on_edge(e, p));
        best = edges.map(|at| p.dist(at)).fold(best, f64::min);
        match self.rays.holds(p) {
            Some(true) => best,
            Some(false) => -best,
            None => 0.0,
        }
    }

    /// The nearest edge to `p` of those within `within` of it.
    pub(crate) fn edge_within(&self, p: Point3, within: f64) -> Option<(EdgeId, f64)> {
        let mut bb = Aabb::EMPTY;
        bb.add(p);
        let mut near = Vec::new();
        self.mesh
            .tree
            .within(&bb, within + self.mesh.deflection, &mut near);
        near.sort_unstable();
        let mut asked: Vec<EdgeId> = Vec::new();
        let mut best: Option<(EdgeId, f64)> = None;
        for j in near {
            let Piece::Chord(e, _) = &self.mesh.pieces[j] else {
                continue;
            };
            if asked.contains(e) {
                continue;
            }
            asked.push(*e);
            let Some(at) = self.on_edge(*e, p) else {
                continue;
            };
            let d = p.dist(at);
            if d <= within && best.is_none_or(|b| d < b.1) {
                best = Some((*e, d));
            }
        }
        best
    }

    /// The nearest point of edge `e` to `p`.
    fn on_edge(&self, e: EdgeId, p: Point3) -> Option<Point3> {
        let edge = self.b.edge(e);
        let c = edge.curve.as_ref()?;
        let (t0, t1) = (
            edge.range.0.min(edge.range.1),
            edge.range.0.max(edge.range.1),
        );
        Some(c.eval(c.project(p, t0, t1)))
    }

    /// The nearest point to `p` of the edges faces `f` and `g` share, and its edge.
    pub(crate) fn between(&self, [f, g]: [FaceId; 2], p: Point3) -> Option<(Point3, EdgeId)> {
        let loops = self.b.face(f).loops.iter();
        loops
            .flat_map(|&lp| &self.b.lp(lp).coedges)
            .map(|&c| self.b.coedge(c).edge)
            .filter(|&e| self.beside(e).any(|h| h == g))
            .filter_map(|e| Some((self.on_edge(e, p)?, e)))
            .min_by(|x, y| p.dist(x.0).total_cmp(&p.dist(y.0)))
    }

    /// The faces that use edge `e`.
    fn beside(&self, e: EdgeId) -> impl Iterator<Item = FaceId> + '_ {
        (self.b.edge_uses(e).iter()).map(|&c| self.b.coedge_face(c))
    }

    /// The normals into the solid at `at`, a point of `part`: of the face, or of each face beside
    /// the edge.
    pub(crate) fn inward(&self, part: Part, at: Point3) -> Vec<Vec3> {
        let faces: Vec<FaceId> = match part {
            Part::Face(f) => vec![f],
            Part::Edge(e) => self.beside(e).collect(),
        };
        let normal = |f: FaceId| {
            let face = self.b.face(f);
            let uv = face.surface.project(at);
            let n = face.surface.normal(uv.x, uv.y);
            if face.reversed { n } else { -n }
        };
        faces.into_iter().map(normal).collect()
    }

    /// The pieces whose boxes come within `reach` of `bb`, the box of `p`: how far each is from `p`, the
    /// nearest first, and of those as far the first.
    fn by_distance(&self, p: Point3, bb: &Aabb, reach: f64) -> Vec<(f64, usize)> {
        let mut found = Vec::new();
        self.mesh.tree.within(bb, reach, &mut found);
        self.ordered(p, found)
    }

    fn ordered(&self, p: Point3, found: Vec<usize>) -> Vec<(f64, usize)> {
        let far = |j: usize| (p.dist(self.mesh.pieces[j].nearest(p)), j);
        let mut out: Vec<_> = found.into_iter().map(far).collect();
        // The piece index breaks ties just as a stable distance sort
        // of the pieces in mesh order would.
        out.sort_unstable_by(|x, y| x.0.total_cmp(&y.0).then_with(|| x.1.cmp(&y.1)));
        out
    }

    /// [`Body::exact`], with the nearest point found and its part.
    fn exact_foot(&self, p: Point3, bb: &Aabb, coarse: f64) -> Near {
        let reach = coarse + 2.0 * self.mesh.deflection;
        if let Some((f, uv)) = self.common_image(p, bb, reach) {
            return self
                .image_foot(p, f, uv, f64::INFINITY)
                .unwrap_or_else(|| self.mesh_bound(coarse));
        }
        let mut found = Vec::new();
        self.mesh.tree.within(bb, reach, &mut found);
        self.foot_from_pieces(p, coarse, found)
    }

    fn foot_from_pieces(&self, p: Point3, coarse: f64, found: Vec<usize>) -> Near {
        if let Some((f, uv)) = self.one_image(p, &found) {
            return self
                .image_foot(p, f, uv, f64::INFINITY)
                .unwrap_or_else(|| self.mesh_bound(coarse));
        }
        self.ordered_foot(p, coarse, found)
    }

    // The same test as one_image on a superset. Every box within reach
    // belongs to a group within reach, and we require one actual hit.
    fn common_image(&self, p: Point3, bb: &Aabb, reach: f64) -> Option<(FaceId, Vec2)> {
        let mesh = &self.mesh;
        let j = self.last.get();
        let Piece::Tri(f, _) = mesh.pieces[j] else {
            return None;
        };
        if box_gap(&mesh.tree.boxes()[j], bb) > reach {
            return None;
        }
        let groups = mesh.groups.get_or_init(|| {
            let mut ids = HashMap::default();
            let mut hints = Vec::new();
            let mut boxes = Vec::new();
            for (k, piece) in mesh.pieces.iter().enumerate() {
                let (face, hint, u, v) = match piece {
                    Piece::Tri(g, _) => {
                        let t = &self.b.face(*g).surface;
                        let h = mesh.middles[k];
                        // Quadrants keep hints together well inside a
                        // half period. Only the actual extrema decide.
                        let quadrant = |x: f64, period: Option<f64>| {
                            period.map_or(0, |t| (4. * x / t).floor() as i64)
                        };
                        (
                            Some(*g),
                            h,
                            quadrant(h.x, t.u_period()),
                            quadrant(h.y, t.v_period()),
                        )
                    }
                    Piece::Chord(e, _) => (None, Vec2::ZERO, e.index() as i64, 0),
                };
                let id = *ids.entry((face, u, v)).or_insert_with(|| {
                    boxes.push(Aabb::EMPTY);
                    hints.push((face, hint, hint));
                    hints.len() - 1
                });
                boxes[id].union(&mesh.tree.boxes()[k]);
                hints[id].1 = hints[id].1.min(hint);
                hints[id].2 = hints[id].2.max(hint);
            }
            Groups {
                tree: Bvh::of_boxes(boxes),
                hints,
            }
        });
        let mut near = Vec::new();
        groups.tree.within(bb, reach, &mut near);
        let mut lo = mesh.middles[j];
        let mut hi = lo;
        for k in near {
            let (face, a, b) = groups.hints[k];
            if face != Some(f) {
                return None;
            }
            lo = lo.min(a);
            hi = hi.max(b);
        }
        Self::same_lift(&self.b.face(f).surface, p, lo, hi).map(|uv| (f, uv))
    }

    // The first triangle in distance order supplies a foot before any
    // distance cutoff. If every candidate gives that very same image,
    // every later triangle would be skipped as a duplicate. Any one
    // then suffices, including when the trim rejects the image.
    fn one_image(&self, p: Point3, found: &[usize]) -> Option<(FaceId, Vec2)> {
        let (f, lo, hi) = self.hints(found)?;
        Self::same_lift(&self.b.face(f).surface, p, lo, hi).map(|uv| (f, uv))
    }

    fn hints(&self, found: &[usize]) -> Option<(FaceId, Vec2, Vec2)> {
        let &j = found.first()?;
        let Piece::Tri(f, _) = self.mesh.pieces[j] else {
            return None;
        };
        let mut lo = self.mesh.middles[j];
        let mut hi = lo;
        for &i in &found[1..] {
            if !matches!(self.mesh.pieces[i], Piece::Tri(g, _) if g == f) {
                return None;
            }
            let h = self.mesh.middles[i];
            lo = Vec2::new(lo.x.min(h.x), lo.y.min(h.y));
            hi = Vec2::new(hi.x.max(h.x), hi.y.max(h.y));
        }
        Some((f, lo, hi))
    }

    fn same_lift(s: &Surface, p: Point3, lo: Vec2, hi: Vec2) -> Option<Vec2> {
        let (raw, su) = s.shared_projection(p)?;
        // Away from a pole, each period shift is monotone in its
        // hint coordinate. At a pole the longitude can be arbitrary.
        if su.norm() <= tol::LINEAR {
            return None;
        }
        let a = s.toward(raw, lo, su);
        let b = s.toward(raw, hi, su);
        (a.x.to_bits() == b.x.to_bits() && a.y.to_bits() == b.y.to_bits()).then_some(a)
    }

    fn image_foot(&self, p: Point3, f: FaceId, uv: Vec2, best: f64) -> Option<Near> {
        let face = self.b.face(f);
        let s = &face.surface;
        let q = s.eval(uv.x, uv.y);
        let d = p.dist(q);
        if d < best && self.within(f, uv) {
            let n = s.normal(uv.x, uv.y);
            let n = if face.reversed { -n } else { n };
            let along = (p - q).dot(n);
            let clear = !held_back(s, uv);
            Some(Near {
                d,
                foot: Some((q, Part::Face(f))),
                behind: (along != 0.0 && clear).then_some(along < 0.0),
                out: clear.then_some(n),
            })
        } else {
            None
        }
    }

    fn ordered_foot(&self, p: Point3, coarse: f64, found: Vec<usize>) -> Near {
        let mut foot = None;
        // Nearest piece first: a face or an edge is no nearer than its piece, less the
        // deflection, so once a foot is found the pieces past it by that much are not asked.
        let near = self.ordered(p, found);
        let mut best = f64::INFINITY;
        let (mut behind, mut out) = (None, None);
        // The feet already weighed on each face.
        let mut feet: Vec<(FaceId, Vec2)> = Vec::new();
        // Triangles of one face often follow each other. Only the raw
        // projection is shared: each triangle has its own parameter hint.
        let mut last = None;
        for &(gap, j) in &near {
            if gap - self.mesh.deflection >= best {
                break;
            }
            match &self.mesh.pieces[j] {
                Piece::Tri(f, _) => {
                    let s = &self.b.face(*f).surface;
                    let hint = self.mesh.middles[j];
                    let uv = if let Some((id, uv, su)) = last
                        && id == *f
                    {
                        s.toward(uv, hint, su)
                    } else if let Some((uv, su)) = s.shared_projection(p) {
                        last = Some((*f, uv, su));
                        s.toward(uv, hint, su)
                    } else {
                        self.foot_by(p, j, *f, gap)
                    };
                    if feet.iter().any(|&(g, w)| g == *f && w == uv) {
                        continue;
                    }
                    feet.push((*f, uv));
                    if let Some(hit) = self.image_foot(p, *f, uv, best) {
                        (best, foot, behind, out) = (hit.d, hit.foot, hit.behind, hit.out);
                    }
                }
                Piece::Chord(e, _) => {
                    let edge = self.b.edge(*e);
                    if let (Some((t, d)), Some(c)) = (self.on_chord(p, j, *e, gap), &edge.curve)
                        && d < best
                    {
                        best = d;
                        (behind, out) = (None, None);
                        foot = Some((c.eval(t), Part::Edge(*e)));
                    }
                }
            }
        }
        // A piece in reach answers, but for a foot rounding puts just off its face beside an
        // edge rounding puts just out of reach: the mesh's bound stands in.
        if best.is_finite() {
            Near {
                d: best,
                behind,
                foot,
                out,
            }
        } else {
            self.mesh_bound(coarse)
        }
    }

    fn mesh_bound(&self, coarse: f64) -> Near {
        Near {
            d: (coarse - self.mesh.deflection).max(0.0),
            behind: None,
            foot: None,
            out: None,
        }
    }
}

/// A superset of the candidates for nearby depth readings in one search.
struct Region {
    area: Aabb,
    upper: f64,
    seed: usize,
    pieces: Vec<usize>,
    image: Option<(FaceId, Vec2, Vec2)>,
}

#[test]
fn converging_depths_match_fresh_searches_across_rims_and_seams() {
    use crate::{math::Frame, primitive};
    let cylinder = primitive::cylinder(&Frame::WORLD, 1., 1., "cylinder").unwrap();
    let readers = Body::readers(&cylinder).unwrap();
    let (body, reference) = (readers().unwrap(), readers().unwrap());
    let d = body.deflection();
    for x in [-1., 1.] {
        for z in [0., 0.5, 1.] {
            for radius in [d, 4. * d] {
                let mut read = body.depths(radius);
                for i in [0., 0.5, -0.5, 1., -1., 2., -4., 0.25, -0.25, 0.] {
                    let p = Vec3::new(x + i * d, i * d, z - i * d);
                    assert_eq!(
                        read(p).to_bits(),
                        reference.nearest_within(p, radius).0.to_bits(),
                        "{p:?}"
                    );
                }
            }
        }
    }
}

#[test]
fn a_single_image_gives_the_same_foot_as_all_triangles_in_order() {
    let ring = crate::primitive::torus(&crate::math::Frame::WORLD, 3., 1., "ring").unwrap();
    let body = Body::of(&ring).unwrap();
    let bits = |v: Vec3| [v.x.to_bits(), v.y.to_bits(), v.z.to_bits()];
    let read = |n: Near| {
        (
            n.d.to_bits(),
            n.behind,
            n.foot.map(|(p, f)| (bits(p), f)),
            n.out.map(bits),
        )
    };
    let mut single = 0;
    let mut grouped = 0;
    for i in 0..16 {
        for j in 0..16 {
            let (s, c) = (i as f64 * std::f64::consts::TAU / 16.).sin_cos();
            let (z, r) = (j as f64 * std::f64::consts::TAU / 16.).sin_cos();
            for d in [0.95, 1.05] {
                let p = Vec3::new(c * (3. + d * r), s * (3. + d * r), d * z);
                let coarse = body.coarse(p);
                let mut bb = Aabb::EMPTY;
                bb.add(p);
                let mut found = Vec::new();
                body.mesh
                    .tree
                    .within(&bb, coarse + 2. * body.mesh.deflection, &mut found);
                single += usize::from(body.one_image(p, &found).is_some());
                if let Some(hit) = body.common_image(p, &bb, coarse + 2. * body.mesh.deflection) {
                    assert!(found.contains(&body.last.get()));
                    assert_eq!(Some(hit), body.one_image(p, &found));
                    grouped += 1;
                }
                assert_eq!(
                    read(body.exact_foot(p, &bb, coarse)),
                    read(body.ordered_foot(p, coarse, found))
                );
            }
        }
    }
    assert!(single > 0 && single < 512);
    assert!(grouped > 0);
}

#[test]
fn projected_feet_match_the_ordered_search_at_poles_rims_and_corners() {
    use crate::{math::Frame, primitive};
    let bits = |v: Vec3| v.to_array().map(f64::to_bits);
    let read = |n: Near| {
        (
            n.d.to_bits(),
            n.behind,
            n.foot.map(|(p, f)| (bits(p), f)),
            n.out.map(bits),
        )
    };
    let frame = &Frame::WORLD;
    for solid in [
        primitive::sphere(frame, 1., "sphere").unwrap(),
        primitive::cylinder(frame, 1., 1., "cylinder").unwrap(),
        primitive::block(frame, Vec3::new(1., 1., 1.), "block").unwrap(),
    ] {
        let readers = Body::readers(&solid).unwrap();
        let (body, reference) = (readers().unwrap(), readers().unwrap());
        let e = tol::LINEAR;
        let coords = [-1., -e, 0., e, 0.5, 1. - e, 1., 1. + e];
        for x in coords {
            for y in coords {
                for z in coords {
                    let p = Vec3::new(x, y, z);
                    let coarse = body.coarse(p);
                    let mut bb = Aabb::EMPTY;
                    bb.add(p);
                    let mut found = Vec::new();
                    body.mesh
                        .tree
                        .within(&bb, coarse + 2. * body.mesh.deflection, &mut found);
                    assert_eq!(
                        read(body.exact_foot(p, &bb, coarse)),
                        read(reference.ordered_foot(p, coarse, found)),
                        "{p:?}"
                    );
                }
            }
        }
    }
}
