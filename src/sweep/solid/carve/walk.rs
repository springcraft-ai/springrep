//! The curves and corners of a swept solid's wall, followed by continuation on the exact sheets
//! that meet there, the reach `D` deciding alone where each is on the wall.
//!
//! A wall point is touched by the moving body at one or more instants: its contacts, each an
//! instant and a body point. A curve of the wall is where two contacts are had at once (two sheets
//! cross), or where one contact stands on a border its sheet has by construction: an end of the
//! motion, a corner of the body, or where a face beside an edge starts to graze ([`Sys`]). Each is
//! a system of equations in the sheets' own parameters with one free direction, followed by a step
//! along it and Newton's method (Allgower and Georg, "Numerical Continuation Methods", 1990). It
//! ends where one more condition holds: a border of one of its sheets ([`Con`]), or a third contact,
//! named by the instant and the body feature at which `D` first rises over the tolerance. The end
//! is solved with that condition added, exactly; there every other curve through the same contacts
//! is tried both ways, and those on the wall are followed in turn.
//!
//! Which side of each border a sheet bounds the swept solid on is read from the body's rate there:
//! an edge's sheet where its two faces' rates differ in sign, a face at an end of the motion where
//! the motion leaves it, a face's grazing sheet where the path of the point through the body's
//! frame bends away from the face (Blackmore, Samulyak and Leu, "Trimming swept volumes",
//! Computer-Aided Design 31(3), 1999).
//!
//! Folds. A grazing sheet's map drops rank where the point's velocity through the body runs along the
//! grazing curve itself, for its two slopes, along the curve and with the instant, both lie in the
//! face's plane and are then one way: across the curve of such points the sheet turns back on itself.
//! Hold a grazing point `p` still and read the height over its face of its place in the body's
//! frame, `σ` after its instant: `H(σ) = a·σ²/2 + c·σ³/6 + …`, `a` what [`Con::Bend`] reads. `a` is
//! the change of the face's rate along the point's way through the body, so it is zero just where that
//! way runs along the curve, on which the rate stays zero. The sheet bounds the solid only where
//! `a > 0`, and folds where `a = 0`. But `H` is less than zero from `σ = −3a/c` on: as the sheet
//! nears its fold, `p` enters the body through the same face ever sooner, and at the fold at once.
//! So no point of a fold inside the face is on the wall, and a wall curve comes near one only where
//! `p` leaves the face over one of its edges by then:
//!
//! - Where the face goes on, the sheet's curve ends short of its fold, where it crosses itself
//!   (`Sys::Cross` of a sheet with itself) or another sheet. The two contacts run into one where `c`
//!   too is zero, at a swallowtail ([`Pinch::Swallowtail`]).
//! - Where an edge of the face is nearer, the wall goes over from the face's grazing sheet to the
//!   edge's, along the crossing of the two. That crossing begins at the point of the edge where the
//!   fold runs over it ([`Pinch::Rim`]), and runs beside the fold from there. A curve of the
//!   grazing sheet and some third one ends on it, at a corner the edge's contact is the third of.
//!   The body holds the points between that corner and the fold no deeper than goes with the cube of
//!   the time to the edge. Where that is less than `tol::LINEAR` the depth does not show the corner,
//!   and it is solved from the fold the curve then runs to ([`Net::before_fold`]).
//! - At an end of the motion, or at an instant its face is held in its own surface, only one side of
//!   `σ` counts, and the curve goes on as another ([`Pinch::Fold`]).

use crate::mesh::zero_products;
use std::collections::VecDeque;
use std::sync::Arc;

use super::bend::{self, Bend};
use super::shared::Crew;
use super::slid;
use super::turn;
use super::{Carve, Fine, Kind, Leaves, Outcome, WallPoint, beside, tracks::Track};

use crate::{
    Error, Result,
    ctx::Ctx as Run,
    geom::{Curve, FirstForm, Surface},
    hash::HashMap,
    math::{Frame, Point3, Vec2, Vec3},
    mesh::bvh::on_segment,
    numeric::jet::{Jet, Jet3},
    sweep::solid::{
        motion::{ROUNDED, gauss5},
        moving::{ClosedForm, place, ruled},
        trim::{
            Meshed, Part, brent,
            sheets::{ExactSheet, Over, Owner, Room, SheetMap, min_norm_step, spline},
        },
    },
    tol,
    topo::{Brep, CoedgeId, EdgeId, FaceId},
};

/// The most Newton's steps of one solve: a fail-safe; each kept step lowers the residual, at
/// last by rounding alone, and what is left is judged the same whenever it stops.
const NEWTON: usize = 64;
/// The most halvings of a bracket, a step or a ball: a fail-safe; a double halved so often is spent.
pub(super) const HALVINGS: usize = 64;
/// The step budget of one curve, apart from the length of a sliding ruling.
const STEPS: usize = 1 << 16;
/// The places on a curve asked together whether the body holds them: a matter of cost alone, as any
/// past the first it holds are asked in vain.
const LEG: usize = 32;
/// The most depths one reading of the reach takes: a fail-safe; a reading that needs more is
/// refused.
pub(super) const READS: usize = 1 << 20;
/// How near a point solved twice, each to within `tol::LINEAR`, may stand from itself.
pub(super) const SAME: f64 = 2.0 * tol::LINEAR;

// A direction obtained from a right angle can have a residual
// transverse component. At time t the displacement missed by the
// axial flow is t times this residual, largest at the far end.
// Require both machine precision relative to travel and absolute
// linear resolution. Contact checks still use the original motion.
fn along_slide(axis: Vec3, d: Vec3) -> bool {
    axis.cross(d) == Vec3::ZERO
        || (d - axis * d.dot(axis)).norm() <= (f64::EPSILON * d.norm()).min(tol::LINEAR)
}
/// The widest ball, as a share of the least radius of curvature in it, that the height over a face is
/// bounded in: at a distance of `t` a level bends by `κ/(1 − κt)`, which has a bound for any share under
/// one and is no more than `2κ` up to a half. [`bend::WAY`] is told for a half.
const BENT: f64 = 0.5;
/// How much wider than the ball the faces are read in the one is that must hold no other edge than the
/// one they meet along: it holds the feet that the proof asks of, no farther than `2.1·t` and `4.3·t`
/// off ([`Net::cleared`]).
const WIDER: f64 = 5.0;

pub(super) fn unsupported(what: &str) -> Error {
    Error::Unsupported(format!("a sweep by carving: {what}"))
}

/// A face of the body: its surface, its outward side, and its edges (seams left out).
pub(super) struct FaceRec {
    pub id: FaceId,
    pub surface: Surface,
    /// Of a spline face that is smooth, how much its pieces bend.
    pub bend: Option<Arc<Bend>>,
    pub out: f64,
    pub edges: Vec<usize>,
    /// The generator parameter and cap instant of a cone's isolated tip.
    pub apex: Option<(f64, f64)>,
    /// A sharp end at which two grazing charts meet along the tip's path.
    pub ridge: Option<f64>,
    /// Whether the motion holds the face in its own surface throughout: it moves nowhere along its
    /// normal, and what it covers over the motion lies on one sheet, the surface as it stands at
    /// every instant ([`Net::cap_sheet`]).
    pub held: bool,
    /// Of a held face, the first of those held in the same surface with the solid on the same
    /// side: what any of them covers lies on that one's sheet. Of any other, itself.
    pub home: usize,
    /// How the motion runs over a continued spline or a held plane's parameters.
    pub flow: Option<slid::Flow>,
    /// Of any other, the instant the motion holds it in its own surface for that instant alone,
    /// where it does. Its rate along its normal is then `τ` less that instant times another, which
    /// goes on smoothly through it ([`Motion::body_twist_since`]) and which [`Con::Rate`] reads.
    pub still: Option<f64>,
    /// Whether its rate is a product at every instant ([`ruled`]), so that its grazing curves are two
    /// families that cross. The rate and its slopes are zero where they do, and each factor, which
    /// [`Con::Part`] reads, is solved for alone.
    pub apart: bool,
    /// Of such a face whose grazing circle is one at every instant and that lies on one side of it,
    /// on it at the most at its own end: which side that is, along the rulings. The circle's factor
    /// has that sign all over the face, and none of it grazes there: at the end it has, where the
    /// factor is nothing, the rate is told by the rulings' factor as it is just inside.
    pub beside: Option<f64>,
    /// Whether, moreover, the rulings that graze are folded on that circle at every instant
    /// ([`ruled::folds`]): what [`Con::Bend`] reads is nothing all along the face's end there, and has
    /// the sign of the way out all over the face.
    pub folds: bool,
}

impl FaceRec {
    /// Whether `other` lies in the same surface, with the solid on the same side.
    fn out_same(&self, other: &FaceRec) -> bool {
        let along = |a: Vec3, b: Vec3| a.cross(b).norm() <= tol::ANGULAR;
        // Two axes of one line, whichever way each runs.
        let axis = |a: &Frame, b: &Frame| {
            let d = b.origin - a.origin;
            along(a.z, b.z) && (d - a.z * d.dot(a.z)).norm() <= tol::LINEAR
        };
        let near = |a: f64, b: f64| (a - b).abs() <= tol::LINEAR;
        match (&self.surface, &other.surface) {
            (Surface::Plane(a), Surface::Plane(b)) => {
                let (n, m) = (a.frame.z * self.out, b.frame.z * other.out);
                along(n, m) && n.dot(m) > 0.0 && near(n.dot(b.frame.origin - a.frame.origin), 0.0)
            }
            (Surface::Cylinder(a), Surface::Cylinder(b)) => {
                self.out == other.out && axis(&a.frame, &b.frame) && near(a.radius, b.radius)
            }
            (Surface::Sphere(a), Surface::Sphere(b)) => {
                self.out == other.out
                    && a.frame.origin.dist(b.frame.origin) <= tol::LINEAR
                    && near(a.radius, b.radius)
            }
            (Surface::Torus(a), Surface::Torus(b)) => {
                self.out == other.out
                    && axis(&a.frame, &b.frame)
                    && a.frame.origin.dist(b.frame.origin) <= tol::LINEAR
                    && near(a.major, b.major)
                    && near(a.minor, b.minor)
            }
            (Surface::Cone(a), Surface::Cone(b)) => {
                let side = a.frame.z.dot(b.frame.z).signum();
                let up = (b.frame.origin - a.frame.origin).dot(a.frame.z);
                self.out == other.out
                    && axis(&a.frame, &b.frame)
                    && (a.half_angle - side * b.half_angle).abs() <= tol::ANGULAR
                    && near(a.radius + up * a.half_angle.tan(), b.radius)
            }
            _ => false,
        }
    }
}

/// An edge between two faces: its curve and range, its vertices, its faces, the way each face's
/// loop runs along it, whether the body is convex along it, and whether it closes on itself. Along a
/// smooth edge its faces are tangent, and `side` crosses them there: such an edge sweeps no sheet
/// of its own, its normals being its faces' own, and the faces' grazing sheets go on into each
/// other where the grazing curve runs over it.
pub(super) struct EdgeRec {
    pub id: EdgeId,
    pub curve: Curve,
    pub range: (f64, f64),
    pub verts: [usize; 2],
    pub faces: [usize; 2],
    pub dir: [f64; 2],
    pub convex: bool,
    pub closed: bool,
    pub side: Option<Side>,
    /// Of a smooth edge between a held face and one that is not, whether the other bends back
    /// behind the held one's surface from it: read at its middle.
    pub behind: bool,
    /// Which of its faces end along it on their own grazing circle ([`FaceRec::beside`]).
    pub on_circle: [bool; 2],
}

/// A surface through a smooth edge that crosses its faces, which a point's height over tells the
/// one face from the other by: the height over the one face itself is zero to the second order at
/// the edge.
pub(super) enum Side {
    /// Through a line at `o`, square to the unit `m`.
    Flat { o: Point3, m: Vec3 },
    /// Through a circle of radius `r` about `z` at `o`: the cone square to `m`, its parts away from
    /// the axis and along it.
    Round {
        o: Point3,
        z: Vec3,
        r: f64,
        m: (f64, f64),
    },
    /// Through any other curve: at each of its points the line along the faces' common normal
    /// there, read off this one of the two ([`Net::over_side`]); with the corners the curve turns
    /// ([`turn::corners`]).
    Normals {
        face: usize,
        corners: Vec<(f64, Vec3)>,
    },
}

impl Side {
    /// The side of the edge `curve` over `range`, `closed` or not, along the faces' common normal `n`
    /// at its middle, which `face` has all along it.
    fn of(curve: &Curve, range: (f64, f64), closed: bool, n: Vec3, face: usize) -> Option<Side> {
        let t = 0.5 * (range.0 + range.1);
        let at = curve.d1(t);
        let (c, m) = (at.0, n.cross(at.1).unit()?);
        Some(match curve {
            Curve::Circle(k) => {
                let (o, z) = (k.frame.origin, k.frame.z);
                Side::Round {
                    o,
                    z,
                    r: k.radius,
                    m: (m.dot((c - o) / k.radius), m.dot(z)),
                }
            }
            Curve::Line(_) => Side::Flat { o: c, m },
            _ => Side::Normals {
                face,
                corners: turn::corners(curve, range, closed)?,
            },
        })
    }
}

impl Net<'_> {
    /// The height of the body point `b` over the side of the smooth edge `e`, to the first order.
    ///
    /// Over a side by normals it is how far `b` stands from the point `c(t)` of the edge nearest it,
    /// along `m = n × c′/|n × c′|`, `n` the face's normal at `c(t)`: the way across the edge in the plane
    /// both faces touch there. `t` moves with `b` as `(b − c)·c′ = 0` has it, by
    /// `c′·db/(|c′|² − (b − c)·c″)`, and not at all past an end of the edge.
    fn over_side(&self, e: usize, side: &Side, b: Jet3) -> Jet {
        let k = Jet3::constant;
        match *side {
            Side::Flat { o, m } => (b - k(o)).dot(k(m)),
            Side::Round { o, z, r, m } => {
                let d = b - k(o);
                let h = d.dot(k(z));
                let e = d - k(z).scale(h);
                (e.dot(e).sqrt() - Jet::constant(r)) * m.0 + h * m.1
            }
            Side::Normals { face, ref corners } => {
                let ed = &self.edges[e];
                let (at, (lo, hi)) = (b.value(), ed.range);
                let t = ed.curve.project(at, lo, hi);
                let (c, d, dd) = ed.curve.d2(t);
                let slope = d.norm2() - (at - c).dot(dd);
                // Of the places nearest a corner some lie on another side of the one way than of the
                // other: the mean of the two tells (the pseudonormal of Bærentzen and Aanæs, IEEE Trans.
                // Visualization and Computer Graphics 11(3), 2005).
                let near = |x: &&(f64, Vec3)| (x.0 - t).abs() * d.norm() <= tol::LINEAR;
                let corner = corners.iter().find(near);
                let moves = corner.is_none() && lo < t && t < hi && slope > 0.0;
                let t = if moves {
                    (b - k(at)).dot(k(d)) * slope.recip()
                } else {
                    Jet::constant(0.0)
                };
                let (mut foot, mut way) = (k(c), k(corner.map_or(d, |x| x.1)));
                foot.add_along(d, &t);
                way.add_along(dd, &t);
                let m = self.level(face, foot).1.cross(way);
                (b - foot).dot(m) * m.dot(m).sqrt().recip()
            }
        }
    }
}

pub(super) struct VertRec {
    pub p: Point3,
    pub edges: Vec<usize>,
}

/// How far along the chord through `nodes` each of them stands.
pub(super) fn lengths(nodes: &[Node]) -> Vec<f64> {
    let steps = nodes.windows(2).map(|w| w[0].p.dist(w[1].p));
    let mut gone = 0.0;
    let on = steps.map(|step| {
        gone += step;
        gone
    });
    std::iter::once(0.0).chain(on).collect()
}

/// A condition on a sheet's point: that it stands at an instant, at a place along its edge, where
/// a face of the body does not move along its normal, on the surface of the face across an edge,
/// where its point's path touches a face to the third order, or, of a grazing sheet, to the
/// fourth, where the sheet's fold turns back; or that it stands on the line through a place of
/// the sheet's parameters along a way in them.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) enum Con {
    CapBranch(f64, bool),
    Tau(f64),
    Par(f64),
    Line {
        at: Vec2,
        way: Vec2,
    },
    Rate(usize),
    /// Of a face held in its own surface for an instant: where what [`Con::Rate`] reads of it does
    /// not change as its point stands still.
    Drift(usize),
    /// Of a face whose rate is a product at every instant ([`ruled`]): where one factor is zero, that
    /// of the circle that grazes, or, where so told, that of the two rulings that do.
    Part(usize, bool),
    /// How that factor changes as the sheet's point stands still.
    Way(usize, bool),
    /// On a side of the room that a grazing sheet, told first, is the chart of: which of its coordinates
    /// is constant there, and whether it is the greater of the two such sides ([`Room::sides`]). Of a
    /// sheet where the rate is steepest along one coordinate, the side `(by, more)`
    /// ([`spline::Boxes::side`]).
    Cut(usize, usize, bool),
    Side(usize),
    Bend(usize),
    Turn(usize),
    /// On a grazing sheet: where its point of the face has the parameter `u`, or `v` where so told, given.
    Knot(bool, f64),
}

/// A curve's equations: two sheets' points meet, or one sheet's point meets a condition.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) enum Sys {
    Cross(usize, usize),
    On(usize, Con),
}

// Measure the rim angle from its point furthest along the motion.
// Reflecting a point across the axial plane changes its longitude
// by twice its azimuth about the turn axis. Advancing the turn by
// the opposite angle leaves its position in space unchanged.
pub(super) struct RimLift {
    base: f64,
    tilt: f64,
    distance: f64,
    radius: f64,
    travel: f64,
}

impl RimLift {
    pub(super) fn forward(&self, q: Vec2) -> bool {
        (q.y - self.base).cos() > 0.
    }

    fn reflect(&self, q: Vec2) -> Vec2 {
        let a = q.y - self.base;
        let azimuth = (self.radius * a.cos()).atan2(self.distance + self.tilt * a.sin());
        Vec2::new(
            q.x + 2. * azimuth / self.travel,
            self.base + std::f64::consts::PI - a,
        )
    }

    pub(super) fn lift(&self, q: Vec2) -> Vec2 {
        let t = if self.forward(q) {
            q.x
        } else {
            self.reflect(q).x
        };
        let (s, c) = (q.y - self.base).sin_cos();
        Vec2::new(t, self.base + s.atan2(c.abs()))
    }
}

/// The sheets' parameters at a point of a curve: one for each of its system's sheets.
#[derive(Clone, Copy, Debug)]
pub(super) struct Node {
    pub q: [Vec2; 2],
    pub p: Point3,
}

/// An instant at which the body touches a point, and the body point it touches it with.
#[derive(Clone, Copy, Debug)]
pub(super) struct Contact {
    pub tau: f64,
    pub y: Point3,
}

/// A curve tried from a corner: its system, its way out, and the contacts it leaves by. Where the
/// motion crosses its own track one system may pass a corner more than once, at different instants
/// and nearly the same way.
#[derive(Clone)]
pub(super) struct Slot {
    sys: Sys,
    way: Vec3,
    by: Vec<Contact>,
}

#[derive(Clone)]
pub(super) struct Vertex {
    pub p: Point3,
    pub contacts: Vec<Contact>,
    /// The curves tried here already: their systems and ways out.
    slots: Vec<Slot>,
    /// Those ordered to be followed from here, some of which come here from their other ends first.
    ordered: Vec<Slot>,
}

impl Vertex {
    /// A corner at `p` that no curve was followed to.
    pub(super) fn bare(p: Point3) -> Vertex {
        Vertex {
            p,
            contacts: Vec::new(),
            slots: Vec::new(),
            ordered: Vec::new(),
        }
    }
}

/// A curve to follow from a corner: from a point of it a way in space, or, where it turns back at
/// a pinch, from there.
#[derive(Clone)]
pub(super) enum Job {
    Walk(Sys, Node, Vec3),
    /// A curve followed before in steps twice as long, to be held against the body again.
    Again(Sys, Vec<Node>),
    /// [`Net::risen`].
    Rise(Sys, Node, Vec3),
    /// The curves that leave a corner, by its place and its contacts.
    Leaving(Point3, Vec<Contact>),
    /// [`Net::unfolded`], by the one of its sheets that is folded there.
    Unfold(Sys, Node, usize),
    Part(Sys, Pinch, Node),

    /// A curve to look for, beside those followed already.
    Near(Near, Arc<[(Sys, Vec<Node>)]>),
}

/// Two wall points of neighboring cells on two sheets: a curve passes within `reach` of `mid`.
#[derive(Clone, Copy)]
pub(super) struct Near {
    pub mid: Point3,
    pub reach: f64,
    pub contacts: [Contact; 2],
}

/// Two neighboring cells on two sheets, by their places among the carve's.
struct Pair {
    cells: [usize; 2],
    sheets: [usize; 2],
    near: Near,
}

/// Two neighboring cells on two sheets with no curve found between them.
pub(super) struct Unmet {
    /// Their places among the carve's.
    pub cells: [usize; 2],
    /// [`Near::reach`].
    pub reach: f64,
    /// Whether no curve followed by then looks to be why ([`Net::wedged`], [`Net::linked`]): this
    /// says only what to try next where the curves close into no regions.
    pub lone: bool,
}

/// What comes of a [`Job`].
pub(super) enum Found {
    /// A curve followed: its nodes and where it stopped, where there is one.
    Curve(Option<(Vec<Node>, Stop)>),
    /// [`Net::again`].
    Again(Option<Vec<Node>>),
    /// [`Net::leaving`].
    Leaving(Vec<(Slot, Job)>),
    /// [`Net::curve_near`].
    Near(Option<(Sys, Node)>, bool),
}

pub(super) type Followed = Result<Found>;

fn inner_touch(d: Vec3, k: Vec3, r: f64, t: f64) -> bool {
    zero_products(&[(d.x, k.x), (d.y, k.y), (d.z, k.z)])
        && zero_products(&[
            (d.x, d.x),
            (d.y, d.y),
            (d.z, d.z),
            (-4. * r, r),
            (8. * r, t),
            (-4. * t, t),
        ])
}

#[test]
fn the_inner_equators_must_touch_exactly() {
    let d = Vec3::new(3., 0., 0.);
    assert!(inner_touch(d, Vec3::Z, 2., 0.5));
    // The transverse term disappears in the rounded squared length.
    let longer = d + Vec3::Y * 2_f64.powi(-28);
    assert_eq!(longer.dot(longer), d.dot(d));
    assert!(!inner_touch(longer, Vec3::Z, 2., 0.5));
    assert!(!inner_touch(d, Vec3::Z, 2_f64.next_up(), 0.5));
    assert!(!inner_touch(d, Vec3::Z, 2_f64.next_down(), 0.5));
    assert!(!inner_touch(d, Vec3::X, 2., 0.5));
}

fn thread_lost() -> Error {
    unsupported("a thread that follows its curves was lost")
}

#[derive(Clone)]
pub(super) struct WallCurve {
    pub sys: Sys,
    pub nodes: Vec<Node>,
    /// The vertices at its two ends, one and the same where it closes on itself.
    pub ends: [usize; 2],
    /// The sheets either side of it.
    pub beside: Vec<usize>,
    /// Of each end whose corner stands off the curve's own end by more than the two were solved to
    /// ([`super::thin`]), how much of its length it is brought to it over.
    pub eased: [Option<f64>; 2],
}

/// Where a curve on which two sheets cross ends alone, its two contacts running into one.
#[derive(Clone, Copy, Debug)]
pub(super) enum Pinch {
    /// Two edges of one corner of the body, with the corner's places on them and the face between:
    /// the point's path through the body's frame cuts the face's corner off from edge to edge, and
    /// cuts off nothing at the corner itself, at an instant the face does not move along its
    /// normal there.
    Corner(f64, f64, usize),
    /// One edge crossing its own sweep: where the path runs along the edge, so neither face
    /// beside it moves along its normal, the sweep pinches (Whitney, "The general type of
    /// singularity of a set of 2n-1 smooth functions of n variables", Duke Math. J. 10, 1943).
    Along(usize, usize),
    /// A face at an end of the motion crossed by the sweep of one of its own edges: where, at that
    /// end, the face does not move along its normal at the edge. The end and the face, and which
    /// of the two sheets is the edge's.
    End(f64, usize, usize),
    /// A face at an end of the motion crossed by its own grazing sheet: where, at that end, the
    /// grazing point's path touches the face to the third order, so its other crossing of the
    /// face comes into it. The end and the face, and which of the two sheets is the grazing one.
    Fold(f64, usize, usize),
    /// A face at an end of the motion crossed by the grazing sheet of the face across a smooth edge:
    /// where, at that end, the edge starts to graze. The point leaves the one face as the motion ends,
    /// and touched the other not long before, or the other way about at the start; both sheets are
    /// tangent there to the body as it stands at that end, so to each other. The end and the face, and
    /// which of the two sheets is the grazing one.
    Across(f64, usize, usize),
    /// A face's grazing sheet crossed by the sweep of one of its own edges: where the path of a
    /// point of the edge touches the face to the third order. The face, and which of the two sheets
    /// is the edge's.
    Rim(usize, usize),
    /// A fold on a smooth edge, with the index of the folded sheet.
    Join(usize, usize),
    /// A grazing sheet crossing itself: where its two folds run into one, at a swallowtail
    /// (Arnold, "Catastrophe Theory", 1984). Its face.
    Swallowtail(usize),
}

impl Pinch {
    /// Whether the crossing turns back there on itself, its two contacts changing places: a sheet
    /// crossing itself. Every other crossing goes on through the pinch as a smooth curve, only no
    /// longer on the wall ([`Net::meeting`]).
    fn turns(self) -> bool {
        matches!(self, Pinch::Along(..) | Pinch::Swallowtail(_))
    }

    /// Whether the two sheets are tangent there, so that it has no way out to be followed along.
    fn tangent(self) -> bool {
        self.turns() || matches!(self, Pinch::Across(..) | Pinch::Join(..))
    }
}

include!("smooth_return.rs");
include!("arrive_join.rs");

/// A curve as far as it is followed.
struct Walked {
    sys: Sys,
    start: Node,
    /// Whether it starts at a corner.
    from: bool,
    /// [`Net::heading`]'s sense all along it.
    sense: f64,
    /// [`Net::borders_of`] its sheets.
    borders: Vec<(usize, Con, f64)>,
    /// Its last point, the borders' values there, and the next step's length.
    z: Node,
    vals: Vec<f64>,
    h: f64,
    nodes: Vec<Node>,
    /// The places on it not yet asked whether the body holds them, in their order: each with the
    /// node before it, and how many nodes there were then.
    pending: Vec<(Node, Node, usize)>,
}

/// What one step of a curve comes to.
enum Step {
    /// The next node.
    On,
    /// It never left its start.
    None,
    /// The pinch it runs into and how many nodes precede it in the fit.
    Pinched(Node, usize),
    /// The border it ends at, by its number, and where.
    Border(Node, usize),
    /// Its start again.
    Closed(Node),
}

/// How a walk ended.
pub(super) enum Stop {
    /// It never left its start: the curve is not on the wall that way.
    None,
    At(Node, Vec<Contact>),
    Closed,
}

/// How a curve crosses a border between two of its points on either side of it.
enum Crossed {
    At(Node),
    /// Not at all: the border's value jumps between them.
    Jumped,
    /// It is not found where.
    Lost,
}

/// The sheets, the body's features and the carve that reads the reach.
pub(super) struct Net<'a> {
    /// Face at time one occupying each initial face's position on a closed cycle.
    pub(super) cycle: Option<Vec<usize>>,
    pub charts: Vec<Option<(usize, Vec2, f64)>>,
    members: HashMap<usize, Vec<usize>>,
    pub(super) extra: HashMap<usize, Vec2>,
    /// From the tracing strip to the angular chart used for assembly.
    periodic: Vec<(usize, usize)>,
    pub run: &'a Run,
    pub carve: &'a Carve<'a>,
    // Workers have independent searches but read the same sheets.
    // Copy only when a net changes a chart or adds an assembly sheet.
    pub sheets: Arc<Vec<ExactSheet>>,
    /// The edges between two faces held in their own surfaces, which slide along themselves: those
    /// that run on into each other between the same two together, as they pass the same places.
    slid: Vec<Vec<usize>>,
    pub side: f64,
    pub curves: Vec<WallCurve>,
    /// [`Net::room`] of each corner of the body, once asked.
    rooms: Vec<std::cell::OnceCell<f64>>,
    pub corners: Vec<Vertex>,
    pub reaches: std::cell::Cell<usize>,
    pub unresolved: usize,
    supports: Vec<(Vec3, f64)>,
    pub faces: Vec<FaceRec>,
    pub edges: Vec<EdgeRec>,
    /// The face each seam lies in, or one of the two faces held in one surface that an edge parts.
    seams: HashMap<EdgeId, usize>,
    pub verts: Vec<VertRec>,
    at: Places,
}

/// Which of the net's sheets and of the body's features go together, by their places in the net.
#[derive(Default)]
struct Places {
    /// The face or the edge each sheet is of, and the other way round.
    of: Vec<Feature>,
    face_index: HashMap<FaceId, usize>,
    edge_index: HashMap<EdgeId, usize>,
    face_sheets: Vec<Vec<usize>>,
    edge_sheets: Vec<Option<usize>>,
}

/// What a sheet is of, by its place among the net's faces or edges.
#[derive(Clone, Copy)]
enum Feature {
    Face(usize),
    Edge(usize),
    /// Of neither: a seam's or a pole's, which is no feature of the shape.
    None,
}

/// A point's height over a face in the middle of a span of instants, its slope there, and the most its
/// second derivative comes to over the span.
#[derive(Clone, Copy)]
struct Height {
    /// The height's second derivative in the middle, and the most its third comes to over the span,
    /// where they are known.
    more: Option<(f64, f64)>,
    at: f64,
    slope: f64,
    bend: f64,
    /// The face's parameters nearest the point's place in the middle, where they are known.
    foot: Option<Vec2>,
    face: usize,
    /// The face's normal there, and the most it bends about.
    normal: Vec3,
    k: f64,
}

impl Height {
    /// The most it changes by within `h` of the middle.
    fn by(self, h: f64) -> f64 {
        self.slope.abs() * h + 0.5 * self.bend * h * h
    }

    /// That over a face held in its own surface, which does not change.
    fn held(self) -> Height {
        Height {
            slope: 0.0,
            bend: 0.0,
            ..self
        }
    }

    /// The coefficients of a parabola that it is nowhere under within `h` of the middle: by Taylor's
    /// formula to the second order or to the third, whichever is the higher.
    fn under(&self, h: f64) -> [f64; 3] {
        match self.more {
            Some((bent, third)) if third * h / 3.0 <= self.bend + bent => {
                [self.at - third * h * h * h / 6.0, self.slope, 0.5 * bent]
            }
            _ => [self.at - 0.5 * self.bend * h * h, self.slope, 0.0],
        }
    }
}

/// The most depth `h` either side of the middle that what lies behind every one of some faces has, by
/// the point's heights over them: `−L` is no more than a parabola ([`Height::under`]), so the least of
/// them is most at an end, at one's top or where two of them cross.
fn least(own: &[Height], h: f64) -> f64 {
    let under: Vec<[f64; 3]> = own.iter().map(|a| a.under(h)).collect();
    let mut most = deep_at(&under, -h).max(deep_at(&under, h));
    let mut read = |x: f64| {
        if x.abs() < h {
            most = most.max(deep_at(&under, x));
        }
    };
    for (i, a) in under.iter().enumerate() {
        if a[2] > 0.0 {
            read(-0.5 * a[1] / a[2]);
        }
        for b in &under[..i] {
            let [c, k, q] = [0, 1, 2].map(|i| a[i] - b[i]);
            // The roots of `c + kx + qx²`, neither by a difference of near numbers.
            let root = k * k - 4.0 * q * c;
            if root >= 0.0 {
                let r = -0.5 * (k + root.sqrt().copysign(k));
                read(c / r);
                read(r / q);
            }
        }
    }
    most
}

/// The least depth at `x` from the middle that the parabolas `under` some heights leave.
fn deep_at(under: &[[f64; 3]], x: f64) -> f64 {
    (under.iter())
        .map(|[c, k, q]| -(c + (k + q * x) * x))
        .fold(f64::INFINITY, f64::min)
}

/// Heights that bound a point's depth over a span of instants together ([`Net::cleared`]).
struct Bounded {
    own: Vec<Height>,
    /// Whether the body is concave along the edge the two faces share.
    hollow: bool,
}

impl Bounded {
    /// Whether they keep the depth under [`SAME`] within `h` of the middle.
    fn hold(&self, h: f64) -> bool {
        if !self.hollow {
            return least(&self.own, h) <= SAME;
        }
        let [f, g] = self.own[..] else { return false };
        let one = |f: Height, g: Height| least(&[f], h) <= SAME && least(&[g], h) <= -SAME;
        one(f, g) || one(g, f)
    }

    fn of(own: Vec<Height>, hollow: bool) -> Bounded {
        Bounded { own, hollow }
    }

    /// How far within `h` of the middle they hold, to the tolerance, for a point that goes no faster than
    /// `s`; `None` where that is no farther than the tolerance.
    fn widest(&self, h: f64, s: f64) -> Option<Cleared> {
        let (mut most, mut half) = (h, h);
        if !self.hold(h) {
            half = 0.0;
            while (most - half) * s > tol::LINEAR {
                let mid = 0.5 * (half + most);
                if self.hold(mid) {
                    half = mid;
                } else {
                    most = mid;
                }
            }
        }
        (half * s > tol::LINEAR).then(|| Cleared {
            half,
            ends: self.ends(half),
        })
    }

    /// The most the depth is `h` before the middle and `h` after it, where they [`hold`](Bounded::hold).
    fn ends(&self, h: f64) -> [f64; 2] {
        if self.hollow {
            return [SAME; 2];
        }
        let under: Vec<[f64; 3]> = self.own.iter().map(|a| a.under(h)).collect();
        [-h, h].map(|x| deep_at(&under, x))
    }
}

/// The radius of a ball about a point `d` from the body's faces that holds the faces nearest every place
/// within `rho` of it.
fn ball_of(d: f64, rho: f64) -> f64 {
    d + 2.0 * (rho + SAME)
}

/// How far either side of the middle of a span a point is proved to stay out ([`Net::cleared`]), and the
/// most its depth is at the two ends of that.
struct Cleared {
    half: f64,
    ends: [f64; 2],
}

/// How two sheets' contacts may run into one: contact `base` of the two (0 or 1) stands on each of
/// `faces`, or on an edge of it, and the other must come to stand on them too, at its own instant.
/// Where the base is a grazing contact its path touches the face, to the order 2, else it passes, 1.
/// It touches it too from an edge along which the face ends on its grazing circle ([`Net::ends_on`]):
/// the face's rate is nothing at the circle at every instant, so the path leaves the face there as
/// `c·η·σ²/2`, `c` how fast it leaves the circle and `η` the factor of the rulings that graze. Two edges
/// of a corner on the circle therefore sweep sheets that are tangent all along the corner's own path, and
/// their crossing comes to it where `η` is nothing, as that of other corners does where the rate is.
///
/// Each of `faces` goes with the order to which the base's path meets it.
struct Shared {
    base: usize,
    faces: Vec<(usize, i32)>,
}

/// The equations for two sheets' points to meet and their slopes along the two sheets' four
/// parameters, and each sheet's point and slopes.
type Meeting = ([f64; 3], [[f64; 4]; 3], [(Point3, Vec3, Vec3); 2]);

/// The pairs of a system's points that meet, and the conditions on them, each by its point.
type Eqs = (Vec<(usize, usize)>, Vec<(usize, Con)>);

/// The sheet a label names, and its parameters there.
pub(super) type Place = (usize, Vec2);

#[test]
fn workers_share_the_sheets_until_assembly_changes_them() {
    use crate::sweep::solid::{Motion, moving::all_sheets};
    let body = super::tests::cube();
    let motion = Motion::Slide(Vec3::X);
    let carve = Carve::new(&body, &motion).unwrap();
    let sheets = all_sheets(&body, &motion).unwrap().unwrap();
    let mut lead = Net::new(&Run::NONE, &carve, &body, sheets, carve.size).unwrap();
    let worker = Net::new(&Run::NONE, &carve, &body, lead.sheets.clone(), carve.size).unwrap();
    assert!(Arc::ptr_eq(&lead.sheets, &worker.sheets));
    let n = worker.sheets.len();
    lead.assembly_sheet(0, lead.sheets[0].clone());
    assert_eq!(worker.sheets.len(), n);
    assert_eq!(lead.sheets.len(), n + 1);
    assert!(!Arc::ptr_eq(&lead.sheets, &worker.sheets));
}

impl<'a> Net<'a> {
    pub(super) fn new(
        run: &'a Run,
        carve: &'a Carve<'a>,
        body: &Brep,
        sheets: impl Into<Arc<Vec<ExactSheet>>>,
        side: f64,
    ) -> Result<Net<'a>> {
        let mut sheets = sheets.into();
        let mut faces: Vec<FaceRec> = Vec::new();
        for id in body.face_ids() {
            let f = body.face(id);
            if matches!(f.surface, Surface::Ruled(_) | Surface::Revolution(_))
                && !sheets.iter().any(|s| {
                    s.owner == Owner::Face(id)
                        && matches!(
                            s.map,
                            SheetMap::Graze {
                                form: ClosedForm::Oval,
                                ..
                            }
                        )
                })
            {
                return Err(unsupported(&format!("a {} face", f.surface.kind())));
            }
            let apart = sheets.iter().any(|s| {
                let circle = |m: &SheetMap| {
                    matches!(
                        m,
                        SheetMap::Graze {
                            form: ClosedForm::Circle | ClosedForm::Parallel { .. },
                            ..
                        }
                    )
                };
                s.owner == Owner::Face(id) && circle(&s.map)
            });
            let beside = (apart.then(|| ruled::stands(carve.motion, &f.surface, 2.0 * carve.rho)))
                .flatten()
                .and_then(|at| {
                    let (lo, hi) = crate::measure::face_uv_bounds(body, id);
                    if lo.y >= at - tol::LINEAR {
                        Some(1.0)
                    } else {
                        (hi.y <= at + tol::LINEAR).then_some(-1.0)
                    }
                });
            faces.push(FaceRec {
                id,
                surface: f.surface.clone(),
                out: if f.reversed { -1.0 } else { 1.0 },
                edges: Vec::new(),
                apex: None,
                ridge: None,
                bend: Bend::of_face(body, id),
                held: sheets.iter().filter(|s| s.owner == Owner::Face(id)).count() == 1,
                home: faces.len(),
                flow: None,
                apart,
                beside,
                folds: beside.is_some() && ruled::folds(carve.motion, &f.surface),
                still: (sheets.iter().filter(|s| s.owner == Owner::Face(id))).find_map(|s| match s
                    .map
                {
                    SheetMap::Graze { still, .. } => still,
                    _ => None,
                }),
            });
        }
        // A spline that ends where its face does is continued over what the face slides over.
        for f in faces.iter_mut().filter(|f| f.held) {
            let Surface::Nurbs(own) = &f.surface else {
                continue;
            };
            let uv = crate::measure::face_uv_bounds(body, f.id);
            let Some(more) = slid::continued(own, carve.motion, uv) else {
                continue;
            };
            f.bend = Bend::of(&more.surface, (more.lo, more.hi)).map(Arc::new);
            f.flow = Some(more.flow);
            for s in Arc::make_mut(&mut sheets)
                .iter_mut()
                .filter(|s| s.owner == Owner::Face(f.id))
            {
                (s.lo, s.hi) = (more.lo, more.hi);
                if let SheetMap::Cap { surface: s, .. } = &mut s.map {
                    *s = more.surface.clone();
                }
            }
            f.surface = more.surface;
        }
        let slides = |f: &&FaceRec| f.held && f.flow.is_none() && !carve.motion.keeps(&f.surface);
        let named = |f: &FaceRec| format!("{:?} (a {})", f.id, f.surface.kind());
        let slides: Vec<String> = faces.iter().filter(slides).map(named).collect();
        if !slides.is_empty() {
            return Err(unsupported(&format!(
                "faces that slide in their own surfaces throughout the motion, where those are not known past the faces: {}",
                slides.join(", ")
            )));
        }
        for k in 0..faces.len() {
            let same = |f: &FaceRec| f.held && f.out_same(&faces[k]);
            if faces[k].held
                && let Some(home) = faces[..k].iter().position(same)
            {
                faces[k].home = home;
            }
        }
        let vids: Vec<_> = body.vertex_ids().collect();
        let supports = if body
            .edge_ids()
            .all(|e| matches!(body.edge(e).curve.as_ref(), Some(Curve::Line(_))))
            && body
                .face_ids()
                .all(|f| matches!(body.face(f).surface, Surface::Plane(_)))
        {
            faces
                .iter()
                .map(|f| {
                    let Surface::Plane(plane) = &f.surface else {
                        unreachable!()
                    };
                    let n = plane.frame.z * f.out;
                    let top = vids
                        .iter()
                        .map(|&v| n.dot(body.vertex(v).point))
                        .fold(f64::NEG_INFINITY, f64::max);
                    (n, top)
                })
                .collect()
        } else {
            vec![]
        };
        let bare = |&v| VertRec {
            p: body.vertex(v).point,
            edges: Vec::new(),
        };
        let mut verts = Vec::from_iter(vids.iter().map(bare));
        let (mut edges, mut seams) = (Vec::<EdgeRec>::new(), HashMap::default());
        for id in body.edge_ids() {
            let e = body.edge(id);
            if e.curve.is_none() {
                // A pole: no feature of a sphere, but the point of a cone.
                let ball = |&c: &CoedgeId| {
                    let f = body.coedge_face(c);
                    matches!(body.face(f).surface, Surface::Sphere(_))
                        || sheets.iter().any(|s| {
                            s.owner == Owner::Face(f)
                                && matches!(
                                    s.map,
                                    SheetMap::Graze {
                                        form: ClosedForm::Oval,
                                        ..
                                    }
                                )
                        })
                };
                if body.edge_uses(id).iter().all(ball)
                    || super::events::mapped_ball(body, carve.motion).is_some()
                {
                    continue;
                }
                let [co] = body.edge_uses(id) else {
                    return Err(unsupported("a face that comes to a point"));
                };
                let f = faces
                    .iter_mut()
                    .find(|f| f.id == body.coedge_face(*co))
                    .unwrap();
                let Surface::Cone(c) = &f.surface else {
                    return Err(unsupported("a face that comes to a point"));
                };
                // The whole neighbourhood of the tip must belong to this
                // face. A seam may end there, but no other face may.
                if body.edge_ids().any(|other| {
                    let edge = body.edge(other);
                    (edge.start == e.start || edge.end == e.start)
                        && body
                            .edge_uses(other)
                            .iter()
                            .any(|&u| body.coedge_face(u) != f.id)
                }) {
                    return Err(unsupported("a cone tip shared with another face"));
                }
                // A sharp vertex traces a wall curve only if some normal in
                // its normal cone is perpendicular to the velocity (Adsul,
                // Machchhar and Sohoni, Incorporating Sharp Features in the
                // General Solid Sweep Framework). At a circular tip the
                // limiting normals are cos(a) radial(u) - sin(a) z. For a
                // steady twist the velocity here is fixed in body coordinates.
                let Some(twist) = carve.motion.steady() else {
                    return Err(unsupported("a cone tip whose velocity changes in the body"));
                };
                let (sin, cos) = c.half_angle.sin_cos();
                let v = -c.radius / sin;
                let z = c.frame.z;
                let tip = c.frame.origin + z * (v * cos);
                let speed = twist.at(tip);
                let axial = -speed.dot(z) * sin * f.out;
                let radial = speed.cross(z).norm() * cos.abs();
                if !v.is_finite() || body.vertex(e.start).point.dist(tip) > tol::LINEAR {
                    return Err(unsupported("a cone tip off its vertex"));
                }
                let slack = tol::ANGULAR * speed.norm();
                if axial.abs() + slack < radial && f.out * cos > 0.0 {
                    let across = sheets.iter().filter(|sh| {
                        sh.owner == Owner::Face(f.id)
                            && matches!(
                                sh.map,
                                SheetMap::Graze {
                                    form: ClosedForm::Across { .. } | ClosedForm::Ruling { .. },
                                    ..
                                }
                            )
                    });
                    if across.count() == 2 {
                        f.ridge = Some(v);
                        continue;
                    }
                }
                if axial.abs() <= radial + slack {
                    return Err(unsupported(
                        "a cone tip without two distinct grazing branches",
                    ));
                }
                f.apex = Some((v, if axial > 0.0 { 1.0 } else { 0.0 }));
                continue;
            }
            let Some(curve) = &e.curve else {
                continue;
            };
            let uses = body.edge_uses(id);
            let [ca, cb] = uses[..] else {
                return Err(unsupported("an edge not between two faces"));
            };
            let face = |c| {
                let f = body.coedge_face(c);
                faces.iter().position(|g| g.id == f).unwrap()
            };
            let (fa, fb) = (face(ca), face(cb));
            if faces[fa].home == faces[fb].home {
                // A seam is no edge of the shape, nor is where two faces held in one surface meet.
                seams.insert(id, fa);
                continue;
            }
            let mut flows = [fa, fb]
                .iter()
                .any(|&f| faces[f].flow.is_some() && matches!(faces[f].surface, Surface::Nurbs(_)));
            // On a plane the parameter lines already extend without
            // limit. A translation along one of them takes a parallel
            // straight trim through exactly the interval of its ends.
            if faces[fa].held
                && faces[fb].held
                && let (crate::sweep::Motion::Slide(d), Curve::Line(l)) = (carve.motion, curve)
                && along_slide(l.dir, *d)
                && let (Surface::Plane(a), Surface::Plane(b)) =
                    (&faces[fa].surface, &faces[fb].surface)
                && a.frame.z.cross(b.frame.z).norm() > tol::TANGENT
            {
                for f in [fa, fb] {
                    let Surface::Plane(p) = &faces[f].surface else {
                        continue;
                    };
                    for (along_u, axis) in [(true, p.frame.x), (false, p.frame.y)] {
                        let ahead = d.dot(axis);
                        if along_slide(axis, *d) && ahead.abs() > tol::LINEAR {
                            faces[f].flow = Some(slid::Flow { along_u, ahead });
                            flows = true;
                            break;
                        }
                    }
                }
            }
            if faces[fa].held && faces[fb].held && !flows {
                return Err(unsupported(
                    "an edge that slides along itself, between two faces held in their own surfaces",
                ));
            }
            if faces[fa].still.is_some() && faces[fa].still == faces[fb].still {
                return Err(unsupported(
                    "an edge between two faces held in their own surfaces at one instant",
                ));
            }
            let way = |c| if body.coedge(c).reversed { -1.0 } else { 1.0 };
            let dir = [way(ca), way(cb)];
            let at = |v| vids.iter().position(|&w| w == v).unwrap();
            let vs = [at(e.start), at(e.end)];
            let range = (e.range.0.min(e.range.1), e.range.0.max(e.range.1));
            let vs = if e.range.0 <= e.range.1 {
                vs
            } else {
                [vs[1], vs[0]]
            };
            let n = |f: usize, p: Point3| {
                let uv = faces[f].surface.project(p);
                faces[f].surface.normal(uv.x, uv.y) * faces[f].out
            };
            // Into face `fa` from the edge: behind face `fb` where the body is convex.
            let bend = |t: f64| {
                let (c, d) = curve.d1(t);
                n(fb, c).dot(n(fa, c).cross(d * dir[0])) / d.norm()
            };
            // Each is of one kind ([`turn::parted`]), but that its turn may come to nothing at its
            // two ends: read at a spline's knots too, and between them.
            let mut at = vec![range.0];
            at.extend(curve.breakpoints(range.0, range.1));
            at.push(range.1);
            let ends: Vec<f64> = at
                .windows(2)
                .flat_map(|w| [w[0], 0.5 * (w[0] + w[1]), w[1]])
                .map(bend)
                .collect();
            let none = |b: f64| b.abs() <= tol::ANGULAR;
            // Smooth as [`turn::parted`] has it.
            let smooth = ends.iter().all(|b| b.abs() <= tol::TANGENT);
            let inner = &ends[1..ends.len() - 1];
            let convex = inner[0] < 0.0;
            // At its two ends alone an edge may be smooth and still be all of one kind.
            let other = |b: f64| (b < 0.0) != convex;
            let tip = |b: f64| !none(b) && other(b);
            if !smooth
                && (inner.iter().any(|&b| none(b) || other(b))
                    || tip(ends[0])
                    || tip(ends[ends.len() - 1]))
            {
                return Err(unsupported(
                    "an edge smooth in part, or convex in part and concave in part",
                ));
            }
            // One whose turn has no bound was left whole, and may turn between the places read.
            let own = [fa, fb].map(|f| (&faces[f].surface, faces[f].out));
            if smooth && !turn::tangent(curve, range, own) {
                return Err(unsupported("an edge smooth in part"));
            }
            let side = if smooth {
                let t = 0.5 * (range.0 + range.1);
                let (a, b) = (n(fa, curve.eval(t)), n(fb, curve.eval(t)));
                if a.dot(b) < 0.0 {
                    return Err(unsupported("an edge along which the body comes to nothing"));
                }
                if [fa, fb].iter().any(|&f| {
                    if !faces[f].apart {
                        return false;
                    }
                    let Surface::Cylinder(c) = &faces[f].surface else {
                        return true;
                    };
                    let crate::sweep::Motion::Turn { axis, .. } = carve.motion else {
                        return true;
                    };
                    c.frame.z.dot(*axis) != 0.
                }) {
                    return Err(unsupported(
                        "a smooth edge of a face whose grazing curves cross at every instant",
                    ));
                }
                if [fa, fb].iter().any(|&f| faces[f].still.is_some()) {
                    return Err(unsupported(
                        "a smooth edge of a face held in its own surface for an instant",
                    ));
                }
                // Read off the face whose normal is had without a search, where one is.
                let searched = |f: usize| {
                    matches!(faces[f].surface, Surface::Nurbs(_) | Surface::Extrusion(_))
                };
                let face = if searched(fa) { fb } else { fa };
                Some(
                    Side::of(curve, range, vs[0] == vs[1], a, face)
                        .ok_or_else(|| unsupported("a smooth edge with no side"))?,
                )
            } else {
                None
            };
            // The face beside a held one is the one that bends.
            let behind = side.is_some() && {
                let k = usize::from(faces[fa].held);
                let (c, d) = curve.d1(0.5 * (range.0 + range.1));
                let f = [fa, fb][k];
                let way = n(f, c).cross(d * dir[k]).unit_or_zero();
                // A difference to one side, for the face ends here: its error is of the first order,
                // and weighs against rounding's at the square root of rounding (Press, Teukolsky,
                // Vetterling and Flannery, "Numerical Recipes", 3rd ed., 2007, section 5.7).
                let step = way * (carve.rho * f64::EPSILON.sqrt());
                (n(f, c + step) - n(f, c)).dot(way) > 0.0
            };
            let k = edges.len();
            edges.push(EdgeRec {
                id,
                curve: curve.clone(),
                range,
                verts: vs,
                faces: [fa, fb],
                dir,
                convex: !smooth && convex,
                closed: vs[0] == vs[1],
                side,
                behind,
                on_circle: [false; 2],
            });
            faces[fa].edges.push(k);
            faces[fb].edges.push(k);
            for v in vs {
                if !verts[v].edges.contains(&k) {
                    verts[v].edges.push(k);
                }
            }
        }
        let mut net = Net {
            cycle: None,
            charts: vec![None; sheets.len()],
            members: HashMap::default(),
            extra: HashMap::default(),
            periodic: Vec::new(),
            run,
            carve,
            sheets,
            side,
            curves: Vec::new(),
            corners: Vec::new(),
            supports,
            reaches: std::cell::Cell::new(0),
            unresolved: 0,
            faces,
            edges,
            seams,
            rooms: vec![Default::default(); verts.len()],
            verts,
            at: Places::default(),
            slid: Vec::new(),
        };
        net.index();
        net.cycle = net.closed_cycle();
        for e in 0..net.edges.len() {
            net.edges[e].on_circle = net.edges[e].faces.map(|f| net.on_circle(f, e));
        }
        net.turn_poles(body);
        net.common_charts();
        for (s, chart) in net.charts.iter().enumerate() {
            if let Some((h, _, _)) = *chart {
                net.members.entry(h).or_insert_with(|| vec![h]).push(s);
            }
        }
        Ok(net)
    }

    /// Finds each sheet's face or edge, and each face's and edge's sheets.
    fn index(&mut self) {
        self.at.face_index = (self.faces.iter().enumerate())
            .map(|(k, f)| (f.id, k))
            .collect();
        self.at.edge_index = (self.edges.iter().enumerate())
            .map(|(k, e)| (e.id, k))
            .collect();
        let between = |e: usize| {
            let [a, b] = self.edges[e].faces.map(|f| self.faces[f].home);
            (a.min(b), a.max(b))
        };
        let mut left: Vec<usize> = (0..self.edges.len())
            .filter(|&e| self.edges[e].faces.iter().all(|&f| self.faces[f].held))
            .collect();
        let runs = std::iter::from_fn(|| {
            let mut own = vec![left.pop()?];
            let mut turn = 0..;
            while let Some(&o) = turn.next().and_then(|k: usize| own.get(k)) {
                let verts = self.edges[o].verts;
                let goes_on = |&mut e: &mut usize| {
                    between(e) == between(o)
                        && self.edges[e].verts.iter().any(|v| verts.contains(v))
                };
                own.extend(left.extract_if(.., goes_on));
            }
            Some(own)
        });
        self.slid = runs.collect();
        self.at.face_sheets = vec![Vec::new(); self.faces.len()];
        self.at.edge_sheets = vec![None; self.edges.len()];
        for (s, sh) in self.sheets.iter().enumerate() {
            let of = match sh.owner {
                Owner::Face(f) => self.at.face_index.get(&f).map(|&k| Feature::Face(k)),
                Owner::Edge(e) => self.at.edge_index.get(&e).map(|&k| Feature::Edge(k)),
            };
            match of {
                Some(Feature::Face(f)) => self.at.face_sheets[f].push(s),
                Some(Feature::Edge(e)) => _ = self.at.edge_sheets[e].get_or_insert(s),
                _ => {}
            }
            self.at.of.push(of.unwrap_or(Feature::None));
        }
    }

    /// Turns the parameters of a sphere's face at each end of the motion, where a pole of theirs
    /// lies in the part of the face the motion leaves, so that none does: a region round a pole
    /// has no ring in the parameters. That part lies in the half of the sphere toward `w`, so an
    /// axis `p` in that half off the face has both its poles out of it. Such are looked for beyond
    /// a circle that bounds the face, where the face does not reach. Prefer the direction with
    /// most clearance from both that circle and the half's rim.
    fn turn_poles(&mut self, body: &Brep) {
        for s in 0..self.sheets.len() {
            let SheetMap::Cap {
                surface: Surface::Sphere(ball),
                out,
                tau,
            } = &self.sheets[s].map
            else {
                continue;
            };
            let (o, r, z) = (ball.frame.origin, ball.radius, ball.frame.z);
            let sign = if *tau == 0.0 { -out } else { *out };
            let Some(w) = (self.carve.motion.body_twist(*tau).at(o) * sign).unit() else {
                continue;
            };
            let Some(f) = self.face_of(s) else { continue };
            // On a whole sphere there is no trim beyond which to
            // place the pole. Make the grazing circle the equator:
            // its entire exposed hemisphere then has one latitude
            // range and the rim stays clear of both poles.
            if self.faces.len() == 1
                && self.faces[f].edges.is_empty()
                && *out > 0.
                && let Ok(frame) = Frame::from_axis(o, w)
                && let SheetMap::Cap {
                    surface: Surface::Sphere(ball),
                    ..
                } = &mut Arc::make_mut(&mut self.sheets)[s].map
            {
                ball.frame = frame;
                continue;
            }
            // At a pole the projected longitude is arbitrary and can
            // miss the trim. A collapsed edge records the pole directly,
            // even though it is omitted from the net's feature edges.
            let pole = |q: Point3| {
                body.face(self.faces[f].id).loops.iter().any(|&lp| {
                    body.lp(lp).coedges.iter().any(|&co| {
                        let e = body.edge(body.coedge(co).edge);
                        e.curve.is_none() && body.vertex(e.start).point.dist(q) <= tol::LINEAR
                    })
                })
            };
            let left = |p: Vec3| {
                let q = o + p * r;
                p.dot(w) >= 0.0 && (self.on_face(f, q) || pole(q))
            };
            if !left(z) && !left(-z) {
                continue;
            }
            let mut best: Option<(f64, Vec3)> = None;
            for &e in &self.faces[f].edges {
                let ed = &self.edges[e];
                let Curve::Circle(c) = &ed.curve else {
                    continue;
                };
                let b = ed.curve.eval(ed.range.0);
                let a = if Net::into(self, f, e, b).dot(c.frame.z) < 0.0 {
                    c.frame.z
                } else {
                    -c.frame.z
                };
                let wide = ((b - o).dot(a) / r).clamp(-1.0, 1.0).acos();
                // Along the short arc from a toward w the clearance from the
                // circle falls as wide − t and that from the hemisphere's
                // rim rises as latitude + t. Their maximum common clearance
                // can lie between the two rims even when neither the centre
                // nor the midpoint of the arc clears both.
                let latitude = a.dot(w).clamp(-1., 1.).asin();
                let t = (wide - latitude) * 0.5;
                let between = if t > 0. && t < std::f64::consts::FRAC_PI_2 - latitude {
                    a.cross(w)
                        .cross(a)
                        .unit()
                        .and_then(|toward| (a * t.cos() + toward * t.sin()).unit())
                } else {
                    None
                };
                for p in [Some(a), (a + w).unit(), between].into_iter().flatten() {
                    let clear = (wide - p.dot(a).clamp(-1.0, 1.0).acos())
                        .min(p.dot(w).clamp(-1.0, 1.0).asin());
                    if clear > best.map_or(0.0, |b| b.0)
                        && !self.on_face(f, o + p * r)
                        && !pole(o + p * r)
                    {
                        best = Some((clear, p));
                    }
                }
            }
            let Some((_, p)) = best else { continue };
            // The seam away from `w`.
            let Ok(frame) = Frame::new(o, p, -w).or_else(|_| Frame::from_axis(o, p)) else {
                continue;
            };
            if let SheetMap::Cap {
                surface: Surface::Sphere(ball),
                ..
            } = &mut Arc::make_mut(&mut self.sheets)[s].map
            {
                ball.frame = frame;
            }
        }
    }

    // The body's features.

    pub(super) fn assembly_sheet(&mut self, home: usize, sh: ExactSheet) {
        let s = self.sheets.len();
        self.periodic.push((home, s));
        Arc::make_mut(&mut self.sheets).push(sh);
        self.at.of.push(Feature::None);
        self.charts.push(None);
    }

    pub(super) fn angular_strip(&self, s: usize) -> Option<usize> {
        self.periodic
            .iter()
            .find_map(|&(h, a)| (a == s).then_some(h))
    }

    pub(super) fn face_of(&self, s: usize) -> Option<usize> {
        match self.at.of[s] {
            Feature::Face(f) => Some(f),
            _ => None,
        }
    }

    pub(super) fn edge_of(&self, s: usize) -> Option<usize> {
        match self.at.of[s] {
            Feature::Edge(e) => Some(e),
            _ => None,
        }
    }

    pub(super) fn edge_sheet(&self, e: usize) -> Option<usize> {
        self.at.edge_sheets[e]
    }

    pub(super) fn cap_sheet(&self, f: usize, end: f64) -> Option<usize> {
        let held = self.faces[f].held;
        (self.at.face_sheets[self.faces[f].home].iter().copied()).find(
            |&s| matches!(self.sheets[s].map, SheetMap::Cap { tau, .. } if tau == end || held),
        )
    }

    /// The face of edge `e` the motion holds in its own surface, if one is: the edge moves in that
    /// surface, so its path is no sheet of its own, but it bounds what the face covers.
    fn held_by(&self, e: usize) -> Option<usize> {
        let mut beside = self.edges[e].faces.iter().copied();
        beside.find(|&f| self.faces[f].held)
    }

    /// The moving face of the smooth edge `e` whose other face the motion holds in its own surface:
    /// it moves along its normal nowhere on the edge, as the held face it is tangent to there.
    fn eased(&self, e: usize) -> Option<usize> {
        let held = self.held_by(e).filter(|_| self.edges[e].side.is_some())?;
        Some(self.other(e, held)).filter(|&g| !self.faces[g].held)
    }

    /// What [`Con::Rate`] and [`Con::Bend`] read of face `f` on the sheet of an edge at `q` that `f`
    /// is [`Net::eased`] along: both are zero all along it, and it is how they change on the way
    /// into the face that tells where the face starts to graze beside it, and its side.
    fn eased_con(&self, s: usize, q: Vec2, f: usize, e: usize, bend: bool) -> Option<Jet> {
        let sh = &self.sheets[s];
        let (tau, b) = sh.generator_jet(q)?;
        let dir = self.edges[e].dir[usize::from(self.edges[e].faces[0] != f)];
        let way = self.level(f, b).1.cross(b.diff(1)).times(dir);
        let way = way.scale(way.dot(way).sqrt().recip());
        if !bend {
            let y = b + way.scale(Jet::var(2, 0.0));
            let (w, v) = sh.motion.body_twist_jet(tau)?;
            return Some(self.level(f, y).1.dot(w.cross(y) + v).diff(2));
        }
        // The jets' third variable is the time already: a central difference, the cube root of
        // rounding of the body's size apart, as [`Con::Turn`]'s.
        let h = self.carve.rho * f64::EPSILON.cbrt();
        let at = |h: f64| {
            let p = sh.motion.pose_jet(tau)?.point(b + way.times(h));
            let pose = sh.motion.pose_jet(tau + Jet::var(2, 0.0))?;
            let l = self.level(f, pose.back_vector(p - pose.t)).0;
            Some(l.diff(2).diff(2))
        };
        Some((at(h)? - at(-h)?) * (0.5 / h))
    }

    // On a circular latitude of two coaxial faces each normal is a
    // constant combination of the radial and axial directions. Neither
    // a transverse slide nor a turn about a parallel axis has axial
    // velocity, so positive radial components make the rates positive
    // multiples of one another. The common zero joins the two grazing
    // sheets directly.
    fn shared_latitude(&self, e: usize) -> bool {
        let edge = &self.edges[e];
        if let Curve::Line(l) = &edge.curve
            && let crate::sweep::Motion::Turn { axis, .. } = self.carve.motion
            && edge.convex
            && edge.side.is_none()
        {
            // A horizontal line has velocity in the plane normal
            // to the axis. Each plane normal perpendicular to the
            // line reads only the component along axis × line.
            // With equal signs the edge contributes no open strip.
            let n = l.dir;
            let perpendicular = |v: Vec3| zero_products(&[(n.x, v.x), (n.y, v.y), (n.z, v.z)]);
            let component = |f: usize| {
                let face = &self.faces[f];
                let Surface::Plane(p) = &face.surface else {
                    return 0.;
                };
                if face.held || !perpendicular(p.frame.z) {
                    return 0.;
                }
                p.frame.z.dot(axis.cross(n)) * face.out
            };
            let [a, b] = edge.faces.map(component);
            return perpendicular(*axis) && a * b > 0.;
        }
        let Curve::Circle(c) = &edge.curve else {
            return false;
        };
        let axis = match self.carve.motion {
            crate::sweep::Motion::Turn { axis, .. } => axis,
            crate::sweep::Motion::Slide(d) => {
                let k = &c.frame.z;
                if !zero_products(&[(k.x, d.x), (k.y, d.y), (k.z, d.z)]) {
                    return false;
                }
                k
            }
            _ => return false,
        };
        if !edge.convex || edge.side.is_some() {
            return false;
        }
        let y = edge.curve.eval(edge.range.0);
        if c.frame.z.cross(*axis) != Vec3::ZERO {
            let crate::sweep::Motion::Turn { origin, .. } = self.carve.motion else {
                return false;
            };
            // On the inner end of a radial cylinder, write the point
            // as d X + u Y + v Z about the turn axis Z. The end's
            // outward normal is -X, the barrel's (u Y + v Z)/r.
            // Their rates per radian are u and d u/r respectively.
            let n = c.frame.z;
            let arm = c.frame.origin - *origin;
            let [mut f, mut g] = edge.faces;
            if matches!(self.faces[g].surface, Surface::Plane(_)) {
                std::mem::swap(&mut f, &mut g);
            }
            let (Surface::Plane(p), Surface::Cylinder(w)) =
                (&self.faces[f].surface, &self.faces[g].surface)
            else {
                return false;
            };
            let d = axis.cross(n);
            let in_plane = |v: Vec3| zero_products(&[(d.x, v.x), (d.y, v.y), (d.z, v.z)]);
            return edge.closed
                && d != Vec3::ZERO
                && zero_products(&[(n.x, axis.x), (n.y, axis.y), (n.z, axis.z)])
                && [*axis, n, arm, w.frame.origin - *origin]
                    .into_iter()
                    .all(in_plane)
                && p.frame.z.cross(n) == Vec3::ZERO
                && w.frame.z.cross(n) == Vec3::ZERO
                && (w.frame.origin - c.frame.origin).cross(n) == Vec3::ZERO
                && !self.faces[f].held
                && !self.faces[g].held
                && self.normal(f, y).dot(arm) < -tol::LINEAR
                && self.normal(g, y).dot(y - c.frame.origin) > tol::LINEAR;
        }
        edge.faces.iter().all(|&f| {
            let face = &self.faces[f];
            let center = match &face.surface {
                Surface::Cylinder(a) if a.frame.z.cross(*axis) == Vec3::ZERO => a.frame.origin,
                Surface::Cone(a) if a.frame.z.cross(*axis) == Vec3::ZERO => a.frame.origin,
                Surface::Sphere(a) => a.frame.origin,
                _ => return false,
            };
            !face.held
                && (center - c.frame.origin).cross(*axis) == Vec3::ZERO
                && self.normal(f, y).dot(y - c.frame.origin) > tol::LINEAR
        })
    }

    /// Whether edge `e` sweeps a sheet that may bound the solid.
    fn sweeps(&self, e: usize) -> bool {
        self.edges[e].convex
            && self.held_by(e).is_none()
            && !self.shared_latitude(e)
            && !self.edges[e]
                .faces
                .iter()
                .any(|&f| self.trim_ruling(f, e).is_some())
    }

    /// The face a sheet of a held face is of: of several held in one surface the first.
    pub(super) fn held_face(&self, s: usize) -> Option<usize> {
        self.face_of(s).filter(|&f| self.faces[f].held)
    }

    /// The face that covers the body point `y` of those held in the surface of `h`, if one does.
    pub(super) fn covers(&self, h: usize, y: Point3) -> Option<usize> {
        (0..self.faces.len()).find(|&f| {
            self.faces[f].held && self.faces[f].home == self.faces[h].home && self.on_face(f, y)
        })
    }

    /// The conditions that face `f` does not move along its normal: one, or one of each factor.
    fn grazing(&self, f: usize) -> Vec<Con> {
        if self.faces[f].beside.is_some() {
            vec![Con::Part(f, true)]
        } else if self.faces[f].apart {
            vec![Con::Part(f, false), Con::Part(f, true)]
        } else {
            vec![Con::Rate(f)]
        }
    }

    /// Whether the grazing sheet `s` is the circle of a face whose rate is a product, and the
    /// rulings that cross it at `q`'s instant are folded there.
    ///
    /// Next to where they cross the height of the face over a point held still changes at
    /// `a·ξ(τ)·η(τ)` for the two factors. Where both change in `τ` as the point stands ([`Con::Way`])
    /// each is zero once and the height goes on past both the way it came, as a cubic does: the body
    /// reaches such a point just before or just after, and only at an end of the motion is the
    /// crossing in the wall, where that end's own curves bound it. Where the rulings' factor stands
    /// still, its zeros come in pairs, before and after, or in none: the rulings' sheet is folded on
    /// the crossing, which is in the wall, and bounds the solid twice over. A cylinder whose axis runs
    /// along the way of its own point does so where that way lies in a plane, as a worm's does round
    /// its wheel and a rod's round a circle it touches: each ruling then stays in a plane.
    fn folded(&self, s: usize, q: Vec2) -> bool {
        let still = || {
            let SheetMap::Graze {
                form: ClosedForm::Circle,
                ..
            } = &self.sheets[s].map
            else {
                return None;
            };
            let f = self.face_of(s).filter(|&f| self.faces[f].apart)?;
            let most = self.carve.motion.back_bounds()?.omega[0];
            let mut at = [q];
            self.solve(
                &[s],
                &mut at,
                &[],
                &[(0, Con::Tau(q.x)), (0, Con::Part(f, true))],
            )?;
            let way = self.con(s, at[0], Con::Way(f, true))?.0;
            Some(way.abs() <= tol::ANGULAR * most)
        };
        still().unwrap_or(false)
    }

    /// The sign [`Con::Rate`] of face `f` has where the motion leaves the face as it stands at `tau`
    /// behind: at the start where it moves in, at the end where it moves out, and at an instant
    /// between that it is held in its own surface where it has moved out and then moves in. (Where it
    /// has moved in and then moves out, the body holds the place just before and just after.)
    pub(super) fn leaves(&self, f: usize, tau: f64) -> f64 {
        match self.faces[f].still {
            Some(at) if at == tau => -1.0,
            Some(_) => 1.0,
            None if tau == 0.0 => -1.0,
            None => 1.0,
        }
    }

    /// The sign that takes [`Con::Rate`] of face `f` at `tau` to that of the face's own rate.
    pub(super) fn sense(&self, f: usize, tau: f64) -> f64 {
        match self.faces[f].still {
            Some(at) if tau < at => -1.0,
            _ => 1.0,
        }
    }

    /// The face of edge `e` held in its own surface at the instant `tau` alone, if one is.
    pub(super) fn stood(&self, e: usize, tau: f64) -> Option<usize> {
        (self.edges[e].faces.into_iter()).find(|&f| self.faces[f].still == Some(tau))
    }

    /// The way into face `f` from the point `b` of its border, from each edge there.
    pub(super) fn inward(&self, f: usize, b: Point3) -> Vec3 {
        let mut es: Vec<usize> = (self.faces[f].edges.iter().copied())
            .filter(|&e| self.on_edge(e, b))
            .collect();
        es.dedup();
        es.into_iter().fold(Vec3::ZERO, |a, e| {
            a + Net::into(self, f, e, b).unit_or_zero()
        })
    }

    /// Face `f`'s height at the body point `b`, more than zero outside, and its outward normal
    /// there: its signed distance from `b`, and the way that grows.
    fn level(&self, f: usize, b: Jet3) -> (Jet, Jet3) {
        let k = Jet3::constant;
        let f = &self.faces[f];
        match &f.surface {
            Surface::Plane(p) => {
                let n = p.frame.z * f.out;
                ((b - k(p.frame.origin)).dot(k(n)), k(n))
            }
            Surface::Cylinder(c) => {
                let (o, z) = (k(c.frame.origin), k(c.frame.z));
                let d = b - o;
                let r = d - z.scale(d.dot(z));
                let rho = r.dot(r).sqrt();
                (
                    (rho - Jet::constant(c.radius)).scale(f.out),
                    r.scale(rho.recip()).times(f.out),
                )
            }
            Surface::Cone(c) => {
                let (o, z) = (k(c.frame.origin), k(c.frame.z));
                let (sin, cos) = c.half_angle.sin_cos();
                let d = b - o;
                let h = d.dot(z);
                let r = d - z.scale(h);
                let rho = r.dot(r).sqrt();
                // Square to the rulings, along them zero.
                (
                    ((rho - Jet::constant(c.radius)) * cos - h * sin) * f.out,
                    (r.scale(rho.recip()).times(cos) - z.times(sin)).times(f.out),
                )
            }
            Surface::Sphere(s) => {
                let d = b - k(s.frame.origin);
                let rho = d.dot(d).sqrt();
                (
                    (rho - Jet::constant(s.radius)) * f.out,
                    d.scale(rho.recip()).times(f.out),
                )
            }
            Surface::Torus(t) => {
                let (o, z) = (k(t.frame.origin), k(t.frame.z));
                let d = b - o;
                let r = d - z.scale(d.dot(z));
                let e = r.scale(r.dot(r).sqrt().recip());
                // From the nearest point of the circle its tube runs round.
                let q = d - e.times(t.major);
                let rho = q.dot(q).sqrt();
                (
                    (rho - Jet::constant(t.minor)) * f.out,
                    q.scale(rho.recip()).times(f.out),
                )
            }
            Surface::Revolution(r) => {
                let none = || {
                    (
                        Jet::constant(f64::NAN),
                        k(Vec3::new(f64::NAN, f64::NAN, f64::NAN)),
                    )
                };
                let Curve::Ellipse(e) = &r.curve else {
                    return none();
                };
                oval_level(b - k(r.origin), r.axis, e.major, e.minor, f.out).unwrap_or_else(none)
            }
            // A foot not found, as at a spline's centers of curvature: no value, which no solve
            // takes for one.
            s => spline::height(s, f.out, b).unwrap_or((
                Jet::constant(f64::NAN),
                Jet3::constant(Vec3::new(f64::NAN, f64::NAN, f64::NAN)),
            )),
        }
    }

    /// [`Net::level`] of a point that stands still, its values alone.
    fn level_at(&self, f: usize, b: Point3) -> (f64, Vec3) {
        let rec = &self.faces[f];
        if let Surface::Plane(plane) = &rec.surface {
            let n = plane.frame.z * rec.out;
            return ((b - plane.frame.origin).dot(n), n);
        }
        if matches!(rec.surface, Surface::Extrusion(_) | Surface::Nurbs(_)) {
            let none = Vec3::new(f64::NAN, f64::NAN, f64::NAN);
            return spline::height_at(&rec.surface, rec.out, b).unwrap_or((f64::NAN, none));
        }
        let (l, n) = self.level(f, Jet3::constant(b));
        (l.value(), n.value())
    }

    pub(super) fn normal(&self, f: usize, b: Point3) -> Vec3 {
        self.level_at(f, b).1
    }

    /// How fast face `f` moves along its outward normal at the body point `b` at `tau`; of a face
    /// beside its grazing circle the sign alone ([`FaceRec::beside`]).
    pub(super) fn rate(&self, f: usize, tau: f64, b: Point3) -> f64 {
        if let Some(side) = self.faces[f].beside
            && let Some(x) = self.part(f, true, Jet::constant(tau), Jet3::constant(b))
        {
            return x.value() * side * self.faces[f].out;
        }
        self.normal(f, b)
            .dot(self.carve.motion.body_twist(tau).at(b))
    }

    /// The way into face `f` from its edge `e` at the body point `b` of the edge.
    pub(super) fn into(&self, f: usize, e: usize, b: Point3) -> Vec3 {
        let ed = &self.edges[e];
        let dir = ed.dir[usize::from(ed.faces[0] != f)];
        let at = ed.curve.project(b, ed.range.0, ed.range.1);
        self.normal(f, b).cross(ed.curve.d1(at).1 * dir)
    }

    pub(super) fn other(&self, e: usize, f: usize) -> usize {
        let [a, b] = self.edges[e].faces;
        if a == f { b } else { a }
    }

    /// The body faces and edges within `within` of the body point `y`'s nearest.
    fn parts(&self, y: Point3, within: f64) -> (Vec<usize>, Vec<usize>) {
        let (mut fs, mut es) = (Vec::<usize>::new(), Vec::<usize>::new());
        for (part, _) in self.carve.parts.near_parts(y, within) {
            match part {
                Part::Face(f) => fs.extend(self.at.face_index.get(&f)),
                Part::Edge(e) => es.extend(self.at.edge_index.get(&e)),
            }
        }
        // A face reaches as far as its edges.
        for &e in &es {
            for f in self.edges[e].faces {
                if !fs.contains(&f) {
                    fs.push(f);
                }
            }
        }
        (fs, es)
    }

    /// Whether face `f` holds the body point `y`, or its trims pass within the tolerance of it. A
    /// spline's sheet goes on past its parameters' ends, and the projection of a point there stops
    /// at the end, inside the face but away from the point.
    fn on_face(&self, f: usize, y: Point3) -> bool {
        let rec = &self.faces[f];
        let uv = Self::contact_uv(&rec.surface, y);
        let foot = rec.surface.eval(uv.x, uv.y).dist(y) <= tol::LINEAR;
        foot && self.carve.parts.within(rec.id, uv) || rec.edges.iter().any(|&e| self.on_edge(e, y))
    }

    pub(super) fn on_edge(&self, e: usize, y: Point3) -> bool {
        let ed = &self.edges[e];
        ed.curve
            .eval(ed.curve.project(y, ed.range.0, ed.range.1))
            .dist(y)
            <= tol::LINEAR
    }

    // The sheets.

    // A full ellipse sweeps the same surface twice. Use the outward
    // half for both finite membership and the inverse of a contact.
    fn contact_uv(surface: &Surface, y: Point3) -> Vec2 {
        if let Surface::Revolution(r) = surface
            && let Curve::Ellipse(e) = &r.curve
        {
            let p = y - r.origin;
            let x = p.dot(e.frame.x);
            let t = p.dot(r.axis.cross(e.frame.x));
            return Vec2::new(
                t.atan2(x).rem_euclid(std::f64::consts::TAU),
                (p.dot(r.axis) / e.minor).atan2(x.hypot(t) / e.major),
            );
        }
        surface.project(y)
    }

    /// The parameters on sheet `s` of the body point `y` at the instant `tau`, those a period
    /// apart brought nearest `hint`.
    pub(super) fn inverse(
        &self,
        s: usize,
        tau: f64,
        y: Point3,
        hint: Option<Vec2>,
    ) -> Option<Vec2> {
        let sh = &self.sheets[s];
        let project = |surface: &Surface| Self::contact_uv(surface, y);
        let q = match &sh.map {
            // A held face's body point at any instant, where the body holds that place at the start.
            SheetMap::Cap {
                surface, tau: at, ..
            } if self.held_face(s).is_some() => {
                let p = sh.motion.rate(tau).0.point(y);
                surface.project(sh.motion.rate(*at).0.inverse().point(p))
            }
            SheetMap::Cap { surface, .. } => project(surface),
            SheetMap::Edge { curve } => match curve {
                Curve::Line(l) => Vec2::new(tau, (y - l.origin).dot(l.dir) / l.dir.dot(l.dir)),
                c => Vec2::new(tau, c.project(y, sh.lo.y, sh.hi.y)),
            },
            SheetMap::Graze {
                surface, form, out, ..
            } => {
                // A part that ends at a knot has a surface that ends there too.
                let whole = self.sided(s).and(self.face_of(s));
                let uv = project(whole.map_or(surface, |f| &self.faces[f].surface));
                let x = match form {
                    ClosedForm::Great { pole, first } => {
                        let Surface::Sphere(ball) = surface else {
                            return None;
                        };
                        let origin = ball.frame.origin;
                        let n = sh.motion.body_twist(tau).at(origin).unit()?;
                        let d = n + *pole;
                        let e = *first - d * (2. * first.dot(d) / d.dot(d));
                        let r = y - origin;
                        r.dot(n.cross(e)).atan2(r.dot(e))
                    }
                    ClosedForm::Line { .. } => {
                        let a = sh.face_uv(Vec2::new(tau, 0.0))?;
                        let d = sh.face_uv(Vec2::new(tau, 1.0))? - a;
                        (uv - a).dot(d) / d.dot(d)
                    }
                    ClosedForm::Oval
                    | ClosedForm::Linear { .. }
                    | ClosedForm::Harmonic { .. }
                    | ClosedForm::Circle
                    | ClosedForm::Parallel { .. } => uv.x,
                    ClosedForm::Across { .. }
                    | ClosedForm::Ruling { .. }
                    | ClosedForm::Meridian { .. } => uv.y,
                    ClosedForm::Solved(b) => {
                        let q = b.place(uv, tau);
                        return Some(hint.map_or(q, |h| self.beside(s, q, h)));
                    }
                    ClosedForm::Round(pole) => {
                        let mut uv = uv;
                        // As far round the face as the chart runs, or as the place looked from is.
                        if let Some(tile) = self.over(s).and_then(Over::own).filter(|r| r.tile) {
                            uv.x += match (hint, tile.period) {
                                (Some(h), Some(p)) => p * ((sh.spot(h).y - uv.x) / p).round(),
                                _ => tile.beside(uv.x),
                            };
                        }
                        let q = pole.inverse(surface, *out, &sh.motion, tau, uv)?;
                        return Some(hint.map_or(q, |h| self.beside(s, q, h)));
                    }
                };
                Vec2::new(tau, x)
            }
        };
        Some(hint.map_or(q, |h| self.beside(s, q, h)))
    }

    /// `q` brought nearest `to` by whole periods of sheet `s`'s parameters.
    pub(super) fn beside(&self, s: usize, q: Vec2, to: Vec2) -> Vec2 {
        let per = self.periods(s);
        let fix = |x: f64, t: f64, p: Option<f64>| p.map_or(x, |p| x + p * ((t - x) / p).round());
        Vec2::new(fix(q.x, to.x, per[0]), fix(q.y, to.y, per[1]))
    }

    /// `q` brought nearest `to` as [`Net::beside`] does, and, on a sheet about a pole, round the face too.
    fn rolled(&self, s: usize, q: Vec2, to: Vec2) -> Vec2 {
        let sh = &self.sheets[s];
        let Some(p) = (self.over(s).and_then(Over::own)).and_then(|r| r.period.filter(|_| r.tile))
        else {
            return self.beside(s, q, to);
        };
        let (at, near) = (sh.spot(q), sh.spot(to));
        let turns = ((near.y - at.y) / p).round();
        let q = if turns == 0.0 {
            q
        } else {
            sh.at_spot(Vec2::new(at.x, at.y + turns * p), q)
        };
        self.beside(s, q, to)
    }

    /// The place of sheet `s` that is also at `q`, round the face, where the sheet meets itself there.
    fn around_from(&self, s: usize, q: Vec2) -> Option<Vec2> {
        let tile = self.over(s)?.own().filter(|r| r.wraps())?;
        let sh = &self.sheets[s];
        let at = sh.spot(q);
        let way = if at.y > 0.5 * (tile.lo.y + tile.hi.y) {
            -1.0
        } else {
            1.0
        };
        let to = Vec2::new(at.x, at.y + way * tile.period?);
        Some(sh.at_spot(to, q))
    }

    /// Whether the curve `sys` is where its sheet meets itself round its face.
    pub(super) fn meets_itself(&self, sys: Sys) -> bool {
        matches!(sys, Sys::On(s, Con::Cut(of, 1, true)) if s == of
            && self.over(s).and_then(Over::own).is_some_and(Room::wraps))
    }

    /// The place on its sheet of the point at `q` of such a curve, as the other of the two sides it is of
    /// comes to it.
    pub(super) fn far_side(&self, sys: Sys, q: Vec2) -> Option<Vec2> {
        let Sys::On(s, _) = sys else { return None };
        (self.meets_itself(sys).then(|| self.around_from(s, q))).flatten()
    }

    /// The part of its face's grazing set sheet `s` is the chart of, where it is not all.
    pub(super) fn over(&self, s: usize) -> Option<&Over> {
        match &self.sheets[s].map {
            SheetMap::Graze { over, .. } => over.as_ref(),
            _ => None,
        }
    }

    /// The place along its face of the body point `b`, by the period nearest the middle of the room the
    /// grazing sheet `s` is the chart of ([`Over`]).
    fn place_on(&self, s: usize, b: Jet3) -> Option<Jet> {
        let x = place(&self.faces[self.face_of(s)?].surface, b)?;
        Some(x + Jet::constant(self.over(s)?.own()?.beside(x.value())))
    }

    /// How far the body point `y` at the instant `tau` lies outside what the grazing sheet `s` is the
    /// chart of, one of its two coordinates left out of account where `but` names it: zero inside, or
    /// where it is the chart of all.
    fn past(&self, s: usize, tau: f64, y: Point3, but: Option<usize>) -> f64 {
        let past = |over: &Over| {
            let surface = &self.faces[self.face_of(s)?].surface;
            let x = place(surface, Jet3::constant(y - Point3::ZERO))?;
            Some(over.past(tau, x.value(), but))
        };
        if let Some((boxes, surface)) = self.sided(s) {
            let read = || {
                let whole = &self.faces[self.face_of(s)?].surface;
                let near = whole.project(y);
                // Beyond its knots the part's surface is no longer the face's.
                let off = boxes.past_knots([near.x, near.y, tau], but);
                if off > tol::ANGULAR {
                    return Some(off);
                }
                let (u, v) = spline::foot_jet(surface, Jet3::constant(y - Point3::ZERO), near)?;
                let at = [u.value(), v.value(), tau];
                boxes.past(surface, self.carve.motion, at, but)
            };
            return read().unwrap_or(f64::INFINITY);
        }
        self.over(s)
            .map_or(0.0, |o| past(o).unwrap_or(f64::INFINITY))
    }

    /// The boxes sheet `s` is solved in, and its surface, where it is a part of its face's grazing set
    /// that has sides of its own ([`spline::Boxes::sides`]).
    fn sided(&self, s: usize) -> Option<(&spline::Boxes, &Surface)> {
        self.sheets[s]
            .solved()
            .filter(|x| x.0.sides().next().is_some())
    }

    /// Whether sheet `s` is the chart of a part of its face's grazing set, not of all of it.
    fn is_part(&self, s: usize) -> bool {
        self.over(s).is_some() || self.sided(s).is_some()
    }

    /// Whether each contact of `z`, a point of the curve `sys`, is in what its sheet is the chart of.
    /// Two charts of one grazing set go on into each other, so a point of their crossing is found with
    /// its contacts either way about, and a sheet bounds nothing at a contact of the other's.
    fn charted(&self, sys: Sys, z: &Node) -> bool {
        let sheets = self.sheets_of(sys);
        let round = (sheets.iter().zip(z.q)).all(|(&s, q)| {
            self.within_turn(s, q)
                .is_none_or(|off| off >= -tol::ANGULAR)
        });
        round
            && self.contacts(sys, z).is_none_or(|cs| {
                (sheets.iter().zip(&cs))
                    .all(|(&s, c)| self.past(s, c.tau, c.y, None) <= tol::ANGULAR)
            })
    }

    /// How far `q`'s place round the face of sheet `s` lies within the turn the sheet runs over, where it
    /// meets itself at both ends of one.
    fn within_turn(&self, s: usize, q: Vec2) -> Option<f64> {
        let tile = self.over(s)?.own().filter(|r| r.wraps())?;
        let x = self.sheets[s].spot(q).y;
        Some((x - tile.lo.y).min(tile.hi.y - x))
    }

    /// Whether the curve `sys` leaves, the way `way` from its point `z`, the turn one of its sheets runs
    /// over: it goes on from the other end of that.
    fn turns_out(&self, sys: Sys, z: &Node, way: Vec3) -> bool {
        if self.meets_itself(sys) {
            return false;
        }
        let Some((r, x)) = self.tangent(sys, z) else {
            return false;
        };
        let ahead = SAME.copysign(x.dot(way));
        (self.sheets_of(sys).iter().zip(z.q).zip(r)).any(|((&s, q), r)| {
            self.within_turn(s, q + r * ahead)
                .is_some_and(|off| off < 0.0)
        })
    }

    /// The conditions of the sides of what sheet `s` is the chart of, each with the sign its value has
    /// inside. The line a room's side runs on goes on past the room, so outside it has either.
    fn cuts(&self, s: usize) -> impl Iterator<Item = (Con, f64)> + '_ {
        let over = self.over(s);
        let beyond = (over.into_iter().flat_map(Over::without)).filter_map(move |(k, _)| {
            let mut of = self.at.face_sheets[self.face_of(s)?].iter().copied();
            of.find(|&t| self.over(t).is_some_and(|o| o.room == Some(k)))
        });
        let sides = over.and_then(Over::own).into_iter().flat_map(Room::sides);
        (sides.filter(|x| x.2.is_finite()))
            .map(move |(by, more, _)| (Con::Cut(s, by, more), if more { -1.0 } else { 1.0 }))
            .chain(beyond.flat_map(|t| self.own_cuts(t)).map(|c| (c, 0.0)))
            .chain(
                (self.sided(s).into_iter())
                    .flat_map(|(boxes, _)| boxes.sides())
                    .map(move |(by, more)| (Con::Cut(s, by, more), if more { -1.0 } else { 1.0 })),
            )
    }

    /// The sides of what sheet `s` is the chart of that are curves of it.
    fn own_cuts(&self, s: usize) -> impl Iterator<Item = Con> + '_ {
        (self.over(s).and_then(Over::own).into_iter())
            .flat_map(Room::own_sides)
            .map(move |(by, more, _)| Con::Cut(s, by, more))
            .chain(
                (self.sided(s).into_iter())
                    .flat_map(|(boxes, _)| boxes.own_sides())
                    .map(move |(by, more)| Con::Cut(s, by, more)),
            )
    }

    /// The periods of sheet `s`'s two parameters.
    pub(super) fn periods(&self, s: usize) -> [Option<f64>; 2] {
        match &self.sheets[s].map {
            SheetMap::Cap {
                surface: Surface::Revolution(_),
                ..
            } => [Some(std::f64::consts::TAU), None],
            SheetMap::Cap { surface, .. } => [surface.u_period(), surface.v_period()],
            SheetMap::Edge { curve } => [None, curve.period()],
            SheetMap::Graze { surface, form, .. } => match form {
                ClosedForm::Great { .. }
                | ClosedForm::Oval
                | ClosedForm::Linear { .. }
                | ClosedForm::Harmonic { .. }
                | ClosedForm::Circle
                | ClosedForm::Parallel { .. } => [None, surface.u_period()],
                ClosedForm::Meridian { .. } | ClosedForm::Across { .. } => {
                    [None, surface.v_period()]
                }
                ClosedForm::Round(pole) => [None, pole.period()],
                ClosedForm::Solved(b) => {
                    let of = [surface.u_period(), surface.v_period(), None];
                    b.others().map(|k| of[k])
                }
                _ => [None, None],
            },
        }
    }

    /// A condition's value on sheet `s` at `q`, and its slope there.
    pub(super) fn con(&self, s: usize, q: Vec2, c: Con) -> Option<(f64, Vec2)> {
        let sh = &self.sheets[s];
        let eased = |f: usize| self.edge_of(s).filter(|&e| self.eased(e) == Some(f));
        let j = match c {
            Con::Rate(f) if let Some(e) = eased(f) => self.eased_con(s, q, f, e, false)?,
            Con::Bend(f) if let Some(e) = eased(f) => self.eased_con(s, q, f, e, true)?,

            Con::Rate(f)
                if self.faces[f].still.is_none()
                    && self.faces[f].beside.is_none()
                    && let Surface::Plane(plane) = &self.faces[f].surface
                    && let SheetMap::Edge { curve } = &sh.map
                    && let crate::sweep::Motion::Then(first, second) = &sh.motion
                    && let (Some(a), Some(b)) = (first.steady(), second.steady()) =>
            {
                let (y, v) = curve.d1(q.y);
                let n = plane.frame.z * self.faces[f].out;
                let pose = first.rate(q.x).0;
                let inv = pose.inverse();
                let by = inv.vector(b.at(pose.point(y)));
                let omega = inv.vector(b.omega);
                let ay = a.at(y);
                let dt = omega.cross(ay) - a.omega.cross(by);
                let du = (omega + a.omega).cross(v);
                return Some((n.dot(ay + by), Vec2::new(n.dot(dt), n.dot(du))));
            }
            // Of a face as it stands, which has one instant, its first parameter.
            Con::Tau(t) if matches!(sh.map, SheetMap::Cap { .. }) => {
                return Some((q.x - t, Vec2::new(1.0, 0.0)));
            }
            Con::CapBranch(_, circle) => {
                // strip(r,phi).time = pole.time + r * L(phi).
                // The derivative in r gives L even on the circle.
                if circle {
                    Jet::var(0, q.x)
                } else {
                    sh.strip(q)?.0.diff(0)
                }
            }
            Con::Tau(t) => {
                let (tau, way) = sh.instant(q)?;
                return Some((tau - t, way));
            }
            Con::Par(t) => return Some((q.y - t, Vec2::new(0.0, 1.0))),
            Con::Knot(v, t) => {
                let uv = sh.face_uv_jet(q)?;
                (if v { uv.1 } else { uv.0 }) - Jet::constant(t)
            }
            Con::Line { at, way } => return Some((way.cross(q - at), Vec2::new(-way.y, way.x))),
            Con::Rate(f) => {
                let (tau, b) = sh.generator_jet(q)?;
                if let Some(side) = self.faces[f].beside {
                    self.part(f, true, tau, b)?.scale(side * self.faces[f].out)
                } else {
                    let (w, v) = match self.faces[f].still {
                        Some(at) => sh.motion.body_twist_since(tau, at)?,
                        None => sh.motion.body_twist_jet(tau)?,
                    };
                    self.level(f, b).1.dot(w.cross(b) + v)
                }
            }
            Con::Part(f, rulings) => {
                let (tau, b) = sh.generator_jet(q)?;
                self.part(f, rulings, tau, b)?
            }
            Con::Way(f, rulings) => {
                let (tau, _) = sh.generator_jet(q)?;
                let (p, tau) = (sh.jet(q)?, tau + Jet::var(2, 0.0));
                let pose = sh.motion.pose_jet(tau)?;
                self.part(f, rulings, tau, pose.back_vector(p - pose.t))?
                    .diff(2)
            }
            Con::Cut(of, by, more) if let Some((boxes, own)) = self.sided(of) => {
                // The part's own polynomials tell its sides on it alone: far past its knots they are
                // nothing of the face's, whose own steepness goes on over them.
                let f = self.face_of(of)?;
                let surface = if s == of { own } else { &self.faces[f].surface };
                let at = if self.face_of(s) == Some(f) && sh.solved().is_some() {
                    sh.solved_jet(q)?
                } else {
                    let (tau, b) = sh.generator_jet(q)?;
                    let near = surface.project(b.value());
                    let (u, v) = spline::foot_jet(surface, b, near)?;
                    [u, v, tau]
                };
                let now = at.map(|x| x.value());
                let (value, slopes) = boxes.side(surface, &sh.motion, now, (by, more))?;
                let along = |i: usize| (0..3).map(|k| slopes[k] * at[k].grad()[i]).sum();
                return Some((value, Vec2::new(along(0), along(1))));
            }
            Con::Cut(of, by, more) => {
                let room = self.over(of)?.own()?;
                let (_, _, at) = (room.sides().into_iter()).find(|x| (x.0, x.1) == (by, more))?;
                if of == s
                    && let Some((tau, x)) = sh.strip(q)
                {
                    let v = if by == 0 { tau } else { x };
                    let g = v.grad();
                    return Some((v.value() - at, Vec2::new(g[0], g[1])));
                }
                let (tau, b) = sh.generator_jet(q)?;
                match (by, room.period) {
                    (0, _) => tau + -at,
                    // By the period nearest the side itself.
                    (_, Some(p)) if room.tile => {
                        let x = place(&self.faces[self.face_of(of)?].surface, b)? + -at;
                        x + -p * (x.value() / p).round()
                    }
                    _ => self.place_on(of, b)? + -at,
                }
            }
            Con::Side(e) => {
                let b = sh.generator_jet(q)?.1;
                match &self.edges[e].side {
                    Some(side) => self.over_side(e, side, b),
                    None => self.level(self.other(e, self.face_of(s)?), b).0,
                }
            }
            // The point held still, its place in the body's frame an instant `z` later, and that
            // place's height over the face: its second derivative in `z`.
            Con::Bend(f) if self.faces[f].folds => {
                return Some((self.faces[f].out, Vec2::ZERO));
            }
            Con::Bend(f) => {
                let (tau, _) = sh.generator_jet(q)?;
                let p = sh.jet(q)?;
                let pose = sh.motion.pose_jet(tau + Jet::var(2, 0.0))?;
                let y = pose.back_vector(p - pose.t);
                // The radial norm is singular at a tip. On a grazing
                // branch squaring the cone equation scales the second
                // derivative by twice the positive radial term. At the
                // tip the quadratic itself distinguishes a sideways pass.
                let level = if self.faces[f].ridge.is_some()
                    && let Surface::Cone(c) = &self.faces[f].surface
                    && matches!(sh.map, SheetMap::Graze { .. })
                {
                    let (sin, cos) = c.half_angle.sin_cos();
                    let d = y - Jet3::constant(c.frame.origin);
                    let z = Jet3::constant(c.frame.z);
                    let h = d.dot(z);
                    let r = d - z.scale(h);
                    let radius = Jet::constant(c.radius * cos) + h * sin;
                    r.dot(r) * (cos * cos) - radius * radius
                } else {
                    self.level(f, y).0
                };
                level.diff(2).diff(2)
            }
            Con::Drift(f) => {
                let (tau, _) = sh.generator_jet(q)?;
                self.drift(f, sh.jet(q)?, tau + Jet::var(2, 0.0))?
            }
            // The fold runs along the way the sheet's map drops rank: the change of the condition
            // before along that way. Its slope asks a derivative past the jets' order, and is read
            // by central differences, the cube root of rounding apart, which weighs their error of
            // the second order against rounding's; Newton's method finds the same zero by it.
            Con::Turn(f) => {
                let at = |q: Vec2| -> Option<f64> {
                    let (_, u, v) = sh.d1(q)?;
                    let (_, g) = self.con(s, q, Con::Bend(f))?;
                    Some(g.x - g.y * u.dot(v) / v.dot(v))
                };
                let step = (sh.hi - sh.lo) * f64::EPSILON.cbrt();
                let slope = |d: Vec2| Some((at(q + d)? - at(q - d)?) / (2.0 * d.norm()));
                return Some((
                    at(q)?,
                    Vec2::new(
                        slope(Vec2::new(step.x, 0.0))?,
                        slope(Vec2::new(0.0, step.y))?,
                    ),
                ));
            }
        };
        let g = j.grad();
        Some((j.value(), Vec2::new(g[0], g[1])))
    }

    /// What [`Con::Part`] reads of face `f` at the body point `b` at `tau`.
    fn part(&self, f: usize, rulings: bool, tau: Jet, b: Jet3) -> Option<Jet> {
        let tw = self.carve.motion.body_twist_jet(tau)?;
        let (circle, across) = ruled::factors(&self.faces[f].surface, tw, b)?;
        Some(if rulings { across } else { circle })
    }

    /// The change with the instant, `at` a jet that turns on variable 2, of what [`Con::Rate`] reads
    /// of face `f`, held in its own surface for an instant, at the point `p` held still.
    fn drift(&self, f: usize, p: Jet3, at: Jet) -> Option<Jet> {
        let motion = self.carve.motion;
        let pose = motion.pose_jet(at)?;
        let y = pose.back_vector(p - pose.t);
        let (w, v) = motion.body_twist_since(at, self.faces[f].still?)?;
        Some(self.level(f, y).1.dot(w.cross(y) + v).diff(2))
    }

    /// How the contacts of the sheets `a` and `b` may run into one, where they are told apart by
    /// [`Net::quotient`]: the two sheets are of one face and its edge, or of two edges of a face, or
    /// of one edge. (Two grazing contacts of one face are by [`Net::twice`].)
    fn shared(&self, a: usize, b: usize) -> Option<Shared> {
        let grazes = |s: usize| matches!(self.sheets[s].map, SheetMap::Graze { .. });
        let stands = |s: usize| {
            let still = self.face_of(s).and_then(|f| self.faces[f].still);
            still.is_some()
                && matches!(self.sheets[s].map, SheetMap::Cap { tau, .. } if still == Some(tau))
        };
        let (base, faces): (usize, Vec<(usize, i32)>) = match (self.at.of[a], self.at.of[b]) {
            (Feature::Edge(d), Feature::Edge(e)) => {
                let on = self.edges[e].faces;
                let both = self.edges[d].faces.into_iter().filter(|f| on.contains(f));
                let both: Vec<usize> = both.collect();
                let touches = |e: usize| both.iter().any(|&f| self.ends_on(f, e));
                let base = usize::from(touches(e) && !touches(d));
                let own = [d, e][base];
                let order = |f| 1 + i32::from(self.ends_on(f, own));
                (base, both.into_iter().map(|f| (f, order(f))).collect())
            }
            (Feature::Edge(e), Feature::Face(f)) | (Feature::Face(f), Feature::Edge(e))
                if self.edges[e].faces.contains(&f) =>
            {
                let (face, i) = match self.at.of[a] {
                    Feature::Face(_) => (a, 0),
                    _ => (b, 1),
                };
                if grazes(face) {
                    (i, vec![(f, 2)])
                } else {
                    (1 - i, vec![(f, 1 + i32::from(self.ends_on(f, e)))])
                }
            }
            (Feature::Face(f), Feature::Face(g)) if f == g && grazes(a) != grazes(b) => {
                (usize::from(grazes(b)), vec![(f, 2)])
            }
            _ => return None,
        };
        // What touches a face held for an instant comes to it as it stands then by an order more:
        // one of its edges by the second, and its own grazing curve by the third.
        let more = i32::from(stands(a) || stands(b));
        let some = !faces.is_empty() && faces.iter().all(|f| !self.faces[f.0].held);
        let faces = faces.into_iter().map(|(f, order)| (f, order + more));
        some.then(|| Shared {
            base,
            faces: faces.collect(),
        })
    }

    /// The condition that sheet `s`'s point at `q`, whose contact stands on face `f` or grazes it,
    /// stands on `f` at the instant `at` too, with the contact itself divided out; and its slopes
    /// along `q` and `at`.
    ///
    /// The height `L(θ)` of the point's place in the body's frame over the face is zero at the
    /// contact's own instant `τ`, to the first order or, at a graze, the second. So with
    /// `a = at − τ` the quotient `L(at)/a^k` is zero just where the point stands on the face again,
    /// and goes on smoothly where the two instants run into one: `L(at) = 0` itself loses its slope
    /// there. By Taylor's formula with the rest as an integral the quotient is
    /// `∫₀¹ (1−x)^(k−1)·L⁽ᵏ⁾(τ+a·x) dx`, which divides by nothing, while dividing leaves `ε/aᵏ` of
    /// the height's rounding. So the integral is read ([`Net::rules`]) until the height has changed in
    /// kind between the two instants, and from there on the height itself, divided. Dividing sooner
    /// leaves a curve near where its contacts run into one known no better than to the tolerance.
    ///
    /// An edge's own curve may stand off its face by as much as it was made to within, `L(τ)`, which
    /// the integral does not read and dividing by a small `aᵏ` blows up: it is taken off first, so
    /// that both read one function.
    ///
    /// A point of an edge stands on a face held in its own surface at the instant `at` to the
    /// second order as `τ` comes to it, though `L′(τ)` is not zero but the face's rate there turned
    /// about: `a` times what [`Con::Rate`] reads, which is then added to the integral. And a grazing
    /// point of such a face does to the third: `L′(θ)` is `(at − θ)·F(θ)` for what `Con::Rate` reads
    /// of the face there, `F`, itself zero at `τ`, so by parts the quotient is
    /// `∫₀¹ ½(1−x)²·F′(τ+a·x) dx`.
    pub(super) fn quotient(
        &self,
        s: usize,
        q: Vec2,
        f: usize,
        at: f64,
        order: i32,
    ) -> Option<(f64, Vec2, f64)> {
        let sh = &self.sheets[s];

        if order == 2
            && self.face_of(s) == Some(f)
            && let Surface::Plane(plane) = &self.faces[f].surface
            && let Some(result) = second_contact(sh, q, at, plane.frame.z * self.faces[f].out)
        {
            return Some(result);
        }
        if order == 1
            && let SheetMap::Edge { curve } = &sh.map
            && let Surface::Plane(plane) = &self.faces[f].surface
            && let crate::sweep::Motion::Then(first, last) = &sh.motion
            && let Some(result) =
                plane_contact(first, last, q, at, curve, plane.frame.z * self.faces[f].out)
        {
            return Some(result);
        }
        let p = sh.jet(q)?;
        let height = |t: f64| -> Option<Jet> {
            let pose = sh.motion.pose_jet(Jet::var(2, t))?;
            Some(self.level(f, pose.back_vector(p - pose.t)).0)
        };
        let (tau, way) = sh.instant(q)?;
        let a = at - tau;
        let Some(rules) = self.rules(f, p.value(), (at, a), 10 + order) else {
            let mut l = height(at)?;
            if self.edge_of(s).is_some() {
                l = l - self.level(f, sh.generator_jet(q)?.1).0;
            }
            let (k, d) = (a.powi(order), l.grad());
            let v = l.value() / k;
            let turn = f64::from(order) * v / a;
            return Some((
                v,
                Vec2::new(d[0], d[1]) * (1.0 / k) + way * turn,
                d[2] / k - turn,
            ));
        };
        let (mut v, mut g, mut end) = (0.0, Vec2::ZERO, 0.0);
        for (x, w) in rules {
            let mut w = w;
            if order == 3 {
                let l = self.drift(f, p, Jet::var(2, tau + a * x))?;
                let d = l.grad();
                w *= 0.5 * (1.0 - x) * (1.0 - x);
                v += w * l.value();
                g = g + (Vec2::new(d[0], d[1]) + way * ((1.0 - x) * d[2])) * w;
                end += w * x * d[2];
                continue;
            }
            let mut l = height(tau + a * x)?;
            for _ in 0..order {
                l = l.diff(2);
            }
            if order == 2 {
                w *= 1.0 - x;
            }
            let d = l.grad();
            v += w * l.value();
            g = g + (Vec2::new(d[0], d[1]) + way * ((1.0 - x) * d[2])) * w;
            end += w * x * d[2];
        }
        if order == 2 && self.faces[f].still == Some(at) && self.edge_of(s).is_some() {
            let (c, d) = self.con(s, q, Con::Rate(f))?;
            (v, g) = (v + c, g + d);
        }
        Some((v, g, end))
    }

    /// The conditions that sheet `s`'s point at `q`, a grazing contact of face `f`, grazes `f` at the
    /// instant `at` too, with the contact itself divided out; and their slopes along `q` and `at`.
    ///
    /// The height `L(θ)` over the face ([`Net::quotient`]) and its slope are zero at the contact's own
    /// instant `τ` and asked to be at `at`. With `a = at − τ` the one quotient is `L(at)/a²`, and
    /// the other `(a·L′(at) − 2·L(at))/a³`, which by parts is `∫₀¹ (2x−1)·L″(τ+a·x) dx / a`: they are zero
    /// together where the height and its slope are, and as the two instants run into one they come to
    /// half of `L″(τ)` and a sixth of `L‴(τ)`, the two that a swallowtail is where both are zero. So no
    /// slope is lost there, and the contact itself, which meets the face at `τ` twice over, is no
    /// solution of them. Each is read as `quotient` reads its own: by the integral the second's error
    /// goes with `a⁸`, and by dividing with `ε/a³`.
    fn twice(&self, s: usize, q: Vec2, f: usize, at: f64) -> Option<[(f64, Vec2, f64); 2]> {
        let one = self.quotient(s, q, f, at, 2)?;
        let sh = &self.sheets[s];
        let p = sh.jet(q)?;
        let height = |t: f64| -> Option<Jet> {
            let pose = sh.motion.pose_jet(Jet::var(2, t))?;
            Some(self.level(f, pose.back_vector(p - pose.t)).0)
        };
        let (tau, way) = sh.instant(q)?;
        let a = at - tau;
        if a == 0.0 {
            return None;
        }
        let (mut v, mut g, mut end) = (0.0, Vec2::ZERO, 0.0);
        if let Some(rules) = self.rules(f, p.value(), (at, a), 11) {
            for (x, w) in rules {
                let l = height(tau + a * x)?.diff(2).diff(2);
                let (d, w) = (l.grad(), w * (2.0 * x - 1.0) / a);
                v += w * l.value();
                g = g + (Vec2::new(d[0], d[1]) + way * ((1.0 - x) * d[2])) * w;
                end += w * x * d[2];
            }
            (g, end) = (g + way * (v / a), end - v / a);
        } else {
            let l = height(at)?;
            let j = l.diff(2) * a.powi(-2) - l * (2.0 * a.powi(-3));
            let d = j.grad();
            let turn = 6.0 * l.value() * a.powi(-4) - 2.0 * l.grad()[2] * a.powi(-3);
            (v, g, end) = (j.value(), Vec2::new(d[0], d[1]) - way * turn, d[2] + turn);
        }
        Some([one, (v, g, end)])
    }

    /// Gauss's rules of five points over the stretch between two instants `a` apart, the one `at`, for what
    /// is made of the height over face `f` of the place of the point `p`: each point's share of the
    /// stretch and its weight. One rule serves a stretch over which its error, that goes with the
    /// stretch to the power `order` against rounding's share, is no more than that, and as many are
    /// taken as the stretch is longer. `None` where the height has changed in kind over it, and is
    /// read by itself.
    ///
    /// Over a face of splines a rule has an error of that order only while the point's foot stays on one
    /// polynomial piece, for the higher derivatives jump at a knot: the stretch is parted at the
    /// instants the foot passes one ([`Net::knots_passed`]).
    fn rules(
        &self,
        f: usize,
        p: Point3,
        (at, a): (f64, f64),
        order: i32,
    ) -> Option<Vec<(f64, f64)>> {
        let quick = self.quick(f, p, at, a);
        let share = a.abs() * quick;
        if share > 1.0 {
            return None;
        }
        // Rounding's share of the height, which is read by places as far off as the point is, by the
        // length the point goes while the height changes in kind.
        let speed = self.carve.speed(p).max(f64::MIN_POSITIVE);
        let far = (p.norm() * quick / speed).max(1.0);
        let one_rule = (f64::EPSILON * far).powf(1.0 / f64::from(order));
        let over = |lo: f64, hi: f64| {
            let n = ((hi - lo) * share / one_rule).ceil().max(1.0);
            (0..n as usize).flat_map(move |k| {
                let (from, long) = (lo + (hi - lo) * k as f64 / n, (hi - lo) / n);
                let rule = gauss5().into_iter();
                rule.map(move |(x, w)| (from + x * long, w * long))
            })
        };
        let whole: Vec<(f64, f64)> = over(0.0, 1.0).collect();
        let passed = self.knots_passed(f, p, (at, a), whole.iter().map(|r| r.0));
        if passed.is_empty() {
            return Some(whole);
        }
        let ends = std::iter::once(0.0).chain(passed.iter().copied());
        let ends = ends.zip(passed.iter().copied().chain([1.0]));
        Some(ends.flat_map(|(lo, hi)| over(lo, hi)).collect())
    }

    /// The shares of the stretch of [`Net::rules`] at which the foot of the point `p` on the spline face `f`
    /// passes a knot, in order: between two of the shares `read`, or an end, that it lies on either side at.
    fn knots_passed(
        &self,
        f: usize,
        p: Point3,
        (at, a): (f64, f64),
        read: impl Iterator<Item = f64>,
    ) -> Vec<f64> {
        let surface = &self.faces[f].surface;
        let knots = spline::knots(surface);
        if knots.iter().all(|k| k.is_empty()) {
            return Vec::new();
        }
        let foot = |x: f64| {
            let y = self.carve.pose(at - a * (1.0 - x)).inverse().point(p);
            let uv = surface.project(y);
            [uv.x, uv.y]
        };
        let mut passed = Vec::new();
        let mut from = (0.0, foot(0.0));
        for x in read.chain([1.0]) {
            let to = (x, foot(x));
            for (k, knots) in knots.iter().enumerate() {
                let (lo, hi) = (from.1[k].min(to.1[k]), from.1[k].max(to.1[k]));
                let first = knots.partition_point(|&t| t <= lo);
                let mut last = lo;
                for &t in knots[first..].iter().take_while(|&&t| t < hi) {
                    if t > last {
                        let ends = ((from.0, from.1[k] - t), (to.0, to.1[k] - t));
                        passed.push(brent::root(&mut |x| foot(x)[k] - t, ends.0, ends.1, 0.0));
                        last = t;
                    }
                }
            }
            from = to;
        }
        passed.sort_by(f64::total_cmp);
        passed
    }

    /// How quickly the height over face `f` of the place of the point `p` in the body's frame changes,
    /// as a rate: its derivatives are no more than its first times this to the power of one less, by
    /// the motion's own ([`Carve::quickness`]) or, a way of `1/κ` at the point's speed at a time, by the
    /// face's curvature `κ` within `a` of the instant `at`. Past a cell's side nothing is told of a face of
    /// splines, whose pieces join with a jump of their higher derivatives.
    fn quick(&self, f: usize, p: Point3, at: f64, a: f64) -> f64 {
        let s = self.carve.speed(p);
        let bend = match &self.faces[f].surface {
            Surface::Extrusion(_) | Surface::Nurbs(_) => f64::INFINITY,
            _ => {
                let y = self.carve.pose(at).inverse().point(p);
                self.bend(f, y, s * a.abs())
            }
        };
        self.carve.quickness(p).max(s * bend.min(self.side.recip()))
    }

    /// The three equations for the points of the sheets `a` and `b` at `qa` and `qb` to meet:
    /// the way between them along the three axes; or, where the two contacts may run into one
    /// ([`Net::shared`]), along the faces they share, and those faces' [`Net::quotient`] for the way
    /// across them, so that no slope is lost where they do. The faces' own normals are taken as
    /// they stand, which leaves the zeros as they are.
    fn meeting(&self, (a, b): (usize, usize), (qa, qb): (Vec2, Vec2)) -> Option<Meeting> {
        let d = [self.sheets[a].d1(qa)?, self.sheets[b].d1(qb)?];
        let gap = d[0].0 - d[1].0;
        let along = |e: Vec3| {
            (
                gap.dot(e),
                [d[0].1.dot(e), d[0].2.dot(e), -d[1].1.dot(e), -d[1].2.dot(e)],
            )
        };
        let grazes = |s: usize| matches!(self.sheets[s].map, SheetMap::Graze { .. });
        let own = (self.face_of(a))
            .filter(|&f| self.face_of(b) == Some(f) && grazes(a) && grazes(b))
            .filter(|&f| self.faces[f].still.is_none());
        // At fixed height, each pose occupies an annulus. An exposed
        // meeting of both ends must be on both inner circles: otherwise
        // some intermediate radius lies strictly inside the annulus
        // (the squared radius is strictly convex along the slide).
        // Thus the tube angles agree. Equating heights instead adds
        // the other factor cos((va+vb)/2), zero on the extreme parallels.
        let meridian = |s: usize| {
            matches!(
                self.sheets[s].map,
                SheetMap::Graze {
                    form: ClosedForm::Meridian { .. },
                    ..
                }
            )
        };
        let rows = if a != b
            && let Some(f) = own
            && let Surface::Torus(r) = &self.faces[f].surface
            && meridian(a)
            && meridian(b)
            && self.at.face_sheets[f]
                .iter()
                .copied()
                .filter(|&s| grazes(s))
                .all(meridian)
            && crate::sweep::solid::funnel::level_riding(self.carve.motion, r.frame.z)
        {
            // Whole meridians without a grazing parallel inside the
            // face lie on one monotone branch of height. Equate their
            // tube angles directly, including at the extreme parallel
            // where the derivative of height vanishes.
            let dv = qa.y - qb.y;
            let period = std::f64::consts::TAU;
            let angle = dv - period * (dv / period).round();
            [
                along(r.frame.x),
                along(r.frame.y),
                (r.minor * angle, [0., r.minor, 0., -r.minor]),
            ]
        } else if let crate::sweep::Motion::Slide(delta) = self.carve.motion
            && let (
                SheetMap::Cap {
                    surface: Surface::Torus(r),
                    tau: t,
                    ..
                },
                SheetMap::Cap { tau: u, .. },
            ) = (&self.sheets[a].map, &self.sheets[b].map)
            && t != u
            && self.face_of(a) == self.face_of(b)
            && self.faces.len() == 1
            && self.faces[0].out > 0.
            && self.faces[0].edges.is_empty()
            && r.major > r.minor
            && delta.norm() > tol::LINEAR
            && zero_products(&[
                (r.frame.z.x, delta.x),
                (r.frame.z.y, delta.y),
                (r.frame.z.z, delta.z),
            ])
        {
            let dv = qa.y - qb.y;
            let period = std::f64::consts::TAU;
            let angle = dv - period * (dv / period).round();
            [
                along(r.frame.x),
                along(r.frame.y),
                (r.minor * angle, [0., r.minor, 0., -r.minor]),
            ]
        } else if let Some((i, _, end)) = self.plane_pair(a, b) {
            let qs = [qa, qb];
            let j = 1 - i;
            let r = self.plane_return([a, b][j], qs[j], end)?;
            let mut rate = [0.; 4];
            rate[2 * j..2 * j + 2].copy_from_slice(&r.grad()[..2]);
            let mut axial = [0.; 4];
            axial[2 * i + 1] = -qs[i].y.sin();
            [
                along(d[i].1.unit()?),
                (qs[i].y.cos(), axial),
                (r.value(), rate),
            ]
        } else {
            match self.shared(a, b) {
                // Two grazing contacts of one face: they are told apart by their instants, and the second's
                // place on the curve that grazes at its own by the way along that.
                None if let Some(f) = own => {
                    let (at, way) = self.sheets[b].instant(qb)?;
                    let [one, two] = self.twice(a, qa, f, at)?;
                    let row = |x: (f64, Vec2, f64)| (x.0, [x.1.x, x.1.y, x.2 * way.x, x.2 * way.y]);
                    let e = d[1].1 * -way.y + d[1].2 * way.x;
                    [along(e.unit()?), row(one), row(two)]
                }
                None => [Vec3::X, Vec3::Y, Vec3::Z].map(along),
                Some(sh) => {
                    let ((s, q), (o, qo)) = if sh.base == 0 {
                        ((a, qa), (b, qb))
                    } else {
                        ((b, qb), (a, qa))
                    };
                    let y = self.sheets[o].generator(qo)?.1;
                    let (tau, way) = self.sheets[o].instant(qo)?;
                    let pose = self.sheets[o].motion.rate(tau).0;
                    let across = |(f, order): (usize, i32)| {
                        let (v, g, end) = self.quotient(s, q, f, tau, order)?;
                        let mut row = [0.0; 4];
                        let (i, j) = (2 * sh.base, 2 - 2 * sh.base);
                        (row[i], row[i + 1]) = (g.x, g.y);
                        (row[j], row[j + 1]) = (end * way.x, end * way.y);
                        Some((v, row))
                    };
                    let n = pose.vector(self.normal(sh.faces[0].0, y));
                    match sh.faces[..] {
                        [f] => {
                            let e = n.any_perpendicular();
                            [along(e), along(n.cross(e)), across(f)?]
                        }
                        _ => {
                            let t = n.cross(pose.vector(self.normal(sh.faces[1].0, y)));
                            [along(t.unit()?), across(sh.faces[0])?, across(sh.faces[1])?]
                        }
                    }
                }
            }
        };
        Some((rows.map(|r| r.0), rows.map(|r| r.1), d))
    }

    /// Newton's method, each step the least change that solves the equations linearized, for
    /// `pairs` of points of `sheets` to meet and each of `cons` to hold. It stops where a step no
    /// longer brings the residual down, which is rounding, and is taken as solved where the points
    /// meet and the step still asked for moves each no farther than `tol::LINEAR`.
    pub(super) fn solve(
        &self,
        sheets: &[usize],
        qs: &mut [Vec2],
        pairs: &[(usize, usize)],
        cons: &[(usize, Con)],
    ) -> Option<()> {
        let n = 2 * qs.len();
        type Lin = (Vec<f64>, Vec<Vec<f64>>, Vec<(Point3, Vec3, Vec3)>);
        let eqs = |qs: &[Vec2]| -> Option<Lin> {
            let mut d: Vec<Option<(Point3, Vec3, Vec3)>> = vec![None; qs.len()];
            let (mut f, mut j) = (Vec::new(), Vec::new());
            for &(a, b) in pairs {
                let (v, rows, at) = self.meeting((sheets[a], sheets[b]), (qs[a], qs[b]))?;
                (d[a], d[b]) = (Some(at[0]), Some(at[1]));
                for (v, r) in v.into_iter().zip(rows) {
                    let mut row = vec![0.0; n];
                    (row[2 * a], row[2 * a + 1]) = (r[0], r[1]);
                    (row[2 * b], row[2 * b + 1]) = (r[2], r[3]);
                    f.push(v);
                    j.push(row);
                }
            }
            let d: Vec<_> = (d.into_iter().enumerate())
                .map(|(i, d)| d.or_else(|| self.sheets[sheets[i]].d1(qs[i])))
                .collect::<Option<_>>()?;
            for &(a, c) in cons {
                let (v, g) = self.con(sheets[a], qs[a], c)?;
                let mut row = vec![0.0; n];
                row[2 * a] = g.x;
                row[2 * a + 1] = g.y;
                f.push(v);
                j.push(row);
            }
            f.iter().all(|x| x.is_finite()).then_some((f, j, d))
        };
        let norm = |f: &[f64]| f.iter().fold(0.0, |sum: f64, x| sum + x * x).sqrt();
        let mut now = eqs(qs)?;
        for round in 0..=NEWTON {
            let step = min_norm_step(&now.1, &now.0)?;
            if step.iter().any(|x| !x.is_finite()) {
                return None;
            }
            let next: Vec<Vec2> = (0..qs.len())
                .map(|i| qs[i] - Vec2::new(step[2 * i], step[2 * i + 1]))
                .collect();
            let then = eqs(&next);
            match then {
                Some(t) if round < NEWTON && norm(&t.0) < norm(&now.0) => {
                    qs.copy_from_slice(&next);
                    now = t;
                }
                _ => {
                    let moved = (0..qs.len())
                        .map(|i| (now.2[i].1 * step[2 * i] + now.2[i].2 * step[2 * i + 1]).norm())
                        .fold(0.0, f64::max);
                    let off = |&(a, b): &(usize, usize)| now.2[a].0.dist(now.2[b].0);
                    let apart = pairs.iter().map(off).fold(0.0, f64::max);
                    // Where the conditions are not independent, as two rates that do not change
                    // with the instant under a slide, the elimination divides by rounding, and
                    // its step need not solve them. A condition is met where the step leaves no
                    // more of it than a move of `tol::LINEAR` along one of its sheet's coordinates
                    // makes.
                    let met = |k: usize, i: usize| {
                        let row = now.1[k].iter().zip(&step);
                        let left = (row.map(|(a, b)| a * b).sum::<f64>() - now.0[k]).abs();
                        let makes = |g: f64, way: Vec3| (tol::LINEAR * g / way.norm()).abs();
                        let (_, u, v) = now.2[i];
                        left <= makes(now.1[k][2 * i], u).max(makes(now.1[k][2 * i + 1], v))
                    };
                    let all = (cons.iter().enumerate()).all(|(k, c)| met(3 * pairs.len() + k, c.0));
                    let near = moved <= tol::LINEAR && apart <= tol::LINEAR;
                    // A triple near a fold can have a small initial gap while
                    // the root is still many tolerances along the sheets.
                    // Keep the full correction for the convergence test.
                    if !near
                        && round < NEWTON
                        && sheets.len() == 3
                        && pairs.len() == 2
                        && cons.is_empty()
                    {
                        let mut trial = next;
                        let mut accepted = false;
                        for _ in 0..HALVINGS {
                            for (x, &q) in trial.iter_mut().zip(qs.iter()) {
                                *x = q.lerp(*x, 0.5);
                            }
                            if trial.as_slice() == &*qs {
                                break;
                            }
                            if let Some(t) = eqs(&trial)
                                && norm(&t.0) < norm(&now.0)
                            {
                                qs.copy_from_slice(&trial);
                                now = t;
                                accepted = true;
                                break;
                            }
                        }
                        if accepted {
                            continue;
                        }
                    }
                    return (near && all).then_some(());
                }
            }
        }
        None
    }

    // The curves' systems.

    pub(super) fn sheets_of(&self, sys: Sys) -> Vec<usize> {
        match sys {
            Sys::Cross(a, b) => vec![a, b],
            Sys::On(s, _) => vec![s],
        }
    }

    fn eqs_of(sys: Sys) -> Eqs {
        match sys {
            Sys::Cross(..) => (vec![(0, 1)], vec![]),
            Sys::On(_, c) => (vec![], vec![(0, c)]),
        }
    }

    /// The point of `sys`, with `more` conditions, that Newton's method reaches from `q`.
    pub(super) fn onto(&self, sys: Sys, q: [Vec2; 2], more: &[(usize, Con)]) -> Option<Node> {
        if more.is_empty()
            && let Sys::On(s, c) = sys
            && matches!(self.sheets[s].map, SheetMap::Edge { .. })
        {
            let at = match c {
                Con::Tau(t) => Some(Vec2::new(t, q[0].y)),
                Con::Par(v) => Some(Vec2::new(q[0].x, v)),
                _ => None,
            };
            if let Some(at) = at {
                return self.node(sys, [at; 2]);
            }
        }
        let sheets = self.sheets_of(sys);
        let (pairs, mut cons) = Self::eqs_of(sys);
        cons.extend_from_slice(more);
        let mut qs = q[..sheets.len()].to_vec();
        self.solve(&sheets, &mut qs, &pairs, &cons)?;
        self.node(sys, [qs[0], *qs.last()?])
    }

    pub(super) fn node(&self, sys: Sys, q: [Vec2; 2]) -> Option<Node> {
        let s = self.sheets_of(sys)[0];
        Some(Node {
            q,
            p: self.sheets[s].point(q[0])?,
        })
    }

    /// The curve's way at `z`, a unit of length in space, as rates of its sheets' parameters and
    /// in space. It has none where its sheets are tangent, nor at a cusp, where its parameters run on
    /// but the point they lead to stands still, as an involute's does on its circle: what each of a
    /// sheet's two parameters makes of the way there takes the other's away, to rounding. A curve is
    /// not followed out of either, but comes to it from its other end.
    pub(super) fn tangent(&self, sys: Sys, z: &Node) -> Option<([Vec2; 2], Vec3)> {
        let (r, x, most) = match sys {
            Sys::Cross(a, b) => {
                let (_, m, [(_, au, av), (_, bu, bv)]) = self.meeting((a, b), (z.q[0], z.q[1]))?;
                let c = |i: usize| Vec3::from_array(m.map(|row| row[i]));
                let det = |i: usize, j: usize, k: usize| c(i).dot(c(j).cross(c(k)));
                let r = [
                    Vec2::new(det(1, 2, 3), -det(0, 2, 3)),
                    Vec2::new(det(0, 1, 3), -det(0, 1, 2)),
                ];
                let (x, y) = (au * r[0].x, av * r[0].y);
                // The point goes the same way on either sheet: on one that is folded there, whose two
                // slopes run one way, by what rounding leaves of steps that undo each other.
                let other = (bu * r[1].x).norm() + (bv * r[1].y).norm();
                (r, x + y, (x.norm() + y.norm()).max(other))
            }
            Sys::On(s, c) => {
                let (_, u, v) = self.sheets[s].d1(z.q[0])?;
                let (_, g) = self.con(s, z.q[0], c)?;
                let r = Vec2::new(-g.y, g.x);
                let (x, y) = (u * r.x, v * r.y);
                ([r, r], x + y, x.norm() + y.norm())
            }
        };
        let l = x.norm();
        (l > tol::ANGULAR * most && l.is_finite()).then(|| (r.map(|r| r * (1.0 / l)), x / l))
    }

    pub(super) fn contacts(&self, sys: Sys, z: &Node) -> Option<Vec<Contact>> {
        self.sheets_of(sys)
            .iter()
            .zip(z.q)
            .map(|(&s, q)| {
                self.sheets[s]
                    .generator(q)
                    .map(|(tau, y)| self.slid_contact(sys, y).unwrap_or(Contact { tau, y }))
            })
            .collect()
    }

    /// Of a grazing sheet of a face whose rate is a product ([`FaceRec::apart`]) on both sides of where its
    /// curves cross, which factor is zero on it, as [`Con::Part`] says.
    fn factor(&self, s: usize) -> Option<bool> {
        let SheetMap::Graze { form, .. } = &self.sheets[s].map else {
            return None;
        };
        self.face_of(s)
            .filter(|&f| self.faces[f].apart && self.faces[f].beside.is_none())?;
        match form {
            ClosedForm::Circle | ClosedForm::Parallel { .. } => Some(false),
            ClosedForm::Ruling { .. } | ClosedForm::Meridian { .. } => Some(true),
            _ => None,
        }
    }

    /// The borders of sheet `s` that a curve on it may run into: each with the sign its value
    /// has where the sheet may bound the swept solid, zero where the two sides are told by what
    /// the other rates are there.
    fn borders(&self, s: usize) -> Vec<(Con, f64)> {
        let sh = &self.sheets[s];
        let ends = [(Con::Tau(0.0), 1.0), (Con::Tau(1.0), -1.0)];
        let mut out = Vec::new();
        match &sh.map {
            // What a held face covers ends where its edges' own curves run.
            SheetMap::Cap { .. } if self.held_face(s).is_some() => {}
            SheetMap::Cap { tau, .. } => {
                let f = self.face_of(s).unwrap();
                if self.faces[f].apart {
                    out.extend(self.grazing(f).into_iter().map(|c| (c, 0.0)));
                } else {
                    out.push((Con::Rate(f), self.leaves(f, *tau)));
                }
                out.extend(self.faces[f].edges.iter().map(|&e| (Con::Side(e), 0.0)));
            }
            SheetMap::Graze { .. } => {
                let f = self.face_of(s).unwrap();
                out.extend(ends);
                if let Some(v) = self.ridge(s) {
                    out.push((Con::Par(v), (sh.lo.y + sh.hi.y - 2.0 * v).signum()));
                }
                out.push((Con::Bend(f), 1.0));
                if let Some(rulings) = self.factor(s) {
                    // What [`Con::Bend`] reads is a product too, of the other factor and of how the
                    // sheet's own changes: each is zero by itself, where they are soon after each other.
                    out.extend([(Con::Part(f, !rulings), 0.0), (Con::Way(f, rulings), 0.0)]);
                }
                out.extend(self.cuts(s));
                out.extend(self.faces[f].still.map(|t| (Con::Tau(t), 0.0)));
                out.extend(self.faces[f].edges.iter().map(|&e| (Con::Side(e), 0.0)));
            }
            SheetMap::Edge { .. } => {
                let k = self.edge_of(s).unwrap();
                let e = &self.edges[k];
                out.extend(ends);
                if !e.closed {
                    out.extend([(Con::Par(e.range.0), 1.0), (Con::Par(e.range.1), -1.0)]);
                }
                // Along a smooth edge its faces' rates are one, but beside a held face.
                let one = (e.side.is_some() || self.shared_latitude(k))
                    && !e.faces.iter().any(|&f| self.faces[f].held);
                let n = if one { 1 } else { 2 };
                let moved = e.faces[..n].iter().filter(|&&f| !self.faces[f].held);
                out.extend(moved.flat_map(|&f| self.trim_rates(k, f)).map(|c| (c, 0.0)));
                let stills = e.faces.iter().filter_map(|&f| self.faces[f].still);
                out.extend(stills.map(|t| (Con::Tau(t), 0.0)));
            }
        }
        out
    }

    /// Bounds of each member in the common phase and axial parameter.
    fn domain_of_strip(&self, s: usize) -> (Vec2, Vec2) {
        let sh = &self.sheets[s];
        let [a, b] = [sh.lo, sh.hi].map(|q| self.in_home(s, q));
        (Vec2::new(a.x, a.y.min(b.y)), Vec2::new(b.x, a.y.max(b.y)))
    }

    fn mates(&self, s: usize) -> impl Iterator<Item = usize> + '_ {
        let h = self.home(s);
        self.members
            .get(&h)
            .into_iter()
            .flatten()
            .copied()
            .filter(move |&m| m != s)
    }

    // Relative to s, the same finite neighbour may overlap a
    // second time, one full turn away and one pitch lower.
    fn copies(&self, s: usize) -> impl Iterator<Item = (usize, Vec2)> + '_ {
        self.mates(s).flat_map(move |b| {
            std::iter::once((b, Vec2::ZERO)).chain(self.extra.get(&s).map(|&d| (b, d)))
        })
    }

    /// A sweep of a vertex is named by any one of its incident edges.
    /// Return the phase and label of each mate along this rim.
    fn rims(&self, s: usize, on: Con) -> Vec<(usize, usize, f64, Vec2)> {
        if self.members.is_empty() {
            return Vec::new();
        }
        let Some(v) = self.corner_at(s, on) else {
            return Vec::new();
        };
        let mut rims = Vec::new();
        for &e in &self.verts[v].edges {
            let Some(a) = self.edge_sheet(e) else {
                continue;
            };
            let edge = &self.edges[e];
            let t = if edge.verts[0] == v {
                edge.range.0
            } else {
                edge.range.1
            };
            let y = self.in_home(a, Vec2::new(0.0, t)).y;
            for (b, d) in self.copies(a) {
                let (lo, hi) = self.domain_of_strip(b);
                if lo.y + d.y <= y && y <= hi.y + d.y {
                    rims.push((a, b, y, d));
                }
            }
        }
        rims
    }

    /// The borders a curve may run into, each with the index of its sheet.
    fn borders_of(&self, sys: Sys) -> Vec<(usize, Con, f64)> {
        if let Sys::Cross(a, b) = sys
            && let Some((cap, f, _)) = self.plane_pair(a, b)
        {
            return [a, b]
                .into_iter()
                .enumerate()
                .flat_map(|(i, s)| {
                    self.borders(s).into_iter().filter_map(move |(c, w)| {
                        // The cap parallel is an equation of this branch, and
                        // the plane's axial velocity is identically zero.
                        if i == cap && c == Con::Part(f, false)
                            || i != cap && c == Con::Way(f, false)
                        {
                            None
                        } else {
                            Some((i, c, w))
                        }
                    })
                })
                .collect();
        }

        match sys {
            Sys::Cross(a, b) => [a, b]
                .into_iter()
                .enumerate()
                .flat_map(|(i, s)| self.borders(s).into_iter().map(move |(c, w)| (i, c, w)))
                .collect(),
            Sys::On(s, on) => {
                let mut out: Vec<_> = self
                    .borders(s)
                    .into_iter()
                    // Neither another instant nor another place along the edge.
                    .filter(|(c, _)| match on {
                        Con::Tau(_) | Con::CapBranch(..) => !matches!(c, Con::Tau(_)),
                        // On a sharp tip's trajectory under a steady
                        // twist the body point and twist are constant.
                        // Neither factor can change there; at the tip
                        // the ruling's longitude is undefined.
                        Con::Par(v)
                            if self.ridge(s) == Some(v) && self.carve.motion.steady().is_some() =>
                        {
                            !matches!(c, Con::Par(_) | Con::Way(..) | Con::Part(..))
                        }
                        // A fixed material endpoint under a steady
                        // twist cannot cross a normal-rate zero.
                        Con::Par(_)
                            if self.edge_of(s).is_some()
                                && self.carve.motion.steady().is_some() =>
                        {
                            !matches!(c, Con::Par(_) | Con::Rate(_))
                        }
                        Con::Par(_) => !matches!(c, Con::Par(_)),
                        // On a reflected rim the two adjacent rates
                        // vanish together at a fixed rim parameter.
                        // Its orbit cannot cross the other rate.
                        Con::Rate(_) | Con::Part(..) if self.zone_axis(s).is_some() => {
                            !matches!(c, Con::Rate(_) | Con::Part(..))
                        }
                        _ => *c != on,
                    })
                    .map(|(c, w)| (0, c, w))
                    .collect();
                match on {
                    Con::CapBranch(end, circle) => out.push((0, Con::CapBranch(end, !circle), 0.)),
                    Con::Tau(_) if self.edge_of(s).is_some() || self.mates(s).next().is_some() => {
                        let (_, shift, scale) = self.charts[s].unwrap_or((s, Vec2::ZERO, 1.0));
                        for (b, d) in self.copies(s) {
                            let (lo, hi) = self.domain_of_strip(b);
                            for y in [lo.y, hi.y] {
                                let v = (y + d.y - shift.y) / scale;
                                if v > self.sheets[s].lo.y && v < self.sheets[s].hi.y {
                                    out.push((0, Con::Par(v), 0.0));
                                }
                            }
                        }
                    }
                    Con::Rate(f) | Con::Part(f, _) if self.edge_of(s).is_some() => {
                        let k = self.edge_of(s).unwrap();
                        let e = &self.edges[k];
                        for &g in e.faces.iter().filter(|_| !self.members.is_empty()) {
                            for a in self.grazes(g) {
                                for b in self.mates(a) {
                                    let start = self.domain_of_strip(a).0.x;
                                    let (lo, hi) = self.domain_of_strip(b);
                                    for t in [lo.x - start, hi.x - start] {
                                        if t > 0. && t < 1. {
                                            out.push((0, Con::Tau(t), 0.));
                                        }
                                    }
                                }
                            }
                        }
                        // Another of a face's grazing sheets goes on from each side of one's part.
                        let shared = self.shared_latitude(k);
                        for f in e
                            .faces
                            .into_iter()
                            .filter(|&g| g == f || e.side.is_some() || shared)
                        {
                            let cuts = self.at.face_sheets[f]
                                .iter()
                                .flat_map(|&s| self.own_cuts(s));
                            out.extend(cuts.map(|c| (0, c, 0.0)));
                        }
                        if shared || (e.side.is_some() && self.eased(k).is_none()) {
                            // Both faces' grazing sheets run from it.
                            out.extend(e.faces.map(|f| (0, Con::Bend(f), 1.0)));
                        } else {
                            out.push((0, Con::Bend(f), 1.0));
                        }
                    }
                    // From where the motion takes the edge's one end from to where it takes the other.
                    Con::Side(e) => {
                        if let Some((lo, hi, along_u)) = self.slides(s, e) {
                            let at = |x| if along_u { Con::Tau(x) } else { Con::Par(x) };
                            out.extend([(0, at(lo), 1.0), (0, at(hi), -1.0)]);
                        }
                    }
                    Con::Par(_) if self.edge_of(s).is_some() => {
                        for (a, b, _, d) in self.rims(s, on) {
                            let start = self.domain_of_strip(a).0.x;
                            let (lo, hi) = self.domain_of_strip(b);
                            for t in [lo.x + d.x - start, hi.x + d.x - start] {
                                if t > 0.0 && t < 1.0 {
                                    out.push((0, Con::Tau(t), 0.0));
                                }
                            }
                        }
                        for e in &self.verts[self.corner_at(s, on).unwrap()].edges {
                            for f in self.edges[*e].faces {
                                for c in self.trim_rates(*e, f) {
                                    if !self.faces[f].held && !out.iter().any(|o| o.1 == c) {
                                        out.push((0, c, 0.0));
                                    }
                                }
                                if let Some(t) = self.faces[f].still
                                    && !out.iter().any(|o| o.1 == Con::Tau(t))
                                {
                                    out.push((0, Con::Tau(t), 0.0));
                                }
                            }
                        }
                    }
                    _ => {}
                }
                out
            }
        }
    }

    /// Over which parameters of the sheet `s` of a continued face its edge `e` slides along itself,
    /// from least to greatest, and whether those are along u.
    fn slides(&self, s: usize, e: usize) -> Option<(f64, f64, bool)> {
        let flow = self.faces[self.held_face(s)?].flow?;
        let ends = (self.slid_with(e)?.iter()).flat_map(|&e| self.edges[e].verts);
        let ends: Option<Vec<f64>> = ends.map(|v| self.along_flow(s, self.verts[v].p)).collect();
        let ends = ends?.into_iter();
        let lo = ends.clone().fold(f64::INFINITY, f64::min);
        let hi = ends.fold(f64::NEG_INFINITY, f64::max);
        let ahead = flow.ahead;
        Some((lo + ahead.min(0.0), hi + ahead.max(0.0), flow.along_u))
    }

    /// The edges that slide along themselves with `e`, `e` among them ([`Net::slid`]).
    fn slid_with(&self, e: usize) -> Option<&[usize]> {
        (self.slid.iter())
            .find(|own| own.contains(&e))
            .map(|own| &own[..])
    }

    /// The body point `y`'s parameter along the flow on the sheet `s` of a continued face.
    fn along_flow(&self, s: usize, y: Point3) -> Option<f64> {
        let flow = self.faces[self.held_face(s)?].flow?;
        let q = self.inverse(s, 0.0, y, None)?;
        Some(if flow.along_u { q.x } else { q.y })
    }

    /// The edge that slides along itself on the curve of `sys`, and the body's contact with the
    /// curve's point `y`, given as the body stands at the start: at an end of the motion, or as an
    /// end of the edge passes.
    fn slid_contact(&self, sys: Sys, y: Point3) -> Option<Contact> {
        let Sys::On(s, Con::Side(e)) = sys else {
            return None;
        };
        let ahead = self.faces[self.held_face(s)?].flow?.ahead;
        let at = self.along_flow(s, y)?;
        let own = self.slid_with(e)?;
        let passed = own.iter().flat_map(|&e| self.edges[e].verts).map(|v| {
            let end = self.along_flow(s, self.verts[v].p);
            end.map_or(0.0, |end| ((at - end) / ahead).clamp(0.0, 1.0))
        });
        let p = self.carve.pose(0.0).point(y);
        let on = |tau: f64| {
            let y = self.carve.pose(tau).inverse().point(p);
            (own.iter().any(|&e| self.on_edge(e, y))).then_some(Contact { tau, y })
        };
        [0.0, 1.0].into_iter().chain(passed).find_map(on)
    }

    /// The body's corner at which the edge sheet `s` meets `con`.
    pub(super) fn corner_at(&self, s: usize, con: Con) -> Option<usize> {
        let e = &self.edges[self.edge_of(s)?];
        match con {
            Con::Par(t) => Some(e.verts[usize::from(t == e.range.1)]),
            _ => None,
        }
    }

    /// Whether the sheet `s` may bound the swept solid about `q` by its own contact alone, for
    /// `q` clear of its borders: an edge's sheet where its faces' rates differ in sign, a cap
    /// where the motion leaves the face, a grazing sheet where the path bends out, each on its
    /// own face or edge.
    pub(super) fn local(&self, s: usize, q: Vec2) -> bool {
        let sh = &self.sheets[s];
        let Some((tau, y)) = sh.generator(q) else {
            return false;
        };
        match &sh.map {
            // The face passes the place at some instant: whether it does is told by the reach.
            SheetMap::Cap { .. } if self.held_face(s).is_some() => true,
            SheetMap::Cap { tau, .. } if self.cycle.is_some() && (*tau == 0. || *tau == 1.) => {
                false
            }
            SheetMap::Cap { tau: end, .. } => {
                let Some(f) = self.face_of(s) else {
                    return false;
                };
                let r = match self.faces[f].still {
                    Some(_) => self.con(s, q, Con::Rate(f)).map_or(0.0, |r| r.0),
                    None => self.rate(f, *end, y),
                };
                r * self.leaves(f, *end) > 0.0 && self.on_face(f, y)
            }
            SheetMap::Graze { .. } => {
                let f = self.face_of(s).unwrap();
                (0.0..=1.0).contains(&tau)
                    && self.on_face(f, y)
                    && self.past(s, tau, y, None) == 0.0
                    && self.con(s, q, Con::Bend(f)).is_some_and(|b| b.0 > 0.0)
            }
            SheetMap::Edge { .. } => {
                let k = self.edge_of(s).unwrap();
                let e = &self.edges[k];
                let [a, b] = e.faces.map(|f| self.rate(f, tau, y));
                self.sweeps(k)
                    && (0.0..=1.0).contains(&tau)
                    && (e.closed || (q.y >= e.range.0 && q.y <= e.range.1))
                    && a * b < 0.0
                    && self.zone_axis(s).is_none_or(|axis| {
                        e.curve.d1(q.y).1.dot(axis) > 0.
                            || self
                                .partial_zone(s)
                                .is_some_and(|zone| zone.reflect(q).x < 0.)
                    })
            }
        }
    }

    /// A region is drawn in the home chart, whose finite strip need
    /// not cover it all. A mate must own the place in its own finite
    /// parameters and carry it to the same point on the wall.
    pub(super) fn region_point(&self, home: usize, q: Vec2) -> Option<Point3> {
        let p = self.sheets[home].point(q)?;
        if let Some(h) = self.angular_strip(home) {
            // At this longitude consecutive lifts differ by one pitch.
            // Each finite strip is shorter, so only the lift nearest
            // its mid-height can own the point. Verify it in space.
            let sh = &self.sheets[h];
            let crate::sweep::Motion::Screw { screw, from, to } = sh.motion else {
                return None;
            };
            let SheetMap::Edge {
                curve: Curve::Line(line),
            } = &sh.map
            else {
                return None;
            };
            let axis = screw.axis.unit()?;
            let rise = screw.rise * (to - from);
            let t = q.x / (screw.sign * (to - from));
            let v = (q.y - (line.origin - screw.origin).dot(axis) - rise * t) / line.dir.dot(axis);
            let period = *self.extra.get(&h)?;
            return self.members.get(&h)?.iter().find_map(|&m| {
                let (lo, hi) = self.domain_of_strip(m);
                let turns = (((lo.y + hi.y) * 0.5 - v) / period.y).round();
                let (_, shift, scale) = self.charts[m].unwrap_or((m, Vec2::ZERO, 1.));
                let at = Vec2::new(t, v) + period * turns - shift;
                let at = Vec2::new(at.x, at.y / scale);
                (self.local(m, at) && self.sheets[m].point(at)?.dist(p) <= tol::LINEAR).then_some(p)
            });
        }
        if self.local(home, q) {
            return Some(p);
        }
        // The increasing half's longitude may precede its first
        // instant. Recover the actual contact on the reflected half.
        if q.x < 0.
            && let Some(zone) = self.partial_zone(home)
        {
            let reflected = zone.reflect(q);
            return (self.local(home, reflected)
                && self.sheets[home].point(reflected)?.dist(p) <= tol::LINEAR)
                .then_some(p);
        }
        self.mates(home).find_map(|m| {
            let (_, shift, scale) = self.charts[m]?;
            let at = Vec2::new(q.x - shift.x, (q.y - shift.y) / scale);
            (self.local(m, at) && self.sheets[m].point(at)?.dist(p) <= tol::LINEAR).then_some(p)
        })
    }

    // On a cylinder parallel to a turn axis k, the normal rate
    // per radian is n · (k × arm), arm from the axis to the
    // cylinder centre. On a radial plane through the turn axis
    // it vanishes along the whole ruling. Read its inward derivative
    // there when the plane and barrel supply opposite cap ends.
    fn trim_ruling(&self, f: usize, e: usize) -> Option<f64> {
        let edge = &self.edges[e];
        let (
            Curve::Line(l),
            Surface::Cylinder(c),
            crate::sweep::Motion::Turn {
                axis,
                origin,
                from,
                to,
            },
        ) = (&edge.curve, &self.faces[f].surface, self.carve.motion)
        else {
            return None;
        };
        let g = self.other(e, f);
        let Surface::Plane(p) = &self.faces[g].surface else {
            return None;
        };
        let arm = c.frame.origin - *origin;
        let across = axis.cross(arm);
        let n = p.frame.z;
        let in_plane = |v: Vec3| zero_products(&[(n.x, v.x), (n.y, v.y), (n.z, v.z)]);
        if !edge.convex
            || edge.side.is_some()
            || axis.cross(c.frame.z) != Vec3::ZERO
            || axis.cross(l.dir) != Vec3::ZERO
            || ![*axis, arm, p.frame.origin - *origin]
                .into_iter()
                .all(in_plane)
        {
            return None;
        }
        // The plane contains both axes, so it cuts the cylinder
        // in two grazing rulings. A line through a rim endpoint
        // can inherit the rounding of sin(π). Its separation from
        // the nearer ruling is constant over the entire trim.
        let y = if in_plane(l.origin - *origin) {
            l.origin
        } else {
            let radial = n.cross(c.frame.z).unit()?;
            let v = l.origin - c.frame.origin;
            let side = v.dot(radial).signum();
            let y = c.frame.origin + c.frame.z * v.dot(c.frame.z) + radial * (side * c.radius);
            if l.origin.dist(y) > super::super::grazing::FIT {
                return None;
            }
            y
        };
        let d = self.into(f, e, y).dot(across) * self.faces[f].out * (to - from);
        (d * self.rate(g, 0., y) < 0.).then_some(d)
    }

    /// A plane's normal rate is affine. If it vanishes on a straight
    /// trim, its inward derivative gives the sign just inside the face.
    fn trim_rate(&self, f: usize, e: usize, y: Point3) -> Option<f64> {
        if let Some(d) = self.trim_ruling(f, e) {
            return Some(d);
        }
        let edge = &self.edges[e];
        if !edge.convex
            || edge.side.is_some()
            || !matches!(self.faces[f].surface, Surface::Plane(_))
        {
            return None;
        }
        let Curve::Line(line) = &edge.curve else {
            return None;
        };
        let twist = self.carve.motion.steady()?;
        let n = self.normal(f, y);
        if n.dot(twist.omega.cross(line.dir)) != 0. || n.dot(twist.at(line.origin)) != 0. {
            return None;
        }
        let d = n.dot(twist.omega.cross(self.into(f, e, y)));
        (d != 0.).then_some(d)
    }

    // In a transverse slide of a whole ring, each section normal to
    // its axis is an annulus. At a meridian contact the squared radial
    // distance is minimal along the slide. At a distinct cap time it
    // is strictly larger. If both contacts lie on the annulus boundary,
    // the intermediate radii are strictly inside. Equal times already
    // have their own border on the grazing sheet.
    fn buried_meridian(&self, a: usize, b: usize) -> bool {
        let crate::sweep::Motion::Slide(d) = self.carve.motion else {
            return false;
        };
        let [face] = self.faces.as_slice() else {
            return false;
        };
        let Surface::Torus(t) = &face.surface else {
            return false;
        };
        face.edges.is_empty()
            && face.out > 0.
            && t.major > t.minor
            && d.norm() > tol::LINEAR
            && zero_products(&[(t.frame.z.x, d.x), (t.frame.z.y, d.y), (t.frame.z.z, d.z)])
            && [(a, b), (b, a)].into_iter().any(|(cap, graze)| {
                matches!(
                    self.sheets[cap].map,
                    SheetMap::Cap {
                        surface: Surface::Torus(_),
                        ..
                    }
                ) && matches!(
                    self.sheets[graze].map,
                    SheetMap::Graze {
                        form: ClosedForm::Meridian { .. },
                        ..
                    }
                )
            })
    }

    /// The sheets either side of a curve that runs along a border, at one of its points, by the
    /// body's rates there: two, or it bounds nothing.
    pub(super) fn flanks(&self, sys: Sys, z: &Node) -> Option<Vec<usize>> {
        let (s, on) = match sys {
            Sys::Cross(a, b) => {
                if self.buried_meridian(a, b) {
                    return None;
                }
                return (self.local(a, z.q[0]) && self.local(b, z.q[1])).then(|| vec![a, b]);
            }
            Sys::On(s, on) => (s, on),
        };
        let (tau, y) = self.sheets[s].generator(z.q[0])?;
        let mut out = Vec::new();
        if let Con::Side(e) = on {
            // An edge that slides along itself, between the two faces that do.
            self.slid_contact(sys, y)?;
            let g = self.other(e, self.held_face(s)?);
            return Some(vec![s, self.cap_sheet(g, 0.0)?]);
        }
        let covered = |a: usize, q: Vec2| {
            let at = self.in_home(a, q);
            self.copies(a).any(|(b, d)| {
                let at = at - d;
                let (lo, hi) = self.domain_of_strip(b);
                lo.x < at.x && at.x < hi.x && lo.y < at.y && at.y < hi.y
            })
        };
        match on {
            Con::Tau(_) | Con::CapBranch(..) if covered(s, z.q[0]) => return None,
            Con::Tau(end) | Con::CapBranch(end, _) => match (self.edge_of(s), self.face_of(s)) {
                (Some(e), _) => {
                    let ed = &self.edges[e];
                    if !ed.closed && (z.q[0].y < ed.range.0 || z.q[0].y > ed.range.1) {
                        return None;
                    }
                    if self.cycle.is_some() && (end == 0. || end == 1.) {
                        // Only the two time strips meet at a closed seam.
                        if end != 0. || !self.local(s, z.q[0]) {
                            return None;
                        }
                        let mate = self.cycle_strip(e, end, z.p)?;
                        let q = self.across_cycle(mate, z.p, end, None)?;
                        return self.local(mate, q).then_some(vec![s, mate]);
                    }
                    if (end == 0. || end == 1.) && self.stood(e, end).is_some() {
                        // On the one available side of the cap, the sign
                        // of a vanishing rate is the sign of the divided
                        // rate times the inward direction of time.
                        let mut signs = [0.; 2];
                        for (i, f) in ed.faces.into_iter().enumerate() {
                            if self.faces[f].held {
                                out.push(self.cap_sheet(f, end)?);
                                continue;
                            }
                            signs[i] = if self.faces[f].still == Some(end) {
                                self.con(s, z.q[0], Con::Rate(f))?.0 * (1. - 2. * end)
                            } else {
                                self.rate(f, end, y)
                            };
                            if (1. - 2. * end) * signs[i] < 0. {
                                out.push(self.cap_sheet(f, end)?)
                            }
                        }
                        if ed.convex && signs[0] * signs[1] < 0. {
                            out.push(s)
                        }
                        return (out.len() == 2).then_some(out);
                    }
                    if let Some(f) = self.stood(e, end) {
                        // The rate over `f` changes sign there, so the edge sweeps on one side.
                        let g = self.other(e, f);
                        let left = self.con(s, z.q[0], Con::Rate(f))?.0 * self.leaves(f, end) > 0.0;
                        let beside = if self.faces[g].held {
                            self.cap_sheet(g, end)?
                        } else {
                            s
                        };
                        return (left && ed.convex && self.rate(g, end, y) != 0.0
                            || left && self.faces[g].held)
                            .then_some(vec![self.cap_sheet(f, end)?, beside]);
                    }
                    if let Some(h) = self.held_by(e) {
                        let g = self.other(e, h);
                        let r = match self.eased(e) {
                            Some(_) => self.con(s, z.q[0], Con::Rate(g))?.0,
                            None => self.rate(g, end, y),
                        };
                        if !self.faces[g].held && r != 0.0 && (end == 0.0) == (r < 0.0) {
                            out.extend([self.cap_sheet(g, end)?, self.cap_sheet(h, end)?]);
                        }
                        return (out.len() == 2).then_some(out);
                    }
                    if ed.faces.iter().any(|&f| self.trim_ruling(f, e).is_some()) {
                        return None;
                    }
                    let r = ed.faces.map(|f| self.rate(f, end, y));
                    if let Some(zone) = self.partial_zone(s)
                        && zone.forward(z.q[0]) != (end == 1.)
                    {
                        return None;
                    }
                    for (f, r) in ed.faces.into_iter().zip(r) {
                        let r = if r == 0. {
                            self.trim_rate(f, e, y).unwrap_or(r)
                        } else {
                            r
                        };
                        if (end == 0.0) == (r < 0.0) {
                            out.push(self.cap_sheet(f, end)?);
                        }
                    }
                    if ed.convex && r[0] * r[1] < 0.0 && !self.shared_latitude(e) {
                        out.push(s);
                    }
                }
                (_, Some(f))
                    if self.on_face(f, y)
                        && self.faces[f].still != Some(end)
                        && self.past(s, tau, y, None) == 0.0
                        && self.con(s, z.q[0], Con::Bend(f))?.0 > 0.0 =>
                {
                    if let Some(map) = &self.cycle
                        && (end == 0. || end == 1.)
                    {
                        let g = if end == 0. {
                            map[f]
                        } else {
                            map.iter().position(|&j| j == f)?
                        };
                        let x = self.carve.pose(1. - end).inverse().point(z.p);
                        let partner = self.graze_at(g, 1. - end, x, tol::LINEAR, None)?;
                        if partner == s && end != 0. {
                            return None;
                        }
                        return Some(vec![partner, s]);
                    }
                    // If this face leaves the cap immediately inside the
                    // trim, the other face must supply the cap there.
                    let mut owner = f;
                    for &e in &self.faces[f].edges {
                        if let Some(d) = self.trim_rate(f, e, y)
                            && self.on_edge(e, y)
                            && (1. - 2. * end) * d > 0.
                        {
                            let g = self.other(e, f);
                            if (1. - 2. * end) * self.rate(g, end, y) >= 0. {
                                return None;
                            }
                            owner = g;
                            break;
                        }
                    }
                    out.extend([self.cap_sheet(owner, end)?, s]);
                }
                _ => {}
            },
            Con::Rate(f) | Con::Part(f, _) => {
                let ed = &self.edges[self.edge_of(s)?];
                let held = ed.closed || (z.q[0].y >= ed.range.0 && z.q[0].y <= ed.range.1);
                if let Some((plane, wall)) = self.zone_border(s)
                    && !self.shared_latitude(self.edge_of(s)?)
                {
                    // The two normal rates vanish on the same latitude.
                    // Trace that border once, using the curved face's rate.
                    if !held || !(0.0..=1.0).contains(&tau) || f != wall {
                        return None;
                    }
                    // At the extremum both rates vanish. On either
                    // side they change in opposite senses iff the
                    // inverse orbit bends out of one face and into
                    // the other. Only then does the rim supply a
                    // flank. Taper can reverse which face is left.
                    let p = self.con(s, z.q[0], Con::Bend(plane))?.0;
                    let w = self.con(s, z.q[0], Con::Bend(wall))?.0;
                    let graze = |g| self.graze_at(g, tau, y, tol::LINEAR, None);
                    let pair = if p > 0. && w > 0. {
                        vec![graze(plane)?, graze(wall)?]
                    } else if p < 0. && w > 0. {
                        vec![s, graze(wall)?]
                    } else if p > 0. && w < 0. {
                        vec![s, graze(plane)?]
                    } else {
                        return None;
                    };
                    return Some(pair);
                }
                if self.shared_latitude(self.edge_of(s)?)
                    || (ed.side.is_some() && self.eased(self.edge_of(s)?).is_none())
                {
                    // The point's path touches the one face on its way in and the other on its way
                    // out, and must bend away from both.
                    for g in ed.faces {
                        if held
                            && (0.0..=1.0).contains(&tau)
                            && self.con(s, z.q[0], Con::Bend(g))?.0 > 0.0
                        {
                            let a = self.graze_at(g, tau, y, tol::LINEAR, None)?;
                            if self.mates(a).next().is_some()
                                && covered(a, self.inverse(a, tau, y, None)?)
                            {
                                return None;
                            }
                            out.push(a);
                        }
                    }
                } else if (ed.convex || self.held_by(self.edge_of(s)?).is_some())
                    && held
                    && (0.0..=1.0).contains(&tau)
                    && self.con(s, z.q[0], Con::Bend(f))?.0 > 0.0
                {
                    // On a circular rim ending on a grazing ruling,
                    // Par owns the ruling's orbit. The rate root can
                    // round just inside the rim. Bound the entire
                    // intervening arc and require the same generator.
                    if let Curve::Circle(c) = &ed.curve
                        && !ed.closed
                        && self.held_by(self.edge_of(s)?).is_some()
                    {
                        for (v, t) in ed.verts.into_iter().zip([ed.range.0, ed.range.1]) {
                            if (z.q[0].y - t).abs() * c.radius <= super::super::grazing::FIT
                                && self.verts[v].edges.iter().any(|&e| {
                                    self.edges[e].faces.contains(&f)
                                        && self.trim_ruling(f, e).is_some()
                                })
                                && let Some(g) = self.graze_at(f, tau, y, tol::LINEAR, None)
                                && self.graze_at(f, tau, self.verts[v].p, tol::LINEAR, None)
                                    == Some(g)
                            {
                                return None;
                            }
                        }
                    }
                    let s = match self.held_by(self.edge_of(s)?) {
                        Some(h) => self.cap_sheet(h, 0.0)?,
                        None => s,
                    };
                    out.extend([s, self.graze_at(f, tau, y, tol::LINEAR, None)?]);
                }
            }
            // Between two charts of one grazing set.
            Con::Cut(of, by, _) => {
                let f = self.face_of(s)?;
                if of != s
                    || !(0.0..=1.0).contains(&tau)
                    || !self.on_face(f, y)
                    || self.past(s, tau, y, Some(by)) > tol::ANGULAR
                    || self.con(s, z.q[0], Con::Bend(f))?.0 <= 0.0
                {
                    return None;
                }
                let other = if self.meets_itself(sys) {
                    s
                } else {
                    self.graze_at(f, tau, y, tol::LINEAR, Some(s))?
                };
                out.extend([s, other]);
            }
            Con::Par(v) if self.ridge(s) == Some(v) => {
                let f = self.face_of(s)?;
                if !(0.0..=1.0).contains(&tau) {
                    return None;
                }
                out.extend(self.grazes(f).filter(|&g| self.ridge(g) == Some(v)));
            }
            Con::Par(_) => {
                if !(0.0..=1.0).contains(&tau) {
                    return None;
                }
                for (a, b, y, d) in self.rims(s, on) {
                    let (own, _) = self.domain_of_strip(a);
                    let (lo, hi) = self.domain_of_strip(b);
                    let (lo, hi) = (lo + d, hi + d);
                    if lo.x < own.x + tau
                        && own.x + tau < hi.x
                        && ((y == own.y) != (y == lo.y)
                            || (lo.y < y && y < hi.y)
                            || (lo.x, b) < (own.x, a))
                    {
                        return None;
                    }
                }
                for &e in &self.verts[self.corner_at(s, on)?].edges {
                    let ed = &self.edges[e];
                    let [a, b] = ed.faces.map(|f| self.rate(f, tau, y));
                    if self.sweeps(e) && a * b < 0.0 {
                        out.push(self.edge_sheet(e)?);
                    }
                    // A radial trim is itself a grazing ruling.
                    // At the corner its endpoint runs between the
                    // held plane and the barrel's grazing sheet.
                    for f in ed.faces {
                        if self.trim_ruling(f, e).is_some()
                            && self.verts[self.corner_at(s, on)?]
                                .edges
                                .iter()
                                .any(|&i| self.held_by(i).is_some())
                            && self.con(s, z.q[0], Con::Bend(f))?.0 > 0.
                        {
                            out.push(self.graze_at(f, tau, y, tol::LINEAR, None)?);
                        }
                    }
                }
                if out.is_empty()
                    && let Some(g) = self.pole_graze(self.corner_at(s, on)?, tau, y)
                {
                    out.push(g);
                }
                // A corner of a held face bounds what the face covers on its path.
                if out.len() == 1 {
                    let mut at = self.verts[self.corner_at(s, on)?].edges.iter();
                    if let Some(h) = at.find_map(|&e| self.held_by(e)) {
                        out.push(self.cap_sheet(h, 0.0)?);
                    }
                }
            }
            _ => return None,
        }
        (out.len() == 2).then_some(out)
    }

    // The grazing great circle has a tangent perpendicular to
    // the sphere normal and centre velocity. It enters a convex
    // spherical corner iff one direction lies inside its tangent cone.
    fn pole_graze(&self, v: usize, tau: f64, y: Point3) -> Option<usize> {
        let edges = &self.verts[v].edges;
        let h = edges.iter().find_map(|&e| self.held_by(e))?;
        if !matches!(self.faces[h].surface, Surface::Plane(_))
            || !edges.iter().all(|&e| self.edges[e].side.is_some())
        {
            return None;
        }
        let tw = self.carve.motion.steady()?;
        for f in edges.iter().flat_map(|&e| self.edges[e].faces) {
            let Surface::Sphere(ball) = &self.faces[f].surface else {
                continue;
            };
            let n = self.normal(f, y);
            if self.faces[f].out < 0.
                || n.dot(self.normal(h, y)) <= 0.
                || n.cross(self.normal(h, y)).norm() > tol::ANGULAR
            {
                continue;
            }
            let d = n.cross(tw.at(ball.frame.origin)).unit()?;
            let sides: Vec<_> = edges
                .iter()
                .filter(|&&e| self.edges[e].faces.contains(&f))
                .map(|&e| self.into(f, e, y).unit().map(|a| a.dot(d)))
                .collect::<Option<Vec<_>>>()?;
            if sides.len() != 2
                || sides[0] * sides[1] <= 0.
                || sides.iter().any(|x| x.abs() <= tol::ANGULAR)
            {
                continue;
            }
            let g = self.graze_at(f, tau, y, crate::sweep::solid::grazing::FIT, None)?;
            return Some(g);
        }
        None
    }

    /// The grazing sheet of face `f` whose curve at `tau` passes within `within` of the body
    /// point `y`, the nearest.
    fn graze_at(
        &self,
        f: usize,
        tau: f64,
        y: Point3,
        within: f64,
        but: Option<usize>,
    ) -> Option<usize> {
        self.grazes(f)
            .filter(|&s| Some(s) != but && self.past(s, tau, y, None) <= tol::ANGULAR)
            .filter_map(|s| {
                let q = self.inverse(s, tau, y, None)?;
                Some((self.sheets[s].generator(q)?.1.dist(y), s))
            })
            .filter(|x| x.0 <= within)
            .min_by(|a, b| a.0.total_cmp(&b.0))
            .map(|x| x.1)
    }

    /// The smooth edges between the faces `f` and `g`.
    fn smooth_between(&self, f: usize, g: usize) -> impl Iterator<Item = usize> + '_ {
        (self.faces[f].edges.iter().copied())
            .filter(move |&e| self.edges[e].side.is_some() && self.other(e, f) == g)
    }

    fn ridge(&self, s: usize) -> Option<f64> {
        match self.sheets[s].map {
            SheetMap::Graze {
                form: ClosedForm::Across { .. } | ClosedForm::Ruling { .. },
                ..
            } => self.faces[self.face_of(s)?].ridge,
            _ => None,
        }
    }

    fn grazes(&self, f: usize) -> impl Iterator<Item = usize> + '_ {
        (self.at.face_sheets[f].iter().copied()).filter(move |&s| match self.sheets[s].map {
            SheetMap::Graze {
                form: ClosedForm::Circle,
                ..
            } => self.faces[f].beside.is_none(),
            SheetMap::Graze { .. } => !self.plane_ruling(f, s),
            _ => false,
        })
    }

    // Under a steady twist the ruling is fixed in body coordinates.
    // Its generator is affine in the axial parameter. If both ends
    // lie on a single straight smooth trim of a held plane, convexity
    // of the segment bounds the entire generator's distance to it.
    // The trim's own sweep then already belongs to the plane.
    fn plane_ruling(&self, f: usize, s: usize) -> bool {
        let sh = &self.sheets[s];
        if !matches!(
            sh.map,
            SheetMap::Graze {
                form: ClosedForm::Ruling { .. },
                surface: Surface::Cylinder(_),
                ..
            }
        ) || self.carve.motion.steady().is_none()
        {
            return false;
        }
        self.faces[f].edges.iter().any(|&e| {
            let edge = &self.edges[e];
            self.eased(e) == Some(f)
                && matches!(edge.curve, Curve::Line(_))
                && matches!(self.faces[self.other(e, f)].surface, Surface::Plane(_))
                && [sh.lo.y, sh.hi.y].into_iter().all(|v| {
                    sh.generator(Vec2::new(0., v)).is_some_and(|(_, y)| {
                        let t = edge.curve.project(y, edge.range.0, edge.range.1);
                        edge.curve.eval(t.clamp(edge.range.0, edge.range.1)).dist(y)
                            <= crate::sweep::solid::grazing::FIT
                    })
                })
        })
    }
    // Along a smooth trim the two normal rates are the same.
    // At a join to a held face one factor vanishes identically;
    // Rate reads the first inward derivative there (eased_con).
    // Keep the product factors separate on the cap itself.
    fn trim_rates(&self, e: usize, f: usize) -> Vec<Con> {
        if self.edges[e].side.is_some() || self.shared_latitude(e) {
            vec![Con::Rate(f)]
        } else {
            self.grazing(f)
        }
    }

    // The reach.

    /// Whether the body holds `p` deeper than `tol::LINEAR` at some instant, and the instant it is
    /// found to, by the method of Piyavskii and Shubert (see [`Carve::settle`]): a depth over it is
    /// found, or the bound between two instants read is brought under [`SAME`] everywhere. Between
    /// the two either answer may come: a bound asked under the very depth told apart would never
    /// be reached at a point just that deep, as a search for where a curve goes under ends on.
    pub(super) fn buried(&self, p: Point3) -> Result<Option<(f64, f64)>> {
        let next = if self.fixed_support(p) || self.slide_clear(p) {
            None
        } else {
            self.pruned_buried(p)?
        };

        Ok(next)
    }
    // Every turn about a line parallel to n preserves n·p, whatever the
    // line's offset. So does their composition. The maximum over the
    // vertices bounds the entire polyhedron, including concave faces.
    fn fixed_support(&self, p: Point3) -> bool {
        fn fixed(m: &crate::sweep::Motion, n: Vec3) -> bool {
            use crate::sweep::Motion;
            match m {
                Motion::Turn { axis, .. } => *axis == n || *axis == -n,
                Motion::Then(a, b) => fixed(a, n) && fixed(b, n),
                _ => false,
            }
        }
        self.supports
            .iter()
            .any(|&(n, top)| fixed(self.carve.motion, n) && n.dot(p) >= top)
    }
    fn support_clear(&self, p: Point3, start: f64, end: f64) -> bool {
        let Some(bounds) = self.carve.bounds.as_ref() else {
            return false;
        };
        if self.supports.is_empty() {
            return false;
        }
        let accel = bounds.of(2, p.norm());
        let at = |t| self.carve.pose(t).inverse().point(p);
        let mut todo = vec![(start, end, at(start), at(end))];
        'span: while let Some((a, b, u, v)) = todo.pop() {
            let error = accel * (b - a).powi(2) / 8.;
            let (mut lo, mut hi) = (0f64, 1f64);
            for &(n, top) in &self.supports {
                let limit = top + error - tol::LINEAR;
                let x = n.dot(u) - limit;
                let y = n.dot(v) - limit;
                if x > 0. && y > 0. {
                    continue 'span;
                }
                if x > 0. {
                    lo = lo.max(x / (x - y))
                }
                if y > 0. {
                    hi = hi.min(x / (x - y))
                }
                if lo > hi {
                    continue 'span;
                }
            }
            let m = (a + b) * 0.5;
            // Stop refining a chord at the clearance being tested.
            if error <= tol::LINEAR || !(a < m && m < b) {
                return false;
            }
            let w = at(m);
            if self
                .supports
                .iter()
                .all(|&(n, top)| n.dot(w) < top - tol::LINEAR)
            {
                return false;
            }
            if hi >= 0.5 {
                todo.push((m, b, w, v))
            }
            if lo <= 0.5 {
                todo.push((a, m, u, w))
            }
        }
        true
    }
    fn pruned_buried(&self, p: Point3) -> Result<Option<(f64, f64)>> {
        self.reaches.set(self.reaches.get() + 1);
        let (a, b) = self.carve.span;
        let (fa, fb) = (self.carve.depth(p, a), self.carve.depth(p, b));
        for (t, f) in [(a, fa), (b, fb)] {
            if f > tol::LINEAR {
                return Ok(Some((t, f)));
            }
        }
        let mut gaps = vec![(a, fa, b, fb)];
        let mut reads = 0;
        while let Some((x, fx, y, fy)) = gaps.pop() {
            let s = self.carve.speed_over(p, (x, y));
            if 0.5 * (fx + fy + s * (y - x)) <= SAME || self.rides(p, (x, y)) {
                continue;
            }
            if self.support_clear(p, x, y) {
                continue;
            }
            // What is left of the span on either side of what the faces clear. A point that moves less
            // than the tolerance in that is read instead.
            if let Some(Cleared { half, ends }) = self.cleared(p, (x, y), fx.max(fy), s) {
                let m = 0.5 * (x + y);
                let (a, b) = (m - half, m + half);
                if a > x {
                    gaps.push((x, fx, a, ends[0]));
                }
                if b < y {
                    gaps.push((b, ends[1], y, fy));
                }
                continue;
            }
            let m = (0.5 * (x + y) + (fy - fx) / (2.0 * s)).clamp(x, y);
            if !(m > x && m < y) {
                continue;
            }
            reads += 1;
            if reads > READS {
                return Err(unsupported("a reach not settled in the reads allowed"));
            }
            let fm = self.carve.depth(p, m);
            if fm > tol::LINEAR {
                return Ok(Some((m, fm)));
            }
            gaps.push((x, fx, m, fm));
            gaps.push((m, fm, y, fy));
        }
        Ok(None)
    }
    pub(super) fn prior_buried(&self, p: Point3) -> Result<Option<(f64, f64)>> {
        self.reaches.set(self.reaches.get() + 1);
        let (a, b) = self.carve.span;
        let (fa, fb) = (self.carve.depth(p, a), self.carve.depth(p, b));
        for (t, f) in [(a, fa), (b, fb)] {
            if f > tol::LINEAR {
                return Ok(Some((t, f)));
            }
        }
        let mut gaps = vec![(a, fa, b, fb)];
        let mut reads = 0;
        while let Some((x, fx, y, fy)) = gaps.pop() {
            let s = self.carve.speed_over(p, (x, y));
            if 0.5 * (fx + fy + s * (y - x)) <= SAME || self.rides(p, (x, y)) {
                continue;
            }
            // What is left of the span on either side of what the faces clear. A point that moves less
            // than the tolerance in that is read instead.
            if let Some(Cleared { half, ends }) = self.cleared(p, (x, y), fx.max(fy), s) {
                let m = 0.5 * (x + y);
                let (a, b) = (m - half, m + half);
                if a > x {
                    gaps.push((x, fx, a, ends[0]));
                }
                if b < y {
                    gaps.push((b, ends[1], y, fy));
                }
                continue;
            }
            let m = (0.5 * (x + y) + (fy - fx) / (2.0 * s)).clamp(x, y);
            if !(m > x && m < y) {
                continue;
            }
            reads += 1;
            if reads > READS {
                return Err(unsupported("a reach not settled in the reads allowed"));
            }
            let fm = self.carve.depth(p, m);
            if fm > tol::LINEAR {
                return Ok(Some((m, fm)));
            }
            gaps.push((x, fx, m, fm));
            gaps.push((m, fm, y, fy));
        }
        Ok(None)
    }

    /// Whether the edges that slide along themselves along one line pass `p` all the while from `x`
    /// to `y`: the body then holds it no deeper than [`SAME`]. What stands at `p` runs along the
    /// line as the motion does, less than once round ([`slid::continued`]) and never turning back,
    /// so where it lies on them at both it does between them.
    fn rides(&self, p: Point3, (x, y): (f64, f64)) -> bool {
        self.slid.iter().any(|own| {
            [x, y].into_iter().all(|t| {
                let b = self.carve.pose(t).inverse().point(p);
                own.iter().any(|&e| {
                    let ed = &self.edges[e];
                    let foot = ed.curve.project(b, ed.range.0, ed.range.1);
                    ed.curve.eval(foot).dist(b) <= SAME
                })
            })
        })
    }

    /// Whether the plane faces held in the surface of `h` are proved to cover the point `p` of it no
    /// farther in than [`SAME`] at any instant from `x` to `y`; `s` is the most its place `c` in the
    /// body's frame moves by there.
    ///
    /// As [`Net::clear`], by Taylor's formula to the second order: over half the span `ρ = s·h` the
    /// place stays in the ball of radius `ρ` about its middle, `d` from the nearest edge the faces
    /// end at. Where the ball of radius `t = d + 2ρ` holds that edge alone, a line or a circle of
    /// curvature `κ`, `κt ≤ ½`, how far in the point is is its distance to the edge's curve,
    /// signed, whose second derivative along its path is no more than `|c″| + s²·κ/(1 − κt)`.
    fn outside(&self, h: usize, p: Point3, (x, y): (f64, f64), s: f64) -> bool {
        let (m, half) = (0.5 * (x + y), 0.5 * (y - x));
        let rho = s * half;
        let (Some(second), Surface::Plane(_)) =
            (self.carve.bend_over(p, (x, y)), &self.faces[h].surface)
        else {
            return false;
        };
        if rho > self.side {
            return false;
        }
        let c = self.carve.pose(m).inverse().point(p);
        let home = self.faces[h].home;
        let rims = (self.faces.iter().enumerate())
            .filter(|(_, f)| f.held && f.home == home)
            .flat_map(|(k, f)| f.edges.iter().map(move |&e| (k, e)));
        let far = |(k, e): (usize, usize)| {
            let ed = &self.edges[e];
            let foot = ed.curve.project(c, ed.range.0, ed.range.1);
            (ed.curve.eval(foot).dist(c), k, e, foot)
        };
        let mut near: Vec<_> = rims.map(far).collect();
        near.sort_by(|a, b| a.0.total_cmp(&b.0));
        let Some(&(d, f, e, foot)) = near.first() else {
            return false;
        };
        let t = ball_of(d, rho);
        let ed = &self.edges[e];
        let k = match &ed.curve {
            Curve::Line(_) => 0.0,
            Curve::Circle(c) => 1.0 / c.radius,
            _ => return false,
        };
        if near.get(1).is_some_and(|n| n.0 <= t) || k * t > BENT {
            return false;
        }
        let at = ed.curve.eval(foot);
        let Some(way) = self.into(f, e, at).unit() else {
            return false;
        };
        let slope = way.dot(self.carve.motion.body_twist(m).at(c));
        let most = second + s * s * k / (1.0 - k * t);
        (c - at).dot(way) + slope.abs() * half + 0.5 * most * half * half <= SAME
    }

    /// The held face whose edge, or a corner of it, the curves of `sys` are of, where the body is
    /// convex there: what they bound beside it then lies behind its surface.
    fn on_held(&self, sys: Sys) -> Option<usize> {
        let Sys::On(s, con) = sys else { return None };
        let e = self.edge_of(s)?;
        let here = [e];
        let edges = match self.corner_at(s, con) {
            Some(v) => &self.verts[v].edges[..],
            None => &here[..],
        };
        let mut own = edges.iter().filter(|&&e| self.held_by(e).is_some());
        let first = own.clone().next()?;
        own.all(|&e| self.edges[e].convex || self.lies_behind(e))
            .then(|| self.held_by(*first))?
    }

    /// Whether the smooth edge `e`'s other face bends back behind its held one's surface there.
    fn lies_behind(&self, e: usize) -> bool {
        self.eased(e).is_some() && self.edges[e].behind
    }

    /// How far inside what the faces held in the surface of `h` cover at `t` the point `p` of that
    /// surface stands, from the nearest of the edges they end at; outside, less than zero.
    pub(super) fn within(&self, h: usize, p: Point3, t: f64) -> f64 {
        let y = self.carve.pose(t).inverse().point(p);
        let home = |f: &&FaceRec| f.held && f.home == self.faces[h].home;
        let mut far = f64::INFINITY;
        let mut inside = false;
        for f in self.faces.iter().filter(home) {
            let uv = f.surface.project(y);
            inside |= self.carve.parts.within(f.id, uv);
            for &e in &f.edges {
                let ed = &self.edges[e];
                let foot = ed.curve.project(y, ed.range.0, ed.range.1);
                far = far.min(ed.curve.eval(foot).dist(y));
            }
        }
        if inside { far } else { -far }
    }

    /// Whether the solid hides the point `p` of a curve of `sys`: the body holds it at some instant
    /// ([`Net::buried`]), or, where the curve runs in the surface of a face held in it and what it
    /// bounds lies behind that ([`Net::on_held`]), the face covers the point and all about it. The
    /// body holds no point there deeper than nothing, but all behind the surface about it.
    pub(super) fn hidden(&self, sys: Sys, p: Point3) -> Result<Option<(f64, f64)>> {
        let found = self.buried(p)?;
        let Some(h) = self.on_held(sys).filter(|_| found.is_none()) else {
            return Ok(found);
        };
        self.held_cover(h, p)
    }
    fn held_cover(&self, h: usize, p: Point3) -> Result<Option<(f64, f64)>> {
        // As the depth is settled: how far inside a point is changes no faster than it moves.
        let (a, b) = self.carve.span;
        let (fa, fb) = (self.within(h, p, a), self.within(h, p, b));
        if let Some(&x) = [(a, fa), (b, fb)].iter().find(|x| x.1 > tol::LINEAR) {
            return Ok(Some(x));
        }
        let mut gaps = vec![(a, fa, b, fb)];
        let mut reads = 0;
        while let Some((x, fx, y, fy)) = gaps.pop() {
            let s = self.carve.speed_over(p, (x, y));
            if 0.5 * (fx + fy + s * (y - x)) <= SAME
                || self.beside_held(h, p, (x, y), s)
                || self.outside(h, p, (x, y), s)
            {
                continue;
            }
            let m = (0.5 * (x + y) + (fy - fx) / (2.0 * s)).clamp(x, y);
            if !(m > x && m < y) {
                continue;
            }
            reads += 1;
            if reads > READS {
                return Err(unsupported("a reach not settled in the reads allowed"));
            }
            let fm = self.within(h, p, m);
            if fm > tol::LINEAR {
                return Ok(Some((m, fm)));
            }
            gaps.push((x, fx, m, fm));
            gaps.push((m, fm, y, fy));
        }
        Ok(None)
    }

    /// [`bend::greatest`] of face `f`.
    fn bend(&self, f: usize, c: Point3, r: f64) -> f64 {
        bend::greatest(&self.faces[f].surface, &self.faces[f].bend, c, r)
    }

    /// Whether the body's faces prove that it holds `p` no deeper than [`SAME`] at any instant from
    /// `x` to `y`: see [`Net::cleared`].
    #[cfg(test)]
    pub(super) fn clear(&self, p: Point3, (x, y): (f64, f64), top: f64, s: f64) -> bool {
        (self.cleared(p, (x, y), top, s)).is_some_and(|c| c.half >= 0.5 * (y - x))
    }

    /// How far either side of the middle of the instants from `x` to `y` the body's faces prove that it
    /// holds `p` no deeper than [`SAME`]; `None` where they prove no way that `p` moves the
    /// tolerance in. `top` is the greater of the depths there and `s` that of [`Carve::speed_over`].
    ///
    /// Over the span `p`'s place `b` in the body's frame stays within half its way `ρ` of its place
    /// `c` in the middle, so the faces' nearest point to it stays in the ball of radius `d + 2ρ`
    /// about `c`, `d` the distance there. Where that ball holds faces that join smoothly alone, the
    /// depth is the height `−L` over them, twice differentiable but where one goes on into another,
    /// and there its slope does not jump: so by Taylor's formula it is no more than
    /// `−L(m) + |L′(m)|·h + K·h²/2` over half the span `h`. `|L″|` is no more than
    /// `K = |b″| + s²·κ/(1 − κt)`, `κ` a bound on the faces' curvature and `t` the ball's radius,
    /// as the level of a surface at a distance of `t` bends by that much (do Carmo, "Differential
    /// Geometry of Curves and Surfaces", 1976, section 3.5).
    ///
    /// Where the ball holds one edge the body is convex along, and its two faces, the body in the
    /// ball lies behind each of them, and a point it holds `δ` deep is `δ` or more behind both. So
    /// either face's height bounds the depth, and at each instant the lesser of the two does. A face leaves the other's surface along their edge at
    /// the slope `sin φ`, `φ` the turn of the normals, and bends back by no more than the two's
    /// curvatures `κ` together: a point of it `a` from the edge is behind while `a·κ/2` is less than
    /// the slope at its nearest place on the edge. Both stay in a ball five times as wide, which
    /// must hold no other edge, and there `6·t·κ ≤ sin φ` at the edge's point nearest `c` is enough:
    /// `a` is no more than `2.1·t`, and that place no farther than `4.3·t` along the edge.
    ///
    /// Where the body is concave along that edge instead, a point over both faces is out of it: of
    /// a point inside whose nearest place is on a face the height over that face is less than zero,
    /// and of one whose nearest is on the edge the height over the one whose normal is nearer the
    /// way there, within `φ/2` of it, as `t·κ/2 < cos(φ/2)` by the same test. So a point no deeper
    /// than [`SAME`] behind the one face and as far over the other leaves the body within
    /// [`SAME`], along the first's normal.
    ///
    /// About a corner of three faces the body is convex at, the lesser of all three heights does so
    /// ([`Net::room`]).
    ///
    /// Over a face the motion holds in its own surface the height is the same at every instant.
    ///
    /// A face that all but slides along itself, as a thread turned about its axis, has a point's place go
    /// far along it and its height hardly change: the two terms of `K` are each large, and the second
    /// derivative itself, `n·b″ + H(b′, b′)` for `H` that of the height over the face, next to nothing.
    /// So where the bound `K` does not do, the height is no less than
    /// `L(m) + L′(m)·x + L″(m)·x²/2 − T·|x|³/6`, `T = |b‴| + 3|b″|·s·κ/(1 − κt) + s³·θ` and `θ`
    /// that of [`bend::third`]. That holds of the height over one face's own surface alone.
    ///
    /// A bound that fails over the whole span may hold about its middle, and a ball with too many edges
    /// in it for the whole span have few enough for less of it.
    fn cleared(&self, p: Point3, (x, y): (f64, f64), top: f64, s: f64) -> Option<Cleared> {
        let (m, h) = (0.5 * (x + y), 0.5 * (y - x));
        let rho = s * h;
        // Wider than the cells the faces are not asked: it is a matter of cost alone.
        if top < -self.side || rho > self.side {
            return None;
        }
        let c = self.carve.motion.rate(m).0.inverse().point(p);
        for (v, at) in self.verts.iter().enumerate() {
            // The balls of radius `SAME` about the places the point runs through.
            let t = at.p.dist(c) + rho + SAME;
            if t > self.side || t > self.room(v) {
                continue;
            }
            let own: Option<Vec<Height>> = (self.around(v).into_iter())
                .map(|f| self.height(f, None, (c, p), self.bend(f, c, t), t, (m, h), s))
                .collect();
            if let Some(own) = own
                && let Some(done) = self.widest(Bounded::of(own, false), (c, p), (m, h), (t, s))
            {
                return Some(done);
            }
        }
        let coarse = self.carve.parts.coarse(c);
        // Less of the span where a ball holds too much for all of it, but not so little that `p`'s own
        // depth at the middle clears as much, which is told for less.
        let (mut rho, mut h) = (rho, h);
        loop {
            match self.beside_faces((c, p), coarse, (m, h), s) {
                Ok(done) => return done,
                Err(less) if less > coarse => {
                    rho = less.min(0.5 * rho);
                    h = rho / s;
                }
                Err(_) => return None,
            }
        }
    }

    /// What the faces near the point `c` prove of a span `h` either way of its middle `m`, in which the
    /// place of `p` there, `c`, moves no faster than `s`: see [`Net::cleared`]. `coarse` is the distance
    /// of `c` from the body's mesh. Where the ball about `c` holds more than one edge the body turns at,
    /// or one it turns at too little for how the faces bend, the most `s·h` that would be short enough.
    fn beside_faces(
        &self,
        (c, p): (Point3, Point3),
        coarse: f64,
        (m, h): (f64, f64),
        s: f64,
    ) -> std::result::Result<Option<Cleared>, f64> {
        let (parts, rho) = (&self.carve.parts, s * h);
        let (first, far) = self.lone(c, coarse, rho)?;
        let known = |e: EdgeId| self.at.edge_index.get(&e).copied();
        let sharp = |k: usize| self.edges[k].side.is_none();
        let ball = |d: f64| ball_of(d, rho);
        let wide = |d: f64| WIDER * ball(d);
        let (d, mut near, mut aside) = parts.around_from(c, first, &ball);
        let t = ball(d);
        // Only beside an edge the body turns at is more asked of than the ball itself.
        let turned = |x: &(Part, f64, Vec2)| match x.0 {
            Part::Edge(e) if x.1 <= t => known(e),
            _ => None,
        };
        let within: Vec<usize> = near.iter().filter_map(turned).collect();
        if within.iter().any(|&k| sharp(k)) {
            if within.len() > 1 {
                return Ok(None);
            }
            let far = far.unwrap_or_else(|| parts.meshed_near(c, coarse, &wide));
            (_, near, aside) = parts.around_from(c, far, &wide);
        }
        let (mut faces, mut edges): (Vec<usize>, Vec<(usize, f64)>) = (Vec::new(), Vec::new());
        let mut nearest = (f64::INFINITY, 0);
        for &(part, far, _) in &near {
            let own: Vec<usize> = match part {
                Part::Face(f) => vec![self.at.face_index[&f]],
                Part::Edge(e) => match self.at.edge_index.get(&e) {
                    Some(&k) => {
                        edges.push((k, far));
                        self.edges[k].faces.to_vec()
                    }
                    // A seam or a pole: no edge of the shape.
                    None => continue,
                },
            };
            if far <= t {
                if far < nearest.0 {
                    nearest = (far, own[0]);
                }
                for f in own {
                    if !faces.contains(&f) {
                        faces.push(f);
                    }
                }
            }
        }
        // Where a face's surface bends little in the ball it has one foot there: one outside the
        // face leaves the face its edges alone.
        let one_foot = |f: usize| self.bend(f, c, t) * t <= BENT;
        if !(aside.iter()).all(|(f, far, _)| *far > t || one_foot(self.at.face_index[f])) {
            return Ok(None);
        }
        let span = (m, h);
        let foot = |f: usize| {
            let id = self.faces[f].id;
            let inside = near.iter().find(|x| x.0 == Part::Face(id)).map(|x| x.2);
            inside.or_else(|| aside.iter().find(|x| x.0 == id).map(|x| x.2))
        };
        let height = |f: usize, k: f64| {
            let foot = foot(f);
            let own = self.height(f, foot, (c, p), k, t, span, s)?;
            Some(if self.faces[f].held { own.held() } else { own })
        };
        let home = |f: usize| self.faces[f].home;
        if !edges.iter().any(|&(k, far)| far <= t && sharp(k)) {
            if nearest.0.is_infinite() {
                return Ok(None);
            }
            // The faces must hang together in the ball: past a gap another may hold the point.
            let mut joined = vec![nearest.1];
            let mut done = 0;
            while done < joined.len() {
                for &(k, _) in edges.iter().filter(|x| x.1 <= t) {
                    let fs = self.edges[k].faces;
                    if fs.contains(&joined[done]) {
                        joined.extend(
                            fs.iter()
                                .filter(|f| !joined.contains(f))
                                .copied()
                                .collect::<Vec<_>>(),
                        );
                    }
                }
                done += 1;
            }
            let k = faces
                .iter()
                .map(|&f| self.bend(f, c, t))
                .fold(0.0, f64::max);
            // Two faces held in one surface are as one.
            let hangs = |f: &usize| joined.iter().any(|&g| home(g) == home(*f));
            let held = (faces.iter()).all(|&f| self.faces[f].held && home(f) == home(nearest.1));
            if !faces.iter().all(hangs) {
                return Ok(None);
            }
            let Some(own) = height(nearest.1, k) else {
                return Ok(None);
            };
            let own = if held { own.held() } else { own };
            // Its second derivative jumps where one face goes on into another.
            let own = Bounded::of(vec![own], false);
            return Ok(match faces[..] {
                [_] => self.widest(own, (c, p), span, (t, s)),
                _ => own.widest(h, s),
            });
        }
        let [(e, _)] = edges[..] else { return Ok(None) };
        let ed = &self.edges[e];
        if faces.iter().any(|f| !ed.faces.contains(f)) {
            return Ok(None);
        }
        let Some(own) = near.iter().find(|x| x.0 == Part::Edge(ed.id)) else {
            return Ok(None);
        };
        let at = ed.curve.eval(own.2.x);
        let [f, g] = ed.faces;
        let (kf, kg) = (self.bend(f, c, WIDER * t), self.bend(g, c, WIDER * t));
        let turn = self.turn(e, at, [foot(f), foot(g)]);
        let most = 6.0 * t * (kf + kg);
        if most > turn || most.is_nan() || turn.is_nan() {
            return Err(0.5 * (turn / (6.0 * (kf + kg)) - d) - SAME);
        }
        let own: Vec<Height> = [(f, kf), (g, kg)]
            .iter()
            .filter_map(|&(f, k)| height(f, k))
            .collect();
        Ok(self.widest(Bounded::of(own, !ed.convex), (c, p), span, (t, s)))
    }

    /// The body's parts near its point `c`, whose distance from its mesh is `coarse`, for a ball in which
    /// a point moves `rho`: those in the ball, and in one five times as wide where just one sharp edge
    /// is in it and no other edge in the wider. Where there are more, the most `rho` that would leave them
    /// out of the balls.
    fn lone(
        &self,
        c: Point3,
        coarse: f64,
        rho: f64,
    ) -> std::result::Result<(Meshed, Option<Meshed>), f64> {
        let parts = &self.carve.parts;
        let ball = |d: f64| ball_of(d, rho);
        let wide = |d: f64| WIDER * ball(d);
        let (least, most) = (
            (coarse - parts.deflection()).max(0.0),
            coarse + parts.deflection(),
        );
        let known = |e: EdgeId| self.at.edge_index.contains_key(&e);
        let sharp =
            |e: EdgeId| (self.at.edge_index.get(&e)).is_some_and(|&k| self.edges[k].side.is_none());
        // The `rho` whose ball is `far` wide at the most.
        let of = |far: f64| 0.5 * (far - most) - SAME;
        let first = parts.meshed_near(c, coarse, &ball);
        let mut turns = parts.edges_from(c, &first, &sharp);
        turns.retain(|x| x.1 <= ball(least));
        turns.sort_by(|x, y| x.1.total_cmp(&y.1));
        let Some(&(_, own)) = turns.first() else {
            return Ok((first, None));
        };
        let far = parts.meshed_near(c, coarse, &wide);
        let mut all = parts.edges_from(c, &far, &known);
        all.sort_by(|x, y| x.1.total_cmp(&y.1));
        match all[..] {
            [_, (_, other)] if other <= wide(least) => Err(of(own).max(of(WIDER.recip() * other))),
            _ => Ok((first, Some(far))),
        }
    }

    /// How far within `h` of the middle `m` the heights `own` of the point `p` keep it out, with `c`,
    /// `t` and `s` as in [`Net::cleared`]: all the way by their bounds to the second order, or as far as
    /// those to the third say, to the tolerance.
    fn widest(
        &self,
        mut all: Bounded,
        (c, p): (Point3, Point3),
        (m, h): (f64, f64),
        (t, s): (f64, f64),
    ) -> Option<Cleared> {
        if !all.hold(h)
            && let Some(way) = self.carve.going(p, m)
            && let Some(most) = self.carve.third_over(p, (m - h, m + h))
            && let Some(second) = self.carve.bend_over(p, (m - h, m + h))
        {
            for a in all
                .own
                .iter_mut()
                .filter(|a| a.slope != 0.0 || a.bend != 0.0)
            {
                a.more = self.finer(a, (c, t), way, [s, second, most]);
            }
        }
        all.widest(h, s)
    }

    /// The sine of the angle the body turns through across edge `e` at its point `at`.
    /// `near` are parameters of its faces' surfaces nearby, where they are known.
    fn turn(&self, e: usize, at: Point3, near: [Option<Vec2>; 2]) -> f64 {
        let [m, n] = [0, 1].map(|i| {
            let s = &self.faces[self.edges[e].faces[i]].surface;
            let own = near[i].and_then(|uv| match s {
                Surface::Nurbs(n) => n.foot_from(at, uv),
                _ => None,
            });
            // The point is on the surface, so a foot at it is its own.
            let uv = own
                .filter(|uv| s.eval(uv.x, uv.y).dist(at) <= tol::LINEAR)
                .unwrap_or_else(|| s.project(at));
            s.normal(uv.x, uv.y)
        });
        m.cross(n).norm()
    }

    /// The three faces about the body's corner `v`, or none where there are more.
    fn around(&self, v: usize) -> Vec<usize> {
        let mut out: Vec<usize> = Vec::new();
        for &e in &self.verts[v].edges {
            for f in self.edges[e].faces {
                if !out.contains(&f) {
                    out.push(f);
                }
            }
        }
        out
    }

    /// How far about the body's corner `v`, where three faces meet along three edges the body is
    /// convex along, the body lies behind each of the three's surfaces; else zero.
    ///
    /// Let nothing else of the body lie within `ρ` of `v`, `κ` bound the faces' curvature within `2ρ` and
    /// `D` be the size of the determinant of their normals `n₁, n₂, n₃` at `v`, which is no more than
    /// the sine of the turn between any two. Within `ρ` each normal, read at a point's foot, differs
    /// from that at `v` by less than `ε = 2.2·κρ`: the foot is no farther from the point than `v` is, so
    /// within `2ρ` of `v`, and the way to it over the surface, along which the normal turns by `κ` at the
    /// most, is no longer than that of a circle so bent, `(2/κ)·asin(κρ)` (do Carmo, section 5.7), which
    /// is `2.01·ρ` where `κρ ≤ 1/8.8`, as the next line asks. So where `4ε ≤ D`
    ///
    /// - the height over the first grows along the second's surface at `D − 2ε` or more, nearly one
    ///   way, and is zero there on one curve, which runs through `v` and holds their edge;
    /// - along the second's other edge, whose way is `n₂ × n₃`, the first's height changes by one sign,
    ///   that of `n₁·(n₂ × n₃)`, and is less than zero from `v` on where it is there.
    ///
    /// The curve then goes on past `v` out of the second face, and comes into it over neither edge: so
    /// the first's height has one sign all over the second face, that by its other edge. All of the
    /// body's boundary near `v` thus lies behind the first's surface, and so does the body, as what is
    /// just over the first face is out of it. The curves and slopes that say so of the points within
    /// `r` of `v` run no farther from it than `5r`: the least height over the first a point within `r`
    /// may have, that of `r` at the greatest slope, is spent within `3r` at the least, which is no less
    /// than a third of it.
    fn room(&self, v: usize) -> f64 {
        *self.rooms[v].get_or_init(|| {
            let (at, faces) = (self.verts[v].p, self.around(v));
            let edges = &self.verts[v].edges;
            let ([f, g, k], 3) = (&faces[..], edges.len()) else {
                return 0.0;
            };
            let sharp = |&e: &usize| self.edges[e].convex && !self.edges[e].closed;
            if !edges.iter().all(sharp) {
                return 0.0;
            }
            let n = [f, g, k].map(|&f| self.normal(f, at));
            let size = n[0].dot(n[1].cross(n[2])).abs();
            // Each edge runs from `v` behind the face it is not of.
            let behind = edges.iter().all(|&e| {
                let ed = &self.edges[e];
                let from = ed.verts[0] == v;
                let (_, d) = ed.curve.d1(if from { ed.range.0 } else { ed.range.1 });
                let off = (0..3).find(|&i| !ed.faces.contains(&faces[i]));
                off.is_some_and(|i| n[i].dot(d) * if from { 1.0 } else { -1.0 } < 0.0)
            });
            if !behind {
                return 0.0;
            }
            // Halved until it holds: a smaller one is as true.
            let mut r = self.side;
            for _ in 0..HALVINGS {
                // What the doc says holds the curves and slopes, and `4ε` there.
                let wide = 5.0 * r;
                // Where the feet of what is in the ball lie.
                let bend = (faces.iter())
                    .map(|&f| self.bend(f, at, 2.0 * wide))
                    .fold(0.0, f64::max);
                if 8.8 * bend * wide <= size && self.alone(at, wide, &faces, edges) {
                    return r;
                }
                r *= 0.5;
            }
            0.0
        })
    }

    /// Whether nothing of the body lies within `within` of its corner `at` but the faces `faces` and
    /// the edges `edges`.
    fn alone(&self, at: Point3, within: f64, faces: &[usize], edges: &[usize]) -> bool {
        let (_, near, _) = self.carve.parts.around(at, &|_| within);
        near.iter().all(|&(part, far, _)| match part {
            Part::Face(f) => far > within || faces.contains(&self.at.face_index[&f]),
            Part::Edge(e) => {
                let own = self.at.edge_index.get(&e);
                far > within || own.is_some_and(|e| edges.contains(e))
            }
        })
    }

    /// The height over face `f` of the point `p` in the middle `m` of a span of instants, `c` its
    /// place in the body's frame there, and how it changes over the span, `h` either way,
    /// `s` the most the place moves in all: by Taylor's formula, as [`Net::clear`] says. `k` bounds
    /// the face's curvature about `c`, and tells the change where the ball of radius `t` about it
    /// that all this happens in is no wider than half the least radius of curvature; else `None`.
    /// `foot` is the face's parameters nearest `c`, where they are known.
    #[allow(clippy::too_many_arguments)]
    fn height(
        &self,
        f: usize,
        foot: Option<Vec2>,
        (c, p): (Point3, Point3),
        k: f64,
        t: f64,
        (m, h): (f64, f64),
        s: f64,
    ) -> Option<Height> {
        let bent = k * t;
        if bent > BENT || bent.is_nan() {
            return None;
        }
        let second = self.carve.bend_over(p, (m - h, m + h))?;
        let rec = &self.faces[f];
        let foot = rec
            .bend
            .is_some()
            .then(|| foot.unwrap_or_else(|| rec.surface.project(c)));
        let (l, n) = foot
            .and_then(|uv| spline::height_at_from(&rec.surface, rec.out, c, uv))
            .unwrap_or_else(|| self.level_at(f, c));
        Some(Height {
            at: l,
            // The place moves against the body.
            slope: -n.dot(self.carve.motion.body_twist(m).at(c)),
            bend: second + s * s * k / (1.0 - k * t),
            more: None,
            face: f,
            normal: n,
            k,
            foot,
        })
    }

    /// The second derivative of the height `a` in the middle of its span, and the most its third comes to
    /// over the span ([`Net::cleared`]), `c` and `t` as there. `way` is how the point's place goes in the
    /// middle, to the second order, and `most` the most each derivative of that comes to over the span, to
    /// the third.
    fn finer(
        &self,
        a: &Height,
        (c, t): (Point3, f64),
        [way, turn]: [Vec3; 2],
        [s, second, third]: [f64; 3],
    ) -> Option<(f64, f64)> {
        let rec = &self.faces[a.face];
        let bent = match a.foot {
            Some(foot) => {
                spline::bent_at_from(&rec.surface, rec.out, c, foot, way)? + a.normal.dot(turn)
            }
            None => {
                let (k, to) = (Jet3::constant, Jet::var(0, 0.0));
                let y = k(c - Point3::ZERO) + k(way).scale(to) + k(turn * 0.5).scale(to * to);
                self.level(a.face, y).0.d([2, 0, 0])
            }
        };
        let own = bend::third(&rec.surface, &rec.bend, c, t, a.k);
        let third = third + 3.0 * second * s * a.k / (1.0 - a.k * t) + s.powi(3) * own;
        (bent.is_finite() && third.is_finite()).then_some((bent, third))
    }

    /// Whether the faces held in the surface of `h` cover the point `p` of it no deeper than
    /// [`SAME`] at any instant from `x` to `y`, proved by the one of their edges near it and the face
    /// `g` across that; `s` is as in [`Net::clear`].
    ///
    /// With `ρ`, `c`, `d` and `t` as there, `d` the distance from the nearest edge: where a ball five
    /// times as wide as `t` holds one edge alone and `12·t·κ ≤ sin φ` at the edge's point nearest
    /// `c`, a point the faces cover, `δ` from the edge, is behind `g` by `δ` times the slope at its
    /// own nearest place on the edge, less `δ²·κ/2`. That place is no farther than `4.3·t` along
    /// the edge, and `δ` no more than `t`, so the point is `δ·sin φ/2` or more behind. So one no more
    /// than `SAME·sin φ/2` behind is covered no deeper than [`SAME`].
    pub(super) fn beside_held(&self, h: usize, p: Point3, (x, y): (f64, f64), s: f64) -> bool {
        let (m, half) = (0.5 * (x + y), 0.5 * (y - x));
        let rho = s * half;
        // Wider than the cells the faces are not asked: it is a matter of cost alone.
        if rho > self.side {
            return false;
        }
        let c = self.carve.motion.rate(m).0.inverse().point(p);
        let mut near: Vec<(f64, usize, Point3)> = Vec::new();
        for f in (self.faces.iter()).filter(|f| f.held && f.home == self.faces[h].home) {
            for &e in &f.edges {
                let ed = &self.edges[e];
                let at = ed.curve.eval(ed.curve.project(c, ed.range.0, ed.range.1));
                near.push((at.dist(c), e, at));
            }
        }
        near.sort_by(|a, b| a.0.total_cmp(&b.0));
        let Some(&(d, e, at)) = near.first() else {
            return false;
        };
        let t = ball_of(d, rho);
        if near.iter().any(|n| n.1 != e && n.0 <= WIDER * t) {
            return false;
        }
        let ed = &self.edges[e];
        let [f, g] = if self.faces[ed.faces[0]].held {
            ed.faces
        } else {
            [ed.faces[1], ed.faces[0]]
        };
        let turn = self.turn(e, at, [None; 2]);
        let (kf, kg) = (self.bend(f, c, WIDER * t), self.bend(g, c, WIDER * t));
        ed.convex
            && 12.0 * t * (kf + kg) <= turn
            && self
                .height(g, None, (c, p), kg, t, (m, half), s)
                .is_some_and(|x| -x.at + x.by(half) <= 0.5 * turn * SAME)
    }

    // The walk.

    fn lost(&self, sys: Sys, z: &Node, why: &str) -> Error {
        Error::Unsupported(format!(
            "a sweep by carving: a curve of {} lost at {:?}: {why}",
            self.title(sys),
            z.p
        ))
    }

    /// The values at `z` of the borders `borders` of the sheets of `sys`.
    fn values(&self, sys: Sys, borders: &[(usize, Con, f64)], z: &Node) -> Option<Vec<f64>> {
        let sheets = self.sheets_of(sys);
        borders
            .iter()
            .map(|&(i, c, _)| self.con(sheets[i], z.q[i], c).map(|v| v.0))
            .collect()
    }

    /// The curve of `sys` followed from `start` the way `way` in space. `from` says that it
    /// starts at a corner, whose own conditions then hold at the start.
    ///
    /// It is followed by its sheets alone for [`LEG`] places and more at a time, and then `crew` tells
    /// the first of them the body holds: that asks far more work, and of each place by itself.
    fn walk(
        &self,
        sys: Sys,
        start: Node,
        way: Vec3,
        from: bool,
        crew: &Crew,
    ) -> Result<(Vec<Node>, Stop)> {
        if matches!(sys, Sys::On(s, Con::Part(..)) if self.edge_of(s).is_none()) {
            return Err(self.lost(
                sys,
                &start,
                "the rulings that graze with it are folded there, and bound the solid twice",
            ));
        }
        // An interior disk in a held plane covers an open initial
        // segment of every incident trim lying in that plane.
        if from
            && let Sys::On(s, Con::Tau(_)) = sys
            && let Some(e) = self.edge_of(s)
            && let Some(h) = self.on_held(sys)
            && self.held_by(e) == Some(h)
            && matches!(self.faces[h].surface, Surface::Plane(_))
            && let Some((_, d)) = self.held_cover(h, start.p)?
            && d > tol::LINEAR
        {
            return Ok((vec![start], Stop::None));
        }
        // The determinants [`Net::tangent`] takes the curve's way from never pass through zero on
        // it, so the sense chosen at the start holds all along it.
        let sense = match self.tangent(sys, &start) {
            Some((_, x)) if x.dot(way) < 0.0 => -1.0,
            _ => 1.0,
        };
        let borders = self.borders_of(sys);
        let vals = (self.values(sys, &borders, &start))
            .ok_or_else(|| self.lost(sys, &start, "no value of a border"))?;
        let mut at = Walked {
            sys,
            start,
            from,
            sense,
            borders,
            z: start,
            vals,
            h: self.side,
            nodes: vec![start],
            pending: Vec::new(),
        };
        // Many a curve ends where it starts: the first place on it is asked by itself.
        let mut leg = 1;
        // On a translating edge the normal speed at each material
        // parameter is constant in time. A regular zero therefore
        // follows a straight ruling as long as the slide itself.
        // Allow its full steps in addition to the usual budget for
        // shortened steps, within the carve's storage limit.
        let steps = match (self.carve.motion, sys) {
            (crate::sweep::Motion::Slide(d), Sys::On(s, Con::Rate(_) | Con::Par(_)))
                if self.edge_of(s).is_some() =>
            {
                STEPS
                    .saturating_add((d.norm() / self.side).ceil() as usize)
                    .min(super::MOST)
            }
            _ => STEPS,
        };
        for _ in 0..steps {
            let step = self.step(&mut at);
            if matches!(step, Ok(Step::On)) && at.pending.len() < leg {
                continue;
            }
            leg = (2 * leg).min(LEG);
            let places = at.pending.iter().map(|x| x.1.p).collect();
            if let Some((i, _)) = crew.first_held(self, sys, places)? {
                let (good, bad, n) = at.pending[i];
                at.nodes.truncate(n);
                let third = self.triple(sys, good, bad)?;
                if third.is_none() && n == 1 && from && self.sunk(sys, &start, &bad)? {
                    return Ok((at.nodes, Stop::None));
                }
                let (w, more) = third.ok_or_else(|| {
                    self.lost(
                        sys,
                        &bad,
                        "the body reaches it, and no third sheet is found to",
                    )
                })?;
                if n == 1 && from && w.p.dist(start.p) <= SAME {
                    return Ok((at.nodes, Stop::None));
                }
                at.nodes.push(w);
                let mut cs =
                    (self.contacts(sys, &w)).ok_or_else(|| self.lost(sys, &w, "no contact"))?;
                cs.push(more);
                return Ok((at.nodes, Stop::At(w, cs)));
            }
            at.pending.clear();
            match step? {
                Step::On => {}
                Step::None => return Ok((at.nodes, Stop::None)),
                Step::Pinched(w, keep) => {
                    // Only after checking every exposure bracket can we
                    // leave the arrival probes out of a regular step.
                    at.nodes.truncate(keep);
                    // In one step from a corner, it is told by a place between them whether the
                    // sheets bound the solid: at the pinch every chart of their set does.
                    let off = |m| self.flanks(sys, &m).is_none();
                    if from && at.nodes.len() == 1 && self.halfway(sys, &start, &w).is_some_and(off)
                    {
                        return Ok((at.nodes, Stop::None));
                    }
                    return self.end_pinched(sys, at.nodes, w);
                }
                Step::Border(w, k) => return self.end_at_border(at, w, k),
                Step::Closed(w) => {
                    at.nodes.push(w);
                    return Ok((at.nodes, Stop::Closed));
                }
            }
        }
        Err(self.lost(sys, &at.z, "it takes more steps than allowed"))
    }

    /// Where a curve ends that comes to `w` on its border `k`.
    fn end_at_border(&self, mut at: Walked, w: Node, k: usize) -> Result<(Vec<Node>, Stop)> {
        let sys = at.sys;
        // A grazing sheet folds there. Where it does at an end of the motion the curve
        // goes on as another; elsewhere the sheet's fold itself would bound it.
        // Along the edge itself it is a corner ([`Pinch::Rim`]): past it the face hides its
        // grazing points, and the crossing of the two sheets goes on from there.
        let rim = |f: usize| {
            matches!(sys, Sys::On(s, Con::Rate(g) | Con::Part(g, _))
            if self.edge_of(s).is_some_and(|e| match self.edges[e].side {
                None => g == f,
                Some(_) => self.eased(e).is_none() && self.edges[e].faces.contains(&f),
            }))
        };
        if let Con::Bend(f) = at.borders[k].1
            && !rim(f)
            && !self.one_contact(sys, &w)
            && !matches!(sys, Sys::On(s, Con::Tau(_) | Con::CapBranch(..)) if self.face_of(s).is_some())
        {
            let (w, more) = self
                .before_fold(sys, at.borders[k].0, f, &w)?
                .ok_or_else(|| {
                    self.lost(
                        sys,
                        &w,
                        &format!("it runs into a fold of a grazing sheet, at {:?}", w.q),
                    )
                })?;
            at.nodes.push(w);
            let mut cs = self
                .contacts(sys, &w)
                .ok_or_else(|| self.lost(sys, &w, "no contact"))?;
            cs.push(more);
            return Ok((at.nodes, Stop::At(w, cs)));
        }
        at.nodes.push(w);
        let cs = self
            .contacts(sys, &w)
            .ok_or_else(|| self.lost(sys, &w, "no contact"))?;
        Ok((at.nodes, Stop::At(w, cs)))
    }

    /// The next step of a curve, by its sheets alone; the places on it that the body may hold are
    /// left in `at`.
    fn step(&self, at: &mut Walked) -> Result<Step> {
        let refine = true;
        'advance: loop {
            let (sys, start, from, sense) = (at.sys, at.start, at.from, at.sense);
            let (z, mut h) = (at.z, at.h);
            let (vals, borders) = (&at.vals, &at.borders);
            self.run.poll()?;
            let first = at.nodes.len() == 1;
            let own_sheets = self.sheets_of(sys);
            let parted = own_sheets.iter().any(|&s| self.is_part(s));
            let (r, x) = self
            .heading(sys, &z, sense)
            .ok_or_else(|| {
                self.lost(
                sys,
                    &z,
                    &format!(
                        "its sheets are tangent there, at {:?}, {} steps from {:?} at {:?}, a corner {from}",
                        z.q,
                        at.nodes.len() - 1,
                        start.p,
                        start.q
                    ),
                )
            })?;
            // The step: no longer than the stated resolution, under which nothing is promised to
            // be told apart, and halved until it follows the curve ([`Net::strays`]).
            let touch = self.touch_ahead(sys, &z, x);
            let mut next =
                touch.and_then(|w| Some((w, self.values(sys, borders, &w)?, 0.0, Some(w))));
            for _ in 0..HALVINGS {
                if h < tol::LINEAR || next.is_some() {
                    break;
                }
                let to = [z.q[0] + r[0] * h, z.q[1] + r[1] * h];
                let n = self.onto(sys, to, &[]).filter(|n| n.p.dist(z.p) > 0.0);
                if let Some((n, v)) = n.and_then(|n| Some((n, self.values(sys, borders, &n)?))) {
                    // Its contacts change sides where they have run through each other.
                    if let Some(Pinch::Fold(end, _, i)) = self.pinch(sys)
                        && let Some((t, _)) = self.sheets[self.sheets_of(sys)[i]].instant(n.q[i])
                        && (t - end) * (0.5 - end) <= 0.
                        && let Some(w) = self.runs_into(sys, &z, x)
                        && w.p.dist(z.p) <= h
                    {
                        next = Some((
                            w,
                            self.values(sys, borders, &w)
                                .ok_or_else(|| self.lost(sys, &w, "no fold values"))?,
                            0.,
                            Some(w),
                        ));
                        break;
                    }
                    if self.swapped(sys, &z, &n)
                        && let Some(w) = self.runs_into(sys, &z, x)
                    {
                        // Where charts part the set, their sides are looked for on the way there, not past it,
                        // where each contact is the other's.
                        let at_pinch = parted.then(|| self.values(sys, borders, &w)).flatten();
                        let (n, v) = at_pinch.map_or((n, v), |v| (w, v));
                        next = Some((n, v, 0.0, Some(w)));
                        break;
                    }
                    if let Some(off) = self.strays(sys, &z, &n, sense)
                        && off <= tol::LINEAR
                    {
                        next = Some((n, v, off, None));
                        break;
                    }
                }
                // Near a pinch the curve slows and turns back on itself: no step passes it.
                if let Some(w) = self.runs_into(sys, &z, x).filter(|w| w.p.dist(z.p) <= h) {
                    // A side of a chart may lie on the way to it.
                    match parted.then(|| self.values(sys, borders, &w)).flatten() {
                        Some(v) => {
                            next = Some((w, v, 0.0, Some(w)));
                            break;
                        }
                        None => return Ok(Step::Pinched(w, at.nodes.len())),
                    }
                }
                h *= 0.5;
            }
            let Some((n, v, off, mut into)) = next else {
                // Where not even a step of the tolerance holds, a sheet of the curve is folded nearer than
                // that and the curve has a cusp: it is not followed out of one, as [`Net::tangent`] says.
                if first {
                    return Ok(Step::None);
                }
                return Err(self.lost(
                    sys,
                    &z,
                    &format!(
                        "no step holds after {} from a corner {from}, at {:?}",
                        at.nodes.len(),
                        z.q
                    ),
                ));
            };
            // Where the two contacts run into one, borders of both sheets are crossed at once,
            // and the crossing alone does not tell where.
            let turned = |k: usize| (vals[k] > 0.0) != (v[k] > 0.0);
            if into.is_none() && (0..vals.len()).any(turned) {
                into = self.runs_into(sys, &z, x).filter(|w| w.p.dist(z.p) <= h);
            }
            let mut approach = Vec::new();
            let mut joining = false;
            let mut regular = false;
            if into.is_none()
                && (0..vals.len()).any(turned)
                && let Some((w, path)) = self.arrive_join(sys, &z, x, at.h)
                && !path.is_empty()
            {
                regular = !first && self.crosses_join(at, n, &v, w);
                approach = path;
                joining = true;
                into = Some(w);
            }
            let (n, v) = if joining && let Some(w) = into {
                (
                    w,
                    self.values(sys, borders, &w)
                        .ok_or_else(|| self.lost(sys, &w, "no join values"))?,
                )
            } else {
                (n, v)
            };
            let turned = |k: usize| (vals[k] > 0.0) != (v[k] > 0.0);
            // The nearest border crossed within the step.
            let mut hit: Option<(f64, Node, usize)> = None;
            for (k, &(i, c, want)) in borders.iter().enumerate() {
                let wrong = want != 0.0 && v[k] * want < 0.0;
                if !turned(k) {
                    if first && wrong {
                        // Wrong from the start on: no sheet of the wall that way.
                        return Ok(Step::None);
                    }
                    continue;
                }
                let w = match self.crossed(sys, (z, vals[k]), (n, v[k]), (i, c)) {
                    Crossed::At(w) => Some(w),
                    Crossed::Jumped => continue,
                    Crossed::Lost => None,
                };
                let Some(w) = w else {
                    if into.is_some() {
                        continue;
                    }
                    if first && from && self.near_zero(vals, &v, k, z.p.dist(n.p)) {
                        if wrong {
                            return Ok(Step::None);
                        }
                        continue;
                    }
                    // A trial step can cross several borders, including one
                    // beyond the portion where the crossing is regular.
                    // Return to the last accepted point and shorten the trial.
                    if refine
                        && !first
                        && touch.is_none()
                        && 0.5 * h >= tol::LINEAR
                        && 0.5 * h < at.h
                    {
                        at.h = 0.5 * h;
                        continue 'advance;
                    }
                    if let Some(f) = self.whole_rulings(sys, &z, &n) {
                        return Err(self.lost(
 sys,
                        &z,
                        &format!(
                            "whole rulings of f{f} and a circle of it graze at one instant there, which its sheet has no single place for"
                        ),
                    ));
                    }
                    return Err(self.lost(
 sys,
                    &z,
                    &format!(
                        "its border {c:?} of sheet {i} is not solved, {:e} to {:e} over a step of {:e}, first {first} from a corner {from}, at {:?} to {:?}",
                        vals[k],
                        v[k],
                        z.p.dist(n.p),
                        z.q,
                        n.q
                    ),
                ));
                };
                // The line a side runs on goes on past it.
                if let Con::Cut(of, by, _) = c
                    && let Some(x) = self.contacts(sys, &w).map(|c| c[i])
                    && self.past(of, x.tau, x.y, Some(by)) > tol::ANGULAR
                {
                    continue;
                }
                if let Con::Side(e) = c {
                    // The face across may run on past the edge: only the edge itself is a side.
                    let y = self.contacts(sys, &w).map(|c| c[i].y);
                    if y.is_none_or(|y| !self.on_edge(e, y)) {
                        continue;
                    }
                }
                let w = if let Con::Side(e) = c {
                    self.vertex_arrival(sys, &z, &w, i, e).unwrap_or(w)
                } else {
                    w
                };
                let at = w.p.dist(z.p);
                // Past the pinch, or a point the two sheets share as one contact, which is on
                // their crossing only at the pinch.
                if into
                    .as_ref()
                    .is_some_and(|m| m.p.dist(z.p) <= at + SAME || self.one_contact(sys, &w))
                {
                    continue;
                }
                if first && from && at <= SAME {
                    // It starts on this border: the way to go is the one into the sheet.
                    if wrong {
                        return Ok(Step::None);
                    }
                    continue;
                }
                // Come in over it from where its sheet bounds nothing.
                if first && want * vals[k] < 0.0 {
                    return Ok(Step::None);
                }
                // A face tangent to a held one along an edge has its bend come to nothing there too: it is
                // the edge the curve ends at, not a fold.
                let fold = |k: usize| matches!(borders[k].1, Con::Bend(_));
                let nearer = |b: &(f64, Node, usize)| match (fold(k), fold(b.2)) {
                    (false, true) => at <= b.0 + SAME,
                    (true, false) => at + SAME < b.0,
                    _ => at < b.0,
                };
                if hit.as_ref().is_none_or(nearer) {
                    hit = Some((at, w, k));
                }
            }
            if let (Some(w), None) = (into, &hit) {
                if joining && first && from {
                    let mut m = approach[0];
                    let mut back = Vec::new();
                    for _ in 0..HALVINGS {
                        if m.p.dist(z.p) <= tol::LINEAR {
                            break;
                        }
                        let q = std::array::from_fn(|i| z.q[i].lerp(m.q[i], 0.5));
                        let Some(mid) = self
                            .onto(sys, q, &[])
                            .filter(|v| v.p.dist(z.p) < m.p.dist(z.p))
                        else {
                            break;
                        };
                        m = mid;
                        back.push(m);
                    }
                    at.pending
                        .extend(back.into_iter().rev().map(|m| (z, m, at.nodes.len())));
                }
                // The time bisections certify arrival; near tangency their
                // transverse coordinates lose precision and need not be
                // interpolation knots when the step already reaches the join.
                let before = at.nodes.len();
                for m in approach {
                    let prev = *at.nodes.last().unwrap();
                    at.pending.push((prev, m, at.nodes.len()));
                    at.nodes.push(m);
                }
                if joining {
                    at.pending
                        .push((*at.nodes.last().unwrap(), w, at.nodes.len()));
                }
                if touch.is_some() {
                    // The body may hold the way there: at a pinch it is the pinch that tells.
                    at.pending.push((z, w, at.nodes.len()));
                }
                let keep = if regular { before } else { at.nodes.len() };
                return Ok(Step::Pinched(w, keep));
            }
            // Before any border on the first step, the sheets must bound the solid by their own
            // contacts; later no border has been crossed since.
            let probe = match &hit {
                Some((_, w, _)) => self
                    .onto(
                        sys,
                        [z.q[0].lerp(w.q[0], 0.5), z.q[1].lerp(w.q[1], 0.5)],
                        &[],
                    )
                    .ok_or_else(|| self.lost(sys, &z, "no middle"))?,
                None => n,
            };
            if first && self.flanks(sys, &probe).is_none() {
                return Ok(Step::None);
            }
            let end = hit.as_ref().map_or(n, |x| x.1);
            if first && from {
                // Out of a corner the body may hold the curve at once and leave it again within the
                // step: halfway back to the corner again and again, the nearest place it does. The
                // places are read from the corner out, so that the first held is the nearest.
                let mut back = Vec::new();
                let mut m = end;
                for _ in 0..HALVINGS {
                    if m.p.dist(z.p) <= tol::LINEAR {
                        break;
                    }
                    let to = [z.q[0].lerp(m.q[0], 0.5), z.q[1].lerp(m.q[1], 0.5)];
                    match self
                        .onto(sys, to, &[])
                        .filter(|w| w.p.dist(z.p) < m.p.dist(z.p))
                    {
                        Some(w) => m = w,
                        None => break,
                    }
                    back.push(m);
                }
                (at.pending).extend(back.into_iter().rev().map(|m| (z, m, at.nodes.len())));
            }
            at.pending.push((z, end, at.nodes.len()));
            if let Some((_, w, k)) = hit {
                return Ok(Step::Border(w, k));
            }
            // Back at a start that is no corner: closed.
            if !from && let Some(w) = self.returns(sys, &z, &n, &start) {
                return Ok(Step::Closed(w));
            }
            // Past a place where its sheets are tangent, short of any border, the determinants'
            // sense has turned about: the curve would be followed back the way it came.
            let step = n.p - z.p;
            let back = |w: &Node| {
                let way = self.heading(sys, w, sense);
                way.is_some_and(|(_, x)| x.dot(step) < 0.0)
            };
            if back(&z) || back(&n) {
                let near = |p: &Point3| p.dist(n.p) <= self.side;
                let twice = (self.sheets_of(sys).iter())
                    .filter_map(|&s| self.face_of(s))
                    .any(|f| self.ends_touch(f).is_some_and(|p| p.iter().any(near)));
                return Err(self.lost(
 sys,
                &n,
                if twice {
                    "the places its face stands at at the motion's two ends are tangent on the way there"
                } else {
                    "its sheets are tangent on the way there"
                },
            ));
            }
            at.nodes.push(n);
            (at.z, at.vals) = (n, v);
            // The strays of a cubic grow with the fourth power of its length.
            at.h = self.side.min(h * (tol::LINEAR / off).sqrt().sqrt());
            return Ok(Step::On);
        }
    }

    /// The two points where the places face `f`, a cylinder's, stands at at the motion's two ends touch,
    /// where they do: two cylinders of one radius whose axes meet do so at the two points square to
    /// both axes. Any curve that both places take part in has more branches than two there.
    fn ends_touch(&self, f: usize) -> Option<[Point3; 2]> {
        let Surface::Cylinder(c) = &self.faces[f].surface else {
            return None;
        };
        let [(p, a), (q, b)] = [self.carve.span.0, self.carve.span.1].map(|t| {
            let at = self.carve.pose(t);
            (at.point(c.frame.origin), at.vector(c.frame.z))
        });
        let n = a.cross(b);
        let sine = n.norm();
        if sine <= tol::ANGULAR || (q - p).dot(n / sine).abs() > tol::LINEAR {
            return None;
        }
        let met = p + a * ((q - p).cross(b).dot(n) / (sine * sine));
        let out = n * (c.radius / sine);
        Some([met + out, met - out])
    }

    /// The points where the two places that a face stands at at the motion's ends touch, on
    /// their crossing `sys`, each with the ways its two branches run through it.
    ///
    /// Two cylinders of one radius whose axes meet, along `a` and `b`, hold one another's points in
    /// the two planes that bisect them, across `a − b` and `a + b`: they cross in two ellipses, which
    /// meet where the cylinders touch, square to both axes, and at right angles, as those planes do.
    fn touches(&self, sys: Sys) -> Vec<(Node, [Vec3; 2])> {
        let Sys::Cross(i, j) = sys else {
            return Vec::new();
        };
        let end = |s: usize| match (&self.sheets[s].map, self.face_of(s)) {
            (SheetMap::Cap { tau, .. }, Some(f)) if !self.faces[f].held => Some((f, *tau)),
            _ => None,
        };
        let Some(((f, s), (g, t))) = end(i).zip(end(j)) else {
            return Vec::new();
        };
        let (from, to) = self.carve.span;
        if f != g || s.min(t) != from || s.max(t) != to {
            return Vec::new();
        }
        if let Surface::Torus(ring) = &self.faces[f].surface
            && self.faces[f].edges.is_empty()
            && self.faces[f].out > 0.
            && let crate::sweep::Motion::Slide(d) = self.carve.motion
            && (from, to) == (0., 1.)
        {
            use crate::sweep::solid::grazing::FIT;
            // In the bisecting plane let h measure distance along the
            // common axis and y along its perpendicular. At the inner
            // equator the crossing obeys y²=(R−sqrt(r²−h²))²−(R−r)².
            // The two null lines of its quadratic part have slopes
            // ±sqrt((R−r)/r). Near misses have different topology.
            let a = ring.major - ring.minor;
            let k = ring.frame.z;
            if a > 0.
                && inner_touch(*d, k, ring.major, ring.minor)
                && let Some(l) = k.cross(*d).unit()
            {
                let p = ring.frame.origin + *d * 0.5;
                let q = |i, t: f64| self.inverse(i, t, p - *d * t, None);
                let v = l * a.sqrt();
                let h = k * ring.minor.sqrt();
                if let (Some(x), Some(y), Some(one), Some(two)) =
                    (q(i, s), q(j, t), (h + v).unit(), (h - v).unit())
                    && self.sheets[i].point(x).is_some_and(|a| a.dist(p) <= FIT)
                    && self.sheets[j].point(y).is_some_and(|a| a.dist(p) <= FIT)
                {
                    return vec![(Node { p, q: [x, y] }, [one, two])];
                }
            }
        }
        let (Some(at), Surface::Cylinder(c)) = (self.ends_touch(f), &self.faces[f].surface) else {
            return Vec::new();
        };
        let [a, b] = [s, t].map(|t| self.carve.pose(t).vector(c.frame.z));
        let n = a.cross(b);
        let ways = [(a - b).cross(n).unit(), (a + b).cross(n).unit()];
        let [Some(u), Some(v)] = ways else {
            return Vec::new();
        };
        at.into_iter()
            .filter_map(|p| {
                let q = |k: usize, t: f64| {
                    self.inverse(k, t, self.carve.pose(t).inverse().point(p), None)
                };
                let mut w = self.node(sys, [q(i, s)?, q(j, t)?])?;
                w.p = p;
                Some((w, [u, v]))
            })
            .collect()
    }

    /// The ways of the branches of `sys` through `p`, where `p` is one of [`Net::touches`].
    pub(super) fn touching(&self, sys: Sys, p: Point3) -> Option<[Vec3; 2]> {
        let of = self.touches(sys).into_iter();
        of.filter(|(w, _)| w.p.dist(p) <= SAME).map(|x| x.1).next()
    }

    /// Joining two cap regions through a point needs exact incidence.
    /// `touches` proves this for inner equators, whereas `ends_touch`
    /// accepts cylinder axes that miss by up to the linear tolerance.
    pub(super) fn exact_saddle(&self, sys: Sys, p: Point3) -> bool {
        let Sys::Cross(i, _) = sys else {
            return false;
        };
        self.face_of(i)
            .is_some_and(|f| matches!(self.faces[f].surface, Surface::Torus(_)))
            && self.touching(sys, p).is_some()
    }

    /// The place among [`Net::touches`] that the curve comes to from `z` the way `way` within a step of
    /// the stated resolution, by the parameters nearest those of `z`.
    fn touch_ahead(&self, sys: Sys, z: &Node, way: Vec3) -> Option<Node> {
        let (mut w, _) = self.touches(sys).into_iter().find(|(w, _)| {
            let d = w.p - z.p;
            d.norm() <= self.side && d.dot(way) > std::f64::consts::FRAC_1_SQRT_2 * d.norm()
        })?;
        for (k, s) in self.sheets_of(sys).into_iter().enumerate() {
            let c = self.contacts(sys, &w)?[k];
            w.q[k] = self.inverse(s, c.tau, c.y, Some(z.q[k]))?;
        }
        (w.p.dist(z.p) > SAME).then_some(w)
    }

    /// Where the curve crosses the border `c` of its sheet `i` between `z` and `n`, the border's
    /// values at which differ in sign. Newton's method may find the border's zero in another place:
    /// then the step is halved, the half kept on whose ends the signs differ, until it finds one
    /// between the two. The height over a face changes no faster than its point moves, so one that
    /// does has jumped, from one of the face's nearest places to another, and is not crossed.
    fn crossed(
        &self,
        sys: Sys,
        (mut z, mut a): (Node, f64),
        (mut n, mut b): (Node, f64),
        (i, c): (usize, Con),
    ) -> Crossed {
        let s = self.sheets_of(sys)[i];
        for _ in 0..HALVINGS {
            let share = a / (a - b);
            let guess = [z.q[0].lerp(n.q[0], share), z.q[1].lerp(n.q[1], share)];
            let l = z.p.dist(n.p) + SAME;
            // No farther from either than they are from each other.
            if let Some(w) = self
                .onto(sys, guess, &[(i, c)])
                .filter(|w| w.p.dist(z.p) <= l && w.p.dist(n.p) <= l)
                // Beside a pinch a side of a chart may be found where the two contacts are one.
                .filter(|w| !matches!(c, Con::Cut(..)) || !self.one_contact(sys, w))
            {
                return Crossed::At(w);
            }
            if let (Con::Side(_), Some(y), Some(x)) =
                (c, self.contacts(sys, &z), self.contacts(sys, &n))
                && (a - b).abs() > y[i].y.dist(x[i].y) + tol::LINEAR
            {
                return Crossed::Jumped;
            }
            // A place round a face jumps by a period of it where its nearest one changes.
            if let Con::Cut(of, 1, _) = c
                && let Some(p) = self.over(of).and_then(|o| o.own()?.period)
                && (a - b).abs() > 0.5 * p
            {
                return Crossed::Jumped;
            }
            let middle = self.halfway(sys, &z, &n).filter(|m| {
                // At a fold two distinct contacts can be within SAME
                // in space. Keep halving while the chart bracket shrinks.
                if l > 2. * SAME {
                    return true;
                }
                let width = (n.q[i] - z.q[i]).norm();
                matches!(c, Con::Bend(_))
                    && (m.q[i] - z.q[i]).norm().max((m.q[i] - n.q[i]).norm()) < width
            });
            let read = middle.and_then(|m| Some((m, self.con(s, m.q[i], c)?.0)));
            let Some((m, v)) = read else {
                // Across a knot where its face's second derivatives jump, the rate's slopes do: of a
                // part that ends there the side is none.
                let off = |w: &Node| {
                    let x = self.contacts(sys, w)?[i];
                    let of = match c {
                        Con::Cut(of, 0 | 1, _) => self.sided(of).zip(self.face_of(of)),
                        _ => None,
                    };
                    let ((boxes, _), f) = of?;
                    let uv = self.faces[f].surface.project(x.y);
                    Some(boxes.past_knots([uv.x, uv.y, x.tau], None) > 0.0)
                };
                if off(&z) == Some(true) || off(&n) == Some(true) {
                    return Crossed::Jumped;
                }
                break;
            };
            let short = (v > 0.0) == (a > 0.0);
            let (end, value) = if short {
                (&mut z, &mut a)
            } else {
                (&mut n, &mut b)
            };
            (*end, *value) = (m, v);
        }
        Crossed::Lost
    }

    fn inward_fold(&self, sys: Sys, w: &Node, end: f64, f: usize) -> Option<f64> {
        if !(end == 0. || end == 1.) {
            return None;
        }
        // A conical ruling in the plane of the turn and cone axes
        // is fixed by reflection in that plane. Its inverse orbit
        // at opposite increments has the same cone level. All odd
        // derivatives vanish, so a rounded third derivative cannot
        // establish an inward fold. Exposure still has to be checked.
        if let crate::sweep::Motion::Turn { axis, origin, .. } = *self.carve.motion
            && let Surface::Cone(c) = &self.faces[f].surface
            && self.sheets_of(sys).iter().any(|&s| {
                matches!(
                    self.sheets[s].map,
                    SheetMap::Graze {
                        form: ClosedForm::Ruling { .. },
                        ..
                    }
                )
            })
        {
            let n = c.frame.z;
            let d = axis.cross(n);
            if d != Vec3::ZERO
                && [axis, n]
                    .into_iter()
                    .all(|v| zero_products(&[(d.x, v.x), (d.y, v.y), (d.z, v.z)]))
                && zero_products(&[
                    (d.x, c.frame.origin.x),
                    (d.y, c.frame.origin.y),
                    (d.z, c.frame.origin.z),
                    (-d.x, origin.x),
                    (-d.y, origin.y),
                    (-d.z, origin.z),
                ])
            {
                return None;
            }
        }
        let pose = self.carve.motion.pose_jet(Jet::var(2, end))?;
        let point = pose.back_vector(Jet3::constant(w.p - Point3::ZERO) - pose.t);
        let level = self.level(f, point).0;
        (level.d([0, 0, 3]) * (1. - 2. * end) < 0.).then_some(())?;
        let t = self.deepest_about(sys, w.p, end);
        let far = w.p.norm() + self.carve.pose(t).inverse().t.norm() + self.carve.size;
        let depth = self.carve.exact(w.p, t, SAME).0;
        (depth > level.value().abs() + ROUNDED * far).then_some(t)
    }

    // On the return to an inward cap fold the cap rate changes sign before
    // the two contacts coincide. Space can turn back before they meet.
    // Bracket the rate in the time of the grazing contact instead.
    fn cap_before_pinch(
        &self,
        sys: Sys,
        nodes: &[Node],
        w: Node,
        end: f64,
        f: usize,
        i: usize,
    ) -> Option<(usize, Node)> {
        let sheets = self.sheets_of(sys);
        let j = 1 - i;
        let time = |n: &Node| Some(self.sheets[sheets[i]].instant(n.q[i])?.0);
        let rate =
            |n: &Node| Some(self.leaves(f, end) * self.con(sheets[j], n.q[j], Con::Rate(f))?.0);
        let mut b = w;
        for (k, &a) in nodes.iter().enumerate().rev() {
            if rate(&a)? <= 0. {
                b = a;
                continue;
            }
            let mut l = a;
            for _ in 0..HALVINGS {
                let (u, v) = (time(&l)?, time(&b)?);
                let t = (u + v) * 0.5;
                if t == u || t == v {
                    break;
                }
                let q = std::array::from_fn(|n| l.q[n].lerp(b.q[n], 0.5));
                let z = self.onto(sys, q, &[(i, Con::Tau(t))])?;
                if !self.charted(sys, &z) || self.one_contact(sys, &z) {
                    break;
                }
                if rate(&z)? <= 0. {
                    b = z
                } else {
                    l = z
                }
                if rate(&b)? < 0. {
                    let share = rate(&l)? / (rate(&l)? - rate(&b)?);
                    let q = std::array::from_fn(|n| l.q[n].lerp(b.q[n], share));
                    if let Some(hit) = self.onto(sys, q, &[(j, Con::Rate(f))])
                        && (time(&hit)? - time(&l)?) * (time(&hit)? - time(&b)?) <= 0.
                        && self.charted(sys, &hit)
                        && !self.one_contact(sys, &hit)
                        && self.con(sheets[i], hit.q[i], Con::Bend(f))?.0 > 0.
                    {
                        return Some((k, hit));
                    }
                }
            }
            break;
        }
        None
    }

    fn end_pinched(&self, sys: Sys, mut nodes: Vec<Node>, w: Node) -> Result<(Vec<Node>, Stop)> {
        if let Some(Pinch::Fold(end, f, i)) = self.pinch(sys)
            && self.inward_fold(sys, &w, end, f).is_some()
        {
            let hit = self.cap_before_pinch(sys, &nodes, w, end, f, i);

            let (k, z) =
                hit.ok_or_else(|| self.lost(sys, &w, "no rate crossing before an inward fold"))?;
            let cs = self
                .contacts(sys, &z)
                .ok_or_else(|| self.lost(sys, &z, "missing return contacts"))?;
            if self.buried(z.p)?.is_some() {
                return Err(self.lost(sys, &z, "buried return"));
            }
            nodes.truncate(k + 1);
            nodes.push(z);
            return Ok((nodes, Stop::At(z, cs)));
        }
        if self.buried(w.p)?.is_some() {
            // A pinch can end a step before its endpoint enters the
            // exposure queue. If the contacts coalesce under a third
            // sheet, the wall ends at that crossing, not at the pinch.
            if let Some(&last) = nodes.last()
                && let Some((hit, more)) = self.triple(sys, last, w)?
                && self.charted(sys, &hit)
                && !self.one_contact(sys, &hit)
                && self.flanks(sys, &hit).is_some()
                && let Some(mut contacts) = self.contacts(sys, &hit)
            {
                contacts.push(more);
                nodes.push(hit);
                return Ok((nodes, Stop::At(hit, contacts)));
            }
            return Err(unsupported(&format!(
                "the two contacts of {} run into one inside the solid at {:?}",
                self.title(sys),
                w.p
            )));
        }
        let c = self
            .contacts(sys, &w)
            .ok_or_else(|| unsupported("a pinch off its sheet"))?;
        nodes.push(w);
        // At a pinch they are one.
        let many = if self.touching(sys, w.p).is_some() {
            2
        } else {
            1
        };
        Ok((nodes, Stop::At(w, c[..many].to_vec())))
    }

    /// Whether `a` and `b` are charts of one grazing set, or one chart of it: a place of the one that
    /// lies on the other too, near the side between them, has parameters on both.
    pub(super) fn one_set(&self, a: usize, b: usize) -> bool {
        a == b || self.is_part(a) && self.is_part(b) && self.face_of(a) == self.face_of(b)
    }

    /// The parameters of both places of the curve's point `z` on the first of its sheets, where both
    /// sheets are charts of one set and the second place has any there.
    fn on_first(&self, sys: Sys, z: &Node) -> Option<[Vec2; 2]> {
        let Sys::Cross(a, b) = sys else { return None };
        let other = if a == b {
            self.rolled(a, z.q[1], z.q[0])
        } else {
            let (tau, y) = self.sheets[b].generator(z.q[1])?;
            // Past a knot the first ends at, its own polynomials do not pass there: the place is told by
            // the coordinates the two share.
            if let Some((boxes, _)) = self.sided(a)
                && let Some(at) = self.sheets[b].solved_jet(z.q[1])
            {
                let [u, v, _] = at.map(|x| x.value());
                if boxes.past_knots([u, v, tau], None) > tol::ANGULAR {
                    return Some([z.q[0], boxes.place(Vec2::new(u, v), tau)]);
                }
            }
            let q = self.inverse(a, tau, y, Some(z.q[0]))?;
            // Its place there is that of the other branch where the two are not one set there.
            (self.sheets[a].generator(q)?.1.dist(y) <= SAME).then_some(q)?
        };
        Some([z.q[0], other])
    }

    /// How the two contacts of `sys` may run into one, where they may.
    pub(super) fn pinch(&self, sys: Sys) -> Option<Pinch> {
        let Sys::Cross(a, b) = sys else { return None };
        if self.one_set(a, b) && matches!(self.sheets[a].map, SheetMap::Graze { .. }) {
            return self.face_of(a).map(Pinch::Swallowtail);
        }
        for (cap, edge, i) in [(a, b, 1), (b, a, 0)] {
            if let SheetMap::Cap { tau, .. } = &self.sheets[cap].map {
                let f = self.face_of(cap)?;
                if self.faces[f].held {
                    return None;
                }
                if matches!(self.sheets[edge].map, SheetMap::Graze { .. }) {
                    let g = self.face_of(edge)?;
                    if g == f {
                        return Some(Pinch::Fold(*tau, f, i));
                    }
                    let across = !self.faces[g].held && self.smooth_between(f, g).next().is_some();
                    return across.then_some(Pinch::Across(*tau, f, i));
                }
                let e = self.edge_of(edge)?;
                // A reflected latitude reaches the cap again along
                // the very same trim. The opposite cylinder section
                // cannot coalesce with it at a nonzero axis distance.
                if self.partial_zone(edge).is_some() {
                    return None;
                }
                return self.faces[f]
                    .edges
                    .contains(&e)
                    .then_some(Pinch::End(*tau, f, i));
            }
        }
        for (graze, edge, i) in [(a, b, 1), (b, a, 0)] {
            if let (Some(f), Some(e)) = (self.face_of(graze), self.edge_of(edge)) {
                return (self.edges[e].faces.contains(&f) && !self.faces[f].folds)
                    .then_some(Pinch::Rim(f, i));
            }
        }
        let (ea, eb) = (self.edge_of(a)?, self.edge_of(b)?);
        let (ra, rb) = (&self.edges[ea], &self.edges[eb]);
        if ea == eb {
            if self.zone_axis(a).is_some() {
                return None;
            }
            return Some(Pinch::Along(ra.faces[0], ra.faces[1]));
        }
        if ra.closed || rb.closed {
            return None;
        }
        let f = *ra.faces.iter().find(|f| rb.faces.contains(f))?;
        let v = *ra.verts.iter().find(|v| rb.verts.contains(v))?;
        let at = |r: &EdgeRec| {
            if r.verts[0] == v {
                r.range.0
            } else {
                r.range.1
            }
        };
        Some(Pinch::Corner(at(ra), at(rb), f))
    }

    /// The pinch Newton's method reaches from `q`, the curve's parameters near it.
    ///
    /// Its place is read off the curve's first sheet, as every place of the curve is ([`Net::node`]):
    /// the body's edge may stand off its face by as much as it was made to within, and a curve that ran
    /// on the face to a place on the edge would have a kink there as high as that, which no points put
    /// in fit.
    pub(super) fn pinched(&self, sys: Sys, m: Pinch, q: [Vec2; 2]) -> Option<Node> {
        let Sys::Cross(a, b) = sys else { return None };
        // One edge's two places may stand a period apart: the pinch is one place, and each sheet's
        // own is brought back beside where its contact came from.
        let near = match m {
            Pinch::Swallowtail(_) if a != b => self.on_first(sys, &Node { q, p: Point3::ZERO })?[1],
            _ if a == b => self.rolled(b, q[1], q[0]),
            _ => q[1],
        };
        let mid = q[0].lerp(near, 0.5);
        match m {
            Pinch::Join(e, i) => self.joined_fold(sys, e, i, q),
            Pinch::End(end, f, i) | Pinch::Fold(end, f, i) => {
                let (cap, edge) = if i == 1 { (a, b) } else { (b, a) };
                let from = self.sheets[edge].at_instant(end, q[i]);
                let more = match m {
                    Pinch::Fold(..) if self.faces[f].still == Some(end) => Con::Drift(f),
                    Pinch::Fold(..) => Con::Bend(f),
                    _ => Con::Rate(f),
                };
                let place = self.sheets[edge].point(q[i])?;
                let w = self
                    .end_curves(edge, end)
                    .into_iter()
                    .filter_map(|on| {
                        let at = match on {
                            Sys::On(_, Con::CapBranch(_, true)) => Vec2::new(0., q[i].y),
                            _ => from,
                        };
                        self.onto(on, [at; 2], &[(0, more)])
                    })
                    .min_by(|u, v| u.p.dist(place).total_cmp(&v.p.dist(place)))?;
                let y = self.sheets[edge].generator(w.q[0])?.1;
                let c = self.inverse(cap, end, y, Some(q[1 - i]))?;
                self.node(sys, if i == 1 { [c, w.q[0]] } else { [w.q[0], c] })
            }
            Pinch::Across(end, f, i) => {
                let (cap, graze) = if i == 1 { (a, b) } else { (b, a) };
                let from = self.sheets[graze].at_instant(end, q[i]);
                let on = Sys::On(graze, Con::Tau(end));
                let far = |w: &Node| (w.q[0] - from).norm();
                let w = (self.smooth_between(f, self.face_of(graze)?))
                    .filter_map(|e| Some((e, self.onto(on, [from, from], &[(0, Con::Side(e))])?)))
                    // The side of an edge runs on past its ends.
                    .filter(|(e, w)| {
                        let own = self.sheets[graze].generator(w.q[0]);
                        own.is_some_and(|(_, y)| self.on_edge(*e, y))
                    })
                    .map(|(_, w)| w)
                    .min_by(|x, y| far(x).total_cmp(&far(y)))?;
                let y = self.sheets[graze].generator(w.q[0])?.1;
                let c = self.inverse(cap, end, y, Some(q[1 - i]))?;
                self.node(sys, if i == 1 { [c, w.q[0]] } else { [w.q[0], c] })
            }
            Pinch::Corner(ta, tb, f) => {
                let from = Vec2::new(mid.x, ta);
                let w = self.onto(Sys::On(a, Con::Par(ta)), [from, from], &[(0, Con::Rate(f))])?;
                Some(Node {
                    q: [w.q[0], Vec2::new(w.q[0].x, tb)],
                    p: w.p,
                })
            }
            Pinch::Rim(f, i) => {
                let (graze, edge) = if i == 1 { (a, b) } else { (b, a) };
                let size = |c: &Con| {
                    self.con(edge, q[i], *c)
                        .map_or(f64::INFINITY, |v| v.0.abs())
                };
                let own =
                    (self.grazing(f).into_iter()).min_by(|a, b| size(a).total_cmp(&size(b)))?;
                let w = self.onto(Sys::On(edge, own), [q[i]; 2], &[(0, Con::Bend(f))])?;
                let (tau, y) = self.sheets[edge].generator(w.q[0])?;
                let g = self.inverse(graze, tau, y, Some(q[1 - i]))?;
                // Another of the face's grazing sheets may be the one that passes there.
                let (_, own) = self.sheets[graze].generator(g)?;
                if own.dist(y) > SAME {
                    return None;
                }
                self.node(sys, if i == 1 { [g, w.q[0]] } else { [w.q[0], g] })
            }
            Pinch::Along(..) | Pinch::Swallowtail(_) => {
                let (one, two) = match m {
                    Pinch::Along(f, g) => (Con::Rate(f), Con::Rate(g)),
                    Pinch::Swallowtail(f) => (Con::Bend(f), Con::Turn(f)),
                    _ => return None,
                };
                let mut w = self.onto(Sys::On(a, one), [mid, mid], &[(0, two)]);
                if let Pinch::Swallowtail(f) = m {
                    let far = |w: &Node| (w.q[0] - mid).norm();
                    let knots = self.swallowtails_on_knots(a, f, mid);
                    w = (w.into_iter().chain(knots)).min_by(|a, b| far(a).total_cmp(&far(b)));
                }
                // The two also run into one where the face is held in its own surface for an
                // instant and its rate past that does not change.
                if let Pinch::Swallowtail(f) = m
                    && let Some(at) = self.faces[f].still
                {
                    let from = Vec2::new(at, mid.y);
                    let held =
                        self.onto(Sys::On(a, Con::Tau(at)), [from; 2], &[(0, Con::Drift(f))]);
                    let far = |w: &Node| (w.q[0].x - mid.x).abs();
                    w = (w.into_iter().chain(held)).min_by(|a, b| far(a).total_cmp(&far(b)));
                }
                let mut w = w?;
                w.q[1] = if a == b {
                    self.rolled(b, w.q[0], q[1])
                } else {
                    let (tau, y) = self.sheets[a].generator(w.q[0])?;
                    self.inverse(b, tau, y, Some(q[1]))?
                };
                Some(w)
            }
        }
    }

    /// The swallowtails of the grazing sheet `s` of the spline face `f` that lie on a knot next to its place
    /// at `q`: there the fold's turn ([`Con::Turn`]), which goes with a third derivative of the face, jumps
    /// past zero from one of its polynomial pieces to the next, and is zero nowhere near.
    fn swallowtails_on_knots(&self, s: usize, f: usize, q: Vec2) -> Vec<Node> {
        let sh = &self.sheets[s];
        let Some((u, v)) = sh.face_uv_jet(q) else {
            return Vec::new();
        };
        let mut found = Vec::new();
        for ((along_v, at), knots) in ([(false, u.value()), (true, v.value())].into_iter())
            .zip(spline::knots(&self.faces[f].surface))
        {
            let k = knots.partition_point(|&t| t <= at);
            let next = [k.checked_sub(1), Some(k)].into_iter().flatten();
            for &t in next.filter_map(|k| knots.get(k)) {
                // Not the ends, past which there is no other piece.
                if t <= knots[0] || t >= knots[knots.len() - 1] {
                    continue;
                }
                let knot = Con::Knot(along_v, t);
                let Some(w) = self.onto(Sys::On(s, Con::Bend(f)), [q, q], &[(0, knot)]) else {
                    continue;
                };
                // As far to either side as the turn's own differences are read over, and as much
                // again, so that none of them is taken across the knot.
                let turn = |side: f64| {
                    let (_, g) = self.con(s, w.q[0], knot)?;
                    let step = (sh.hi - sh.lo) * f64::EPSILON.cbrt();
                    let way = g * (1.0 / g.norm());
                    let d = way * (2.0 * side * step.x.max(step.y));
                    Some(self.con(s, w.q[0] + d, Con::Turn(f))?.0)
                };
                if (turn(-1.0).zip(turn(1.0))).is_some_and(|(a, b)| a * b < 0.0) {
                    found.push(w);
                }
            }
        }
        found
    }

    /// The curve's way at `z` in the sense `sense`: its determinants' own, or against it.
    fn heading(&self, sys: Sys, z: &Node, sense: f64) -> Option<([Vec2; 2], Vec3)> {
        let (r, x) = self.tangent(sys, z)?;
        Some((r.map(|r| r * sense), x * sense))
    }

    /// How far, across the chord from `z` to `n`, the curve's own point nearest halfway stands
    /// from the cubic with the curve's points and ways at both (Hermite's, over the chord's
    /// length). A step that jumped to another branch, or cut a bend, does not find the curve
    /// there; one that holds the curve does, to the fourth power of its length.
    fn strays(&self, sys: Sys, z: &Node, n: &Node, sense: f64) -> Option<f64> {
        let ((r0, x0), (r1, x1)) = (self.heading(sys, z, sense)?, self.heading(sys, n, sense)?);
        let l = z.p.dist(n.p);
        let half = |k: usize| z.q[k].lerp(n.q[k], 0.5) + (r0[k] - r1[k]) * (l / 8.0);
        let m = self.onto(sys, [half(0), half(1)], &[])?;
        let d = m.p - (z.p.lerp(n.p, 0.5) + (x0 - x1) * (l / 8.0));
        let u = (n.p - z.p) / l;
        // Beyond either end is no point between them.
        let at = (m.p - z.p).dot(u);
        (at > 0.0 && at < l).then(|| (d - u * d.dot(u)).norm())
    }

    /// Whether the way from the one contact to the other has turned about between `z` and `n`.
    fn swapped(&self, sys: Sys, z: &Node, n: &Node) -> bool {
        // Between their places on the sheet, the same one: they are changed over where it turns.
        let apart = |z: &Node| self.on_first(sys, z).map(|q| q[1] - q[0]);
        self.pinch(sys).is_some_and(Pinch::turns)
            && (apart(z).zip(apart(n))).is_some_and(|(a, b)| a.dot(b) < 0.0)
    }

    /// The start of the curve, as the end of a step from `z` to `n` that comes back to it: the
    /// curve's point between the two, moved along it to where it stands nearest, is the start,
    /// touched by the same points of the body.
    fn returns(&self, sys: Sys, z: &Node, n: &Node, start: &Node) -> Option<Node> {
        let d = n.p - z.p;
        let share = (start.p - z.p).dot(d) / d.dot(d);
        // Between the two, not across the curve's far side: no farther from either than they are
        // from each other.
        let far = z.p.dist(start.p).max(n.p.dist(start.p));
        if !(share > 0.0 && share <= 1.0 && far <= d.norm()) {
            return None;
        }
        let w = self.nearest(sys, z, n, share, start.p)?;
        let same = w.p.dist(start.p) <= SAME && {
            let (own, first) = (self.contacts(sys, &w)?, self.contacts(sys, start)?);
            own.iter().zip(&first).all(|(a, b)| a.y.dist(b.y) <= SAME)
        };
        same.then_some(Node { q: w.q, p: start.p })
    }

    /// The curve's point nearest `p`, from the one `share` of the way from its point `z` to its
    /// point `n`.
    fn nearest(&self, sys: Sys, z: &Node, n: &Node, share: f64, p: Point3) -> Option<Node> {
        let mut w = self.onto(
            sys,
            [z.q[0].lerp(n.q[0], share), z.q[1].lerp(n.q[1], share)],
            &[],
        )?;
        for _ in 0..NEWTON {
            let (r, x) = self.tangent(sys, &w)?;
            let a = (p - w.p).dot(x);
            let Some(to) = self.onto(sys, [w.q[0] + r[0] * a, w.q[1] + r[1] * a], &[]) else {
                break;
            };
            if to.p.dist(p) >= w.p.dist(p) {
                break;
            }
            w = to;
        }
        Some(w)
    }

    /// The step of the curve followed through `nodes` that runs through `p`, and its point there.
    pub(super) fn on_nodes(&self, sys: Sys, nodes: &[Node], p: Point3) -> Option<(usize, Node)> {
        nodes.windows(2).enumerate().find_map(|(i, w)| {
            let d = w[1].p - w[0].p;
            // A step's curve strays from its chord by far less than its length.
            if off_chord(p, w[0].p, w[1].p) > d.norm() {
                return None;
            }
            let share = ((p - w[0].p).dot(d) / d.dot(d)).clamp(0.0, 1.0);
            let at = self.nearest(sys, &w[0], &w[1], share, p)?;
            let far = at.p.dist(w[0].p).max(at.p.dist(w[1].p));
            (at.p.dist(p) <= SAME && far <= d.norm() + SAME).then_some((i, at))
        })
    }

    /// Cuts every curve at the corners it runs through. A step along a curve tells nothing of a
    /// stretch between its two ends that the body holds: another curve that ends at the corners
    /// either end of such a stretch does. Of the pieces those the body holds are let go, and those
    /// followed twice, from either side of such a stretch, kept once.
    fn cut_at_corners(&mut self) -> Result<()> {
        let mut out: Vec<WallCurve> = Vec::new();
        for c in std::mem::take(&mut self.curves) {
            self.run.poll()?;
            let mut cuts = Vec::new();
            for (k, v) in self.corners.iter().enumerate() {
                if c.ends.contains(&k) || v.contacts.is_empty() {
                    continue;
                }
                let Some((i, at)) = self.on_nodes(c.sys, &c.nodes, v.p) else {
                    continue;
                };
                // By the same points of the body.
                let same = self.contacts(c.sys, &at).is_some_and(|own| {
                    (own.iter()).all(|o| v.contacts.iter().any(|c| self.same(v.p, c, o)))
                });
                if same {
                    cuts.push((i, at.p.dist(c.nodes[i].p), at, k));
                }
            }
            if cuts.is_empty() {
                out.push(c);
                continue;
            }
            cuts.sort_by(|a, b| (a.0, a.1).partial_cmp(&(b.0, b.1)).unwrap());
            let (mut from, mut nodes, mut next) = (c.ends[0], vec![c.nodes[0]], 1);
            let last = (
                c.nodes.len() - 1,
                f64::INFINITY,
                c.nodes[c.nodes.len() - 1],
                c.ends[1],
            );
            for (i, _, at, k) in cuts.into_iter().chain([last]) {
                let upto = if k == c.ends[1] { i } else { i + 1 };
                nodes.extend(
                    c.nodes[next..upto.max(next)]
                        .iter()
                        .filter(|n| n.p.dist(at.p) > SAME),
                );
                nodes.push(at);
                next = upto.max(next);
                // The ones by the cut before are it.
                let first = nodes[0].p;
                let mut n = 0;
                nodes.retain(|w| (std::mem::replace(&mut n, 1) == 0) || w.p.dist(first) > SAME);
                let whole = std::mem::replace(&mut nodes, vec![at]);
                let ends = [std::mem::replace(&mut from, k), k];
                if whole.len() < 2 {
                    continue;
                }
                let Some((_, m)) = self.middle(c.sys, &whole) else {
                    return Err(unsupported(&format!(
                        "{} cut at a corner it runs through, with no middle",
                        self.title(c.sys)
                    )));
                };
                if self.hidden(c.sys, m.p)?.is_none() {
                    let beside = self.parted(c.sys, &whole);
                    out.push(WallCurve {
                        sys: c.sys,
                        nodes: whole,
                        ends,
                        beside,
                        eased: [None; 2],
                    });
                }
            }
        }
        for c in out {
            let twice = (self.curves.iter()).any(|o| {
                o.sys == c.sys
                    && (o.ends == c.ends || o.ends == [c.ends[1], c.ends[0]])
                    && c.ends[0] != c.ends[1]
                    && (self.middle(c.sys, &c.nodes))
                        .is_some_and(|(_, m)| self.on_nodes(c.sys, &o.nodes, m.p).is_some())
            });
            if !twice {
                self.curves.push(c);
            }
        }
        Ok(())
    }

    /// The pinch the curve runs into from `z` the way `way`, where it does: followed to it by
    /// halves of the way left, its two contacts come nearer each other each time, until the points
    /// found run into the pinch itself. Neither contact passes a fold on the way to a swallowtail:
    /// where one's bend changes its sign the points found are another pair's.
    fn runs_into(&self, sys: Sys, z: &Node, way: Vec3) -> Option<Node> {
        let m = self
            .pinch(sys)
            .filter(|m| m.turns() || matches!(m, Pinch::Fold(..)))?;
        let w = self
            .pinched(sys, m, z.q)
            .filter(|w| (w.p - z.p).dot(way) > 0.0)?;
        let sheets = self.sheets_of(sys);
        if let Pinch::Fold(end, f, i) = m {
            let sh = &self.sheets[sheets[i]];
            // A zero of the extended surface can be beyond a trim.
            // There is then a side to meet before the contacts coalesce.
            if !self.on_face(f, sh.generator(w.q[i])?.1) {
                return None;
            }
            let mut z = *z;
            for _ in 0..HALVINGS {
                let d = z.p.dist(w.p);
                if d <= SAME {
                    return Some(w);
                }
                let t = sh.instant(z.q[i])?.0;
                let mid = t + (end - t) * 0.5;
                let q = [z.q[0].lerp(w.q[0], 0.5), z.q[1].lerp(w.q[1], 0.5)];
                let half = self.onto(sys, q, &[(i, Con::Tau(mid))])?;
                if half.p.dist(w.p) >= d || !self.charted(sys, &half) {
                    return None;
                }
                z = half;
            }
            return None;
        }
        let gap =
            |n: &Node| (self.on_first(sys, n)).map_or(f64::INFINITY, |q| (q[1] - q[0]).norm());
        let folds = |n: &Node| match m {
            Pinch::Swallowtail(f) => {
                let bend = |k: usize| self.con(sheets[k], n.q[k], Con::Bend(f)).map(|b| b.0 > 0.0);
                Some([bend(0), bend(1)])
            }
            _ => None,
        };
        let side = folds(z);
        let mut z = *z;
        let mut g = gap(&z);
        for _ in 0..HALVINGS {
            if z.p.dist(w.p) <= SAME {
                return Some(w);
            }
            let half = self.onto(
                sys,
                [z.q[0].lerp(w.q[0], 0.5), z.q[1].lerp(w.q[1], 0.5)],
                &[],
            )?;
            let then = gap(&half);
            if then >= g || half.p.dist(w.p) >= z.p.dist(w.p) || folds(&half) != side {
                return None;
            }
            // Where the last two points say the contacts meet: the two sheets' equations lose
            // their rank at the pinch, so no point much nearer it is solved. The curve turns back
            // there with its contacts changed over, so its way from the pinch goes with the square
            // of the way between their places on the sheet, and their fourth power is left out.
            let met = half.p + (half.p - z.p) * (then * then / (g * g - then * then));
            if met.dist(w.p) <= SAME {
                return Some(w);
            }
            (z, g) = (half, then);
        }
        None
    }

    /// The curve that leaves the pinch `w`, where it turns back, as its two contacts part, followed; `None` where none
    /// does on the wall. The two contacts lie on one line along the point's velocity through the
    /// body's frame there, which gives where Newton's method starts from.
    fn parting(
        &self,
        sys: Sys,
        m: Pinch,
        w: Node,
        crew: &Crew,
    ) -> Result<Option<(Vec<Node>, Stop)>> {
        let Sys::Cross(a, b) = sys else {
            return Ok(None);
        };
        let Some((tau, y)) = self.sheets[a].generator(w.q[0]) else {
            return Ok(None);
        };
        if let Pinch::Join(e, i) = m {
            return self.parting_at(sys, w, &|h| self.step_from_join(sys, w, e, i, h), crew);
        }
        if let Pinch::Fold(end, f, i) = m {
            // At a cap fold the first two time derivatives vanish.
            // A negative cubic into the motion places the corner inside.
            // Confirm it on the trimmed solid, allowing for the residual
            // of the solved corner as well as coordinate rounding.
            if self.inward_fold(sys, &w, end, f).is_some() {
                return Ok(None);
            }
            // At higher order contact the return curve may have zero
            // spatial velocity. Continue in contact time at departure.
            let s = [a, b][i];
            let speed = self.carve.speed(w.p);
            let at = |h: f64| {
                let t = end + (h / speed).min(0.5).copysign(0.5 - end);
                let mut q = w.q;
                let (_, dt) = self.sheets[s].instant(q[i])?;
                q[i] = q[i] + dt * ((t - end) / dt.dot(dt));
                let z = self.onto(sys, q, &[(i, Con::Tau(t))])?;
                (z.p.dist(w.p) > SAME && self.charted(sys, &z)).then_some(z)
            };
            return self.parting_at(sys, w, &at, crew);
        }
        if let Pinch::Across(end, _, i) = m {
            // The point's place in the body at the end lies past the edge on its way through the body,
            // and the one it touched before on the near side: from as far off either way.
            let (cap, graze) = if i == 1 { (a, b) } else { (b, a) };
            let speed = self.carve.motion.body_twist(end).at(y).norm();
            let at = |h: f64| {
                let gone = (h / speed).min(0.5);
                let tau = if end > 0.5 { end - gone } else { end + gone };
                let half = (self.carve.pose(tau).inverse().point(w.p) - y) * 0.5;
                let on = self.inverse(cap, end, y - half, Some(w.q[1 - i]))?;
                let by = self.inverse(graze, tau, y + half, Some(w.q[i]))?;
                let q = if i == 1 { [on, by] } else { [by, on] };
                self.onto(sys, q, &[(i, Con::Tau(tau))])
            };
            return self.parting_at(sys, w, &at, crew);
        }
        let v = self.carve.motion.body_twist(tau).at(y);
        // The two contacts' ways from the pinch along the sheet: there its map drops rank, and the
        // points either way along the way it does run into one, `d·Δx + u·Δτ = 0` for the sheet's
        // slopes. (The point may be at rest, `u = 0`: the instants alone part the two then.)
        if !matches!(m, Pinch::Along(..) | Pinch::Swallowtail(_)) {
            return Ok(None);
        }
        let Some(((_, u, x), (_, dt))) = self.sheets[a]
            .d1(w.q[0])
            .zip(self.sheets[a].instant(w.q[0]))
        else {
            return Ok(None);
        };
        // By a length of the point's way through the body, but no more than the motion's time.
        let scale = v.norm().recip().min(0.5 / self.side);
        let r = if dt.y == 0.0 {
            Vec2::new(1.0, -u.dot(x) / x.dot(x))
        } else {
            // Of a sheet whose first parameter is no instant, the way the map drops rank along.
            let (uu, uv, vv) = (u.dot(u), u.dot(x), x.dot(x));
            if uu > vv {
                Vec2::new(-uv / uu, 1.0)
            } else {
                Vec2::new(1.0, -uv / vv)
            }
        };
        let r = r * (scale / dt.dot(r));
        if !(r.x.is_finite() && r.y.is_finite()) {
            return Ok(None);
        }
        let at = |h: f64| {
            let q = [w.q[0] + r * h, w.q[1] - r * h];
            let tau = self.sheets[a].instant(q[0])?.0;
            self.onto(sys, q, &[(0, Con::Tau(tau))])
        };
        self.parting_at(sys, w, &at, crew)
    }

    /// The curve of `sys` out of its point `w`, where its sheets are tangent, followed from the
    /// farthest place short of the stated resolution at which `at` finds it on the wall, by the
    /// length to look for it at; `None` where it finds none.
    fn parting_at(
        &self,
        sys: Sys,
        w: Node,
        at: &dyn Fn(f64) -> Option<Node>,
        crew: &Crew,
    ) -> Result<Option<(Vec<Node>, Stop)>> {
        // Of two charts of one set, those that hold the place part there; another's curve starts
        // farther off, where a side of it is crossed.
        if !self.charted(sys, &w) {
            return Ok(None);
        }
        let mut h = self.side;
        while h > SAME {
            if let Some(z) = at(h)
                && z.p.dist(w.p) <= self.side
                && !self.one_contact(sys, &z)
                && self.flanks(sys, &z).is_some()
                && self.hidden(sys, z.p)?.is_none()
            {
                let (rest, stop) = self.walk(sys, z, z.p - w.p, false, crew)?;
                let mut nodes = vec![w];
                nodes.extend(rest);
                return Ok(Some((nodes, stop)));
            }
            h *= 0.5;
        }
        Ok(None)
    }

    /// The face of a grazing sheet of `sys`, a cylinder or a cone, that whole rulings of graze at
    /// one instant between `z` and `n`.
    ///
    /// The rate runs along each ruling as a line does, `n·(A₀ + l·A₁)` ([`ruled`]). A sheet by the
    /// instant and the place round the face solves that for the one place `l`, and has none where
    /// `n·A₁` is nothing. A grazing point there has `n·A₀` nothing too, so its whole ruling grazes,
    /// and `A₀` and `A₁` run along one line, so that the circle where they cancel does as well.
    fn whole_rulings(&self, sys: Sys, z: &Node, n: &Node) -> Option<usize> {
        let sheets = self.sheets_of(sys);
        sheets.iter().enumerate().find_map(|(i, &s)| {
            let SheetMap::Graze {
                form: ClosedForm::Linear { .. },
                ..
            } = &self.sheets[s].map
            else {
                return None;
            };
            let f = self.face_of(s)?;
            let turned = |z: &Node| {
                let (tau, y) = self.sheets[s].generator_jet(z.q[i])?;
                let tw = self.carve.motion.body_twist_jet(tau)?;
                Some(ruled::factors(&self.faces[f].surface, tw, y)?.1.value())
            };
            (turned(z)? * turned(n)? <= 0.0).then_some(f)
        })
    }

    /// Whether border `k`'s value at the start of a step `h` long stands within [`SAME`] of zero
    /// along the step, by its change over it.
    fn near_zero(&self, a: &[f64], b: &[f64], k: usize, h: f64) -> bool {
        a[k].abs() * h <= SAME * (a[k] - b[k]).abs()
    }

    /// Whether the corner `start` of a curve is held by the contact that holds `bad`, its first place,
    /// less than `tol::LINEAR` deep but deeper than rounding: the curve then goes from it under the wall
    /// that contact is on, and there is no place between where it comes out. Where the wall does go
    /// this way after all, its regions do not close, or run on over the gap, and are refused.
    fn sunk(&self, sys: Sys, start: &Node, bad: &Node) -> Result<bool> {
        if self.ball_entry(sys, start, bad).is_some() {
            return Ok(true);
        }
        let Some((t, _)) = self.hidden(sys, bad.p)? else {
            return Ok(false);
        };
        let t = self.deepest_about(sys, start.p, self.deepest_about(sys, bad.p, t));
        Ok(self.held_past_rounding(start.p, t))
    }

    /// Where between `good`, on the wall, and `bad`, held by the body, a third contact first
    /// comes: the point the curve's sheets share with the sheet of the body feature the body
    /// holds it deepest by there.
    fn triple(&self, sys: Sys, good: Node, bad: Node) -> Result<Option<(Node, Contact)>> {
        let (mut good, mut bad) = (good, bad);
        let Some((mut t, _)) = self.hidden(sys, bad.p)? else {
            return Ok(None);
        };
        for _ in 0..HALVINGS {
            let d = bad.p - good.p;
            if d.norm() <= tol::LINEAR {
                break;
            }
            let half = |a: &Node, b: &Node| {
                self.onto(
                    sys,
                    [a.q[0].lerp(b.q[0], 0.5), a.q[1].lerp(b.q[1], 0.5)],
                    &[],
                )
            };
            // The sheet that hides the one may be solved for from afar: it is what first does where
            // it meets the curve between the two, and what is past that is hidden too.
            if let Some((w, more)) = self.third_at(sys, bad, t)?
                && (0.0..=d.norm2()).contains(&(w.p - good.p).dot(d))
            {
                let past = match half(&w, &bad) {
                    _ if w.p.dist(bad.p) <= SAME => true,
                    Some(past) => self.hidden(sys, past.p)?.is_some(),
                    None => false,
                };
                if past {
                    return Ok(Some((w, more)));
                }
            }
            let Some(m) = half(&good, &bad) else {
                return Ok(None);
            };
            match self.hidden(sys, m.p)? {
                Some(at) => (bad, t) = (m, at.0),
                None => good = m,
            }
        }
        self.third_at(sys, bad, t)
    }

    /// The point near `bad`, on the curve of `sys`, that a third sheet meets it at: the nearest
    /// that nothing hides, of the sheets of what of the body is at `bad` at the instant `t`; and
    /// that sheet's contact there. No farther than a cell is wide, as `bad` is an end of the one step of
    /// the curve it is looked for on, or nearer its other end, and no step is longer; what lies farther is
    /// no answer, and the curve is refused as lost.
    fn third_at(&self, sys: Sys, bad: Node, t: f64) -> Result<Option<(Node, Contact)>> {
        let t = self.deepest_about(sys, bad.p, t);
        let y = self.carve.motion.rate(t).0.inverse().point(bad.p);
        let sheets = self.sheets_of(sys);
        let own = self.contacts(sys, &bad).unwrap_or_default();
        let (fs, es) = self.parts(y, self.side);
        let mut named: Vec<usize> = es
            .iter()
            .filter(|&&e| self.sweeps(e))
            .filter_map(|&e| self.edge_sheet(e))
            .collect();
        for &f in &fs {
            if self.faces[f].held {
                named.extend(self.cap_sheet(f, 0.0));
                continue;
            }
            named.extend(self.grazes(f));
            for end in [0.0, 1.0] {
                if (t - end).abs() * self.carve.speed(bad.p) <= self.side {
                    named.extend(self.cap_sheet(f, end));
                }
            }
            named.extend(self.faces[f].still.and_then(|at| self.cap_sheet(f, at)));
        }
        let mut best: Option<(f64, Node, Contact)> = None;

        for c in named {
            let Some(q) = self.inverse(c, t, y, None) else {
                continue;
            };
            // A contact the curve has already is no third one.
            if sheets.contains(&c)
                && own
                    .iter()
                    .any(|o| self.same(bad.p, o, &Contact { tau: t, y }))
            {
                continue;
            }
            // Told from the contact it may run into, where there is one.
            let i = (0..sheets.len()).find(|&i| self.shared(sheets[i], c).is_some());

            let Some((w, more)) = self.third(sys, &bad, i.unwrap_or(0), c, q, t) else {
                continue;
            };
            let far = w.p.dist(bad.p);

            if far > self.side || best.as_ref().is_some_and(|b| b.0 <= far) {
                continue;
            }
            if self.hidden(sys, w.p)?.is_none() {
                best = Some((far, w, more));
            }
        }
        Ok(best.map(|b| (b.1, b.2)))
    }

    /// The point near `from` where the curve of `sys` meets the sheet `c`, near its parameters `q`,
    /// the third contact told from that of the curve's sheet `i`; and that contact, where it lies on
    /// the sheet's own face or edge and is none of the curve's. `t` is the instant a held face's
    /// sheet is touched at.
    fn third(
        &self,
        sys: Sys,
        from: &Node,
        i: usize,
        c: usize,
        q: Vec2,
        t: f64,
    ) -> Option<(Node, Contact)> {
        let sheets = self.sheets_of(sys);
        let (mut meet, cons) = Self::eqs_of(sys);
        let mut all = sheets.clone();
        all.push(c);
        let mut qs = from.q[..sheets.len()].to_vec();
        qs.push(q);
        meet.push((i, sheets.len()));
        self.solve(&all, &mut qs, &meet, &cons)?;
        let w = self.node(sys, [qs[0], qs[sheets.len() - 1]])?;
        let qc = qs[sheets.len()];
        let (tau, y) = match self.held_face(c) {
            // On a held face's sheet, the point the body holds there at the instant itself.
            Some(_) => (t, self.carve.pose(t).inverse().point(w.p)),
            None => self.sheets[c].generator(qc)?,
        };
        let twice = |o: &Contact| {
            o.y.dist(y) <= SAME && (o.tau - tau).abs() * self.carve.speed(w.p) <= SAME
        };

        (self.held(c, qc, y) && !self.contacts(sys, &w)?.iter().any(twice))
            .then_some((w, Contact { tau, y }))
    }

    /// Where the curve of `sys` ends that comes to `w`, on a fold of its sheet `i`, a grazing sheet
    /// of face `f`: the point just short of it that an edge of the face touches too (the module's
    /// words on folds). The place of the point in the body's frame runs in the face there, and first
    /// reaches the edge after as long as its way to it takes. Or, beside a swallowtail, that the
    /// face itself touches again. As in [`Net::third_at`] no farther off than a step is long.
    fn before_fold(
        &self,
        sys: Sys,
        i: usize,
        f: usize,
        w: &Node,
    ) -> Result<Option<(Node, Contact)>> {
        let s = self.sheets_of(sys)[i];
        let Some(at) = self.contacts(sys, w).map(|c| c[i]) else {
            return Ok(None);
        };
        let way = -self.carve.motion.body_twist(at.tau).at(at.y);
        let n = self.normal(f, at.y);
        let mut best: Option<(f64, Node, Contact)> = None;
        for &e in self.faces[f].edges.iter().filter(|&&e| self.sweeps(e)) {
            let ed = &self.edges[e];
            let foot = |y: Point3| {
                let t = ed.curve.project(y, ed.range.0, ed.range.1);
                let (p, d) = ed.curve.d1(t);
                (t, p, n.cross(d))
            };
            let (_, p, m) = foot(at.y);
            let after = (p - at.y).dot(m) / way.dot(m);
            let Some(c) = self.edge_sheet(e).filter(|_| after.is_finite()) else {
                continue;
            };
            let q = Vec2::new(at.tau + after, foot(at.y + way * after).0);
            let Some((z, more)) = self.third(sys, w, i, c, q, q.x) else {
                continue;
            };
            let far = z.p.dist(w.p);
            let short = self.con(s, z.q[i], Con::Bend(f)).is_some_and(|b| b.0 > 0.0);
            if !short || far > self.side || best.as_ref().is_some_and(|b| b.0 <= far) {
                continue;
            }
            if self.hidden(sys, z.p)?.is_none() {
                best = Some((far, z, more));
            }
        }
        for (from, c, q, t) in self.before_swallowtail(sys, i, f, w).unwrap_or_default() {
            let Some((z, more)) = self.third(sys, &from, i, c, q, t) else {
                continue;
            };
            let far = z.p.dist(w.p);
            let short = self.con(s, z.q[i], Con::Bend(f)).is_some_and(|b| b.0 > 0.0);
            if !short || far > self.side || best.as_ref().is_some_and(|b| b.0 <= far) {
                continue;
            }
            if self.hidden(sys, z.p)?.is_none() {
                best = Some((far, z, more));
            }
        }
        Ok(best.map(|b| (b.1, b.2)))
    }

    /// Where to look from for the place at which the curve of `sys`, which comes to `w` on a fold of
    /// its grazing sheet `i` beside a swallowtail, touches face `f` a second time: a point of the curve,
    /// and that contact's sheet, its parameters and its instant.
    ///
    /// Short of the fold the height of the point's place over the face goes, `σ` after its contact, as
    /// `a·σ²/2 + c·σ³/6 + d·σ⁴/24`. Where `c` is small and `d` over zero that is under zero only between
    /// two zeros near its contact, too little to show, and touches zero at one more place just where
    /// `a = c²/(3d)`, at `σ = −2c/d`. `d` is read by central differences of `c`, the cube root of
    /// rounding apart ([`Con::Turn`]): it says only where to look from.
    fn before_swallowtail(
        &self,
        sys: Sys,
        i: usize,
        f: usize,
        w: &Node,
    ) -> Option<Vec<(Node, usize, Vec2, f64)>> {
        let s = self.sheets_of(sys)[i];
        let at = self.contacts(sys, w)?[i];
        let third = |t: f64| {
            let pose = self.carve.motion.pose_jet(Jet::var(2, t))?;
            let y = pose.back_vector(Jet3::constant(w.p - Point3::ZERO) - pose.t);
            Some(self.level(f, y).0.d([0, 0, 3]))
        };
        let step = f64::EPSILON.cbrt();
        let c = third(at.tau)?;
        let d = (third(at.tau + step)? - third(at.tau - step)?) / (2.0 * step);
        if d.is_nan() || d <= 0.0 {
            return None;
        }
        let (r, _) = self.tangent(sys, w)?;
        let slope = self.con(s, w.q[i], Con::Bend(f))?.1.dot(r[i]);
        let l = c * c / (3.0 * d) / slope;
        let from = self.onto(sys, [w.q[0] + r[0] * l, w.q[1] + r[1] * l], &[])?;
        let t = self.contacts(sys, &from)?[i].tau - 2.0 * c / d;
        let y = self.carve.pose(t).inverse().point(from.p);
        let seen = |s: usize| Some((from, s, self.inverse(s, t, y, None)?, t));
        Some(self.grazes(f).filter_map(seen).collect())
    }

    /// Whether `q`, touched by the body point `y`, lies on sheet `s`'s own face or edge, within the
    /// motion.
    fn held(&self, s: usize, q: Vec2, y: Point3) -> bool {
        if let Some(h) = self.held_face(s) {
            return self.covers(h, y).is_some();
        }
        let sh = &self.sheets[s];
        let Some((tau, _)) = sh.generator(q) else {
            return false;
        };
        let slack = tol::LINEAR
            / self
                .carve
                .speed(sh.point(q).unwrap_or(y))
                .max(f64::MIN_POSITIVE);
        tau >= -slack
            && tau <= 1.0 + slack
            && match (self.face_of(s), self.edge_of(s)) {
                (Some(f), _) => self.on_face(f, y),
                (_, Some(e)) => self.on_edge(e, y),
                _ => false,
            }
    }

    /// The instant of the depth's top about `t`, climbed to by steps halved until the point moves
    /// less than `tol::LINEAR` through the body's frame over one.
    fn deepest_about(&self, sys: Sys, p: Point3, t: f64) -> f64 {
        let s = self.carve.speed(p).max(f64::MIN_POSITIVE);
        let on = (self.on_held(sys)).filter(|_| self.carve.depth(p, t) <= tol::LINEAR);
        let depth = |t: f64| on.map_or_else(|| self.carve.depth(p, t), |h| self.within(h, p, t));
        let (mut t, mut d) = (t, depth(t));
        let mut h = self.side / s;
        while h * s > tol::LINEAR {
            let mut moved = false;
            for x in [t - h, t + h] {
                let x = x.clamp(0.0, 1.0);
                let dx = depth(x);
                if dx > d {
                    (t, d, moved) = (x, dx, true);
                }
            }
            if !moved {
                h *= 0.5;
            }
        }
        t
    }

    // The corners.

    /// Every system whose curve may pass through a point with `contacts`, its features those
    /// within `within` of each, with its parameters there.
    fn candidates(&self, contacts: &[Contact], within: f64, slack: f64) -> Vec<(Sys, [Vec2; 2])> {
        let mut out: Vec<(Sys, [Vec2; 2])> = Vec::new();
        let mut through: Vec<Vec<(usize, Vec2)>> = Vec::new();
        for c in contacts {
            let (fs, es) = self.parts(c.y, within);
            let at_end = [0.0, 1.0].into_iter().find(|e| (c.tau - e).abs() <= slack);
            let mut mine = Vec::new();
            for &e in &es {
                if let Some(own) = self.slid_with(e) {
                    let e = own[0];
                    let faces = self.edges[e].faces;
                    let on = faces.iter().find(|&&f| self.faces[f].flow.is_some());
                    if let Some(s) = on.and_then(|&f| self.cap_sheet(f, 0.0))
                        && let Some(q) = self.inverse(s, c.tau, c.y, None)
                    {
                        out.push((Sys::On(s, Con::Side(e)), [q, q]));
                    }
                    continue;
                }
                let Some(s) = self.edge_sheet(e) else {
                    continue;
                };
                let Some(q) = self.inverse(s, c.tau, c.y, None) else {
                    continue;
                };
                if let Some(end) = at_end
                    && (self.cycle.is_none() || (self.held_by(e).is_none() && end == 0.))
                {
                    out.push((Sys::On(s, Con::Tau(end)), [q, q]));
                }
                let stills = self.edges[e].faces.map(|f| self.faces[f].still);
                for at in stills.into_iter().flatten() {
                    if (c.tau - at).abs() <= slack {
                        out.push((Sys::On(s, Con::Tau(at)), [q, q]));
                    }
                }
                if let Some(h) = self.held_by(e) {
                    let g = self.other(e, h);
                    if !self.faces[g].held {
                        let on = self.trim_rates(e, g).into_iter();
                        out.extend(on.map(|c| (Sys::On(s, c), [q, q])));
                    }
                } else if self.edges[e].side.is_some() || self.shared_latitude(e) {
                    out.push((Sys::On(s, Con::Rate(self.edges[e].faces[0])), [q, q]));
                } else if self.edges[e].convex {
                    mine.push((s, q));
                    for f in self.edges[e].faces {
                        let on = self.grazing(f).into_iter();
                        out.extend(on.map(|c| (Sys::On(s, c), [q, q])));
                    }
                }
            }
            for &f in &fs {
                for s in self.grazes(f) {
                    if let Some(v) = self.ridge(s)
                        && self.grazes(f).find(|&g| self.ridge(g).is_some()) == Some(s)
                    {
                        let q = Vec2::new(c.tau, v);
                        if self.sheets[s]
                            .generator(q)
                            .is_some_and(|(_, y)| y.dist(c.y) <= within.max(SAME))
                        {
                            out.push((Sys::On(s, Con::Par(v)), [q, q]));
                        }
                    }
                    let Some(q) = self.inverse(s, c.tau, c.y, None) else {
                        continue;
                    };
                    if self.sheets[s]
                        .generator(q)
                        .is_none_or(|g| g.1.dist(c.y) > within.max(SAME))
                    {
                        continue;
                    }
                    // Where the sheet meets itself its curves leave from either side.
                    for q in [Some(q), self.around_from(s, q)].into_iter().flatten() {
                        mine.push((s, q));
                        out.extend(self.own_cuts(s).map(|c| (Sys::On(s, c), [q, q])));
                        if self.folded(s, q) {
                            // A fixed ruling along a smooth plane trim already
                            // has the edge's inward rate as its border equation.
                            let covered = self.at.face_sheets[f].iter().any(|&g| {
                                self.plane_ruling(f, g)
                                    && self.inverse(g, c.tau, c.y, None).is_some_and(|u| {
                                        self.sheets[g].generator(u).is_some_and(|(_, p)| {
                                            p.dist(c.y) <= crate::sweep::solid::grazing::FIT
                                        })
                                    })
                            }) && self.faces[f]
                                .edges
                                .iter()
                                .any(|&e| self.eased(e) == Some(f) && self.on_edge(e, c.y));
                            if !covered {
                                out.push((Sys::On(s, Con::Part(f, true)), [q, q]));
                            }
                        }
                        if let Some(end) = at_end
                            && (self.cycle.is_none() || end == 0.)
                        {
                            for sys in self.end_curves(s, end) {
                                out.push((sys, [q, q]));
                            }
                        }
                    }
                }
                if let Some(end) = at_end
                    .filter(|_| self.cycle.is_none())
                    .or(self.faces[f].held.then_some(0.0))
                    && let Some(s) = self.cap_sheet(f, end)
                    && let Some(q) = self.inverse(s, c.tau, c.y, None)
                {
                    mine.push((s, q));
                }
                if let Some(at) = self.faces[f].still
                    && (c.tau - at).abs() <= slack
                    && let Some(s) = self.cap_sheet(f, at)
                    && let Some(q) = self.inverse(s, c.tau, c.y, None)
                {
                    mine.push((s, q));
                }
            }
            for v in &self.verts {
                if v.p.dist(c.y) <= within.max(SAME)
                    && let Some(&e) = v.edges.iter().min()
                    && !self.edges[e].closed
                    && let Some(s) = self.edge_sheet(e)
                {
                    let ed = &self.edges[e];
                    let t = if self.verts[ed.verts[0]].p.dist(v.p) == 0.0 {
                        ed.range.0
                    } else {
                        ed.range.1
                    };
                    let q = Vec2::new(c.tau, t);
                    out.push((Sys::On(s, Con::Par(t)), [q, q]));
                }
            }
            through.push(mine);
        }
        for i in 0..through.len() {
            for j in i + 1..through.len() {
                if self.cycle.is_some() && (contacts[i].tau - contacts[j].tau).abs() == 1. {
                    continue;
                }
                for &(a, qa) in &through[i] {
                    for &(b, qb) in &through[j] {
                        if self.touch(a, b) || (a != b && self.home(a) == self.home(b)) {
                            continue;
                        }
                        out.push(if (a, qa.x) <= (b, qb.x) {
                            (Sys::Cross(a, b), [qa, qb])
                        } else {
                            (Sys::Cross(b, a), [qb, qa])
                        });
                    }
                }
            }
        }
        out
    }

    /// The corner at `p`, found or made, its contacts joined with `contacts`.
    pub(super) fn corner(
        &mut self,
        p: Point3,
        mut contacts: Vec<Contact>,
        todo: &mut Vec<usize>,
    ) -> usize {
        if self.cycle.is_some() {
            for i in 0..contacts.len() {
                let t = contacts[i].tau;
                if (t == 0. || t == 1.) && !contacts.iter().any(|c| c.tau == 1. - t) {
                    contacts.push(Contact {
                        tau: 1. - t,
                        y: self.carve.pose(1. - t).inverse().point(p),
                    });
                }
            }
        }
        // At a change of ownership the next curve may leave by a
        // different body point, at a different instant on the orbit.
        for i in 0..contacts.len() {
            let c = contacts[i];
            for &s in self.members.values().flatten() {
                let sh = &self.sheets[s];
                let Some(q) = self.inverse(s, c.tau, c.y, None) else {
                    continue;
                };
                if q.y < sh.lo.y - tol::LINEAR
                    || q.y > sh.hi.y + tol::LINEAR
                    || sh.point(q).is_none_or(|z| z.dist(p) > tol::LINEAR)
                {
                    continue;
                }
                let at = self.in_home(s, q);
                for (b, d) in self.copies(s) {
                    let at = at - d;
                    let (_, shift, scale) = self.charts[b].unwrap_or((b, Vec2::ZERO, 1.0));
                    let other = Vec2::new(at.x - shift.x, (at.y - shift.y) / scale);
                    let mate = &self.sheets[b];
                    if other.y < mate.lo.y - tol::LINEAR || other.y > mate.hi.y + tol::LINEAR {
                        continue;
                    }
                    let other = Vec2::new(other.x.clamp(0.0, 1.0), other.y);
                    if mate.point(other).is_some_and(|z| z.dist(p) <= tol::LINEAR)
                        && let Some((tau, y)) = mate.generator(other)
                    {
                        contacts.push(Contact { tau, y });
                    }
                }
            }
        }
        let k = match self.corners.iter().position(|v| v.p.dist(p) <= SAME) {
            Some(k) => k,
            None => {
                self.corners.push(Vertex::bare(p));
                self.corners.len() - 1
            }
        };
        let mut grew = false;
        for c in contacts {
            let known = |d: &Contact| self.same(p, d, &c) || self.over_smooth(p, d, &c);
            if !self.corners[k].contacts.iter().any(known) {
                self.corners[k].contacts.push(c);
                grew = true;
            }
        }
        if grew && !todo.contains(&k) {
            todo.push(k);
        }
        k
    }

    /// What comes of `job`.
    pub(super) fn follow_one(&self, job: Job, crew: &Crew) -> Followed {
        match job {
            Job::Walk(sys, z, way) => {
                (self.walk(sys, z, way, true, crew)).map(|c| Found::Curve(Some(c)))
            }
            Job::Rise(sys, z, way) => self.risen(sys, z, way, crew).map(Found::Curve),
            Job::Unfold(sys, z, i) => self.unfolded(sys, z, i, crew).map(Found::Curve),
            Job::Part(sys, m, w) => self.parting(sys, m, w, crew).map(Found::Curve),
            Job::Again(sys, nodes) => self.again(sys, &nodes, crew).map(Found::Again),
            Job::Leaving(p, contacts) => Ok(Found::Leaving(self.leaving(p, &contacts))),
            Job::Near(near, curves) => self.curve_near(&near, &curves),
        }
    }

    /// The curve of `sys` through `nodes`, with its points halfway between each two put in, where these
    /// are on the wall as they are: the body holds none of them, and no border of the sheets has
    /// another sign at one than at the node before it. What a walk in steps half as long would tell.
    fn again(&self, sys: Sys, nodes: &[Node], crew: &Crew) -> Result<Option<Vec<Node>>> {
        let borders = self.borders_of(sys);
        let mut all = vec![nodes[0]];
        for w in nodes.windows(2) {
            let Some(m) = self.halfway(sys, &w[0], &w[1]) else {
                return Ok(None);
            };
            all.extend([m, w[1]]);
        }
        let mut last: Option<Vec<f64>> = None;
        for z in &all[1..all.len() - 1] {
            let Some(own) = self.values(sys, &borders, z) else {
                return Ok(None);
            };
            if let Some(last) = &last
                && own.iter().zip(last).any(|(a, b)| a * b < 0.0)
            {
                return Ok(None);
            }
            last = Some(own);
        }
        let new = all.iter().skip(1).step_by(2).map(|z| z.p).collect();
        Ok((crew.first_held(self, sys, new)?).is_none().then_some(all))
    }

    /// Takes the curves of `kept`, followed in steps twice as long, that hold in steps half as long
    /// too, and follows all else that leaves their corners.
    fn follow_kept(&mut self, kept: &[(WallCurve, [Vertex; 2])], crew: &Crew) -> Result<()> {
        let orders: Vec<usize> = (kept.iter())
            .map(|(c, _)| crew.order(Job::Again(c.sys, c.nodes.clone())))
            .collect();
        let mut todo = Vec::new();
        for ((c, ends), i) in kept.iter().zip(orders) {
            self.run.poll()?;
            let Found::Again(Some(nodes)) = (crew.ask(self, i)).ok_or_else(thread_lost)?? else {
                continue;
            };
            let at = [0, 1].map(|i| self.corner(ends[i].p, ends[i].contacts.clone(), &mut todo));
            if !ends[0].contacts.is_empty() {
                let n = nodes.len();
                for (v, z, next) in [(at[0], 0, 1), (at[1], n - 1, n - 2)] {
                    let way = self.way_from(c.sys, &nodes[z], nodes[next].p - nodes[z].p);
                    let by = self.contacts(c.sys, &nodes[z]).unwrap_or_default();
                    self.corners[v].slots.push(Slot {
                        sys: c.sys,
                        way,
                        by,
                    });
                }
            }
            self.curves.push(WallCurve {
                sys: c.sys,
                nodes,
                ends: at,
                beside: c.beside.clone(),
                eased: [None; 2],
            });
        }
        self.spread(todo, crew)
    }

    /// The curves followed, each with its corners.
    pub(super) fn kept(&self) -> Vec<(WallCurve, [Vertex; 2])> {
        (self.curves.iter())
            .map(|c| (c.clone(), c.ends.map(|v| self.corners[v].clone())))
            .collect()
    }

    /// Follows every curve through each corner in `todo`, and through the corners they reach.
    fn spread(&mut self, mut todo: Vec<usize>, crew: &Crew) -> Result<()> {
        // Each corner's curves are found, and each followed, by whichever thread is free, and what comes
        // of them is taken in the order they were asked for.
        let mut orders: VecDeque<(usize, usize, Option<Slot>)> = VecDeque::new();
        loop {
            for k in std::mem::take(&mut todo).into_iter().rev() {
                let v = &self.corners[k];
                let i = crew.order(Job::Leaving(v.p, v.contacts.clone()));
                orders.push_back((k, i, None));
            }
            let Some((k, i, from)) = orders.pop_front() else {
                return Ok(());
            };
            self.run.poll()?;
            let found = (crew.ask(self, i)).ok_or_else(thread_lost)?;
            let Some(slot) = from else {
                let Found::Leaving(out) = found? else {
                    continue;
                };
                for (slot, job) in out {
                    let v = &self.corners[k];
                    if self.among(v.p, &v.slots, &slot) || self.among(v.p, &v.ordered, &slot) {
                        continue;
                    }
                    self.corners[k].ordered.push(slot.clone());
                    orders.push_back((k, crew.order(job), Some(slot)));
                }
                continue;
            };
            // It has come here from its other end since.
            let v = &self.corners[k];
            if self.among(v.p, &v.slots, &slot) {
                continue;
            }
            let found = found.map_err(|e| self.tip(v.p, &v.contacts, e))?;
            let sys = slot.sys;
            self.corners[k].slots.push(slot);
            if let Found::Curve(Some((nodes, stop))) = found {
                self.keep(k, sys, nodes, stop, &mut todo);
            }
        }
    }

    /// The curves that may leave a corner at `p`, of `contacts`; the way out is nothing where it is a
    /// pinch the curve turns back at.
    fn leaving(&self, p: Point3, contacts: &[Contact]) -> Vec<(Slot, Job)> {
        let mut out = Vec::new();
        let slack = SAME / self.carve.speed(p).max(f64::MIN_POSITIVE);
        let mut done: Vec<Sys> = Vec::new();
        for (sys, q) in self.candidates(contacts, tol::LINEAR, slack) {
            if let Some((w, ways)) =
                (self.touches(sys).into_iter()).find(|(w, _)| w.p.dist(p) <= SAME)
            {
                if !done.contains(&sys) {
                    done.push(sys);
                    let by = self.contacts(sys, &w).unwrap_or_default();
                    for way in ways.into_iter().flat_map(|t| [t, -t]) {
                        if !self.goes_in(contacts, sys, &w, way) {
                            let by = by.clone();
                            out.push((Slot { sys, way, by }, Job::Rise(sys, w, way)));
                        }
                    }
                }
                continue;
            }
            let Some(z) = self.onto(sys, q, &[]).filter(|z| {
                z.p.dist(p) <= SAME && !self.one_contact(sys, z) && self.charted(sys, z)
            }) else {
                continue;
            };
            let by = self.contacts(sys, &z).unwrap_or_default();
            let slot = |way: Vec3| Slot {
                sys,
                way,
                by: by.clone(),
            };
            if let Some(way) = self.rising(sys, &z) {
                out.extend(way.map(|way| (slot(way), Job::Rise(sys, z, way))));
                continue;
            }
            if let Some(i) = self.on_fold(sys, &z) {
                let slot = slot(Vec3::ZERO);
                out.push((slot, Job::Unfold(sys, z, i)));
                continue;
            }
            let Some((_, x)) = self.tangent(sys, &z) else {
                // Two sheets tangent here, as an edge's sheet and its face's are where the
                // face starts to graze: they share no curve by crossing.
                continue;
            };
            for way in [x, -x] {
                if !self.goes_in(contacts, sys, &z, way) && !self.turns_out(sys, &z, way) {
                    out.push((slot(way), Job::Walk(sys, z, way)));
                }
            }
        }
        for c in contacts {
            let (fs, es) = self.parts(c.y, tol::LINEAR);
            for &e in &es {
                self.join_jobs(p, c, e, &mut out);
            }
            let mut pairs: Vec<Sys> = Vec::new();
            let swept: Vec<usize> = es
                .iter()
                .filter(|&&e| self.sweeps(e))
                .filter_map(|&e| self.edge_sheet(e))
                .collect();
            for (i, &a) in swept.iter().enumerate() {
                pairs.extend(swept[i..].iter().map(|&b| Sys::Cross(a.min(b), a.max(b))));
                for &f in &fs {
                    pairs.extend(self.grazes(f).map(|b| Sys::Cross(a.min(b), a.max(b))));
                    for end in [0.0, 1.0].into_iter().chain(self.faces[f].still) {
                        if (c.tau - end).abs() <= slack {
                            pairs.extend(
                                self.cap_sheet(f, end)
                                    .map(|b| Sys::Cross(a.min(b), a.max(b))),
                            );
                        }
                    }
                }
            }
            pairs.extend(
                fs.iter()
                    .flat_map(|&f| self.grazes(f))
                    .map(|a| Sys::Cross(a, a)),
            );
            for &f in &fs {
                for end in [0.0, 1.0].into_iter().chain(self.faces[f].still) {
                    if (c.tau - end).abs() > slack {
                        continue;
                    }
                    let Some(b) = self.cap_sheet(f, end) else {
                        continue;
                    };
                    let across = es
                        .iter()
                        .filter(|&&e| self.edges[e].side.is_some() && self.held_by(e).is_none())
                        .filter(|&&e| self.edges[e].faces.contains(&f))
                        .map(|&e| self.other(e, f));
                    let own = std::iter::once(f).chain(across);
                    let grazes = own.flat_map(|g| self.grazes(g));
                    pairs.extend(grazes.map(|a| Sys::Cross(a.min(b), a.max(b))));
                }
            }
            for sys in pairs {
                let (Some(m), Sys::Cross(a, b)) = (self.pinch(sys), sys) else {
                    continue;
                };
                let Some(w) = self
                    .inverse(a, c.tau, c.y, None)
                    .zip(self.inverse(b, c.tau, c.y, None))
                    .and_then(|(qa, qb)| self.pinched(sys, m, [qa, qb]))
                    .filter(|w| w.p.dist(p) <= SAME)
                else {
                    continue;
                };
                if !m.tangent() && !matches!(m,Pinch::Fold(t,_,_) if t==0. || t==1.) {
                    let Some((_, x)) = self.tangent(sys, &w) else {
                        continue;
                    };
                    let by = self.contacts(sys, &w).unwrap_or_default();
                    for way in [x, -x] {
                        let slot = Slot {
                            sys,
                            way,
                            by: by.clone(),
                        };
                        out.push((slot, Job::Walk(sys, w, way)));
                    }
                    continue;
                }
                let slot = Slot {
                    sys,
                    way: Vec3::ZERO,
                    by: Vec::new(),
                };
                out.push((slot, Job::Part(sys, m, w)));
            }
        }
        out
    }

    /// The way out of `z` of the crossing of two grazing sheets there, where it is by two contacts on
    /// smooth edges ([`Net::eased`]) beside faces held in one surface, and whether it goes any way;
    /// `None` where it is not by such contacts.
    ///
    /// Both sheets are tangent to that surface there, so to each other, and their own way is nothing
    /// but rounding. Each leaves the surface by `κᵢdᵢ²/2`, `dᵢ` the way from its edge into its face
    /// `nᵢ` and `κᵢ` how the face bends along it: the two meet where `√κ₁ n₁·t = √κ₂ n₂·t`, and
    /// within both faces where that is positive.
    fn rising(&self, sys: Sys, z: &Node) -> Option<Option<Vec3>> {
        let Sys::Cross(a, b) = sys else { return None };
        let side = |i: usize, s: usize| {
            let f = self.face_of(s).filter(|&f| !self.faces[f].held)?;
            let (tau, y) = self.sheets[s].generator(z.q[i])?;
            let (_, edges) = self.parts(y, SAME);
            let e = (edges.into_iter()).find(|&e| self.eased(e) == Some(f))?;
            let way = self.into(f, e, y).unit()?;
            // To one side, as [`EdgeRec::behind`] is read.
            let h = self.carve.rho * f64::EPSILON.sqrt();
            let bend = (self.normal(f, y + way * h) - self.normal(f, y)).dot(way) / h;
            let pose = self.carve.pose(tau);
            let (way, up) = (pose.vector(way), pose.vector(self.normal(f, y)));
            let home = self.faces[self.held_by(e)?].home;
            Some((home, way * bend.max(0.0).sqrt(), up))
        };
        let ((ha, wa, up), (hb, wb, _)) = (side(0, a)?, side(1, b)?);
        if ha != hb {
            return None;
        }
        let t = (wa - wb).cross(up).unit();
        let t = t.map(|t| if wa.dot(t) < 0.0 { -t } else { t });
        Some(t.filter(|t| wa.dot(*t) > 0.0 && wb.dot(*t) > 0.0))
    }

    /// The crossing `sys` out of `w` along `t` ([`Net::rising`]), followed; `None` where it is not
    /// on the wall.
    fn risen(&self, sys: Sys, w: Node, t: Vec3, crew: &Crew) -> Result<Option<(Vec<Node>, Stop)>> {
        let sheets = self.sheets_of(sys);
        // The change of each sheet's parameters that moves its point along `t` by one.
        let along = |i: usize| {
            let (_, u, v) = self.sheets[sheets[i]].d1(w.q[i])?;
            let form = FirstForm::of(u, v);
            let det = form.det();
            (det > 0.0).then(|| form.raised(u.dot(t), v.dot(t)) * det.recip())
        };
        let (Some(da), Some(db)) = (along(0), along(1)) else {
            return Ok(None);
        };
        let at = |h: f64| self.onto(sys, [w.q[0] + da * h, w.q[1] + db * h], &[]);
        self.parting_at(sys, w, &at, crew)
    }

    /// Which sheet of the crossing `sys` is of the grazing rulings of a face that ends on its grazing
    /// circle, folded there ([`FaceRec::folds`]), with its place `z` on that circle.
    fn on_fold(&self, sys: Sys, z: &Node) -> Option<usize> {
        let Sys::Cross(a, b) = sys else { return None };
        [a, b].iter().zip(z.q).position(|(&s, q)| {
            let ruling = matches!(self.sheets[s].map, SheetMap::Graze { .. });
            (self.face_of(s).filter(|&f| ruling && self.faces[f].folds))
                .and_then(|f| self.con(s, q, Con::Part(f, false)))
                .is_some_and(|l| l.0.abs() <= tol::LINEAR)
        })
    }

    /// The crossing `sys` out of `w`, a place at which its sheet `i` is folded ([`Net::on_fold`]),
    /// followed; `None` where it is not on the wall.
    ///
    /// The sheet's map drops rank there: its slope with the instant runs along the ruling, as the
    /// points of the circle go. The other sheet crosses the ruling, so the crossing leaves by the change
    /// of the folded sheet's parameters that moves its point nowhere, and in space goes with the
    /// square of that: it has no way out to the first order, but a place on it is found by that change.
    fn unfolded(
        &self,
        sys: Sys,
        w: Node,
        i: usize,
        crew: &Crew,
    ) -> Result<Option<(Vec<Node>, Stop)>> {
        let s = self.sheets_of(sys)[i];
        let Some((p, u, x)) = self.sheets[s].d1(w.q[i]) else {
            return Ok(None);
        };
        // By a length of the point's way through the body, to the side of the circle the face is on.
        let scale = self.carve.speed(p).max(f64::MIN_POSITIVE).recip();
        let r = Vec2::new(1.0, -u.dot(x) / x.dot(x)) * scale;
        let side = |f: usize| {
            let off = self.con(s, w.q[i], Con::Part(f, false))?.1.dot(r);
            Some(off * self.faces[f].beside?)
        };
        let Some(side) = self.face_of(s).and_then(side) else {
            return Ok(None);
        };
        let at = |h: f64| {
            let mut q = w.q;
            q[i] = q[i] + r * h.copysign(side);
            let tau = self.sheets[s].instant(q[i])?.0;
            self.onto(sys, q, &[(i, Con::Tau(tau))])
        };
        self.parting_at(sys, w, &at, crew)
    }

    /// The reason `e` that no curve is followed out of the corner `p`, named where it is that one
    /// face touches `p` throughout the motion, as a ball does a point of the axis it turns about:
    /// every grazing curve of the face runs through it, so a whole line of the grazing sheet's
    /// parameters comes to the one point, a tip of the wall's face, and the sheet's slopes tell no
    /// way out of it.
    fn tip(&self, p: Point3, contacts: &[Contact], e: Error) -> Error {
        let (a, b) = self.carve.span;
        let on = |f: usize, t: f64| {
            let y = self.carve.pose(t).inverse().point(p);
            self.level(f, Jet3::constant(y)).0.value().abs() <= SAME
        };
        let whole = |f: &usize| [a, 0.5 * (a + b), b].iter().all(|&t| on(*f, t));

        let touched = |c: &Contact| {
            self.parts(c.y, SAME)
                .0
                .iter()
                .filter(|&&f| !self.faces[f].held)
                .any(whole)
        };
        if e == Error::Canceled || !contacts.iter().any(touched) {
            return e;
        }
        unsupported(&format!(
            "a face that comes to a tip at {p:?}, which it touches throughout the motion"
        ))
    }

    /// Whether the curve `c` runs under the wall all its way from its end `z`, as one of the `contacts` of
    /// the corner there that is not its own and is tangent to it holds each of its places, less than
    /// `tol::LINEAR` deep but deeper than rounding: what [`Net::goes_in`] cannot tell by the slope there.
    fn runs_under(&self, contacts: &[Contact], c: &WallCurve, z: &Node) -> bool {
        let own = self.contacts(c.sys, z).unwrap_or_default();
        let one = |o: &Contact, x: &Contact| self.same(z.p, o, x) || self.at_once(z.p, o, x);
        let others = contacts.iter().filter(|x| !own.iter().any(|o| one(o, x)));
        let mut places: Vec<Point3> = c.nodes.iter().map(|n| n.p).collect();
        if places[0].dist(z.p) > 0.0 {
            places.reverse();
        }
        others.into_iter().any(|x| {
            let mut t = x.tau;
            places[1..].iter().all(|&p| {
                t = self.deepest_about(c.sys, p, t);
                self.held_past_rounding(p, t)
            })
        })
    }

    /// Whether the body holds `p` at the instant `t` deeper than rounding makes of a point on its
    /// boundary.
    fn held_past_rounding(&self, p: Point3, t: f64) -> bool {
        // The point's place in the body's frame is out by no more than seven half roundings of the
        // lengths it is made of, and its height over a face by the few of another three products: under
        // the 32 of [`ROUNDED`].
        let far = p.norm() + self.carve.pose(t).inverse().t.norm() + self.carve.size;
        self.carve.depth(p, t) > ROUNDED * far
    }

    /// Drops the curves that leave a corner they end at into the body ([`Net::goes_in`]): one followed
    /// past the corner before it was found, and cut there since.
    fn drop_hidden(&mut self) {
        let hidden = |c: &WallCurve| {
            let n = c.nodes.len();
            [(0, 1, 0), (n - 1, n - 2, 1)]
                .into_iter()
                .any(|(i, j, end)| {
                    let (z, next) = (&c.nodes[i], &c.nodes[j]);
                    self.tangent(c.sys, z).is_some_and(|(_, x)| {
                        let way = if x.dot(next.p - z.p) < 0.0 { -x } else { x };
                        self.goes_in(&self.corners[c.ends[end]].contacts, c.sys, z, way)
                    }) || self.runs_under(&self.corners[c.ends[end]].contacts, c, z)
                })
        };
        let keep: Vec<bool> = self.curves.iter().map(|c| !hidden(c)).collect();
        let mut keep = keep.into_iter();
        self.curves.retain(|_| keep.next().unwrap_or(true));
    }

    /// Whether the curve of `sys` out of `z` the way `way` goes at once into the body as one of the
    /// corner's `contacts` that is not its own places it: behind the face the body touches the
    /// corner with there. Near a swallowtail it may come out again before it is deep enough for its
    /// depth to tell ([`Net::hidden`]).
    fn goes_in(&self, contacts: &[Contact], sys: Sys, z: &Node, way: Vec3) -> bool {
        let own = self.contacts(sys, z).unwrap_or_default();
        contacts.iter().any(|c| {
            let (faces, edges) = self.parts(c.y, SAME);
            let &[f] = &faces[..] else { return false };
            if !edges.is_empty() || own.iter().any(|o| self.same(z.p, o, c)) {
                return false;
            }
            let pose = self.carve.pose(c.tau);
            if let Some(v) = self.faces[f].ridge
                && let Surface::Cone(cone) = &self.faces[f].surface
            {
                let (sin, cos) = cone.half_angle.sin_cos();
                let axis = cone.frame.z;
                let tip = cone.frame.origin + axis * (v * cos);
                if c.y.dist(tip) <= SAME {
                    // At an apex the projected longitude is arbitrary.
                    // A direction enters the cone only if it goes
                    // behind every limiting tangent plane.
                    let k = pose.vector(axis);
                    return way.cross(k).norm() * cos.abs() - way.dot(k) * sin * self.faces[f].out
                        < -tol::TANGENT;
                }
            }
            way.dot(pose.vector(self.normal(f, c.y))) < -tol::TANGENT
        })
    }

    /// Whether the curve `slot` out of a corner at `p` is among `of`; where it leaves only one way,
    /// that is nothing. A sheet that crosses itself has its two contacts in either order.
    fn among(&self, p: Point3, of: &[Slot], slot: &Slot) -> bool {
        let one = |a: &Slot| {
            let known = |b: &Contact| a.by.iter().any(|a| self.same(p, a, b));
            a.by.is_empty() || slot.by.iter().all(known)
        };
        // Keep directions within half the acute angle between the two lines.
        let near = match self.touching(slot.sys, p) {
            Some([a, b]) => ((1. + a.dot(b).abs()) * 0.5).sqrt(),
            None => 0.0,
        };
        of.iter().any(|s| {
            s.sys == slot.sys && (slot.way == Vec3::ZERO || s.way.dot(slot.way) > near && one(s))
        })
    }

    /// Keeps a curve followed from corner `k` to where it stopped, and that corner.
    fn keep(&mut self, k: usize, sys: Sys, nodes: Vec<Node>, stop: Stop, todo: &mut Vec<usize>) {
        let Stop::At(w, cs) = stop else { return };
        let e = self.corner(w.p, cs, todo);
        let way = self.way_from(sys, &w, nodes[nodes.len() - 2].p - w.p);
        let by = self.contacts(sys, &w).unwrap_or_default();
        self.corners[e].slots.push(Slot { sys, way, by });
        let beside = self.parted(sys, &nodes);
        self.curves.push(WallCurve {
            sys,
            nodes,
            ends: [k, e],
            beside,
            eased: [None; 2],
        });
    }

    /// The way the curve of `sys` leaves its end `w` by, `chord` the way to a point of it near by:
    /// along that where its sheets are tangent.
    fn way_from(&self, sys: Sys, w: &Node, chord: Vec3) -> Vec3 {
        if let Some(ways) = self.touching(sys, w.p) {
            let ways = ways.into_iter().flat_map(|t| [t, -t]);
            return ways
                .max_by(|a, b| a.dot(chord).total_cmp(&b.dot(chord)))
                .unwrap_or(chord);
        }
        match (self.tangent(sys, w)).filter(|_| self.rising(sys, w).is_none()) {
            Some((_, t)) if t.dot(chord) < 0.0 => -t,
            Some((_, t)) => t,
            None => chord,
        }
    }

    /// Whether two contacts at `p` are one: by the same point of the body, which stays there between
    /// their instants too. A point of the body may come back to where it was, on an edge that turns
    /// about a point of its own above all, and touches it then a second time. One that rides along a
    /// path touches every place with one point of its rim, and a place it touches three times may be
    /// touched midway between two of them: so each part of the time between is halved until the point is
    /// found elsewhere, or moves no farther than two solutions of one point stand apart.
    pub(super) fn same(&self, p: Point3, a: &Contact, b: &Contact) -> bool {
        if a.y.dist(b.y) > SAME {
            return false;
        }
        let mut parts = vec![(a.tau.min(b.tau), a.tau.max(b.tau))];
        while let Some((x, y)) = parts.pop() {
            let m = 0.5 * (x + y);
            if self.carve.pose(m).inverse().point(p).dist(a.y) > SAME {
                return false;
            }
            if m > x && m < y && self.carve.speed_over(p, (x, y)) * (y - x) > SAME {
                parts.extend([(x, m), (m, y)]);
            }
        }
        true
    }

    /// Whether two contacts at `p` are one, over a smooth edge.
    ///
    /// The faces beside it may meet there at an angle of `tol::TANGENT` and be `tol::LINEAR` apart, and
    /// where the edge starts to graze is told by each a little elsewhere. Between the two instants the
    /// point crosses the edge near it. Where its height over each of the two faces is bounded to change by
    /// no more than `tol::LINEAR` either way of the middle ([`Net::height`]), it touches the body all the
    /// while.
    fn over_smooth(&self, p: Point3, a: &Contact, b: &Contact) -> bool {
        let far = a.y.dist(b.y);
        // Farther apart, the two faces are told from each other whatever angle they meet at.
        if far > tol::RESOLVED {
            return false;
        }
        let near = self.parts(a.y, far + tol::LINEAR).1;
        let mut smooth = near
            .into_iter()
            .filter(|&e| self.edges[e].side.is_some())
            .peekable();
        if smooth.peek().is_none() {
            return false;
        }
        let (x, y) = (a.tau.min(b.tau), a.tau.max(b.tau));
        let (m, h) = (0.5 * (x + y), 0.5 * (y - x));
        let s = self.carve.speed_over(p, (x, y));
        let c = self.carve.pose(m).inverse().point(p);
        let t = s * h + SAME;
        let still = |f: usize| {
            // Over a face held in its own surface the height stays as it is.
            self.faces[f].held
                || (self.height(f, None, (c, p), self.bend(f, c, t), t, (m, h), s))
                    .is_some_and(|a| a.slope.abs() * h + 0.5 * a.bend * h * h <= tol::LINEAR)
        };
        smooth.any(|e| self.edges[e].faces.iter().all(|&f| still(f)))
    }

    /// Whether the body moves by `p` less than twice [`SAME`] between the instants of two contacts: `p`,
    /// which lies on it at both, is then no farther from it than that all the while between, and the two
    /// are one contact, solved for twice. Where an edge slides along itself its place on the body is
    /// known no better.
    pub(super) fn at_once(&self, p: Point3, a: &Contact, b: &Contact) -> bool {
        let (first, last) = if a.tau <= b.tau { (a, b) } else { (b, a) };
        let gone = self.carve.speed_over(p, (first.tau, last.tau)) * (last.tau - first.tau);
        gone <= 2.0 * SAME
    }

    /// Whether edge `e` of the face `f`, which lies beside its grazing circle ([`FaceRec::beside`]),
    /// runs along that circle.
    fn ends_on(&self, f: usize, e: usize) -> bool {
        let ed = &self.edges[e];
        (0..2).any(|k| ed.faces[k] == f && ed.on_circle[k])
    }

    /// [`Net::ends_on`], found.
    fn on_circle(&self, f: usize, e: usize) -> bool {
        let (a, b) = self.edges[e].range;
        self.faces[f].beside.is_some()
            && self.edge_sheet(e).is_some_and(|s| {
                [a, 0.5 * (a + b), b].iter().all(|&t| {
                    let from = self.con(s, Vec2::new(0.5, t), Con::Part(f, false));
                    from.is_some_and(|c| c.0.abs() <= tol::LINEAR)
                })
            })
    }

    /// Whether the sheets `a` and `b` are the grazing rulings of a face that ends on its grazing circle,
    /// folded there ([`FaceRec::folds`]), and the sweep of that end. They touch all along it, by one
    /// contact, and a point of the rulings comes back to the face past the end by as much as it stands
    /// short of it: next to it they do not cross, and Newton's method sent to find where they do closes
    /// in on it from all about. The two part there by the curve on which the end grazes.
    fn touch(&self, a: usize, b: usize) -> bool {
        [(a, b), (b, a)].into_iter().any(|(graze, edge)| {
            let (Some(f), Some(e)) = (self.face_of(graze), self.edge_of(edge)) else {
                return false;
            };
            matches!(self.sheets[graze].map, SheetMap::Graze { .. })
                && self.faces[f].folds
                && self.edges[e].faces.contains(&f)
                && self.ends_on(f, e)
        })
    }

    /// Whether the two sheets of `sys` share the point at `z` by one contact of the body, which
    /// both hold wherever their features meet, and not by two: no crossing.
    ///
    /// A sheet meets itself at every point of its own by one contact, and Newton's method sent to
    /// find a crossing may close in on such a pair and stop short of it, the two places still
    /// apart. Then what gap is left between their points is what the sheet's slope makes of the
    /// way between the places, and going that way by the slope alone closes it; at a crossing the
    /// points meet to rounding, and the slope alone opens a gap that the sheet's bend closes.
    pub(super) fn one_contact(&self, sys: Sys, z: &Node) -> bool {
        let Sys::Cross(a, b) = sys else { return false };
        if !self.members.is_empty()
            && (self.on_axial_border(a, b, z.q[1]) || self.on_axial_border(b, a, z.q[0]))
        {
            return true;
        }
        // The increasing-height half covers each latitude exactly once.
        if a == b && self.zone_axis(a).is_some() {
            return true;
        }
        // A vertex trajectory may be named by an edge ending on a
        // strip. Inside a mate's domain it is already accounted for
        // by the shared rim, even when that mate arrives later.
        if !self.members.is_empty() {
            for (s, strip, q) in [(a, b, z.q[0]), (b, a, z.q[1])] {
                let Some(e) = self.edge_of(s) else { continue };
                let range = self.edges[e].range;
                for v in [range.0, range.1] {
                    if self.sheets[s]
                        .point(Vec2::new(q.x, v))
                        .is_none_or(|p| p.dist(z.p) > tol::LINEAR)
                    {
                        continue;
                    }
                    for (owner, mate, y, d) in self.rims(s, Con::Par(v)) {
                        let y = y - d.y;
                        if mate != strip {
                            continue;
                        }
                        let (lo, hi) = self.domain_of_strip(mate);
                        if !(lo.y < y && y < hi.y) {
                            continue;
                        }
                        // This rim also reaches the mate's first or
                        // last instant. Test the finite strip in space
                        // so a rounded phase cannot start a second walk.
                        let t = self.domain_of_strip(owner).0.x + q.x - d.x;
                        let (_, shift, scale) =
                            self.charts[mate].unwrap_or((mate, Vec2::ZERO, 1.0));
                        let other = Vec2::new((t - shift.x).clamp(0.0, 1.0), (y - shift.y) / scale);
                        if self.sheets[mate]
                            .point(other)
                            .is_some_and(|p| p.dist(z.p) <= tol::LINEAR)
                        {
                            return true;
                        }
                    }
                }
            }
        }
        // A cap can meet a strip along the end of another member.
        // That contact is already named by the member's Tau border,
        // including where the union makes the border interior.
        for (cap, strip, i) in [(a, b, 1), (b, a, 0)] {
            let SheetMap::Cap { tau, .. } = self.sheets[cap].map else {
                continue;
            };
            let Some(f) = self.face_of(cap) else { continue };
            // The sphere of a radial rim meets its end plane only
            // along the rim. Its coaxial cylinder cuts that sphere
            // in two circles, one on each side of the centre. Only
            // the one on the rim's side belongs to this end trim.
            // A reflected contact can arrive at a different time.
            if let Some(e) = self.edge_of(strip)
                && self.edges[e].faces.contains(&f)
                && self.partial_zone(strip).is_some()
                && let Curve::Circle(c) = &self.edges[e].curve
                && let crate::sweep::Motion::Turn { origin, .. } = *self.carve.motion
            {
                let y = self.carve.pose(tau).inverse().point(z.p);
                let n = c.frame.z;
                if matches!(self.faces[f].surface, Surface::Plane(_))
                    || (matches!(self.faces[f].surface, Surface::Cylinder(_))
                        && n.dot(y - origin) * n.dot(c.frame.origin - origin) > 0.)
                    || self.on_edge(e, y)
                {
                    return true;
                }
            }
            for (m, d) in self.copies(strip) {
                let Some(e) = self.edge_of(m) else { continue };
                if !self.edges[e].faces.contains(&f) {
                    continue;
                }
                let at = self.in_home(strip, z.q[i]) - d;
                let (_, shift, scale) = self.charts[m].unwrap_or((m, Vec2::ZERO, 1.0));
                let v = (at.y - shift.y) / scale;
                let sh = &self.sheets[m];
                // Test the nearest point on the finite end itself:
                // a lifted corner can round beyond its parameter range.
                if sh
                    .point(Vec2::new(tau, v.clamp(sh.lo.y, sh.hi.y)))
                    .is_some_and(|p| p.dist(z.p) <= tol::LINEAR)
                {
                    return true;
                }
            }
        }
        if self
            .contacts(sys, z)
            .is_none_or(|c| self.same(z.p, &c[0], &c[1]))
        {
            return true;
        }
        // A held face touches a place all the while it covers it: another feature's contact there
        // that is a point of the face is the same.
        for (h, o, i) in [(a, b, 1), (b, a, 0)] {
            if let Some(f) = self.held_face(h)
                && self.sheets[o]
                    .generator(z.q[i])
                    .is_none_or(|(_, y)| self.covers(f, y).is_some())
            {
                return true;
            }
        }
        if !self.one_set(a, b) {
            return false;
        }
        let Some([_, near]) = self.on_first(sys, z) else {
            return false;
        };
        self.sheets[a]
            .d1(z.q[0])
            .zip(self.sheets[b].point(z.q[1]))
            .is_none_or(|((p, u, v), o)| {
                let d = near - z.q[0];
                let there = p + u * d.x + v * d.y;
                there.dist(o) <= p.dist(o)
            })
    }

    // A parallel cylinder meets its outermost orbit only on the
    // outward radial ruling. A sphere of the same radius centred on
    // that axis attains this radius only at the ruling's end. In a
    // shared chart those contacts already belong to the time border
    // or the smooth trim, even when another strip visits them later.
    fn on_axial_border(&self, strip: usize, other: usize, q: Vec2) -> bool {
        let Some(g) = self.face_of(other) else {
            return false;
        };
        if self.face_of(strip).is_none() {
            return false;
        }
        let Some((t, y)) = self.sheets[other].generator(q) else {
            return false;
        };
        self.mates(strip).any(|s| {
            let Some(f) = self.face_of(s) else {
                return false;
            };
            let Surface::Cylinder(c) = &self.faces[f].surface else {
                return false;
            };
            let v = (y - c.frame.origin).dot(c.frame.z);
            let sh = &self.sheets[s];
            let Some((_, p)) = sh.generator(Vec2::new(t, v)) else {
                return false;
            };
            let axis = c.frame.z;
            match &self.sheets[other].map {
                SheetMap::Cap { .. } if f == g => self.on_face(f, p),
                SheetMap::Graze { .. } if s == other => true,
                SheetMap::Graze {
                    surface: Surface::Sphere(ball),
                    ..
                }
                | SheetMap::Cap {
                    surface: Surface::Sphere(ball),
                    ..
                } => {
                    let offset = ball.frame.origin - c.frame.origin;
                    if c.radius != ball.radius || offset.cross(axis) != Vec3::ZERO {
                        return false;
                    }
                    let Some((_, tip)) = sh.generator(Vec2::new(t, offset.dot(axis))) else {
                        return false;
                    };
                    self.smooth_between(f, g).any(|e| self.on_edge(e, tip))
                }
                _ => false,
            }
        })
    }

    /// The curve's point at the middle of its longest step, which stands farthest from its ends,
    /// where the body's rates change sign, and that step.
    pub(super) fn middle(&self, sys: Sys, nodes: &[Node]) -> Option<(usize, Node)> {
        let long = |i: usize| nodes[i].p.dist(nodes[i + 1].p);
        let k = (0..nodes.len() - 1).max_by(|&i, &j| long(i).total_cmp(&long(j)))?;
        let (a, b) = (&nodes[k], &nodes[k + 1]);
        Some((k, self.halfway(sys, a, b)?))
    }

    /// The two sheets a followed curve parts; none where it parts none.
    fn parted(&self, sys: Sys, nodes: &[Node]) -> Vec<usize> {
        self.middle(sys, nodes)
            .and_then(|(_, m)| self.flanks(sys, &m))
            .unwrap_or_default()
    }

    /// Whether a curve of `sys` already followed passes within `within` of `p`.
    pub(super) fn followed(&self, sys: Option<Sys>, p: Point3, within: f64) -> bool {
        let asked = |c: &&WallCurve| sys.is_none_or(|s| s == c.sys);
        (self.curves.iter().filter(asked)).any(|c| passes(&c.nodes, p, within))
    }

    /// A curve on the wall near where a pair of neighboring cells' wall points on two sheets says one
    /// must pass, a point of it, and whether one of `curves`, followed already, is one that may.
    fn curve_near(&self, near: &Near, curves: &[(Sys, Vec<Node>)]) -> Followed {
        let Near {
            mid,
            reach,
            ref contacts,
        } = *near;
        let slack = reach / self.carve.speed(mid).max(f64::MIN_POSITIVE);
        let mut known = false;
        for (sys, q) in self.candidates(contacts, reach, slack) {
            let Some(z) = self.onto(sys, q, &[]).filter(|z| z.p.dist(mid) <= reach) else {
                continue;
            };
            if self.one_contact(sys, &z) || !self.charted(sys, &z) {
                continue;
            }
            // A curve is no farther from the chord of one of its steps than that is long.
            if (curves.iter()).any(|(s, nodes)| *s == sys && passes(nodes, z.p, self.side)) {
                known = true;
                continue;
            }
            if self.flanks(sys, &z).is_some() && self.hidden(sys, z.p)?.is_none() {
                return Ok(Found::Near(Some((sys, z)), known));
            }
        }
        Ok(Found::Near(None, known))
    }

    /// Whether curves followed already that pass within reach of `near` join the one sheet to the other,
    /// by the sheets between: a part of the wall narrower than the cells may lie between two neighbors,
    /// which then share no curve of their own. Nearness alone, and no proof ([`Unmet::lone`]).
    fn linked(&self, [a, b]: [usize; 2], near: &Near) -> bool {
        let mut by: Vec<&[usize]> = (self.curves.iter())
            .filter(|c| passes(&c.nodes, near.mid, near.reach))
            .map(|c| &c.beside[..])
            .collect();
        let mut met = vec![a];
        loop {
            let n = by.len();
            by.retain(|of| {
                let on = of.iter().any(|&s| met.contains(&self.home(s)));
                if on {
                    met.extend(of.iter().map(|&s| self.home(s)));
                }
                !on
            });
            if by.len() == n {
                return met.contains(&b);
            }
        }
    }

    /// Whether two wall points of neighboring cells, on two sheets, are the two sides of a wedge whose
    /// edge is followed already. Cells of any size touch both sides of a thin wedge farther from its
    /// edge than `reach`: that far off as the walls' two tangent planes meet, to the first order. No proof
    /// ([`Unmet::lone`]).
    fn wedged(&self, walls: &[Option<WallPoint>; 2], reach: f64) -> bool {
        let side = |w: &Option<WallPoint>| {
            let w = w.as_ref()?;
            let (s, q) = self.place(w)?;
            let (_, u, v) = self.sheets[s].d1(q)?;
            Some((s, w.p, u.cross(v).unit()?))
        };
        let [Some((a, p, m)), Some((b, q, n))] = walls.each_ref().map(side) else {
            return false;
        };
        // From halfway between them, the nearest point of the line both planes hold.
        let (mid, c) = (p.lerp(q, 0.5), m.dot(n));
        let (d, e) = (m.dot(p - mid), n.dot(q - mid));
        let far = ((d * d - 2.0 * c * d * e + e * e) / (1.0 - c * c)).sqrt();
        far.is_finite()
            && self
                .curves
                .iter()
                .any(|x| self.joins(x, [a, b]) && passes(&x.nodes, mid, reach + far))
    }

    /// Follows the curve of `sys` through `z`, and all that hang on it; whether it could be followed.
    pub(super) fn seed(&mut self, sys: Sys, z: Node, crew: &Crew) -> Result<bool> {
        let Some((_, x)) = self.tangent(sys, &z) else {
            return Ok(false);
        };
        let (fwd, stop) = self.walk(sys, z, x, false, crew)?;
        match stop {
            Stop::Closed => {
                // It starts and ends at a vertex of its own, where no other curve runs.
                let k = self.corner(z.p, Vec::new(), &mut Vec::new());
                let beside = self.parted(sys, &fwd);
                self.curves.push(WallCurve {
                    sys,
                    nodes: fwd,
                    ends: [k, k],
                    beside,
                    eased: [None; 2],
                });
            }
            Stop::None => return Ok(false),
            Stop::At(w, cs) => {
                // The corner it ends at follows it back.
                let mut todo = Vec::new();
                self.corner(w.p, cs, &mut todo);
                self.spread(todo, crew)?;
            }
        }
        Ok(true)
    }

    /// The sheet a label names, and the wall point's parameters on it; none for a body edge at an
    /// end of the motion, which is a curve.
    pub(super) fn place(&self, w: &WallPoint) -> Option<Place> {
        let (s, q) = self.contact_place(w)?;
        for &(h, a) in &self.periodic {
            if self.home(s) == h
                && let SheetMap::Cap { surface, tau, .. } = &self.sheets[a].map
            {
                let uv = surface.project(self.carve.pose(*tau).inverse().point(w.p));
                return Some((a, uv));
            }
        }
        Some((self.home(s), self.in_home(s, q)))
    }

    fn contact_place(&self, w: &WallPoint) -> Option<Place> {
        let seam = |e: &EdgeId| self.seams.get(e).map(|&f| Part::Face(self.faces[f].id));
        let part = match &w.part {
            Part::Edge(e) => seam(e).unwrap_or(w.part),
            part => *part,
        };
        match (w.kind, part) {
            (Kind::Cap(_), Part::Edge(_)) => None,
            (_, Part::Face(f))
                if self
                    .at
                    .face_index
                    .get(&f)
                    .is_some_and(|&f| self.faces[f].held) =>
            {
                let s = self.cap_sheet(*self.at.face_index.get(&f)?, 0.0)?;
                Some((s, self.inverse(s, w.tau, w.foot, None)?))
            }
            (Kind::Cap(end), Part::Face(f)) => {
                let f = *self.at.face_index.get(&f)?;
                let end = f64::from(u8::from(end));
                let s = self.cap_sheet(f, end)?;
                Some((s, self.inverse(s, end, w.foot, None)?))
            }
            (_, Part::Edge(e)) => {
                let e = *self.at.edge_index.get(&e)?;
                if self.edges[e].side.is_some() && self.held_by(e).is_none() {
                    // The grazing sheets of its faces run into each other there: either is as good.
                    return self.edges[e].faces.iter().find_map(|&f| {
                        let s = self.graze_at(f, w.tau, w.foot, f64::INFINITY, None)?;
                        Some((s, self.inverse(s, w.tau, w.foot, None)?))
                    });
                }
                let s = match self.held_by(e) {
                    Some(h) => self.cap_sheet(h, 0.0)?,
                    None if self.edges[e].convex => self.edge_sheet(e)?,
                    // A hollow edge comes to the wall at its ends alone, where others start.
                    None => {
                        let faces = self.edges[e].faces.into_iter();
                        let beside = faces.flat_map(|f| self.left_over(f, w));
                        let near = beside.min_by(|a, b| a.1.total_cmp(&b.1));
                        return near.map(|x| x.0).or_else(|| {
                            let s = self.edge_sheet(e)?;
                            Some((s, self.inverse(s, w.tau, w.foot, None)?))
                        });
                    }
                };
                Some((s, self.inverse(s, w.tau, w.foot, None)?))
            }
            (_, Part::Face(f)) => {
                let f = *self.at.face_index.get(&f)?;
                let on = |s: usize| Some((s, self.inverse(s, w.tau, w.foot, None)?));
                let graze = self
                    .graze_at(f, w.tau, w.foot, f64::INFINITY, None)
                    .and_then(on);
                // About an instant the face is held it touches all it covers, not one curve.
                let whole = (self.faces[f].still).and_then(|at| on(self.cap_sheet(f, at)?));
                let far = |p: &Place| {
                    self.sheets[p.0]
                        .point(p.1)
                        .map_or(f64::INFINITY, |p| p.dist(w.p))
                };
                let near = (graze.into_iter().chain(whole))
                    .map(|p| (far(&p), p))
                    .min_by(|a, b| a.0.total_cmp(&b.0));
                // A face that ends on its grazing circle is as near a place all along that end, where
                // it is the end's own sweep that touches it.
                let ends = (self.faces[f].edges.iter())
                    .filter(|&&e| self.sweeps(e) && self.ends_on(f, e))
                    .filter_map(|&e| on(self.edge_sheet(e)?));
                let astray = near.as_ref().is_none_or(|x| x.0 > SAME);
                let left = astray.then(|| self.left_over(f, w));
                let left = left.into_iter().flatten().map(|x| x.0);
                (near
                    .into_iter()
                    .chain(ends.chain(left).map(|p| (far(&p), p))))
                .min_by(|a, b| a.0.total_cmp(&b.0))
                .map(|x| x.1)
            }
        }
    }

    /// The places on the sweeps of the edges of `f` at which the wall point `w`, read as one that face
    /// touches, leaves the face, and how far it stands from each. Where the face does not graze at the point the body holds it deepest
    /// not there but where its path through the body runs out over an edge, and a face that moves
    /// along its normal by next to nothing, as one does beside its grazing circle, is within the
    /// tolerance of the point a long way before. The path may cross two edges, on its way in and on
    /// its way out: the one it comes to as the face comes nearer is taken. And beside a sharp edge the
    /// point may stand as far off it as the wedge there is thinner than the tolerance: the nearest is
    /// taken, however far.
    fn left_over(&self, f: usize, w: &WallPoint) -> Vec<(Place, f64)> {
        let ahead = self.rate(f, w.tau, w.foot).signum();
        let s = self.carve.speed(w.p).max(f64::MIN_POSITIVE);
        let out = |e: usize| {
            let (sheet, ed) = (self.edge_sheet(e)?, &self.edges[e]);
            let (mut tau, mut last) = (w.tau, f64::INFINITY);
            for _ in 0..NEWTON {
                let y = self.carve.pose(tau).inverse().point(w.p);
                let way = -self.carve.motion.body_twist(tau).at(y);
                let t = ed.curve.project(y, ed.range.0, ed.range.1);
                let (p, d) = ed.curve.d1(t);
                let m = self.normal(f, p).cross(d);
                let after = (p - y).dot(m) / way.dot(m);
                tau += after;
                if after.abs() * s <= tol::LINEAR {
                    let place = (sheet, Vec2::new(tau, t));
                    return Some((place, p.dist(y), (tau - w.tau) * ahead >= 0.0));
                }
                // Newton's steps toward a crossing shrink.
                if after.abs() >= last || !after.is_finite() || !(0.0..=1.0).contains(&tau) {
                    return None;
                }
                last = after.abs();
            }
            None
        };
        let edges = self.faces[f].edges.iter().filter(|&&e| self.sweeps(e));
        let mut found: Vec<(Place, f64, bool)> = edges.filter_map(|&e| out(e)).collect();
        let least = found.iter().map(|x| x.1).fold(f64::INFINITY, f64::min);
        found.retain(|x| x.1 <= least + SAME);
        if found.iter().any(|x| x.2) {
            found.retain(|x| x.2);
        }
        found.into_iter().map(|x| (x.0, x.1)).collect()
    }

    /// Follows the wall's curves from the carve's neighboring cells whose labels name different
    /// sheets. Returns how many pairs of cells were tried, and those between which no curve was found:
    /// each is held against the regions the curves close ([`Net::parted_by_regions`]). `kept` are the
    /// curves followed from cells twice as wide, and `tracks` what is read of the edges narrower than
    /// the cells.
    pub(super) fn follow(
        &mut self,
        (out, walls): (&Outcome, &[Option<WallPoint>]),
        tracks: &[Track],
        kept: &[(WallCurve, [Vertex; 2])],
        crew: &Crew,
    ) -> Result<(usize, Vec<Unmet>)> {
        let pairs = self.neighbors(out, walls);
        let walls_of = |k: usize| pairs[k].cells.map(|i| walls[i]);
        self.follow_kept(kept, crew)?;
        let (mut tried, mut open) = (0, Vec::new());
        // The pairs are looked at in their order, twice as many at a time as before while none finds
        // a curve: one found passes near others after it, which are then looked at again.
        let (mut from, mut many) = (0, 1);
        while from < pairs.len() {
            self.run.poll()?;
            let asked: Vec<usize> = (from..pairs.len())
                .filter(|&k| !self.met(&pairs[k]))
                .take(many)
                .collect();
            let Some(&last) = asked.last() else { break };
            let curves: Arc<[(Sys, Vec<Node>)]> =
                (self.curves.iter().map(|c| (c.sys, c.nodes.clone()))).collect();
            let order = |&k: &usize| crew.order(Job::Near(pairs[k].near, curves.clone()));
            let orders: Vec<usize> = asked.iter().map(order).collect();
            (from, many) = (last + 1, 2 * many);
            for (k, i) in asked.into_iter().zip(orders) {
                tried += 1;
                let Found::Near(found, known) = (crew.ask(self, i)).ok_or_else(thread_lost)??
                else {
                    continue;
                };
                let mut followed = false;
                if let Some((sys, z)) = found {
                    crew.drop_orders();
                    followed = self.seed(sys, z, crew)?;
                    (from, many) = (k + 1, 1);
                }
                if !followed {
                    open.push(Unmet {
                        cells: pairs[k].cells,
                        reach: pairs[k].near.reach,
                        lone: !known
                            && !self.wedged(&walls_of(k), pairs[k].near.reach)
                            && !self.linked(pairs[k].sheets, &pairs[k].near),
                    });
                }
                if found.is_some() {
                    break;
                }
            }
        }
        self.follow_tracks(tracks, crew)?;
        self.cut_at_corners()?;
        self.drop_hidden();
        Ok((tried, open))
    }

    /// The pairs of neighboring cells whose labels name different sheets.
    fn neighbors(&self, out: &Outcome, walls: &[Option<WallPoint>]) -> Vec<Pair> {
        let cells = out.fine.iter().enumerate();
        let at: Leaves = cells.map(|(i, f)| ((f.level, f.ijk), i)).collect();
        let place = |w: &Option<WallPoint>| self.place(w.as_ref()?);
        let places: Vec<Option<Place>> = walls.iter().map(place).collect();
        let mut pairs: Vec<[usize; 2]> = Vec::new();
        for (i, f) in out.fine.iter().enumerate() {
            let Some(pi) = places[i] else { continue };
            pairs.extend(
                beside(&at, f)
                    .into_iter()
                    .filter(|&j| places[j].is_some_and(|pj| pi.0 != pj.0))
                    .map(|j| [i, j]),
            );
        }
        let r = |f: &Fine| self.carve.cell(f.level, f.ijk).1;
        (pairs.iter())
            .filter_map(|&[i, j]| {
                let (wi, wj) = (walls[i].as_ref()?, walls[j].as_ref()?);
                Some(Pair {
                    cells: [i, j],
                    sheets: [places[i]?.0, places[j]?.0],
                    near: Near {
                        mid: wi.p.lerp(wj.p, 0.5),
                        reach: reach_of(r(&out.fine[i]), r(&out.fine[j])),
                        contacts: [wi, wj].map(|w| Contact {
                            tau: w.tau,
                            y: w.foot,
                        }),
                    },
                })
            })
            .collect()
    }

    /// Wall points name the shared chart, while a curve records the
    /// particular generators it was followed on.
    fn joins(&self, curve: &WallCurve, sheets: [usize; 2]) -> bool {
        sheets
            .into_iter()
            .all(|s| curve.beside.iter().any(|&b| self.home(b) == s))
    }

    /// Whether a curve followed already between the sheets of `pair` passes near it, or a corner,
    /// where more than two sheets meet and any two of them may neighbor each other.
    fn met(&self, pair: &Pair) -> bool {
        let Near { mid, reach, .. } = pair.near;
        self.corners.iter().any(|v| v.p.dist(mid) <= reach)
            || self
                .curves
                .iter()
                .any(|c| self.joins(c, pair.sheets) && passes(&c.nodes, mid, reach))
    }

    /// Follows no curve of the title `lost`, nor any that is joined to it: what [`Net::follow`] would
    /// have come to had it missed them, its unmet pairs in `open`.
    #[cfg(test)]
    pub(super) fn lose(
        &mut self,
        lost: &str,
        (out, walls): (&Outcome, &[Option<WallPoint>]),
        open: &mut Vec<Unmet>,
    ) {
        let mut ends: Vec<usize> = Vec::new();
        let mut gone = vec![false; self.curves.len()];
        loop {
            let n = gone.iter().filter(|&&g| g).count();
            for (g, c) in gone.iter_mut().zip(&self.curves) {
                let joined = c.ends.iter().any(|v| ends.contains(v));
                let first = ends.is_empty() && self.title(c.sys) == lost;
                if !*g && (joined || first) {
                    *g = true;
                    ends.extend(c.ends);
                }
            }
            if gone.iter().filter(|&&g| g).count() == n {
                break;
            }
        }
        let mut k = 0..;
        self.curves.retain(|_| !gone[k.next().unwrap()]);
        // A corner of no curve left is none, and its place is kept for the others' numbers.
        for v in ends {
            self.corners[v].p = Point3::new(f64::INFINITY, 0.0, 0.0);
        }
        *open = (self.neighbors(out, walls).into_iter())
            .filter(|p| !self.met(p))
            .map(|p| Unmet {
                cells: p.cells,
                reach: p.near.reach,
                lone: true,
            })
            .collect();
    }

    pub(super) fn sheet_title(&self, s: usize) -> String {
        match (&self.sheets[s].map, self.edge_of(s), self.face_of(s)) {
            (SheetMap::Cap { .. }, _, Some(f)) if self.faces[f].held => format!("held f{f}"),
            (SheetMap::Cap { tau, .. }, _, Some(f)) => format!("cap{tau} f{f}"),
            (SheetMap::Graze { .. }, _, Some(f)) => format!("graze f{f} (s{s})"),
            (_, Some(e), _) if self.edges[e].side.is_some() => format!("smooth edge e{e}"),
            (_, Some(e), _) => format!("edge e{e}"),
            _ => format!("sheet {s}"),
        }
    }

    pub(super) fn title(&self, sys: Sys) -> String {
        match sys {
            Sys::Cross(a, b) => format!("{} x {}", self.sheet_title(a), self.sheet_title(b)),
            Sys::On(s, c) => format!("{} at {c:?}", self.sheet_title(s)),
        }
    }
}

/// How far from the middle of the wall points of two cells that touch the curve between their sheets is
/// looked for, `a` and `b` their half diagonals. Their centers are no farther apart than the two
/// together, and each wall point is within its own of its center: so this is the most the two points may
/// be apart.
pub(super) fn reach_of(a: f64, b: f64) -> f64 {
    2.0 * (a + b)
}

impl WallCurve {
    /// Whether it passes within `within` of `p`.
    pub(super) fn passes(&self, p: Point3, within: f64) -> bool {
        passes(&self.nodes, p, within)
    }
}

fn passes(nodes: &[Node], p: Point3, within: f64) -> bool {
    nodes
        .windows(2)
        .any(|w| off_chord(p, w[0].p, w[1].p) <= within)
}

fn off_chord(p: Point3, a: Point3, b: Point3) -> f64 {
    p.dist(on_segment(p, a, b))
}

impl Net<'_> {
    fn event_exposed(&self, p: Point3, y: Point3) -> Result<bool> {
        if self.buried(p)?.is_some() {
            return Ok(false);
        }
        if !self
            .faces
            .iter()
            .all(|f| matches!(f.surface, Surface::Plane(_)))
            || !self.edges.iter().all(|e| matches!(e.curve, Curve::Line(_)))
        {
            return Ok(true);
        }
        // A planar polygon whose plane supports the whole body at
        // every instant covers a neighborhood on the wall at an
        // interior witness. No other face can end the wall there.
        for (h, face) in self.faces.iter().enumerate() {
            if !face.held || !self.on_face(h, y) {
                continue;
            }
            let Surface::Plane(plane) = &face.surface else {
                continue;
            };
            let n = plane.frame.z * face.out;
            if self
                .verts
                .iter()
                .any(|v| n.dot(v.p - plane.frame.origin) > 0.)
            {
                continue;
            }
            if self.held_cover(h, p)?.is_some() {
                return Ok(false);
            }
        }
        Ok(true)
    }
    pub(super) fn start_events(
        &mut self,
        events: &[(f64, Point3)],
        pairs: &[[(f64, Point3); 2]],
        crew: &Crew,
    ) -> Result<()> {
        let mut todo = vec![];
        self.orbit_seeds(&mut todo)?;
        self.start_triples(&mut todo)?;
        for &(tau, y) in events {
            let p = self.carve.pose(tau).point(y);
            if self.event_exposed(p, y)? {
                self.corner(p, vec![Contact { tau, y }], &mut todo);
            }
        }
        for &[(tau, y), (s, x)] in pairs {
            let p = self.carve.pose(tau).point(y);
            let gap = p.dist(self.carve.pose(s).point(x));
            if !gap.is_finite() || gap > tol::LINEAR {
                return Err(unsupported("two contact instants disagree on their point"));
            }
            if self.event_exposed(p, y)? {
                self.corner(
                    p,
                    vec![Contact { tau, y }, Contact { tau: s, y: x }],
                    &mut todo,
                );
            }
        }
        self.spread(todo, crew)?;

        self.radial_starts(crew)?;
        self.discover_charts(crew)
    }
    pub(super) fn finish_events(&mut self, tracks: &[Track], crew: &Crew) -> Result<()> {
        self.follow_tracks(tracks, crew)?;
        self.axial_caps(crew)?;
        self.fixed_rims();
        self.cut_at_corners()?;
        self.drop_hidden();
        self.periodic_vertices();
        Ok(())
    }

    // A turn axis tangent to a circular rim fixes one material point.
    // Both end trims pass through it. Split them there after tracing:
    // there is no trajectory of positive length to follow from it.
    fn fixed_rims(&mut self) {
        for e in 0..self.edges.len() {
            if let Some(y) = self.fixed_rim(e) {
                self.corner(y, vec![Contact { tau: 0., y }], &mut vec![]);
            }
        }
    }

    pub(super) fn fixed_rim(&self, e: usize) -> Option<Point3> {
        let crate::sweep::Motion::Turn { origin, axis, .. } = *self.carve.motion else {
            return None;
        };
        let k = axis.unit()?;
        let edge = &self.edges[e];
        let Curve::Circle(c) = &edge.curve else {
            return None;
        };
        let d = c.frame.origin - origin;
        if !edge.closed || k.dot(c.frame.z) != 0. || d.dot(c.frame.z) != 0. {
            return None;
        }
        let y = origin + k * d.dot(k);
        ((c.frame.origin - y).norm2() == c.radius * c.radius).then_some(y)
    }

    // The intersection of a planar face containing the turn axis
    // with its other end is the axis itself. At an interior point
    // the material fills a half-plane in transverse section, hence
    // a sector of angle pi plus the travel after a partial turn.
    fn axial_caps(&mut self, crew: &Crew) -> Result<()> {
        let crate::sweep::Motion::Turn {
            origin,
            axis,
            from,
            to,
        } = *self.carve.motion
        else {
            return Ok(());
        };
        let Some(k) = axis.unit() else { return Ok(()) };
        if (to - from).abs() >= std::f64::consts::PI || from == to {
            return Ok(());
        }
        for f in 0..self.faces.len() {
            let face = &self.faces[f];
            let Surface::Plane(plane) = &face.surface else {
                continue;
            };
            let &[e] = face.edges.as_slice() else {
                continue;
            };
            let Curve::Circle(c) = &self.edges[e].curve else {
                continue;
            };
            if !self.edges[e].closed
                || k.dot(plane.frame.z) != 0.
                || (plane.frame.origin - origin).dot(plane.frame.z) != 0.
            {
                continue;
            }
            let center = origin + k * k.dot(c.frame.origin - origin);
            let h2 = c.radius * c.radius - (center - c.frame.origin).norm2();
            if h2 <= tol::LINEAR * tol::LINEAR {
                continue;
            }
            let (Some(a), Some(b), Some(s)) = (
                self.cap_sheet(f, 0.),
                self.cap_sheet(f, 1.),
                self.edge_sheet(e),
            ) else {
                continue;
            };
            let sys = Sys::Cross(a, b);
            let mut ends = [0; 2];
            let mut nodes = vec![];
            for (i, y) in [center - k * h2.sqrt(), center + k * h2.sqrt()]
                .into_iter()
                .enumerate()
            {
                let mut todo = vec![];
                ends[i] = self.corner(y, vec![Contact { tau: 0., y }], &mut todo);
                let (Some(u), Some(v)) =
                    (self.inverse(a, 0., y, None), self.inverse(b, 1., y, None))
                else {
                    return Err(unsupported("fixed cap chord"));
                };
                nodes.push(Node { p: y, q: [u, v] });
                // The material contact is one throughout, but its two
                // time lifts start different trims of the rim.
                for t in [0., 1.] {
                    let trim = Sys::On(s, Con::Tau(t));
                    let Some(q) = self.inverse(s, t, y, None) else {
                        continue;
                    };
                    let z = Node { p: y, q: [q, q] };
                    let Some((_, way)) = self.tangent(trim, &z) else {
                        continue;
                    };
                    for dir in [way, -way] {
                        if self
                            .curves
                            .iter()
                            .any(|c| c.sys == trim && c.ends.contains(&ends[i]))
                        {
                            break;
                        }
                        let (points, stop) = self.walk(trim, z, dir, true, crew)?;
                        self.keep(ends[i], trim, points, stop, &mut todo);
                    }
                }
                self.spread(todo, crew)?;
            }
            self.curves.push(WallCurve {
                sys,
                ends,
                nodes,
                beside: vec![a, b],
                eased: [None; 2],
            });
        }
        Ok(())
    }
    pub(super) fn ensure_exposed(&self) -> Result<()> {
        if self.curves.is_empty() {
            return Err(unsupported("no exposed contact component"));
        }
        Ok(())
    }
}
// At the nearest point p on the spheroid x = p + λ Qp,
// Q = diag(1/a²,1/a²,1/c²). A solution with λ > -c² is
// the unique minimum: I + λ Q is positive definite. Solve for
// s = λ+c² to retain precision near the medial disk.
fn oval_level(x: Jet3, axis: Vec3, a: f64, c: f64, out: f64) -> Option<(Jet, Jet3)> {
    let k = Jet3::constant(axis);
    let h = x.dot(k);
    let r = x - k.scale(h);
    let gap = (a - c) * (a + c);
    let u = a * r.value().norm();
    let v = c * h.value().abs();
    let (mut lo, mut hi) = (0., u.hypot(v));
    if !hi.is_finite() || gap < 0. || (v == 0. && u <= gap) {
        return None;
    }
    loop {
        let mid = lo + (hi - lo) * 0.5;
        if mid == lo || mid == hi {
            break;
        }
        let l = u / (mid + gap);
        let t = v / mid;
        if l * l + t * t > 1. {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    // Two Newton lifts recover all coefficients through order three.
    let mut s = Jet::constant(hi);
    for _ in 0..2 {
        let b = s + gap;
        let l = r.dot(r) * (a * a) / (b * b);
        let t = h * h * (c * c) / (s * s);
        s = s + (l + t + -1.) / ((l / b + t / s) * 2.);
    }
    if !(s.value() > 0. && s.value().is_finite()) {
        return None;
    }
    let g = r.scale((s + gap).recip()) + k.scale(h / s);
    let norm = g.dot(g).sqrt();
    Some(((s + -c * c) * norm * out, g.scale(norm.recip()).times(out)))
}

#[test]
fn oblate_distance_follows_normal_offsets_at_the_poles_and_equator() {
    for p in [Vec3::X * 2., Vec3::Z, -Vec3::Z, Vec3::new(1.2, 0., 0.8)] {
        let n = Vec3::new(p.x / 4., p.y / 4., p.z).unit().unwrap();
        for d in [-0.125, 0., 0.125] {
            let x = Jet3::constant(p) + Jet3::constant(n).scale(Jet::var(0, d));
            let (l, g) = oval_level(x, Vec3::Z, 2., 1., 1.).unwrap();
            assert!((l.value() - d).abs() < tol::LINEAR);
            assert!((l.grad()[0] - 1.).abs() < tol::ANGULAR);
            assert!(g.value().dist(n) < tol::ANGULAR);
        }
    }
    assert!(oval_level(Jet3::constant(Vec3::X), Vec3::Z, 2., 1., 1.).is_none());
}

// D(X)=(exp(-d T)X-X)/d, evaluated without subtracting positions.
// Return D, its spatial linear part and the derivative in d.
fn plane_step(
    t: crate::sweep::solid::motion::Twist,
    d: f64,
) -> impl Fn(Vec3, bool) -> (Vec3, Vec3) {
    let w = t.omega;
    let speed = w.norm();
    let z = d * speed;
    let sinc = |x: f64| if x == 0. { 1. } else { x.sin() / x };
    let s = sinc(z);
    let h = sinc(0.5 * z);
    let c = 0.5 * h * h;
    // Below a radian the derivative series alternates with
    // decreasing terms. The first omitted term bounds the tail.
    let ds = if z.abs() <= 1. {
        let mut term = -z / 3.;
        let mut sum = term;
        let mut k = 1.;
        loop {
            term *= -z * z / (2. * k * (2. * k + 3.));
            if term.abs() <= f64::EPSILON * sum.abs() {
                break;
            }
            sum += term;
            k += 1.;
        }
        sum
    } else {
        (z.cos() - s) / z
    };
    let along = if speed == 0. {
        t.v
    } else {
        let axis = w / speed;
        axis * axis.dot(t.v)
    };
    move |p, point| {
        let v = w.cross(p) + if point { t.v - along } else { Vec3::ZERO };
        let b = w.cross(v);
        let shift = if point { along } else { Vec3::ZERO };
        (b * (d * c) - v * s - shift, b * (s - c) - v * (speed * ds))
    }
}
fn plane_contact(
    first: &crate::sweep::Motion,
    last: &crate::sweep::Motion,
    q: Vec2,
    at: f64,
    curve: &Curve,
    n: Vec3,
) -> Option<(f64, Vec2, f64)> {
    use crate::sweep::solid::motion::Twist;
    let (a, b) = (first.steady()?, last.steady()?);
    let pose = first.rate(q.x).0;
    let inv = pose.inverse();
    let b = Twist {
        omega: inv.vector(b.omega),
        v: inv.vector(b.at(pose.t)),
    };
    let d = at - q.x;
    let (y, dy) = curve.d1(q.y);
    let da = plane_step(a, d);
    let db = plane_step(b, d);
    let rotate = |v: Vec3| v + da(v, false).0 * d;
    let (u, du) = da(y, true);
    let (v, dv) = db(y, true);
    let val = u + rotate(v);
    let end = du + rotate(dv - a.omega.cross(v));
    // At fixed d the inner increment is conjugated by the
    // first pose. Differentiate both sides of that conjugation.
    let change = rotate(db(a.at(y), false).0 - a.omega.cross(v));
    let slope = da(dy, false).0 + rotate(db(dy, false).0);
    Some((
        n.dot(val),
        Vec2::new(n.dot(change - end), n.dot(slope)),
        n.dot(end),
    ))
}
// E_T(y) = (exp(-dT)y - y + d T(y))/d²
//        = c W T(y) - d k W² T(y), W v = omega cross v.
fn second_step(w: Vec3, d: f64) -> impl Fn(Vec3) -> (Vec3, Vec3) {
    let speed = w.norm();
    let z = speed * d;
    let (c, dc, k, dk) = if z.abs() <= 1. {
        // c=sum (-z²)^j/(2j+2)!; k=sum (-z²)^j/(2j+3)!.
        // dc is dc/dz, dk is d(zk)/dz. Accumulate without division by z.
        let (mut c, mut dc, mut k, mut dk) = (0.5, 0., 1. / 6., 1. / 6.);
        let mut term = 0.5;
        let mut j = 2.;
        loop {
            let prior = -z * term / ((j + 1.) * (j + 2.));
            term = prior * z;
            let delta = [term, j * prior, term / (j + 3.), (j + 1.) * term / (j + 3.)];
            let next = (c + delta[0], dc + delta[1], k + delta[2], dk + delta[3]);
            if next == (c, dc, k, dk) {
                break next;
            }
            (c, dc, k, dk) = next;
            j += 2.;
        }
    } else {
        let s = z.sin() / z;
        let c = 2. * ((0.5 * z).sin() / z).powi(2);
        let k = (1. - s) / (z * z);
        (c, (s - 2. * c) / z, k, (s - z.cos()) / (z * z) - k)
    };
    move |u| {
        let v = w.cross(u);
        let b = w.cross(v);
        (v * c - b * (d * k), v * (speed * dc) - b * dk)
    }
}
fn second_contact(sh: &ExactSheet, q: Vec2, at: f64, n: Vec3) -> Option<(f64, Vec2, f64)> {
    use crate::sweep::solid::motion::Twist;
    let crate::sweep::Motion::Then(first, last) = &sh.motion else {
        return None;
    };
    let (_, y, yt, yu) = sh.plane_line(q)?;
    let (a, b) = (first.steady()?, last.steady()?);
    let pose = first.rate(q.x).0;
    let inv = pose.inverse();
    let b = Twist {
        omega: inv.vector(b.omega),
        v: inv.vector(b.at(pose.t)),
    };
    let d = at - q.x;
    let da = plane_step(a, d);
    let ea = second_step(a.omega, d);
    let eb = second_step(b.omega, d);
    let wa = |u| a.omega.cross(u);
    let wb = |u| b.omega.cross(u);
    let rotate = |u: Vec3| u + da(u, false).0 * d;
    let (ay, by) = (a.at(y), b.at(y));
    let (u, du) = ea(ay);
    let (v, dv) = eb(by);
    // E_AB = E_A + R_A E_B - D_A(linear) B(y).
    let (h, dh) = da(by, false);
    let val = u + rotate(v) - h;
    let end = du + rotate(dv - wa(v)) - dh;
    let slope = ea(wa(yu)).0 + rotate(eb(wb(yu)).0) - da(wb(yu), false).0;
    let by_t = wb(yt + ay) - wa(by);
    let change = ea(wa(yt)).0 + rotate(eb(wb(yt + ay)).0 - wa(v)) - da(by_t, false).0;
    Some((
        n.dot(val),
        Vec2::new(n.dot(change - end), n.dot(slope)),
        n.dot(end),
    ))
}

include!("discovery.rs");
impl Net<'_> {
    fn flat_parallel(&self, s: usize) -> Option<usize> {
        let SheetMap::Graze {
            form: ClosedForm::Parallel { .. },
            surface: Surface::Torus(t),
            ..
        } = &self.sheets[s].map
        else {
            return None;
        };
        let tw = self.carve.motion.steady()?;
        let z = t.frame.z;
        (tw.omega.cross(z).norm() == 0. && tw.v.dot(z) == 0.).then(|| self.face_of(s))?
    }
    fn plane_pair(&self, a: usize, b: usize) -> Option<(usize, usize, f64)> {
        let ss = [a, b];
        for i in 0..2 {
            if let SheetMap::Cap { tau, .. } = self.sheets[ss[i]].map
                && let Some(f) = self.flat_parallel(ss[1 - i])
                && self.face_of(ss[i]) == Some(f)
            {
                return Some((i, f, tau));
            }
        }
        None
    }

    // In the returning circle frame let D be its displacement from the cap
    // center and q its radius vector. Then 2 q.D + D.D = 0. Divide out the
    // travel (sine of half the angle for a turn), keeping the returning root.
    fn plane_return(&self, s: usize, q: Vec2, end: f64) -> Option<Jet> {
        let sh = &self.sheets[s];
        let Surface::Torus(t) = &self.faces[self.face_of(s)?].surface else {
            return None;
        };
        let (time, y) = sh.generator_jet(q)?;
        let k = Jet3::constant;
        let arm = y - k(t.frame.origin);
        let dt = time - Jet::constant(end);
        let tw = sh.motion.steady()?;
        let speed = tw.omega.norm();
        if speed == 0. {
            return Some(arm.dot(k(tw.v)) + dt * (0.5 * tw.v.dot(tw.v)));
        }
        let axis = tw.omega * (1. / speed);
        let velocity = tw.omega.cross(t.frame.origin) + tw.v;
        let radius = velocity.cross(axis) * (1. / speed);
        let half = dt * (0.5 * speed);
        Some(
            arm.dot(k(axis.cross(radius))) * half.cos()
                + (arm.dot(k(radius)) + Jet::constant(radius.dot(radius))) * half.sin(),
        )
    }
}
impl Net<'_> {
    pub(super) fn plane_owner(&self, s: usize) -> bool {
        matches!(
            self.sheets[s].map,
            SheetMap::Cap {
                surface: Surface::Plane(_) | Surface::Sphere(_),
                ..
            }
        ) && self
            .face_of(s)
            .is_some_and(|f| matches!(self.faces[f].surface, Surface::Torus(_)))
    }
    // For a complete circular generator in an invariant plane, the two
    // sheets over each orbit form one interval if travel exceeds the
    // largest gap. The two limits of the orbit coordinate are the folds
    // where the generator's velocity is tangent to the circle.
    pub(super) fn plane_owners(&mut self) -> Result<()> {
        use std::f64::consts::{FRAC_PI_2, TAU};
        let Some(tw) = self.carve.motion.steady() else {
            return Ok(());
        };
        let flats: Vec<_> = (0..self.sheets.len())
            .filter_map(|s| {
                matches!(
                    self.sheets[s].map,
                    SheetMap::Graze {
                        form: ClosedForm::Parallel { .. },
                        surface: Surface::Torus(_),
                        ..
                    }
                )
                .then(|| self.face_of(s).map(|f| (s, f)))?
            })
            .collect();
        let bands = self.coaxial_bands();

        if bands {
            self.creases()?
        }
        for (s, f) in flats {
            let Surface::Torus(t) = &self.faces[f].surface else {
                continue;
            };
            if !bands && !self.faces[f].edges.is_empty() || self.faces[f].out < 0. {
                continue;
            }
            let o = t.frame.origin;
            let velocity = tw.at(o);
            let travel = tw.omega.norm();
            let spherical = self.flat_parallel(s).is_none();
            // At exactly one diameter the two end disks touch at
            // a single point. Every chord parallel to the slide
            // is then covered, including the longest one. No inner
            // arc bounds the plane. Prove equality before discarding
            // that arc: rounding the length can hide a thin lens.
            let diameter = 2. * t.major;
            let tangent = travel == 0.
                && crate::mesh::zero_products(&[
                    (velocity.x, velocity.x),
                    (velocity.y, velocity.y),
                    (velocity.z, velocity.z),
                    (-diameter, diameter),
                ])
                && crate::mesh::zero_products(&[
                    (velocity.x, t.frame.z.x),
                    (velocity.y, t.frame.z.y),
                    (velocity.z, t.frame.z.z),
                ]);
            if spherical {
                if travel == 0. || !matches!(self.carve.motion, crate::sweep::Motion::Turn { .. }) {
                    continue;
                }
                let k = tw.omega * (1. / travel);
                let arm = velocity.cross(k) * (1. / travel);
                let d = arm.norm();
                if d <= t.minor || arm.cross(t.frame.z) != Vec3::ZERO || arm.dot(t.frame.z) <= 0. {
                    continue;
                }
                let width = 2. * (t.major.atan2(d) + (t.minor / d.hypot(t.major)).asin());
                if width + tol::ANGULAR >= travel.min(TAU - travel) {
                    continue;
                }
            } else if travel == 0. {
                if velocity.norm() <= tol::LINEAR
                    || (!tangent && (velocity.norm() - diameter).abs() <= tol::LINEAR)
                {
                    continue;
                }
            } else {
                let d = velocity.norm() / travel;
                if d <= t.major + t.minor
                    || travel <= 2. * (t.major / d).asin() + tol::ANGULAR
                    || TAU - travel <= 2. * ((t.major + t.minor) / d).asin() + tol::ANGULAR
                {
                    continue;
                }
            }
            let mut sh = self.sheets[s].clone();
            let (_, y) = sh
                .generator(Vec2::ZERO)
                .ok_or_else(|| unsupported("parallel generator"))?;
            if bands && !self.on_face(f, y) {
                continue;
            }
            let sign = (y - o).dot(t.frame.z).signum();
            let v = if spherical {
                let k = tw.omega * (1. / travel);
                let arm = velocity.cross(k) * (1. / travel);
                let frame = crate::math::Frame::new(o - arm, k, arm)?;
                let radius = arm.norm().hypot(t.major) + sign * t.minor;
                if ((y - frame.origin).norm() - radius).abs() > tol::LINEAR {
                    return Err(unsupported("parallel radius"));
                }
                sh.map = SheetMap::Cap {
                    surface: Surface::Sphere(crate::geom::Sphere { frame, radius }),
                    out: sign,
                    tau: 0.,
                };
                sh.lo = Vec2::new(-TAU / 2., -FRAC_PI_2);
                sh.hi = Vec2::new(TAU / 2., FRAC_PI_2);
                self.faces[f].surface.project(y).y
            } else {
                let mut frame = t.frame;
                frame.origin = o + frame.z * (t.minor * sign);
                sh.map = SheetMap::Cap {
                    surface: Surface::Plane(crate::geom::Plane { frame }),
                    out: sign,
                    tau: 0.,
                };
                let extent = t.major + velocity.norm();
                sh.lo = Vec2::new(-extent, -extent);
                sh.hi = Vec2::new(extent, extent);
                sign * FRAC_PI_2
            };
            let owner = self.sheets.len();
            let mut mapped = vec![];
            for mut cv in self.curves.clone() {
                match cv.sys {
                    Sys::On(a, Con::Tau(end)) if a == s => {
                        // A first harmonic on the circle has only two rate
                        // zeros. Between them the cap is on the outer rim
                        // when it faces away from the travel. On the other
                        // half, the other end circle cuts out the inner rim.
                        let (_, mid) = self
                            .middle(cv.sys, &cv.nodes)
                            .ok_or_else(|| unsupported("orbit arc"))?;
                        let (_, p) = self.sheets[s]
                            .generator(mid.q[0])
                            .ok_or_else(|| unsupported("orbit point"))?;
                        let arm = p - o;
                        let direction = velocity * (2. * end - 1.);
                        let rate = arm.dot(direction);
                        if rate.abs() <= tol::LINEAR * velocity.norm() {
                            return Err(unsupported("short orbit arc"));
                        }
                        if rate < 0. {
                            if travel != 0. || tangent {
                                continue;
                            }
                            let gap = (arm + direction).norm() - t.major;
                            if gap.abs() <= tol::LINEAR {
                                return Err(unsupported("unresolved orbit limit"));
                            }
                            if gap > 0. {
                                continue;
                            }
                        }
                        let cap = self
                            .cap_sheet(f, end)
                            .ok_or_else(|| unsupported("parallel cap"))?;
                        cv.beside = vec![s, cap];
                        cv.beside[0] = owner;
                    }
                    // A return to the same cap circle at a distinct time
                    // lies strictly inside the occupied orbit interval.
                    Sys::Cross(a, b) if (a == s || b == s) && self.plane_pair(a, b).is_some() => {
                        continue;
                    }
                    _ => {}
                }
                mapped.push(cv)
            }
            for m in self.grazes(f).filter(|&m| {
                matches!(
                    self.sheets[m].map,
                    SheetMap::Graze {
                        form: ClosedForm::Meridian { .. },
                        ..
                    }
                )
            }) {
                let sys = Sys::On(m, Con::Par(v));
                let speed = velocity.norm() + travel * t.major;
                let count = (speed / self.side).ceil().max(2.) as usize;
                let mut nodes = vec![];
                for i in 0..=count {
                    let q = Vec2::new(i as f64 / count as f64, v);
                    let z = self
                        .node(sys, [q, q])
                        .ok_or_else(|| unsupported("parallel fold"))?;
                    if self.buried(z.p)?.is_some() {
                        return Err(unsupported("occluded parallel fold"));
                    }
                    nodes.push(z)
                }
                let end = |p: Point3| {
                    self.corners
                        .iter()
                        .position(|c| c.p.dist(p) <= SAME)
                        .ok_or_else(|| unsupported("unmatched parallel fold"))
                };
                let ends = [end(nodes[0].p)?, end(nodes[count].p)?];
                mapped.push(WallCurve {
                    sys,
                    nodes,
                    ends,
                    beside: vec![m, owner],
                    eased: [None, None],
                });
            }

            Arc::make_mut(&mut self.sheets).push(sh);
            self.at.of.push(Feature::Face(f));
            self.charts.push(None);
            self.curves = mapped;
        }
        Ok(())
    }
}
impl Net<'_> {
    // At a planar circle the two cap contacts bound a missing interval
    // on the orbit exactly where the end circles meet. For translation,
    // squared distance to the moving center is convex: the entire hole
    // at each height is the intersection of the two open end disks.
    fn orbit_seeds(&mut self, todo: &mut Vec<usize>) -> Result<()> {
        let Some(tw) = self.carve.motion.steady() else {
            return Ok(());
        };
        if tw.omega.norm() != 0. {
            return Ok(());
        }
        let d = tw.v.norm();
        for s in 0..self.sheets.len() {
            let Some(f) = self.flat_parallel(s) else {
                continue;
            };
            if !self.faces[f].edges.is_empty() || self.faces[f].out < 0. {
                continue;
            }
            let Surface::Torus(t) = &self.faces[f].surface else {
                continue;
            };
            if d <= tol::LINEAR || d >= 2. * t.major - tol::LINEAR {
                continue;
            }
            let (_, y) = self.sheets[s]
                .generator(Vec2::ZERO)
                .ok_or_else(|| unsupported("orbit latitude"))?;
            let o = t.frame.origin;
            let z = t.frame.z;
            let center = o + z * (y - o).dot(z) + tw.v * 0.5;
            let arm = z.cross(tw.v) * (((t.major - d * 0.5) * (t.major + d * 0.5)).sqrt() / d);
            for p in [center + arm, center - arm] {
                let cs = vec![
                    Contact { tau: 0., y: p },
                    Contact {
                        tau: 1.,
                        y: p - tw.v,
                    },
                ];
                if self.buried(p)?.is_none() {
                    self.corner(p, cs, todo);
                }
            }
        }
        Ok(())
    }
}
impl Net<'_> {
    // Coaxial circular bands with one common core radius. The intervals
    // in each normal section are concentric. A long translation covers
    // their inner rims. Wherever the outer profile switches band, both
    // exterior meridians carry that crease for the whole translation.
    fn coaxial_bands(&self) -> bool {
        let Some(tw) = self.carve.motion.steady() else {
            return false;
        };
        if self.edges.is_empty() || tw.omega != Vec3::ZERO {
            return false;
        }
        let Surface::Torus(first) = &self.faces[0].surface else {
            return false;
        };
        let axis = first.frame.z;
        let o = first.frame.origin;
        if tw.v.dot(axis) != 0. || tw.v.norm() <= 2. * first.major + tol::LINEAR {
            return false;
        }
        self.faces.iter().all(|f| {
            let Surface::Torus(t) = &f.surface else {
                return false;
            };
            f.out > 0.
                && t.frame.z == axis
                && (t.frame.origin - o).cross(axis) == Vec3::ZERO
                && t.major == first.major
                && t.minor < t.major
        }) && self.edges.iter().all(|e| {
            let Curve::Circle(c) = &e.curve else {
                return false;
            };
            c.frame.z.cross(axis) == Vec3::ZERO
                && (c.frame.origin - o).cross(axis).norm() <= tol::LINEAR
                && e.closed
                && (e.range.1 - e.range.0 - std::f64::consts::TAU).abs() <= tol::ANGULAR
        })
    }
    fn creases(&mut self) -> Result<()> {
        let Some(tw) = self.carve.motion.steady() else {
            return Ok(());
        };
        let mut add = vec![];
        for ed in &self.edges {
            let [f, g] = ed.faces;
            let Surface::Torus(t) = &self.faces[f].surface else {
                continue;
            };
            let Curve::Circle(c) = &ed.curve else {
                continue;
            };
            if c.radius < t.major {
                continue;
            }
            let axis = t.frame.z;
            let radial = axis
                .cross(tw.v)
                .unit()
                .ok_or_else(|| unsupported("stationary crease"))?;
            for sign in [-1., 1.] {
                let y = c.frame.origin + radial * (sign * c.radius);
                let at = |f| {
                    self.graze_at(f, 0., y, tol::LINEAR, None)
                        .ok_or_else(|| unsupported("crease meridian"))
                };
                let (m, n) = (at(f)?, at(g)?);
                let v = self.faces[f].surface.project(y).y;
                let sys = Sys::On(m, Con::Par(v));
                let count = (tw.v.norm() / self.side).ceil().max(2.) as usize;
                let mut nodes = vec![];
                for i in 0..=count {
                    let q = Vec2::new(i as f64 / count as f64, v);
                    let z = self
                        .node(sys, [q, q])
                        .ok_or_else(|| unsupported("crease node"))?;
                    if z.p.dist(y + tw.v * q.x) > tol::LINEAR || self.buried(z.p)?.is_some() {
                        return Err(unsupported("crease off the wall"));
                    }
                    nodes.push(z)
                }
                let end = |p: Point3| {
                    self.corners
                        .iter()
                        .position(|c| c.p.dist(p) <= SAME)
                        .ok_or_else(|| unsupported("crease endpoint"))
                };
                let ends = [end(nodes[0].p)?, end(nodes[count].p)?];

                add.push(WallCurve {
                    sys,
                    nodes,
                    ends,
                    beside: vec![m, n],
                    eased: [None, None],
                });
            }
        }
        self.curves.extend(add);
        Ok(())
    }
    pub(super) fn crease_left(
        &self,
        s: usize,
        other: usize,
        y: Point3,
        t: f64,
        dt: f64,
    ) -> Option<bool> {
        let f = self.face_of(s)?;
        let g = self.face_of(other)?;
        let e = self.faces[f]
            .edges
            .iter()
            .copied()
            .find(|&e| self.other(e, f) == g && self.on_edge(e, y))?;
        let q = self.inverse(s, t, y, None)?;
        let dv = self.sheets[s].generator_jet(q)?.1.d1(1);
        let d = dv.dot(self.into(f, e, y)) * dt;
        (d != 0.).then_some(d > 0.)
    }
}
// For each torus find a plane separating a ray from the whole moving
// surface. If all planes admit the same ray, its start is outside the
// solid: it can reach infinity without crossing any boundary. The
// displacement to that start bounds depth even in a concave crease.
impl Net<'_> {
    fn slide_clear(&self, p: Point3) -> bool {
        let crate::sweep::Motion::Slide(d) = self.carve.motion else {
            return false;
        };
        if self.carve.span != (0., 1.)
            || !self
                .faces
                .iter()
                .all(|f| matches!(f.surface, Surface::Torus(_)))
        {
            return false;
        }
        let Surface::Torus(first) = &self.faces[0].surface else {
            return false;
        };
        let k = first.frame.z;
        let Some(mut side) = k.cross(*d).unit() else {
            return false;
        };
        if side.dot(p - first.frame.origin) < 0. {
            side = -side
        }
        let dot_hi = |n: Vec3, v: Vec3| {
            let mut sum = 0f64;
            for i in 0..3 {
                sum = (sum + (n[i] * v[i]).next_up()).next_up()
            }
            sum
        };
        let squared = |n: Vec3, v: Vec3| {
            let largest = dot_hi(n, v).max(dot_hi(-n, v));
            (largest * largest).next_up()
        };
        let escapes = |way: Vec3| {
            let delta = way * (tol::LINEAR * 0.5);
            if !(..(tol::LINEAR * tol::LINEAR).next_down()).contains(&dot_hi(delta, delta)) {
                return false;
            }
            self.faces.iter().all(|f| {
                let Surface::Torus(t) = &f.surface else {
                    return false;
                };
                let frame = t.frame;
                let q = p - frame.origin;
                // The tentative normal only chooses a separating plane;
                // its actual support below includes both ends of travel.
                let n = side * (q.dot(side) - t.major).max(0.) + k * q.dot(k);
                if !(..0.).contains(&dot_hi(-n, delta)) {
                    return false;
                }
                let xy = (squared(n, frame.x) + squared(n, frame.y)).next_up();
                let xyz = (xy + squared(n, frame.z)).next_up();
                let core = (t.major * xy.sqrt().next_up()).next_up();
                let tube = (t.minor * xyz.sqrt().next_up()).next_up();
                let mut excess = (core + tube).next_up();
                for term in [
                    dot_hi(n, frame.origin),
                    dot_hi(n, *d).max(0.),
                    dot_hi(-n, p),
                    dot_hi(-n, delta),
                ] {
                    excess = (excess + term).next_up();
                }
                excess < 0.
            })
        };
        escapes(side) || escapes(k) || escapes(-k)
    }
}

impl Net<'_> {
    // For a piecewise planar body, a bijection of straight edges
    // preserving oriented incident planes identifies the boundary.
    // Compare velocities at both ends: rigid velocity is affine so
    // this also bounds the mismatch everywhere on a matched segment.
    fn closed_cycle(&self) -> Option<Vec<usize>> {
        use crate::sweep::Motion;
        use crate::sweep::solid::grazing::FIT;
        let m = self.carve.motion;
        // A complete turn carries each face back to itself, including curved faces.
        if let Motion::Turn { from, to, .. } = m
            && (to - from).abs() == std::f64::consts::TAU
        {
            return Some((0..self.faces.len()).collect());
        }
        if self.edges.is_empty()
            || !self
                .faces
                .iter()
                .all(|f| matches!(f.surface, Surface::Plane(_)))
            || !self.edges.iter().all(|e| matches!(e.curve, Curve::Line(_)))
        {
            return None;
        }
        // For two fixed-axis turns A and B, if B has one full turn
        // then B(t+1)A(t+1)=B(t)A(t)S, with S the fixed travel of A.
        // The boundary permutation below must realize S on the body.
        let Motion::Then(inner, outer) = m else {
            return None;
        };
        let (Motion::Turn { .. }, Motion::Turn { from, to, .. }) = (&**inner, &**outer) else {
            return None;
        };
        if (to - from).abs() != std::f64::consts::TAU {
            return None;
        }
        let (a, b) = (self.carve.pose(0.), self.carve.pose(1.));
        let mut perm = vec![];
        for v in &self.verts {
            let p = a.point(v.p);
            let mut matches = self
                .verts
                .iter()
                .enumerate()
                .filter(|(_, u)| b.point(u.p).dist(p) <= FIT);
            let (j, u) = matches.next()?;
            if matches.next().is_some() || perm.contains(&j) {
                return None;
            }
            if (a.vector(m.body_twist(0.).at(v.p)) - b.vector(m.body_twist(1.).at(u.p))).norm()
                > FIT
            {
                return None;
            }
            perm.push(j)
        }
        let mut map = vec![usize::MAX; self.faces.len()];
        let mut edges = vec![];
        for e in &self.edges {
            let ends = e.verts.map(|v| perm[v]);
            let mut matches = self
                .edges
                .iter()
                .enumerate()
                .filter(|(_, other)| other.verts == ends || other.verts == [ends[1], ends[0]]);
            let (k, other) = matches.next()?;
            if matches.next().is_some() || edges.contains(&k) {
                return None;
            }
            edges.push(k);
            for f in e.faces {
                let n = a.vector(self.normal(f, self.verts[e.verts[0]].p));
                let mut faces = other.faces.into_iter().filter(|&g| {
                    (b.vector(self.normal(g, self.verts[ends[0]].p)) - n).norm() <= tol::ANGULAR
                });
                let g = faces.next()?;
                if faces.next().is_some() || (map[f] != usize::MAX && map[f] != g) {
                    return None;
                }
                map[f] = g
            }
        }
        if (0..map.len()).any(|i| !map.contains(&i)) {
            return None;
        }
        Some(map)
    }
    pub(super) fn across_cycle(
        &self,
        s: usize,
        p: Point3,
        end: f64,
        near: Option<Vec2>,
    ) -> Option<Vec2> {
        let tau = 1. - end;
        let y = self.carve.pose(tau).inverse().point(p);
        let q = self.inverse(s, tau, y, near)?;
        (self.sheets[s].point(q)?.dist(p) <= tol::LINEAR).then_some(q)
    }
}
impl Net<'_> {
    // A turn about the outer axis preserves radial distance to it.
    // With parallel axes the squared distance after the inner turn
    // is a constant plus a first harmonic. On planar polygons its
    // maximum is attained by a vertex, by convexity of the norm.
    fn radial_starts(&mut self, crew: &Crew) -> Result<()> {
        use crate::sweep::Motion;
        use std::f64::consts::TAU;
        if self.cycle.is_none() {
            return Ok(());
        }
        let Motion::Then(a, b) = self.carve.motion else {
            return Ok(());
        };
        let (
            Motion::Turn {
                origin: o,
                axis: k,
                from,
                to,
            },
            Motion::Turn {
                origin: h, axis: l, ..
            },
        ) = (&**a, &**b)
        else {
            return Ok(());
        };
        let Some(k) = k.unit() else { return Ok(()) };
        if k.cross(*l) != Vec3::ZERO || from == to {
            return Ok(());
        }
        let d = *o - *h;
        if d.cross(k) == Vec3::ZERO {
            return Ok(());
        }
        let mut places = vec![];
        let mut most = 0f64;
        // The reverse triangle inequality is attained at the
        // antiparallel phase of any farthest vertex that reaches it.
        let bound = d.cross(k).norm()
            - self
                .verts
                .iter()
                .map(|v| (v.p - *o).cross(k).norm())
                .fold(0., f64::max);
        for (i, v) in self.verts.iter().enumerate() {
            let arm = v.p - *o;
            let phi = k.dot(arm.cross(d)).atan2(arm.cross(k).dot(d.cross(k)));
            for phi in [phi, phi + TAU / 2.] {
                let first = ((from.min(*to) - phi) / TAU).ceil() as i64;
                let last = ((from.max(*to) - phi) / TAU).floor() as i64;
                for t in [0., 1.]
                    .into_iter()
                    .chain((first..=last).map(|n| (phi + TAU * n as f64 - from) / (to - from)))
                {
                    if !(0.0..=1.).contains(&t) {
                        continue;
                    }
                    let p = self.carve.pose(t).point(v.p);
                    let radius = (p - *h).cross(k).norm();
                    most = most.max(radius);
                    places.push((radius, i, t, p));
                }
            }
        }
        for (radius, i, t, p) in places {
            if radius < most - tol::LINEAR && !(bound > 0. && radius <= bound + tol::LINEAR) {
                continue;
            }
            let v = &self.verts[i];
            let Some(&e) = v.edges.iter().min() else {
                continue;
            };
            let Some(s) = self.edge_sheet(e) else {
                continue;
            };
            let edge = &self.edges[e];
            let par = if edge.verts[0] == i {
                edge.range.0
            } else {
                edge.range.1
            };
            let sys = Sys::On(s, Con::Par(par));
            if self
                .curves
                .iter()
                .any(|c| c.sys == sys && self.on_nodes(sys, &c.nodes, p).is_some())
            {
                continue;
            }
            let Some(z) = self.node(sys, [Vec2::new(t, par); 2]) else {
                continue;
            };
            if self.flanks(sys, &z).is_some() && self.hidden(sys, p)?.is_none() {
                self.seed(sys, z, crew)?;
            }
        }
        Ok(())
    }
    // Reflection in the plane of the rotation axis and the rim center
    // preserves both carriers and reverses both normal rates. A complete
    // turn sweeps the two halves of this rim over the same zone.
    pub(super) fn zone_axis(&self, s: usize) -> Option<Vec3> {
        self.rim_axis(s).map(|v| v.0)
    }

    pub(super) fn partial_zone(&self, s: usize) -> Option<RimLift> {
        let crate::sweep::Motion::Turn { from, to, .. } = *self.carve.motion else {
            return None;
        };
        if (to - from).abs() == std::f64::consts::TAU {
            return None;
        }
        let (axis, radial, travel) = self.rim_axis(s)?;
        let SheetMap::Edge {
            curve: Curve::Circle(c),
        } = &self.sheets[s].map
        else {
            return None;
        };
        let tangent = axis.cross(c.frame.z).unit()?;
        Some(RimLift {
            tilt: c.radius * c.frame.z.cross(tangent).dot(radial.unit()?),
            base: tangent.dot(c.frame.y).atan2(tangent.dot(c.frame.x)),
            radius: c.radius,
            distance: radial.norm(),
            travel,
        })
    }

    fn rim_axis(&self, s: usize) -> Option<(Vec3, Vec3, f64)> {
        let crate::sweep::Motion::Turn {
            origin,
            axis,
            from,
            to,
        } = *self.carve.motion
        else {
            return None;
        };
        let edge = &self.edges[self.edge_of(s)?];
        let Curve::Circle(c) = &edge.curve else {
            return None;
        };
        if !edge.closed || !edge.convex || edge.side.is_some() {
            return None;
        }
        let n = c.frame.z;
        let k = axis.unit()?;
        let arm = c.frame.origin - origin;
        let radial = arm - k * k.dot(arm);
        if radial == Vec3::ZERO || n.dot(radial) == 0. {
            return None;
        }
        let [mut f, mut g] = edge.faces;
        if matches!(self.faces[g].surface, Surface::Plane(_)) {
            std::mem::swap(&mut f, &mut g);
        }
        let Surface::Plane(p) = &self.faces[f].surface else {
            return None;
        };
        // At rim angle a the longitude has tangent r cos(a)/(d+b sin(a)),
        // |b| = r |k·n|. Its extrema have sin(a) = -b/d. Both swept
        // arcs overlap without wrapping if the turn and its complement
        // exceed the largest separation of the two longitudes.
        let travel = (to - from).abs();
        if travel != std::f64::consts::TAU {
            let b = c.radius * k.dot(n).abs();
            let d = radial.norm();
            if d <= b {
                return None;
            }
            let separation = 2. * c.radius.atan2(((d - b) * (d + b)).sqrt());
            if travel.min(std::f64::consts::TAU - travel) <= separation {
                return None;
            }
            // The outward sphere radius is r*u + h*n, with u
            // the radial unit vector of the rim. Resolve it into
            // the wall normal out*(cos(a)*u - sin(a)*z) and the
            // cap normal. Both coefficients must be positive.
            let cap = self.normal(f, c.frame.origin);
            let h = radial.norm2() / radial.dot(n);
            let (radial_out, axial_out) = match &self.faces[g].surface {
                Surface::Cylinder(_) => (self.faces[g].out, 0.),
                Surface::Cone(w) => {
                    let (sin, cos) = w.half_angle.sin_cos();
                    let out = self.faces[g].out;
                    (out * cos, -out * sin * w.frame.z.dot(cap))
                }
                _ => return None,
            };
            // The determinant divided by the radius is the sine
            // of the angle to the wall normal. Leave tangencies
            // to the ordinary chart even when rounding changes sign.
            if radial_out <= tol::ANGULAR
                || h * n.dot(cap) * radial_out - c.radius * axial_out
                    <= tol::ANGULAR * h.hypot(c.radius)
            {
                return None;
            }
        }
        if p.frame.z.cross(n) != Vec3::ZERO {
            return None;
        }
        // Prove the reflection plane contains both axes, including
        // the rim centre. A nearly coplanar pair can have two
        // different extrema and must keep both halves.
        let d = k.cross(n);
        let in_plane = |v: Vec3| zero_products(&[(d.x, v.x), (d.y, v.y), (d.z, v.z)]);
        match &self.faces[g].surface {
            Surface::Cylinder(b)
                if radial.cross(n) == Vec3::ZERO
                    && k.dot(n) == 0.
                    && b.frame.z.cross(n) == Vec3::ZERO
                    && (b.frame.origin - c.frame.origin).cross(n) == Vec3::ZERO => {}
            Surface::Cone(b)
                if b.frame.z.cross(n) == Vec3::ZERO
                    && d != Vec3::ZERO
                    && [k, n, arm, b.frame.origin - origin]
                        .into_iter()
                        .all(in_plane) => {}
            _ => return None,
        }
        // Choose the half facing the rim center's velocity. At offset u
        // the rim tangent is n × u, so its dot with the signed axis below
        // has the sign of u · ((to - from) k × radial). This choice survives
        // reversing the rim normal or reversing both axis and angles.
        Some((
            k * (to - from).signum() * n.dot(radial).signum(),
            radial,
            travel,
        ))
    }

    fn zone_border(&self, s: usize) -> Option<(usize, usize)> {
        self.zone_axis(s)?;
        let edge = &self.edges[self.edge_of(s)?];
        let [mut f, mut g] = edge.faces;
        if matches!(self.faces[g].surface, Surface::Plane(_)) {
            std::mem::swap(&mut f, &mut g)
        }
        Some((f, g))
    }

    fn cycle_strip(&self, e: usize, end: f64, p: Point3) -> Option<usize> {
        let map = self.cycle.as_ref()?;
        let faces = self.edges[e].faces;
        let y = self.carve.pose(1. - end).inverse().point(p);
        let mut mates = self.edges.iter().enumerate().filter(|(i, other)| {
            let (a, b) = if end == 0. {
                (faces, other.faces)
            } else {
                (other.faces, faces)
            };
            a.iter().all(|&f| b.contains(&map[f])) && self.on_edge(*i, y)
        });
        let (j, _) = mates.next()?;
        if mates.next().is_some() {
            return None;
        }
        self.edge_sheet(j)
    }
}

impl Net<'_> {
    // When a second inscribed ball coincides with the circle's
    // ball at an interior time, every circle point with nonzero
    // normal speed is strictly inside at some nearby time. A
    // nonconstant sinusoid has isolated zeros, so this decides
    // the open germ even where the starting point has zero speed.
    fn ball_entry(&self, sys: Sys, start: &Node, bad: &Node) -> Option<f64> {
        use crate::sweep::solid::grazing::FIT;
        let Sys::On(s, Con::Tau(end)) = sys else {
            return None;
        };
        let e = self.edge_of(s)?;
        let ed = &self.edges[e];
        let Curve::Circle(c) = &ed.curve else {
            return None;
        };
        if ed.side.is_none() || (end != 0. && end != 1.) {
            return None;
        }
        let crate::sweep::Motion::Turn {
            origin,
            axis,
            from,
            to,
        } = self.carve.motion
        else {
            return None;
        };
        let k = axis.unit()?;
        let w = to - from;
        // The rim's frame may have been reconstructed from its endpoints.
        // Use the incident sphere for the orbit identity. At every rim
        // angle the distance to the corresponding point on its great
        // circle is bounded by center displacement + radius difference.
        let local = ed
            .faces
            .iter()
            .find_map(|&i| match &self.faces[i].surface {
                Surface::Sphere(b) if self.faces[i].out > 0. => Some(b),
                _ => None,
            })?;
        let centre = local.frame.origin;
        let offset = centre.dist(c.frame.origin) + (local.radius - c.radius).abs();
        if offset > FIT {
            return None;
        }
        let x = centre - *origin;
        let speed = k.cross(x);
        let radial = x - k * x.dot(k);
        let phase = |u: f64| speed.dot(c.frame.x) * u.cos() + speed.dot(c.frame.y) * u.sin();
        let lo = start.q[0].y;
        let hi = bad.q[0].y;
        // At most one zero on an interval shorter than half a turn.
        if (hi - lo).abs() >= std::f64::consts::PI || phase(hi) == 0. {
            return None;
        }
        if phase(lo) * phase(hi) < 0. {
            // The first point is itself a rounded root. Compute the
            // unique zero between the two samples relative to lo.
            let slope = speed.dot(c.frame.y) * lo.cos() - speed.dot(c.frame.x) * lo.sin();
            let mut delta = (-phase(lo)).atan2(slope);
            if delta.signum() != (hi - lo).signum() {
                delta += (hi - lo).signum() * std::f64::consts::PI;
            }
            let at = self.carve.pose(end).point(ed.curve.eval(lo + delta));
            let gap = at.dist(start.p);
            if !(delta.abs() <= (hi - lo).abs() && delta.abs() * c.radius <= FIT && gap <= FIT) {
                return None;
            }
        }
        for f in &self.faces {
            let Surface::Sphere(b) = &f.surface else {
                continue;
            };
            let y = b.frame.origin - *origin;
            if f.out < 0.
                || b.radius != local.radius
                || x == y
                || !crate::mesh::zero_products(&[
                    (x.x, k.x),
                    (x.y, k.y),
                    (x.z, k.z),
                    (-y.x, k.x),
                    (-y.y, k.y),
                    (-y.z, k.z),
                ])
                || !crate::mesh::zero_products(&[
                    (x.x, x.x),
                    (x.y, x.y),
                    (x.z, x.z),
                    (-y.x, y.x),
                    (-y.y, y.y),
                    (-y.z, y.z),
                ])
            {
                continue;
            }
            let angle = k.dot(y.cross(x)).atan2(y.dot(radial));
            let t = end + angle / w;
            if !(t > 0. && t < 1.) {
                continue;
            }
            let near = self.carve.pose(end).point(centre);
            let other = self.carve.pose(t).point(b.frame.origin);
            let clearance = self
                .carve
                .parts
                .nearest_within(b.frame.origin, b.radius + FIT)
                .0;
            let bound = offset + near.dist(other) + (local.radius - clearance).max(0.);
            if !bound.is_finite() || bound > FIT {
                continue;
            }
            let p = self.carve.pose(end).inverse().point(bad.p) - *origin;
            let optimum = t + k.dot(x.cross(p)).atan2(p.dot(radial)) / w;
            if optimum > 0.
                && optimum < 1.
                && self.carve.pose(optimum).point(b.frame.origin).dist(bad.p) + tol::LINEAR
                    < clearance
            {
                return Some(optimum);
            }
        }
        None
    }
}

struct OrbitBand {
    home: usize,
    member: usize,
    shift: Vec2,
    scale: f64,
    ends: [usize; 2],
}

impl Net<'_> {
    // A steady turn carries each endpoint of a meridian along a
    // parallel. Require both complete paths, ending on the opposite
    // meridian, with no other trim on this sheet.
    fn whole_strip(&self, sheet: usize, cap: &WallCurve, time: f64) -> Option<()> {
        use crate::sweep::solid::grazing::FIT;
        let mut opposite = None;
        let mut rims = [None; 2];
        for c in self.curves.iter().filter(|c| c.beside.contains(&sheet)) {
            if std::ptr::eq(c, cap) {
                continue;
            }
            match c.sys {
                Sys::On(s, Con::Tau(t)) if s == sheet && t == 1. - time => {
                    if opposite.replace(c.ends).is_some() {
                        return None;
                    }
                }
                Sys::On(e, Con::Rate(_) | Con::Par(_)) if self.edge_of(e).is_some() => {
                    let i = cap.ends.iter().position(|v| c.ends.contains(v))?;
                    let j = usize::from(c.ends[1] == cap.ends[i]);
                    let mut pair = [c.nodes.first()?, c.nodes.last()?];
                    if j == 1 {
                        pair.reverse()
                    }
                    let [a, b] = pair.map(|z| z.q[0]);
                    if a.x != time || b.x != 1. - time || rims[i].replace(c.ends[1 - j]).is_some() {
                        return None;
                    }
                    let (_, p) = self.sheets[e].generator(a)?;
                    if c.nodes.windows(2).any(|w| {
                        (w[1].q[0].x - w[0].q[0].x) * (b.x - a.x) * (if j == 0 { 1. } else { -1. })
                            <= 0.
                    }) || c
                        .nodes
                        .iter()
                        .any(|z| self.carve.pose(z.q[0].x).point(p).dist(z.p) > FIT)
                    {
                        return None;
                    }
                }
                _ => return None,
            }
        }
        let [x, y] = [rims[0]?, rims[1]?];
        (x != y && (opposite? == [x, y] || opposite? == [y, x])).then_some(())
    }

    // Each complete grazing strip has two constant-time meridians
    // and two constant-generator rims. Identify the meridian at the
    // later end of one strip with a section inside its neighbour.
    fn equal_band(&self, i: usize, j: usize) -> Option<OrbitBand> {
        use crate::sweep::solid::grazing::FIT;
        let crate::sweep::Motion::Turn {
            origin,
            axis,
            from,
            to,
        } = *self.carve.motion
        else {
            return None;
        };
        let k = axis.unit()?;
        let (a, b) = (&self.curves[i], &self.curves[j]);
        let (Sys::On(h, Con::Tau(1.)), Sys::On(s, Con::Tau(0.))) = (a.sys, b.sys) else {
            return None;
        };
        if h == s || !a.beside.contains(&h) || !b.beside.contains(&s) {
            return None;
        }
        let support = |id: usize| match &self.sheets[id].map {
            SheetMap::Graze {
                surface: Surface::Sphere(c),
                form: ClosedForm::Great { .. },
                out,
                ..
            } => Some((true, c.frame.origin - origin, c.radius, *out)),
            SheetMap::Graze {
                surface: Surface::Cylinder(c),
                form: ClosedForm::Across { .. },
                out,
                over: None,
                ..
            } if c.frame.z.cross(k) == Vec3::ZERO => {
                Some((false, c.frame.origin - origin, c.radius, *out))
            }
            _ => None,
        };
        let (ball, x, r, n) = support(h)?;
        let (other, y, d, m) = support(s)?;
        if ball != other
            || r != d
            || n != m
            || !crate::mesh::zero_products(&[
                (x.x, k.x),
                (x.y, k.y),
                (x.z, k.z),
                (-y.x, k.x),
                (-y.y, k.y),
                (-y.z, k.z),
            ])
            || !crate::mesh::zero_products(&[
                (x.x, x.x),
                (x.y, x.y),
                (x.z, x.z),
                (-y.x, y.x),
                (-y.y, y.y),
                (-y.z, y.z),
            ])
        {
            return None;
        }
        let angle = k.dot(x.cross(y)).atan2((x - k * x.dot(k)).dot(y));
        let phase = angle / (to - from);
        if !(phase > 0. && phase < 1. && angle.abs() + (to - from).abs() < std::f64::consts::TAU) {
            return None;
        }
        let u = a.nodes.first()?.q[0];
        let v = b.nodes.first()?.q[0];
        let (_, _, du) = self.sheets[h].d1(u)?;
        let (_, _, dv) = self.sheets[s].d1(Vec2::new(1. - phase, v.y))?;
        let at = |z: &Node| self.sheets[s].point(Vec2::new(1. - phase, z.q[0].y));
        let reverse = at(b.nodes.first()?)?.dist(a.nodes.first()?.p) > FIT;
        let bv = if reverse {
            b.nodes.last()?
        } else {
            b.nodes.first()?
        };
        let (_, _, w) = self.sheets[s].d1(Vec2::new(1. - phase, bv.q[0].y))?;
        let scale = du.dot(w).signum();
        if (du - w * scale).norm() > FIT || dv.norm() == 0. {
            return None;
        }
        let shift = Vec2::new(phase, u.y - scale * bv.q[0].y);
        let mut ends = b.ends;
        if reverse {
            ends.reverse()
        }
        let other = if reverse {
            b.nodes.first()?
        } else {
            b.nodes.last()?
        };
        let span = a.nodes.last()?.q[0].y - u.y;
        let mismatch = (span - scale * (other.q[0].y - bv.q[0].y)).abs();
        // A great circle at meridian increment v is C + (P-C)cos v
        // + P' sin v. Bound the difference by the sum of coefficient
        // norms, plus the length of any unmatched end. A ruling is
        // affine. The same bound holds at every time by rigid rotation.
        let delta = self.sheets[h].point(u)? - at(bv)?;
        let slope = (du - w * scale).norm();
        let bound = if ball {
            if span.abs().max((other.q[0].y - bv.q[0].y).abs()) >= std::f64::consts::PI {
                return None;
            }
            let center = self.carve.pose(1.).point(origin + x)
                - self.carve.pose(1. - phase).point(origin + y);
            center.norm() + (delta - center).norm() + slope + r * mismatch
        } else {
            delta.norm() + span.abs() * slope + mismatch
        };
        if !bound.is_finite() || bound > FIT || at(other)?.dist(a.nodes.last()?.p) > FIT {
            return None;
        }
        self.whole_strip(h, a, 1.)?;
        self.whole_strip(s, b, 0.)?;
        Some(OrbitBand {
            home: h,
            member: s,
            shift,
            scale,
            ends,
        })
    }
    pub(super) fn union_orbits(&mut self) -> Result<()> {
        use crate::sweep::solid::grazing::FIT;
        let mut skip = vec![false; self.curves.len()];
        let mut cuts = vec![None; self.corners.len()];
        let mut owners = vec![false; self.sheets.len()];
        for (i, a) in self.curves.iter().enumerate() {
            if !matches!(a.sys, Sys::On(_, Con::Tau(1.))) {
                continue;
            }
            for (j, b) in self.curves.iter().enumerate() {
                if !matches!(b.sys, Sys::On(_, Con::Tau(0.))) {
                    continue;
                }
                let Some(OrbitBand {
                    home: h,
                    member: s,
                    shift,
                    scale,
                    ends,
                }) = self.equal_band(i, j)
                else {
                    continue;
                };
                if owners[s] || owners[h] || self.charts[h].is_some() {
                    return Err(unsupported("overlapping orbit groups"));
                }
                owners[s] = true;
                owners[h] = true;
                if skip[i] || skip[j] || self.charts[s].is_some() {
                    return Err(unsupported("multiple orbit owners"));
                }
                self.charts[s] = Some((h, shift, scale));
                skip[i] = true;
                skip[j] = true;
                for (v, w) in ends.into_iter().zip(self.curves[i].ends) {
                    if let Some((id, t)) = cuts[v]
                        && (w != id || t != 1. - shift.x)
                    {
                        return Err(unsupported("conflicting orbit cuts"));
                    }
                    cuts[v] = Some((w, 1. - shift.x));
                }
            }
        }
        if !skip.contains(&true) {
            return Ok(());
        }
        let mut kept = Vec::new();
        for (mut c, remove) in std::mem::take(&mut self.curves).into_iter().zip(skip) {
            if remove {
                continue;
            }
            for end in 0..2 {
                let Some((w, t)) = cuts[c.ends[end]] else {
                    continue;
                };
                let Sys::On(e, Con::Rate(_) | Con::Par(_)) = c.sys else {
                    return Err(unsupported("orbit rim is not a generator path"));
                };
                if self.edge_of(e).is_none() {
                    return Err(unsupported("orbit rim has no edge"));
                }
                if end == 1 {
                    c.nodes.reverse()
                }
                let u = c.nodes[0].q[0];
                let q = Vec2::new(t, u.y);
                let z = self
                    .node(c.sys, [q; 2])
                    .ok_or_else(|| unsupported("orbit rim lift"))?;
                if z.p.dist(self.corners[w].p) > FIT
                    || c.nodes.windows(2).any(|p| p[0].q[0].x >= p[1].q[0].x)
                    || c.nodes.iter().any(|p| {
                        self.sheets[e]
                            .point(Vec2::new(p.q[0].x, u.y))
                            .is_none_or(|x| x.dist(p.p) > FIT)
                    })
                {
                    return Err(unsupported("orbit rim does not follow one body point"));
                }
                c.nodes.retain(|p| p.q[0].x > t && z.p.dist(p.p) > FIT);
                if c.nodes.is_empty() {
                    return Err(unsupported("empty orbit interval"));
                }
                c.nodes.insert(0, z);
                if end == 1 {
                    c.nodes.reverse()
                }
                c.ends[end] = w;
                let (tau, y) = self.sheets[e].generator(q).unwrap();
                self.corners[w].contacts.push(Contact { tau, y });
            }
            kept.push(c);
        }
        self.curves = kept;
        Ok(())
    }
}
