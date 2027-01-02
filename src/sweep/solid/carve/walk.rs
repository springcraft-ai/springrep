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
mod advance;
mod axial;
mod borders;
mod corners;
mod coverage;
mod crossings;
mod equations;
mod exposure;
mod folds;
mod parameters;
mod rims;
mod singular;

use std::collections::VecDeque;
use std::sync::Arc;

use super::bend::{self, Bend};
use super::shared::Crew;
use super::slid;
use super::turn;
use super::{Carve, Kind, WallPoint, tracks::Track};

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
        moving::{ClosedForm, diameter_turn, level_slide, place, ruled},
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
pub(super) const STEPS: usize = 1 << 16;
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

// Compare rotation about the unit axis k with rotation by the
// same angle about the nearer of the two oriented rim normals.
// The center moves by at most twice its offset. For the arm,
// the relative rotation moves a unit vector by at most twice
// the chord between the axes (the bound at a half turn).
pub(super) fn rim_drift(c: &crate::geom::Circle, origin: Point3, k: Vec3) -> f64 {
    let chord = (k - c.frame.z).norm().min((k + c.frame.z).norm());
    let offset = (c.frame.origin - origin).cross(k).norm();
    2. * (offset + c.radius * chord)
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

#[derive(Clone, Copy, PartialEq, Eq)]
pub(super) enum TurnPlane {
    Axial,
    Transverse,
    Other,
}

impl TurnPlane {
    // Along an axial plane the normal changes by at most twice
    // its axial component when projected perpendicular to the axis
    // and renormalized. The same bound uses the transverse component
    // for a transverse plane. Bound the resulting change of signed
    // distance throughout the swept cube, including the turn axis
    // at the heights of the body. Keep the original plane for solves.
    fn of(carve: &Carve, surface: &Surface) -> Self {
        use crate::sweep::{Motion, solid::grazing::FIT};
        let (Motion::Turn { origin, axis, .. }, Surface::Plane(p)) = (carve.motion, surface) else {
            return Self::Other;
        };
        let Some(k) = axis.unit() else {
            return Self::Other;
        };
        let reach = origin.dist(p.frame.origin) + origin.dist(carve.lo) + 3_f64.sqrt() * carve.size;
        let fits = |gap: f64| gap <= ROUNDED && 2. * gap * reach <= FIT;
        if fits(p.frame.z.dot(k).abs()) {
            Self::Axial
        } else if fits(p.frame.z.cross(k).norm()) {
            Self::Transverse
        } else {
            Self::Other
        }
    }
}

/// A face of the body: its surface, its outward side, and its edges (seams left out).
pub(super) struct FaceRec {
    pub id: FaceId,
    pub surface: Surface,
    pub turn_plane: TurnPlane,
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
    /// Interior sign when the plane grazes only along its trim.
    trim_sign: Option<f64>,
    /// Of a held face, the first of those held in the same surface with the solid on the same
    /// side: what any of them covers lies on that one's sheet. Of any other, itself.
    pub home: usize,
    /// How the motion runs over a continued spline, plane or spherical latitude.
    pub flow: Option<slid::Flow>,
    /// Of any other, the instant the motion holds it in its own surface for that instant alone,
    /// where it does. Its rate along its normal is then `τ` less that instant times another, which
    /// goes on smoothly through it ([`Motion::body_twist_since`]) and which [`Con::Rate`] reads.
    pub still: Option<f64>,
    /// Whether its rate is a product at every instant ([`ruled`]), so that its grazing curves are two
    /// families that cross. The rate and its slopes are zero where they do, and each factor, which
    /// [`Con::Part`] reads, is solved for alone.
    pub apart: bool,
    /// The two extreme parallels and both grazing meridians are
    /// uncut even though the rest of the torus has trims.
    clear_orbits: bool,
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
    // On a transverse cylinder the two end planes meet at this
    // distance along the end disk, measured from its centre.
    fn chord(&self) -> Option<f64> {
        if self.travel >= std::f64::consts::PI || self.tilt.abs() > ROUNDED * self.radius {
            return None;
        }
        let d = self.distance * (0.5 * self.travel).tan();
        (d > tol::LINEAR && self.radius - d > tol::LINEAR).then_some(d)
    }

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
    /// [`Net::risen`].
    Rise(Sys, Node, Vec3),
    /// The curves that leave a corner, by its place and its contacts.
    Leaving(Point3, Vec<Contact>),
    /// [`Net::unfolded`], by the one of its sheets that is folded there.
    Unfold(Sys, Node, usize),
    Part(Sys, Pinch, Node),

    /// A curve to look for, beside those followed already.
    Near(Near),
}

/// Two wall points of neighboring cells on two sheets: a curve passes within `reach` of `mid`.
#[derive(Clone, Copy)]
pub(super) struct Near {
    pub mid: Point3,
    pub reach: f64,
    pub contacts: [Contact; 2],
}

/// What comes of a [`Job`].
pub(super) enum Found {
    /// A curve followed: its nodes and where it stopped, where there is one.
    Curve(Option<(Vec<Node>, Stop)>),
    /// [`Net::leaving`].
    Leaving(Vec<(Slot, Job)>),
    /// [`Net::curve_near`].
    Near(Option<(Sys, Node)>),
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

// Include rounding of the two positions as well as operations on
// their difference. Callers separately bound the physical displacement.
pub(super) fn arm_rounding(p: Point3, origin: Point3) -> f64 {
    ROUNDED * (p.norm() + origin.norm() + p.dist(origin))
}

// For intersecting axes, arm = axial*n + height*k. Taking the
// dot product with the transverse arm eliminates height. Reconstruct
// the entire vector: a small scalar triple product alone says little
// about the intersection when the axes are nearly parallel.
//
// Allow only rounding in this identity. Translating the generator
// onto the common plane moves every point by the residual. Comparing
// two rotated copies costs at most twice that displacement.
pub(super) fn rounded_pivot(p: Point3, origin: Point3, k: Vec3, n: Vec3) -> bool {
    use crate::sweep::solid::grazing::FIT;
    let arm = p - origin;
    let radial = arm - k * k.dot(arm);
    let projection = radial.dot(n);
    if projection == 0. {
        // The generator's origin may already lie on the turn axis.
        return radial == Vec3::ZERO;
    }
    let axial = radial.norm2() / projection;
    let gap = (radial - (n - k * k.dot(n)) * axial).norm();
    gap <= arm_rounding(p, origin) && 2. * gap <= FIT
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
    /// Border at which the held plane ends on a particular material trim.
    ledge: Option<(usize, Contact)>,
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
    // A permutation of the outer boundary need not extend to the bore rims.
    cycle_core: Option<(Point3, Vec3, f64)>,
    // Axial strips whose angles return even where their heights do not.
    outer: Option<axial::Outer>,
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
    /// Every cap is held, including its finite boundary.
    pub(super) whole_caps: bool,
    /// A held face and the loop of chart seams left after the turn covers its cuts.
    pub(super) covered_cap: Option<(FaceId, usize)>,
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
fn a_rounding_angle_must_still_fit_at_the_farthest_point() {
    use crate::sweep::{Motion, solid::grazing::FIT};
    let body = super::tests::cube();
    let axis = Vec3::Z + Vec3::X * (ROUNDED / 2.);
    let turn = |origin| Motion::Turn {
        origin,
        axis,
        from: 0.,
        to: 1.,
    };
    let near = turn(Vec3::ZERO);
    let far = turn(Vec3::X * (4. * FIT / ROUNDED));
    let near = Carve::new(&body, &near).unwrap();
    let far = Carve::new(&body, &far).unwrap();
    let mut checked = 0;
    for id in body.face_ids() {
        let surface = &body.face(id).surface;
        let Surface::Plane(p) = surface else { continue };
        if p.frame.z.dot(Vec3::Y) == 0. {
            assert!(TurnPlane::of(&near, surface) != TurnPlane::Other);
            assert!(TurnPlane::of(&far, surface) == TurnPlane::Other);
            checked += 1;
        }
    }
    assert_eq!(checked, 4);
}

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
                turn_plane: TurnPlane::of(carve, &f.surface),
                out: if f.reversed { -1.0 } else { 1.0 },
                edges: Vec::new(),
                apex: None,
                ridge: None,
                bend: Bend::of_face(body, id),
                held: sheets.iter().filter(|s| s.owner == Owner::Face(id)).count() == 1,
                trim_sign: None,
                home: faces.len(),
                flow: None,
                apart,
                clear_orbits: false,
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
        let whole_caps = faces.iter().all(|f| f.held) && Self::keeps_trims(body, carve.motion);
        let covered_cap = Self::covered_cap(body, carve, &faces);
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
                    || whole_caps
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
            if faces[fa].held
                && faces[fb].held
                && !flows
                && !whole_caps
                && let (crate::sweep::Motion::Turn { origin, axis, .. }, Curve::Circle(c)) =
                    (carve.motion, curve)
                && let Some(k) = axis.unit()
            {
                // Bound the displacement of the entire rim relative
                // to rotation about its own normal, at every angle.
                let chord = (k - c.frame.z).norm().min((k + c.frame.z).norm());
                flows = [fa, fb]
                    .into_iter()
                    .any(|f| matches!(faces[f].surface, Surface::Plane(_)))
                    && [fa, fb].into_iter().any(|f| {
                        matches!(
                            faces[f].surface,
                            Surface::Cylinder(_) | Surface::Cone(_) | Surface::Sphere(_)
                        )
                    })
                    && chord <= tol::ANGULAR
                    && rim_drift(c, *origin, k) <= crate::sweep::solid::grazing::FIT;
            }
            if faces[fa].held
                && faces[fb].held
                && !flows
                && !whole_caps
                && !covered_cap.is_some_and(|(id, _)| faces[fa].id == id || faces[fb].id == id)
            {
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
            cycle_core: None,
            outer: None,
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
            whole_caps,
            covered_cap,
            edges,
            seams,
            rooms: vec![Default::default(); verts.len()],
            verts,
            at: Places::default(),
            slid: Vec::new(),
        };
        for f in 0..net.faces.len() {
            net.faces[f].trim_sign = net.plane_trim_sign(f);
        }
        net.index();
        net.cycle = net.closed_cycle();
        if net.cycle.is_none()
            && let Some(core) = net.inner_rims()
            && let Some(map) = net.polygon_cycle(true)
        {
            net.cycle = Some(map);
            net.cycle_core = Some(core);
        }
        for e in 0..net.edges.len() {
            net.edges[e].on_circle = net.edges[e].faces.map(|f| net.on_circle(f, e));
        }
        net.turn_poles(body);
        for f in 0..net.faces.len() {
            net.faces[f].clear_orbits = net.clear_ring_orbits(body, f);
        }
        if net.covered_cap.is_none() {
            net.latitude_charts(body)?;
        }
        net.common_charts(None);
        net.outer = net.outer_strips();
        for (s, chart) in net.charts.iter().enumerate() {
            if let Some((h, _, _)) = *chart {
                net.members.entry(h).or_insert_with(|| vec![h]).push(s);
            }
        }
        Ok(net)
    }

    // Motion::keeps has checked each held support. Also bound its
    // displacement over the actual extent of the cap and test its
    // physical trims. A spherical pole or a seam is only a chart cut.
    fn keeps_trims(body: &Brep, motion: &crate::sweep::Motion) -> bool {
        let crate::sweep::Motion::Turn { origin, axis, .. } = *motion else {
            return false;
        };
        let Some(k) = axis.unit() else { return false };
        let bounds = crate::measure::bbox(body);
        // At equal angles the quaternion difference is bounded by
        // the chord between the axes. Acting on a point costs twice
        // that times its reach, plus twice the transverse pivot shift.
        let aligned = |z: Vec3, pivot: Point3| {
            let gap = (k - z).norm().min((k + z).norm());
            let reach = pivot.dist(bounds.center()) + bounds.diagonal() / 2.;
            gap <= tol::ANGULAR
                && 2. * ((pivot - origin).cross(k).norm() + gap * reach) <= tol::LINEAR
        };
        let coaxial = |f: &Frame| aligned(f.z, f.origin);
        body.face_ids().all(|id| match &body.face(id).surface {
            Surface::Plane(p) => aligned(p.frame.z, origin),
            Surface::Sphere(s) => aligned(k, s.frame.origin),
            Surface::Cylinder(c) => coaxial(&c.frame),
            Surface::Cone(c) => coaxial(&c.frame),
            Surface::Torus(t) => coaxial(&t.frame),
            _ => false,
        }) && body.edge_ids().all(|id| {
            let edge = body.edge(id);
            match &edge.curve {
                None => body.edge_uses(id).iter().all(|&c| matches!(body.face(body.coedge_face(c)).surface, Surface::Sphere(_)))
                    || aligned(k, body.vertex(edge.start).point),
                Some(c) => {
                    matches!(body.edge_uses(id), [a,b] if body.coedge_face(*a) == body.coedge_face(*b))
                        || matches!(c, Curve::Circle(c) if coaxial(&c.frame))
                }
            }
        })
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
            // If no trim reaches the exposed hemisphere, draw its
            // grazing circle on the equator. It can otherwise pass
            // through both chart poles. Test the ends, knot corners
            // and extrema of the trim's projection onto the cap axis.
            let clear = self.faces[f].edges.iter().all(|&e| {
                let ed = &self.edges[e];
                let (a, b) = ed.range;
                let slack = body.edge_tolerance(ed.id).max(tol::LINEAR);
                let knots = match &ed.curve {
                    Curve::Nurbs(c) => c.knots(),
                    c => c.spline().map_or(&[][..], |s| s.knots()),
                };
                [a, b]
                    .into_iter()
                    .chain(knots.iter().copied().filter(|&q| a < q && q < b))
                    .chain(ed.curve.extremes(w, a, b))
                    .all(|q| (ed.curve.eval(q) - o).dot(w) < -slack)
            });
            if clear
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
            let left = |p: Vec3| {
                let q = o + p * r;
                p.dot(w) >= 0.0 && self.on_sphere(body, f, q)
            };
            if z.dot(w).abs() * r > tol::LINEAR && !left(z) && !left(-z) {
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
                    if clear > best.map_or(0.0, |b| b.0) && !self.on_sphere(body, f, o + p * r) {
                        best = Some((clear, p));
                    }
                }
            }
            // Several arcs, or a spline trim, can bound a hole that
            // no single circle describes. Try the mean direction of
            // their midpoints, checking it against the trimmed face.
            let hole = || {
                let sum = self.faces[f].edges.iter().fold(Vec3::ZERO, |sum, &e| {
                    let ed = &self.edges[e];
                    sum + (ed.curve.eval((ed.range.0 + ed.range.1) * 0.5) - o)
                });
                let outside = |p: &Vec3| p.dot(w) * r > tol::LINEAR && !left(*p);
                sum.unit()
                    .filter(outside)
                    .or_else(|| self.clipped_pole(f, o, w).filter(outside))
            };
            let Some(p) = best.map(|(_, p)| p).or_else(hole) else {
                continue;
            };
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
        if let Some((center, k, outer, inner)) = self.ring_diameter() {
            // The two equators meet the fixed axis at four poles.
            for d in [outer, -outer, inner, -inner] {
                let p = center + k * d;
                self.corner(p, vec![Contact { tau: 0., y: p }], &mut todo);
            }
        }
        // When strips jointly cover a circle, all their time cuts
        // may be internal. Start both rims of the representative
        // strip even if no single generator makes a complete turn.
        if !self.extra.is_empty() {
            for i in 0..self.verts.len() {
                let v = &self.verts[i];
                if !v.edges.iter().any(|&e| self.wrapped_rim(e, i)) {
                    continue;
                }
                let y = v.p;
                let p = self.carve.pose(0.).point(y);
                if self.event_exposed(p, y)? {
                    self.corner(p, vec![Contact { tau: 0., y }], &mut todo);
                }
            }
        }
        // A grazing line can end in the interior of a held trim.
        // There is no body vertex at either end to start its orbit.
        for s in 0..self.sheets.len() {
            if !self.orbit_strip(s) || self.face_of(s).is_none() {
                continue;
            }
            for q in [self.sheets[s].lo, self.sheets[s].hi] {
                let (tau, y) = self.sheets[s]
                    .generator(q)
                    .ok_or_else(|| unsupported("missing grazing strip endpoint"))?;
                let p = self.carve.pose(tau).point(y);
                if self.event_exposed(p, y)? {
                    self.corner(p, vec![Contact { tau, y }], &mut todo);
                }
            }
        }
        self.start_triples(&mut todo)?;
        self.rim_crossings(&mut todo)?;
        self.bore_crossings(&mut todo)?;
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

        self.circular_rims(crew)?;
        self.radial_starts(crew)?;
        self.discover_charts(crew)
    }
    // An arc carried along its own circle can close without a
    // vertex event. Only seed a complete orbit; the finite contact
    // test still applies at every point followed from this seed.
    fn circular_rims(&mut self, crew: &Crew) -> Result<()> {
        // When every support and trim stays put, the complete
        // cap loops already contain these rims. Seeding them as
        // dividing curves would refit an unchanged boundary.
        if self.whole_caps {
            return Ok(());
        }
        let crate::sweep::Motion::Turn { from, to, .. } = *self.carve.motion else {
            return Ok(());
        };
        for i in 0..self.slid.len() {
            let e = self.slid[i][0];
            let ed = &self.edges[e];
            let Curve::Circle(c) = &ed.curve else {
                continue;
            };
            if !ed.closed && (to - from).abs() + (ed.range.1 - ed.range.0) < std::f64::consts::TAU {
                continue;
            }
            let Some(f) = ed.faces.into_iter().find(|&f| {
                matches!(
                    self.faces[f].surface,
                    Surface::Cylinder(_) | Surface::Cone(_)
                )
            }) else {
                continue;
            };
            let Some(s) = self.cap_sheet(f, 0.) else {
                continue;
            };
            let sys = Sys::On(s, Con::Side(e));
            if self.curves.iter().any(|c| c.sys == sys) {
                continue;
            }
            let y = ed.curve.eval(0.5 * (ed.range.0 + ed.range.1));
            // An interior contact of the same held face sweeps a
            // neighbourhood across the entire latitude in one turn.
            // A trim there cannot divide that face.
            if self.full_cycle() {
                let across = c.frame.origin * 2. - y;
                let (faces, edges) = self.parts(across, SAME);
                if edges.is_empty() && faces.contains(&f) && self.on_face(f, across) {
                    continue;
                }
            }
            let Some(q) = self.inverse(s, 0., y, None) else {
                continue;
            };
            let Some(z) = self.node(sys, [q, q]) else {
                continue;
            };
            if self.flanks(sys, &z).is_some() && self.hidden(sys, z.p)?.is_none() {
                self.seed(sys, z, crew)?;
            }
        }
        Ok(())
    }

    pub(super) fn finish_events(&mut self, tracks: &[Track], crew: &Crew) -> Result<()> {
        self.follow_tracks(tracks, crew)?;
        self.axial_caps(crew)?;
        self.fixed_rims();
        self.cut_at_corners()?;
        self.drop_hidden();
        // A time cut between two parts of the same angular chart
        // lies inside the strip. Keep every cut with a distinct neighbour.
        let home = |s: usize| self.charts[s].map_or(s, |(h, _, _)| h);
        self.curves.retain(|c| {
            !matches!(c.beside.as_slice(), &[a,b] if matches!(c.sys,Sys::On(_, Con::Tau(_)))
                && home(a)==home(b) && self.extra.get(&a).is_some_and(|p|p.y==0.))
        });
        self.join_outer_strips()?;
        self.merge_repeated_turns();
        self.overlapping_rims();
        self.folded_planes()?;
        self.merge_coplanar_caps();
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

    // The zero-rate line of a plane is fixed in body coordinates
    // throughout a turn. Its chart spans the face box. Distance to
    // the turn axis is convex along the line, and the displacement
    // of any point is at most twice its distance to that axis.
    fn fixed_line(&self, s: usize) -> bool {
        use crate::sweep::solid::grazing::FIT;
        let sh = &self.sheets[s];
        let crate::sweep::Motion::Turn { origin, axis, .. } = sh.motion else {
            return false;
        };
        let Some(k) = axis.unit() else { return false };
        matches!(
            sh.map,
            SheetMap::Graze {
                surface: Surface::Plane(_),
                form: ClosedForm::Line { .. },
                still: None,
                ..
            }
        ) && [sh.lo.y, sh.hi.y].into_iter().all(|v| {
            sh.generator(Vec2::new(0., v))
                .is_some_and(|(_, y)| 2. * (y - origin).cross(k).norm() <= FIT)
        })
    }

    // Intersect the axis with the finite trims of a coplanar face.
    // Leave coincidences, tangencies and shared vertices to the
    // existing border events: none is a simple crossing.
    fn axial_crossings(&self, f: usize, origin: Point3, k: Vec3) -> Option<Vec<(f64, usize)>> {
        let face = &self.faces[f];
        let Surface::Plane(plane) = &face.surface else {
            return None;
        };
        let n = plane.frame.z;
        if (k.dot(n) != 0. || (plane.frame.origin - origin).dot(n) != 0.)
            && !self.at.face_sheets[f].iter().any(|&s| self.fixed_line(s))
        {
            return None;
        }
        let across = n.cross(k);
        let mut hits = Vec::new();
        for &e in &face.edges {
            let edge = &self.edges[e];
            if !edge.closed
                && edge
                    .verts
                    .iter()
                    .any(|&v| (self.verts[v].p - origin).cross(k).norm() <= tol::LINEAR)
            {
                return None;
            }
            match &edge.curve {
                Curve::Line(line) => {
                    let (a, b) = edge.range;
                    let [u, v] = [a, b].map(|t| (line.origin + line.dir * t - origin).dot(across));
                    if u.abs().min(v.abs()) <= tol::LINEAR {
                        return None;
                    }
                    if u.signum() != v.signum() {
                        let t = a + (b - a) * u / (u - v);
                        let p = line.origin + line.dir * t - origin;
                        if p.cross(k).norm() > crate::sweep::solid::grazing::FIT {
                            return None;
                        }
                        hits.push((k.dot(p), e));
                    }
                }
                Curve::Circle(c) => {
                    let d = c.frame.origin - origin;
                    let center = d.dot(k);
                    let h2 = c.radius * c.radius - (d - k * center).norm2();
                    if h2 < 0. {
                        continue;
                    }
                    if h2 <= tol::LINEAR * tol::LINEAR {
                        return None;
                    }
                    for t in [center - h2.sqrt(), center + h2.sqrt()] {
                        if self.on_edge(e, origin + k * t) {
                            hits.push((t, e));
                        }
                    }
                }
                _ => return None,
            }
        }
        hits.sort_by(|a, b| a.0.total_cmp(&b.0));
        // The intervals alternate outside and inside, starting
        // outside the bounded face. Check against its own domain.
        if !hits.len().is_multiple_of(2)
            || hits.windows(2).enumerate().any(|(i, w)| {
                w[1].0 - w[0].0 <= tol::LINEAR
                    || self.on_face(f, origin + k * (0.5 * (w[0].0 + w[1].0)))
                        != i.is_multiple_of(2)
            })
        {
            return None;
        }
        Some(hits)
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
            let Some(hits) = self.axial_crossings(f, origin, k) else {
                continue;
            };
            let (Some(a), Some(b)) = (self.cap_sheet(f, 0.), self.cap_sheet(f, 1.)) else {
                continue;
            };
            for pair in hits.as_chunks::<2>().0 {
                let sys = Sys::Cross(a, b);
                let mut ends = [0; 2];
                let mut nodes = vec![];
                for (i, &(t, e)) in pair.iter().enumerate() {
                    let y = origin + k * t;
                    let s = self
                        .edge_sheet(e)
                        .ok_or_else(|| unsupported("no sheet at fixed cap chord"))?;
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
                            // A rim crossing the axis can leave the same
                            // fixed point both ways at one cap time. Only
                            // the outgoing tangent already traced is taken.
                            if self.curves.iter().any(|c| {
                                c.sys == trim
                                    && c.ends.iter().enumerate().any(|(j, &v)| {
                                        if v != ends[i] {
                                            return false;
                                        }
                                        let near = if j == 0 { 1 } else { c.nodes.len() - 2 };
                                        (c.nodes[near].p - y).dot(dir) > 0.
                                    })
                            }) {
                                continue;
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
    // For level motion, the meridians meet both extreme parallels.
    // This connected set lies on the face if one point belongs to it
    // and no trim reaches it. Separate every trim from the two support
    // planes and the meridian plane, including its edge tolerance.
    fn clear_ring_orbits(&self, body: &Brep, f: usize) -> bool {
        use crate::sweep::{Motion, solid::moving::level_turn};
        let face = &self.faces[f];
        let Surface::Torus(t) = &face.surface else {
            return false;
        };
        if face.edges.is_empty() || face.out < 0. {
            return false;
        }
        let k = t.frame.z;
        let o = t.frame.origin;
        // In body coordinates the centre velocity is constant per
        // radian. Keep the whole tube clear of the axis so neither
        // meridian changes radial sense.
        let d = match *self.carve.motion {
            Motion::Slide(d) if level_slide(t, d) => d,
            Motion::Turn { origin, .. } => {
                let Some(axis) = level_turn(t, self.carve.motion) else {
                    return false;
                };
                let v = axis.cross(o - origin);
                if v.norm() <= t.major + t.minor + SAME {
                    return false;
                }
                v
            }
            _ => return false,
        };
        let Some(n) = (d - k * d.dot(k)).unit() else {
            return false;
        };
        let pole = o + t.frame.x * t.major + k * t.minor;
        self.on_face(f, pole)
            && face.edges.iter().all(|&e| {
                let ed = &self.edges[e];
                let (a, b) = ed.range;
                let margin = body.edge_tolerance(ed.id).max(tol::LINEAR) + tol::LINEAR;
                let sign = (ed.curve.eval(a) - o).dot(n).signum();
                let clear = |p: Point3| {
                    let arm = p - o;
                    arm.dot(n) * sign > margin && arm.dot(k).abs() < t.minor - margin
                };
                // Both conditions are intersections of half spaces.
                // A spline stays in the convex hull of its controls.
                if let Some(curve) = ed.curve.spline() {
                    curve.control_points().iter().copied().all(clear)
                } else {
                    matches!(
                        ed.curve,
                        Curve::Line(_) | Curve::Circle(_) | Curve::Ellipse(_)
                    ) && [a, b]
                        .into_iter()
                        .chain(ed.curve.extremes(k, a, b))
                        .chain(ed.curve.extremes(n, a, b))
                        .all(|u| clear(ed.curve.eval(u)))
                }
            })
    }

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
        // Use the same bounded alignment as the meridian walls.
        // A rounded cross product in an inclined frame must not
        // turn a return to the cap circle into a sheet crossing.
        (tw.omega.cross(z).norm() == 0. && tw.v.dot(z) == 0.
            || crate::sweep::solid::moving::level_turn(t, self.carve.motion).is_some()
            || matches!(self.carve.motion, crate::sweep::Motion::Slide(d) if level_slide(t, *d)))
        .then(|| self.face_of(s))?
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
        ) && self.face_of(s).is_some_and(|f| {
            matches!(
                self.faces[f].surface,
                Surface::Torus(_) | Surface::Cylinder(_)
            )
        })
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
            if !bands && !self.faces[f].clear_orbits && !self.faces[f].edges.is_empty()
                || self.faces[f].out < 0.
            {
                continue;
            }
            let o = t.frame.origin;
            let velocity = tw.at(o);
            let travel = tw.omega.norm();
            let aligned = crate::sweep::solid::moving::level_turn(t, self.carve.motion);
            let closed = self.full_cycle() && aligned.is_some();
            let spherical = !closed && self.flat_parallel(s).is_none();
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
            } else if closed {
                // Each extremum of distance to the turn axis
                // traces a full circle. The two intervening arcs
                // cover the same annulus, with no end cap.
                let d = velocity.norm() / travel;
                if (d - t.major).abs() <= t.minor + tol::LINEAR || 2. * d <= tol::LINEAR {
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
                if let Some(k) = aligned {
                    frame = crate::math::Frame::new(o, k, frame.x)?;
                }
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
                        if closed {
                            continue;
                        }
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
                            // Both end circles lie in this parallel's
                            // plane. Measure from the other circle's
                            // centre there: the offset from the core
                            // plane is not part of the disk radius.
                            let gap = (arm + direction).cross(t.frame.z).norm() - t.major;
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
            if !self.faces[f].clear_orbits && !self.faces[f].edges.is_empty()
                || self.faces[f].out < 0.
            {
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
    // In either motion one period restores every point and velocity.
    pub(super) fn full_cycle(&self) -> bool {
        use crate::sweep::Motion;
        matches!(self.carve.motion,
            Motion::Turn {from,to,..} | Motion::Translate {path:Curve::Circle(_), range:(from,to)}
            if (to-from).abs() == std::f64::consts::TAU)
    }

    // For a piecewise planar body, a bijection of straight edges
    // preserving oriented incident planes identifies the boundary.
    // Compare velocities at both ends: rigid velocity is affine so
    // this also bounds the mismatch everywhere on a matched segment.
    fn closed_cycle(&self) -> Option<Vec<usize>> {
        if self.full_cycle() {
            return Some((0..self.faces.len()).collect());
        }
        if let Some(map) = self.returning_rims() {
            return Some(map);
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
        self.polygon_cycle(false)
    }

    pub(super) fn cycles_at(&self, p: Point3) -> bool {
        self.cycle.is_some()
            && self
                .cycle_core
                .is_none_or(|(o, k, r)| (p - o).cross(k).norm() > r)
    }

    fn polygon_cycle(&self, outer_only: bool) -> Option<Vec<usize>> {
        use crate::sweep::{Motion, solid::grazing::FIT};
        let m = self.carve.motion;
        // For two fixed-axis turns A and B, if B has one full turn
        // then B(t+1)A(t+1)=B(t)A(t)S, with S the fixed travel of A.
        // The boundary permutation below must realize S on the body.
        // For a single turn the travel itself must permute the boundary.
        match m {
            Motion::Turn { .. } => {}
            Motion::Then(inner, outer)
                if matches!((&**inner, &**outer),
                (Motion::Turn { .. }, Motion::Turn { from, to, .. })
                if (to-from).abs() == std::f64::consts::TAU) => {}
            _ => return None,
        }
        let (a, b) = (self.carve.pose(0.), self.carve.pose(1.));
        let mut perm = vec![];
        for v in &self.verts {
            if outer_only && v.edges.iter().all(|&e| self.edges[e].closed) {
                perm.push(usize::MAX);
                continue;
            }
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
            if outer_only && e.closed {
                continue;
            }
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
        // Only faces incident on straight edges participate in the
        // outer permutation. Every such face must have a unique mate.
        if edges.is_empty()
            || (0..map.len()).any(|i| (!outer_only || map[i] != usize::MAX) && !map.contains(&i))
        {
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

    // At each end of the chord both rims meet. Seed both contacts
    // there so the cap crossing and the four finite rim arcs leave
    // the same two vertices, even if a hole cuts the chord.
    fn rim_crossings(&mut self, todo: &mut Vec<usize>) -> Result<()> {
        use crate::sweep::solid::grazing::FIT;
        for s in 0..self.sheets.len() {
            let Some(zone) = self.partial_zone(s) else {
                continue;
            };
            let Some(d) = zone.chord() else { continue };
            let Some((_, g)) = self.zone_border(s) else {
                continue;
            };
            if !matches!(self.faces[g].surface, Surface::Cylinder(_)) {
                continue;
            }
            let angle = (d / zone.radius).acos();
            for a in [zone.base - angle, zone.base + angle] {
                let other = zone.reflect(Vec2::new(0., a));
                let edge = &self.edges[self.edge_of(s).unwrap()].curve;
                let y = edge.eval(a);
                let x = edge.eval(other.y);
                let e = self.edge_of(s).unwrap();
                if !self.edges[e].closed && !(self.on_edge(e, y) && self.on_edge(e, x)) {
                    continue;
                }
                let p = self.carve.pose(0.).point(y);
                if self.carve.pose(1.).point(x).dist(p) > FIT {
                    return Err(unsupported(
                        "the two rim positions disagree at the cap chord",
                    ));
                }
                if self.event_exposed(p, y)? {
                    self.corner(
                        p,
                        vec![Contact { tau: 0., y }, Contact { tau: 1., y: x }],
                        todo,
                    );
                }
            }
        }
        Ok(())
    }

    // A vertex moves at fixed latitude. The other rim point at that
    // latitude follows the same orbit with a constant shift in time.
    // Only the part strictly within the other strip can disappear.
    fn covered_vertex(&self, c: &WallCurve) -> bool {
        use crate::sweep::solid::grazing::FIT;
        let (s, v, i) = match c.sys {
            Sys::On(s, Con::Par(v)) => (s, v, 0),
            // The same orbit can also be traced as the crossing
            // of a straight strip and the rim sphere. On the line
            // the squared distance from the sphere centre is a
            // quadratic independent of time. Each root therefore
            // fixes one generator point for the whole crossing.
            Sys::Cross(a, b) => {
                let (s, i) = if self.partial_zone(b).is_some() {
                    (a, 0)
                } else if self.partial_zone(a).is_some() {
                    (b, 1)
                } else {
                    return false;
                };
                let Some(e) = self.edge_of(s) else {
                    return false;
                };
                let edge = &self.edges[e];
                let Curve::Line(l) = &edge.curve else {
                    return false;
                };
                let Some(v) = [edge.range.0, edge.range.1].into_iter().find(|v| {
                    c.nodes
                        .iter()
                        .all(|n| (n.q[i].y - v).abs() * l.dir.norm() <= FIT)
                }) else {
                    return false;
                };
                (s, v, i)
            }
            _ => return false,
        };
        let Some(e) = self.edge_of(s) else {
            return false;
        };
        let y = self.edges[e].curve.eval(v);
        c.beside.iter().any(|&b| {
            let Some(zone) = self.partial_zone(b) else {
                return false;
            };
            let ed = &self.edges[self.edge_of(b).unwrap()];
            if ed.closed {
                return false;
            }
            let u = ed.curve.project(y, ed.range.0, ed.range.1);
            if y.dist(ed.curve.eval(u)) > FIT {
                return false;
            }
            let other = zone.reflect(Vec2::new(0., u));
            let x = ed.curve.eval(other.y);
            let w = ed.curve.project(x, ed.range.0, ed.range.1);
            if x.dist(ed.curve.eval(w)) > FIT
                || (w - ed.range.0).min(ed.range.1 - w) * zone.radius <= tol::LINEAR
            {
                return false;
            }
            let Some((_, mid)) = self.middle(c.sys, &c.nodes) else {
                return false;
            };
            let t = mid.q[i].x + other.x;
            t > 0.
                && t < 1.
                && c.nodes.iter().all(|n| {
                    let t = n.q[i].x + other.x;
                    self.carve.pose(t.clamp(0., 1.)).point(x).dist(n.p) <= FIT
                })
        })
    }

    // After splitting the rim at the chord and latitude extrema,
    // the arcs between them are interior to the spherical sheet:
    // their reflected lift lies strictly inside the motion. Require
    // the entire arc to stay in one such angular interval.
    fn covered_rim(&self, c: &WallCurve) -> bool {
        use crate::sweep::solid::grazing::FIT;
        if !c.beside.is_empty() {
            return false;
        }
        let Sys::On(s, Con::Tau(end)) = c.sys else {
            return false;
        };
        let Some(zone) = self.partial_zone(s) else {
            return false;
        };
        let Some(d) = zone.chord() else { return false };
        let Some((_, g)) = self.zone_border(s) else {
            return false;
        };
        if !matches!(self.faces[g].surface, Surface::Cylinder(_)) {
            return false;
        }
        let Some((_, mid)) = self.middle(c.sys, &c.nodes) else {
            return false;
        };
        let t = zone.reflect(mid.q[0]).x;
        if !(t > 0. && t < 1.) {
            return false;
        }
        let half = 0.5 * (d / zone.radius).asin();
        let sign = (mid.q[0].y - zone.base).sin().signum();
        let center = zone.base + sign * (std::f64::consts::FRAC_PI_2 + (2. * end - 1.) * half);
        let ed = &self.edges[self.edge_of(s).unwrap()];
        let reflected = zone.reflect(mid.q[0]).y;
        let w = ed
            .curve
            .project(ed.curve.eval(reflected), ed.range.0, ed.range.1);
        let shift = std::f64::consts::TAU * ((w - reflected) / std::f64::consts::TAU).round();
        c.nodes.iter().all(|n| {
            if !ed.closed {
                let u = zone.reflect(n.q[0]).y + shift;
                if (u - u.clamp(ed.range.0, ed.range.1)).abs() * zone.radius > FIT {
                    return false;
                }
            }
            let (sin, cos) = (n.q[0].y - center).sin_cos();
            (sin.atan2(cos).abs() - half) * zone.radius <= FIT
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
        if !edge.convex || edge.side.is_some() {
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
        if !edge.closed
            && (travel >= std::f64::consts::PI
                || !matches!(self.faces[g].surface, Surface::Cylinder(_)))
        {
            return None;
        }
        if travel != std::f64::consts::TAU {
            let b = c.radius * k.dot(n).abs();
            let d = radial.norm();
            if d <= b {
                return None;
            }
            let separation = 2. * c.radius.atan2(((d - b) * (d + b)).sqrt());
            if std::f64::consts::TAU - travel <= separation {
                return None;
            }
            // For a transverse cylinder we can split at both ends
            // of the chord instead. Exclude tangency to the rim and
            // a chord indistinguishable from the diameter.
            if travel <= separation {
                let offset = d * (travel * 0.5).tan();
                if !matches!(self.faces[g].surface, Surface::Cylinder(_))
                    || offset <= tol::LINEAR
                    || c.radius - offset <= tol::LINEAR
                {
                    return None;
                }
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
                if (k.dot(n).abs() <= ROUNDED
                    && b.frame.z.cross(n) == Vec3::ZERO
                    && rounded_pivot(c.frame.origin, origin, k, n)
                    && rounded_pivot(b.frame.origin, origin, k, n)
                    && 2. * self.carve.size * k.dot(n).abs()
                        <= crate::sweep::solid::grazing::FIT)
                    || radial.cross(n) == Vec3::ZERO
                        && k.dot(n) == 0.
                        && b.frame.z.cross(n) == Vec3::ZERO
                        && (b.frame.origin - c.frame.origin).cross(n) == Vec3::ZERO => {}
            Surface::Cone(b)
                if b.frame.z.cross(n) == Vec3::ZERO
                    && d != Vec3::ZERO
                    && ([k, n, arm, b.frame.origin - origin]
                        .into_iter()
                        .all(in_plane)
                        || (travel != std::f64::consts::TAU
                            && rounded_pivot(c.frame.origin, origin, k, n)
                            && rounded_pivot(b.frame.origin, origin, k, n))) => {}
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
