//! A segment of a rolling ball's blend that is a closed-form surface, built outright rather than
//! fitted: wherever the section the ball makes is the same all along the segment, moved or turned.
//!
//! Between two faces each of which is the same in every plane square to one direction (two planes,
//! the direction their crossing's; or a plane and a cylinder or an extrusion along a direction the
//! plane holds; or two such cylinders or extrusions), every plane square to it meets the faces in
//! the same two curves, moved: the ball's centre runs on a line along it, at the radius from both,
//! its contacts on lines too, and the round is the cylinder of the ball's radius about the
//! centres' line ([`Tube`]). Between two faces each turned about one axis (a plane square to it, or
//! a cylinder, cone, sphere, torus or surface of revolution about it), every half plane through the
//! axis meets the faces in the same two meridians, turned: the centre runs on a circle about the
//! axis, the contacts on circles about it, and the round is the torus of the centres' circle and
//! the ball's radius ([`Ring`]). Both are the constant-radius blends of Rossignac and Requicha
//! (Constant-radius blending in solid modelling, Computers in Mechanical Engineering 3, 1984), the
//! rolling ball's surface where its section is constant. Which edge of the chain the ball rolls
//! along does not matter: the ball touching those two faces is on that cylinder or torus wherever
//! the chain's planes cut its path, so a segment that runs on through a chain vertex, from a line
//! into a curve, is as much one piece as one along a single line.
//!
//! The section is found once, by Newton steps as anywhere, and moved or turned to every other. It
//! is checked against the sections Newton finds at even steps across the segment, which must lie
//! on the same faces and on the piece to within what a settled section may miss. The segment's
//! face is then the cylinder or the torus, its contacts lines or circles, and the arcs across it
//! at its ends circles, each along one of the surface's parameter lines. A section's place on the
//! piece is its centre's: its height along the line, or its angle round the axis ([`Exact::at`]).

use super::{Ring, Roll, SETTLED, Section};
use crate::{
    geom::{Circle, Curve, Cylinder, Line, Surface},
    math::{Frame, Point3, Vec2, Vec3},
    tol,
    topo::{FaceId, PCurve},
};
use std::f64::consts::{PI, TAU};

/// A ball rolled between two faces each the same in every plane square to one direction: the
/// round is a cylinder about the centres' line.
#[derive(Clone, Debug)]
pub(super) struct Tube {
    /// The centres' line, `z` the way the chain runs along it, `x` towards contact 0, so a
    /// point's height along `z` is its place on the piece.
    frame: Frame,
    face: [FaceId; 2],
    /// Each contact's angle round the tube from `x` towards `y`, contact 0's nothing and contact
    /// 1's within a half turn of it.
    tube: [f64; 2],
}

/// A segment's closed-form surface: its place is a height along a [`Tube`], an angle round a
/// [`Ring`]'s axis.
#[derive(Clone, Debug)]
pub(super) enum Piece {
    Tube(Tube),
    Ring(Ring),
}

/// The value nearest `near` of the angle `a`, by whole turns.
fn unwrap(a: f64, near: f64) -> f64 {
    near + (a - near + PI).rem_euclid(TAU) - PI
}

impl Piece {
    /// Each contact's angle round the ball's section.
    fn tube(&self) -> [f64; 2] {
        match self {
            Piece::Tube(t) => t.tube,
            Piece::Ring(r) => r.tube,
        }
    }

    pub(super) fn face(&self) -> [FaceId; 2] {
        match self {
            Piece::Tube(t) => t.face,
            Piece::Ring(r) => r.face,
        }
    }

    /// Whether the section's arc runs with the angle round the tube, or against it.
    fn sense(&self) -> f64 {
        let t = self.tube();
        if t[1] >= t[0] { 1.0 } else { -1.0 }
    }

    /// The place of the point `p`, near `near`: along a tube, its height; round a ring, its angle
    /// round the axis, by whole turns nearest `near`.
    fn place(&self, p: Point3, near: f64) -> f64 {
        match self {
            Piece::Tube(t) => (p - t.frame.origin).dot(t.frame.z),
            Piece::Ring(r) => {
                let d = p - r.frame.origin;
                unwrap(d.dot(r.frame.y).atan2(d.dot(r.frame.x)), near)
            }
        }
    }

    /// The section at place `t`.
    pub(super) fn section(&self, t: f64, radius: f64) -> Section {
        match self {
            Piece::Tube(tb) => {
                let centre = tb.frame.origin + tb.frame.z * t;
                Section {
                    centre,
                    contact: tb.tube.map(|a| centre + tb.frame.radial(a) * radius),
                    face: tb.face,
                    radius: Some(radius),
                }
            }
            Piece::Ring(r) => r.section(t, radius),
        }
    }

    /// The surface the ball's section sweeps; its natural normal points away from the centres.
    pub(super) fn surface(&self, radius: f64) -> Surface {
        match self {
            Piece::Tube(t) => Surface::Cylinder(Cylinder {
                frame: t.frame,
                radius,
            }),
            Piece::Ring(r) => r.torus(radius),
        }
    }

    /// Contact `k`'s curve, its parameter the place.
    pub(super) fn contact(&self, k: usize, radius: f64) -> Curve {
        match self {
            Piece::Tube(t) => Curve::Line(Line {
                origin: t.frame.origin + t.frame.radial(t.tube[k]) * radius,
                dir: t.frame.z,
            }),
            Piece::Ring(r) => r.about(r.contact[k]),
        }
    }

    /// Contact `k`'s parameter curve on [`Piece::surface`], in the contact's own parameter.
    pub(super) fn row(&self, k: usize) -> PCurve {
        let a = self.tube()[k];
        match self {
            Piece::Tube(_) => PCurve::Affine {
                origin: Vec2::new(a, 0.0),
                dir: Vec2::new(0.0, 1.0),
            },
            Piece::Ring(_) => PCurve::Affine {
                origin: Vec2::new(0.0, a),
                dir: Vec2::new(1.0, 0.0),
            },
        }
    }

    /// The arc of the section at place `t` from contact 0 to contact 1, as a circle whose
    /// parameter runs with the angle round the tube or against it, its range, and its parameter
    /// curve on [`Piece::surface`].
    pub(super) fn arc(&self, t: f64, radius: f64) -> (Curve, (f64, f64), PCurve) {
        match self {
            Piece::Tube(tb) => {
                let sense = self.sense();
                let f = &tb.frame;
                let (x, y) = (f.x, f.y * sense);
                let curve = Curve::Circle(Circle {
                    frame: Frame {
                        origin: f.origin + f.z * t,
                        x,
                        y,
                        z: x.cross(y),
                    },
                    radius,
                });
                let pcurve = PCurve::Affine {
                    origin: Vec2::new(0.0, t),
                    dir: Vec2::new(sense, 0.0),
                };
                (curve, (tb.tube[0] * sense, tb.tube[1] * sense), pcurve)
            }
            Piece::Ring(r) => r.arc(t, radius),
        }
    }

    /// The parameter on [`Piece::arc`] at place `t` of its point `p`.
    pub(super) fn on_arc(&self, t: f64, radius: f64, p: Point3) -> f64 {
        let (curve, (t0, t1), _) = self.arc(t, radius);
        let Curve::Circle(c) = curve else {
            unreachable!("a section's arc is a circle")
        };
        let d = p - c.frame.origin;
        unwrap(d.dot(c.frame.y).atan2(d.dot(c.frame.x)), 0.5 * (t0 + t1))
    }

    /// The surface's parameters of its point `p`, near place `t` and the middle of the section.
    pub(super) fn uv(&self, p: Point3, t: f64) -> Vec2 {
        let tube = self.tube();
        let half = 0.5 * (tube[0] + tube[1]);
        match self {
            Piece::Tube(tb) => {
                let d = p - tb.frame.origin;
                let a = d.dot(tb.frame.y).atan2(d.dot(tb.frame.x));
                Vec2::new(unwrap(a, half), d.dot(tb.frame.z))
            }
            Piece::Ring(r) => {
                let u = self.place(p, t);
                let c = r.point(r.centre, u);
                let d = p - c;
                let a = d.dot(r.frame.z).atan2(d.dot(r.frame.radial(u)));
                Vec2::new(u, unwrap(a, half))
            }
        }
    }

    /// The surface's parameters at place `t` halfway round the section.
    pub(super) fn middle(&self, t: f64) -> Vec2 {
        let tube = self.tube();
        let half = 0.5 * (tube[0] + tube[1]);
        match self {
            Piece::Tube(_) => Vec2::new(half, t),
            Piece::Ring(_) => Vec2::new(t, half),
        }
    }
}

/// A segment's piece, and the places on it of the sections at the segment's ends.
#[derive(Clone, Debug)]
pub(super) struct Exact {
    pub(super) piece: Piece,
    /// The segment's ends in the blend's parameter, and their places.
    ends: (f64, f64),
    places: (f64, f64),
}

impl Exact {
    /// The place of the section at blend parameter `u`, whose centre is `centre`.
    pub(super) fn at(&self, u: f64, centre: Point3) -> f64 {
        let ((a, b), (ta, tb)) = (self.ends, self.places);
        let near = ta + (tb - ta) * (u - a) / (b - a);
        self.piece.place(centre, near)
    }

    /// The place of the segment's end nearer blend parameter `u`.
    pub(super) fn end(&self, u: f64) -> f64 {
        if (u - self.ends.0).abs() <= (u - self.ends.1).abs() {
            self.places.0
        } else {
            self.places.1
        }
    }

    /// The place of the section at blend parameter `u`, found by `roll`.
    pub(super) fn at_u(&self, roll: &Roll, u: f64) -> crate::Result<f64> {
        if u == self.ends.0 {
            return Ok(self.places.0);
        }
        if u == self.ends.1 {
            return Ok(self.places.1);
        }
        Ok(self.at(u, roll.section(u, None)?.centre))
    }
}

/// How many even steps across a segment its piece is checked at, against Newton's sections.
const CHECKS: usize = 4;

/// The closed-form surface of `roll`'s ball from blend parameter `a` to `b`, where the sections
/// there lie on two faces whose section is constant (see the module's notes) and the surface's
/// sections agree with Newton's across it; `None` otherwise, where the segment is fitted.
pub(super) fn exact_of(roll: &Roll, a: f64, b: f64) -> Option<Exact> {
    if !roll.shape.ball() || roll.spine || roll.limits || roll.exact.is_some() || b <= a {
        return None;
    }
    // A blend that dies out at an end shrinks there: its section is not the same all along.
    let near = 1e-9 * roll.total.max(1.0);
    if roll
        .vanish
        .iter()
        .flatten()
        .any(|end| end.s >= a - near && end.s <= b + near)
    {
        return None;
    }
    let mid = 0.5 * (a + b);
    let sec = roll.section(mid, None).ok()?;
    // Round a whole ring of circles every section is known already ([`super::ring_of`]).
    let piece = match &roll.ring {
        Some(ring) => Piece::Ring(ring.clone()),
        None => {
            let (_, along, _) = roll.frame(roll.place(mid)).ok()?;
            tube(roll, &sec, along).or_else(|| ring(roll, &sec, along))?
        }
    };
    // Checked against Newton's sections across the segment, each on the same faces inside it and
    // all where the piece puts them, their places running on the way the blend's parameter does.
    let mut guess = Some(sec.centre);
    let mut places = Vec::with_capacity(CHECKS + 1);
    let mut last = piece.place(sec.centre, 0.0);
    let middle = last;
    for j in (0..=CHECKS / 2).rev().chain(CHECKS / 2 + 1..=CHECKS) {
        if j == CHECKS / 2 + 1 {
            (last, guess) = (middle, Some(sec.centre));
        }
        let u = a + (b - a) * j as f64 / CHECKS as f64;
        let found = roll.section(u, guess).ok()?;
        guess = Some(found.centre);
        let t = piece.place(found.centre, last);
        last = t;
        let made = piece.section(t, roll.radius);
        if j > 0 && j < CHECKS && found.face != sec.face {
            return None;
        }
        let miss = (0..2)
            .map(|k| found.contact[k].dist(made.contact[k]))
            .fold(found.centre.dist(made.centre), f64::max);
        if miss > SETTLED {
            return None;
        }
        places.push((j, t));
    }
    places.sort_by_key(|p| p.0);
    if places.windows(2).any(|w| w[1].1 <= w[0].1) {
        return None;
    }
    Some(Exact {
        piece,
        ends: (a, b),
        places: (places[0].1, places[CHECKS].1),
    })
}

/// Whether the direction `d` lies along the unit vector `z`.
fn along(d: Vec3, z: Vec3) -> bool {
    d.cross(z).norm() <= tol::ANGULAR
}

/// The [`Tube`] about the centres' line through `sec`, the chain running along `dir` there,
/// where both its faces are the same in every plane square to one direction.
fn tube(roll: &Roll, sec: &Section, dir: Vec3) -> Option<Piece> {
    let axis = |f: FaceId| match roll.surface(f) {
        Surface::Cylinder(c) => Some(c.frame.z),
        Surface::Extrusion(e) => e.dir.unit(),
        _ => None,
    };
    let normal = |f: FaceId| match roll.surface(f) {
        Surface::Plane(p) => Some(p.frame.z),
        _ => None,
    };
    let [f, g] = sec.face;
    let z = match (axis(f).or(axis(g)), normal(f), normal(g)) {
        (Some(z), ..) => z,
        (None, Some(m), Some(n)) => m.cross(n).unit()?,
        _ => return None,
    };
    let constant = |f: FaceId| match roll.surface(f) {
        Surface::Plane(p) => p.frame.z.dot(z).abs() <= tol::ANGULAR,
        _ => axis(f).is_some_and(|d| along(d, z)),
    };
    if !sec.face.iter().all(|&f| constant(f)) {
        return None;
    }
    // The way the chain runs along the line, which must not stand square to it.
    let z = match z.dot(dir) {
        d if d > 0.1 => z,
        d if d < -0.1 => -z,
        _ => return None,
    };
    let x = (sec.contact[0] - sec.centre).unit()?;
    let x = (x - z * x.dot(z)).unit()?;
    let frame = Frame {
        origin: sec.centre,
        x,
        y: z.cross(x),
        z,
    };
    let d = sec.contact[1] - sec.centre;
    let t1 = d.dot(frame.y).atan2(d.dot(frame.x));
    Some(Piece::Tube(Tube {
        frame,
        face: sec.face,
        tube: [0.0, t1],
    }))
}

/// The [`Ring`] through `sec` about the axis both its faces are turned about, the chain running
/// along `dir` there.
fn ring(roll: &Roll, sec: &Section, dir: Vec3) -> Option<Piece> {
    let axis_of = |f: FaceId| match roll.surface(f) {
        Surface::Cylinder(c) => Some((c.frame.origin, c.frame.z)),
        Surface::Cone(c) => Some((c.frame.origin, c.frame.z)),
        Surface::Torus(t) => Some((t.frame.origin, t.frame.z)),
        Surface::Revolution(r) => Some((r.origin, r.axis.unit()?)),
        _ => None,
    };
    let [f, g] = sec.face;
    let (origin, axis) = match (axis_of(f).or(axis_of(g)), roll.surface(f), roll.surface(g)) {
        (Some(a), ..) => a,
        // A sphere's axis is any line through its centre: the plane's normal through it.
        (None, Surface::Sphere(s), Surface::Plane(p))
        | (None, Surface::Plane(p), Surface::Sphere(s)) => (s.frame.origin, p.frame.z),
        _ => return None,
    };
    let on = |p: Point3| (p - origin).cross(axis).norm() <= tol::LINEAR;
    let about = |f: FaceId| match roll.surface(f) {
        Surface::Plane(p) => along(p.frame.z, axis),
        Surface::Sphere(s) => on(s.frame.origin),
        _ => axis_of(f).is_some_and(|(o, d)| along(d, axis) && on(o)),
    };
    if !sec.face.iter().all(|&f| about(f)) {
        return None;
    }
    // The axis turned so the chain runs round it counter-clockwise, `x` out to the centre.
    let out = (sec.centre - origin - axis * (sec.centre - origin).dot(axis)).unit()?;
    let z = match axis.cross(out).dot(dir) {
        d if d > 0.1 => axis,
        d if d < -0.1 => -axis,
        _ => return None,
    };
    let frame = Frame {
        origin,
        x: out,
        y: z.cross(out),
        z,
    };
    let local = |p: Point3| {
        let d = p - origin;
        let h = d.dot(z);
        Vec2::new((d - z * h).norm(), h)
    };
    let centre = local(sec.centre);
    let contact = sec.contact.map(local);
    if centre.x <= roll.radius || contact.iter().any(|q| q.x <= tol::LINEAR) {
        return None;
    }
    let angle = |q: Vec2| (q.y - centre.y).atan2(q.x - centre.x);
    let t0 = angle(contact[0]);
    let t1 = unwrap(angle(contact[1]), t0);
    Some(Piece::Ring(Ring {
        frame,
        centre,
        contact,
        face: sec.face,
        tube: [t0, t1],
    }))
}
