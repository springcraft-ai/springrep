//! Source faces and the characteristic curves they carry through the motion.

mod charmap;
pub(super) use charmap::{ClosedForm, closed_uv, surface_jet};
mod exact;
pub(super) use exact::all_sheets;
#[cfg(test)]
pub(super) use exact::unparted_sheets;
pub(in crate::sweep::solid) mod fit;
mod pole;
pub(super) use pole::{Pole, place};
pub(in crate::sweep::solid) mod region;
pub(super) mod ruled;
mod seams;
#[cfg(test)]
mod tests;
mod whole;
pub(in crate::sweep::solid) use whole::{diameter_turn, level_slide, level_turn, parallel_core};

use super::funnel;
use super::motion::{Motion, STILL};
use crate::{
    boolean::{domain::Domain, face_domain},
    geom::{Curve, Surface},
    math::{Point3, Vec3},
    measure,
    numeric::jet::{Jet, Jet3},
    topo::{Brep, EdgeId, FaceId},
};

/// `body`, a whole ball whose axis its center's way goes near square to, turned about its center so
/// that one axis serves the motion ([`seams::ball_spans`]): over a longitude about an axis the way is
/// square to, the grazing circle runs through both poles. `None` where it serves as it is drawn, or
/// where none does throughout.
pub(super) fn ball_turned(body: &Brep, motion: &Motion) -> Option<Brep> {
    match seams::ball_spans(body, motion)?.as_slice() {
        [(_, ball)] => Some(ball.clone()),
        _ => None,
    }
}

/// A positive sample witnesses a bend tighter than the sphere.
/// This is diagnostic only: missing a bend cannot certify a sweep.
pub(super) fn tight_center(surface: &Surface, motion: &Motion, (t0, t1): (f64, f64)) -> bool {
    const INSTANTS: usize = 64;
    let Surface::Sphere(ball) = surface else {
        return false;
    };
    let center = Jet3::constant(ball.frame.origin - Point3::ZERO);
    (0..=INSTANTS).any(|k| {
        let tau = t0 + (t1 - t0) * k as f64 / INSTANTS as f64;
        let Some(pose) = motion.pose_jet(Jet::var(0, tau)) else {
            return false;
        };
        let c = pose.point(center);
        let (v, a) = (c.d1(0), c.diff(0).d1(0));
        v.cross(a).norm() * ball.radius > v.norm().powi(3)
    })
}

/// A face of the body: its surface, which way is out, its domain, whether the motion keeps it in
/// its own surface throughout.
struct Face {
    id: FaceId,
    surface: Surface,
    out: f64,
    dom: Domain,
    still: bool,
}

struct Edge {
    id: EdgeId,
    curve: Curve,
    range: (f64, f64),
}

struct Ctx<'a> {
    motion: &'a Motion,
    size: f64,
    faces: Vec<Face>,
    edges: Vec<Edge>,
}

/// The points of face `f` of `body` the rate is sampled at, with the outward normal there.
fn face_samples(body: &Brep, f: FaceId) -> Vec<(Point3, Vec3)> {
    let face = body.face(f);
    let out = if face.reversed { -1.0 } else { 1.0 };
    let dom = face_domain(body, f);
    let mut uvs = dom.interior_points();
    uvs.extend(dom.samples().iter().flatten().flatten().copied());
    uvs.iter()
        .map(|uv| {
            (
                face.surface.eval(uv.x, uv.y),
                face.surface.normal(uv.x, uv.y) * out,
            )
        })
        .collect()
}

/// The places inside the motion where a face that moves outward somewhere moves within its own
/// surface for an instant.
fn stills(body: &Brep, motion: &Motion) -> Vec<f64> {
    let size = measure::bbox(body).diagonal();
    let n = 256;
    let speed = (0..=n)
        .map(|k| {
            let tw = motion.body_twist(k as f64 / n as f64);
            tw.omega.norm() * size + tw.v.norm()
        })
        .fold(0.0, f64::max);
    let mut out: Vec<f64> = Vec::new();
    for f in body.face_ids() {
        let samples = face_samples(body, f);
        let rate = |tau: f64| {
            let tw = motion.body_twist(tau);
            samples
                .iter()
                .map(|(p, n)| n.dot(tw.at(*p)).abs())
                .fold(0.0, f64::max)
        };
        let vals: Vec<f64> = (0..=n).map(|k| rate(k as f64 / n as f64)).collect();
        if vals.iter().all(|&v| v <= 1e-9 * speed) {
            continue;
        }
        for k in 1..n {
            if vals[k] > vals[k - 1] || vals[k] > vals[k + 1] || vals[k] > 1e-3 * speed {
                continue;
            }
            // Golden-section search for the least rate between the neighbours.
            let (mut a, mut b) = ((k - 1) as f64 / n as f64, (k + 1) as f64 / n as f64);
            let g = 0.5 * (5f64.sqrt() - 1.0);
            for _ in 0..80 {
                let (x1, x2) = (b - g * (b - a), a + g * (b - a));
                if rate(x1) < rate(x2) {
                    b = x2;
                } else {
                    a = x1;
                }
            }
            let t = 0.5 * (a + b);
            if rate(t) <= STILL * speed && !out.iter().any(|&o| (o - t).abs() <= 1e-9) {
                out.push(t);
            }
        }
    }
    out.sort_by(f64::total_cmp);
    out
}

/// Whether the motion keeps face `f` of `body`, whose box is `size` across, in its own surface
/// at `tau`. The size is the caller's to measure, once: a body of many spline faces costs far
/// more to box than a face costs to ask about.
pub(super) fn held(body: &Brep, motion: &Motion, size: f64, f: FaceId, tau: f64) -> bool {
    let tw = motion.body_twist(tau);
    let speed = tw.omega.norm() * size + tw.v.norm();
    face_samples(body, f)
        .iter()
        .all(|(p, n)| n.dot(tw.at(*p)).abs() <= 1e-9 * speed.max(1e-300))
}

impl<'a> Ctx<'a> {
    fn new(body: &Brep, motion: &'a Motion) -> Self {
        let size = measure::bbox(body).diagonal();
        let mut faces = Vec::new();
        let n = 64;
        for f in body.face_ids() {
            let face = body.face(f);
            let samples = face_samples(body, f);
            let still = (0..=n).all(|k| {
                let tw = motion.body_twist(k as f64 / n as f64);
                let speed = tw.omega.norm() * size + tw.v.norm();
                samples
                    .iter()
                    .all(|(p, nn)| nn.dot(tw.at(*p)).abs() <= 1e-9 * speed.max(1e-300))
            });
            let dom = face_domain(body, f);
            faces.push(Face {
                id: f,
                surface: face.surface.clone(),
                out: if face.reversed { -1.0 } else { 1.0 },
                dom,
                still,
            });
        }
        let edges = body
            .edge_ids()
            .filter_map(|id| {
                let edge = body.edge(id);
                Some(Edge {
                    id,
                    curve: edge.curve.clone()?,
                    range: edge.range,
                })
            })
            .collect();
        Self {
            motion,
            size,
            faces,
            edges,
        }
    }
}
