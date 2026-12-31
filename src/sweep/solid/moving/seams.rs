//! Choose a regular axis for a ball without changing its position.
use super::{
    Motion,
    funnel::{
        iv::{D, Iv3},
        twist,
    },
};
use crate::{
    geom::Surface,
    math::{Frame, Point3, Transform, Vec3},
    topo::Brep,
};

/// The frame of `body` where it is one whole sphere: about its center, its poles on z.
fn whole_ball(body: &Brep) -> Option<Frame> {
    let only = body.face_ids().next()?;
    match &body.face(only).surface {
        Surface::Sphere(ball) if body.face_ids().count() == 1 => Some(ball.frame),
        _ => None,
    }
}

/// The least cosine between a ball's axis and the way its center moves, over a stretch of the
/// motion the ball is swept over with that axis: the grazing circle, across the way, then stays
/// at least a twelfth of a turn from both poles. A ball is the same solid about any axis, so the
/// stretches this cuts the motion into change how the sweep is built and not what it is.
const CONE: f64 = 0.5;

/// How many times a stretch of the motion is halved in looking for one whose ways all lie in the
/// cone, or in proving that they do: a stop for a center that comes to rest, whose way has no
/// bound clear of zero at any depth. Past it the ball is left to the sweep of any other body.
const HALVINGS: usize = 8;

/// Whether every way the point `c` of the body moves over the instants `lo` to `hi` lies within
/// the cone of [`CONE`] about `axis`, and is no rest: proved from bounds of the motion's twist
/// over the stretch, which is halved where the bounds over the whole of it are too wide.
fn in_cone(motion: &Motion, c: Point3, axis: Vec3, (lo, hi): (f64, f64), depth: usize) -> bool {
    // A way outside the cone at either end settles it without a bound.
    let out = |t: f64| {
        let w = motion.body_twist(t).at(c);
        axis.dot(w) < CONE * w.norm()
    };
    if out(lo) || out(hi) {
        return false;
    }
    let Some((omega, v)) = twist(motion, D::var(lo, hi)) else {
        return false;
    };
    let w = v
        .value()
        .add(omega.value().cross(Iv3::point(c - Point3::ZERO)));
    let along = Iv3::point(axis).dot(w);
    // `axis·w > 0` and `(axis·w)² ≥ CONE²·w·w` for every `w` the bounds hold.
    if along.lo > 0.0 && along.sqr().sub(w.dot(w).scale(CONE * CONE)).lo >= 0.0 {
        return true;
    }
    let mid = 0.5 * (lo + hi);
    depth > 0
        && lo < mid
        && mid < hi
        && in_cone(motion, c, axis, (lo, mid), depth - 1)
        && in_cone(motion, c, axis, (mid, hi), depth - 1)
}

/// Where `body` is one whole sphere whose center never rests and whose axis the center's way
/// leaves the cone of [`CONE`] about: stretches of the motion, each with the ball turned about
/// its center so its axis runs along the center's way at the middle of the stretch, every way in
/// the stretch proved within the cone about it ([`in_cone`]). Each stretch is the longest of the
/// motion's rest, its halves, their halves and so on that is proved. Each turned ball is the same
/// solid, and the sweep is the union of the stretches' sweeps. `None` for any other body, a ball
/// whose axis already serves, or a motion whose twist has no bounds or leaves a stretch
/// unproved.
pub(super) fn ball_spans(body: &Brep, motion: &Motion) -> Option<Vec<((f64, f64), Brep)>> {
    let frame = whole_ball(body)?;
    let (c, z) = (frame.origin, frame.z);
    let way = |t: f64| motion.body_twist(t).at(c).unit();
    let drawn = if z.dot(way(0.0)?) < 0.0 { -z } else { z };
    if in_cone(motion, c, drawn, (0.0, 1.0), HALVINGS) {
        return None;
    }
    let mut out = Vec::new();
    let mut lo = 0.0;
    while lo < 1.0 {
        let (mut hi, mut halved) = (1.0, 0);
        let axis = loop {
            let axis = way(0.5 * (lo + hi))?;
            if in_cone(motion, c, axis, (lo, hi), HALVINGS) {
                break axis;
            }
            if halved == HALVINGS {
                return None;
            }
            (hi, halved) = (0.5 * (lo + hi), halved + 1);
        };
        let cross = z.cross(axis);
        let about = cross.unit().or_else(|| frame.x.unit())?;
        let turn = Transform::rotation(c, about, cross.norm().atan2(z.dot(axis)));
        let mut ball = body.clone();
        ball.transform(&turn);
        out.push(((lo, hi), ball));
        lo = hi;
    }
    Some(out)
}
