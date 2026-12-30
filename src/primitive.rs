//! The primitive solids, each placed by a frame: a block and a cylinder extruded along the
//! frame's z, a sphere, a torus and a cone revolved about it, and an ellipsoid stretched from a
//! ball.

mod slab;

pub use slab::slab;

use std::f64::consts::{PI, TAU};

use crate::Result;
use crate::check;
use crate::edit::{Affine, affine};
use crate::error::invalid;
use crate::math::{Frame, Vec2, Vec3};
use crate::profile::{NamedSegment, Profile, ProfileLoop, Segment};
use crate::sweep::{extrude_unchecked, finish, revolve_unchecked};
use crate::tol;
use crate::topo::Brep;

fn named(segment: Segment, name: &str) -> NamedSegment {
    NamedSegment::new(segment, name)
}

fn one(segments: Vec<NamedSegment>) -> Profile {
    Profile {
        loops: vec![ProfileLoop { segments }],
    }
}

/// Revolves a meridian, drawn with x out from the frame's z axis and y along it, a whole turn,
/// without the check of its result.
fn turned(meridian: &Profile, frame: &Frame, feature: &str) -> Result<Brep> {
    let plane = Frame::new(frame.origin, -frame.y, frame.x)?;
    revolve_unchecked(meridian, &plane, frame.origin, frame.z, TAU, feature)
}

fn finish_primitive(b: Brep, frame: &Frame, sizes: &[f64]) -> Result<Brep> {
    if !sound_by_construction(frame, sizes) {
        return finish(b);
    }
    check::record_sound(&b);
    Ok(b)
}

/// Whether the checker finds nothing in a block, cylinder, ball or ring torus on `frame`. On an
/// orthonormal frame and without rounding, no two of its vertices, edges and faces that do not
/// meet are nearer each other than the least of `sizes`, and it reaches no farther from the
/// frame's origin than twice their sum.
///
/// Its faces are joined and turned the same way at any size, and its edges are exact curves of
/// its faces' exact surfaces. That leaves how far the frame's skew and rounding, 32 ulps being
/// ample for the few products and sums behind a point, can move a point: `off`. It must be small
/// beside the tolerance, for edges to lie on their faces and end at their vertices, and parts that
/// it moves toward each other must stay farther apart than the checker takes for a meeting. A
/// frame or a size that is not finite fails.
fn sound_by_construction(frame: &Frame, sizes: &[f64]) -> bool {
    let Frame { origin, x, y, z } = *frame;
    let skew =
        (x.dot(x) - 1.0).abs() + (y.dot(y) - 1.0).abs() + x.dot(y).abs() + (z - x.cross(y)).norm();
    let farthest = origin.norm() + 2.0 * sizes.iter().sum::<f64>();
    let off = (skew + 32.0 * f64::EPSILON) * farthest;
    off <= 0.1 * tol::LINEAR
        && sizes
            .iter()
            .all(|&s| s - 2.0 * off > check::REACH * tol::LINEAR)
}

/// The block from the frame's origin out along its axes by `size`; its faces are `start`, `end`,
/// `v_min`, `u_max`, `v_max` and `u_min`.
pub fn block(frame: &Frame, size: Vec3, feature: &str) -> Result<Brep> {
    if size.x <= 0.0 || size.y <= 0.0 || size.z <= 0.0 {
        return invalid("a block's sizes must be positive");
    }
    let base = Profile::rect(Vec2::new(size.x / 2.0, size.y / 2.0), size.x, size.y);
    let b = extrude_unchecked(&base, frame, size.z, feature)?;
    finish_primitive(b, frame, &size.to_array())
}

/// The cylinder about the frame's z axis from its origin up by `height`; its faces are `start`,
/// `end` and `side`.
pub fn cylinder(frame: &Frame, radius: f64, height: f64, feature: &str) -> Result<Brep> {
    if radius <= 0.0 || height <= 0.0 {
        return invalid("a cylinder's radius and height must be positive");
    }
    let base = Profile::circle(Vec2::ZERO, 2.0 * radius);
    let b = extrude_unchecked(&base, frame, height, feature)?;
    finish_primitive(b, frame, &[radius, height])
}

/// The ball about the frame's origin, its poles on the frame's z axis; its one face is `skin`.
pub fn sphere(frame: &Frame, radius: f64, feature: &str) -> Result<Brep> {
    if radius <= 0.0 {
        return invalid("a sphere's radius must be positive");
    }
    let half = one(vec![
        named(
            Segment::Arc {
                center: Vec2::ZERO,
                radius,
                start: -PI / 2.0,
                sweep: PI,
            },
            "skin",
        ),
        named(
            Segment::Line {
                a: Vec2::new(0.0, radius),
                b: Vec2::new(0.0, -radius),
            },
            "axis",
        ),
    ]);
    finish_primitive(turned(&half, frame, feature)?, frame, &[radius])
}

/// The solid ellipsoid about the frame's origin, its semi-axes `radii.x`, `radii.y` and `radii.z`
/// along the frame's x, y and z: the unit ball stretched along those axes, its one face `skin`.
/// Equal radii give the sphere; otherwise the face is the exact rational image of the sphere's
/// rational form under the stretch (`edit::affine`), poles on the frame's z axis.
pub fn ellipsoid(frame: &Frame, radii: Vec3, feature: &str) -> Result<Brep> {
    let r = [radii.x, radii.y, radii.z];
    if r.iter().any(|&x| !(x > 0.0 && x.is_finite())) {
        return invalid("an ellipsoid's radii must be positive");
    }
    if (r[0] - r[2]).abs() <= tol::LINEAR && (r[1] - r[2]).abs() <= tol::LINEAR {
        return sphere(frame, r[2], feature);
    }
    let ball = sphere(frame, 1.0, feature)?;
    let axes = [frame.x, frame.y, frame.z];
    let mut m = [[0.0; 3]; 3];
    for (i, row) in m.iter_mut().enumerate() {
        for (j, cell) in row.iter_mut().enumerate() {
            *cell = (0..3)
                .map(|k| r[k] * axes[k].to_array()[i] * axes[k].to_array()[j])
                .sum();
        }
    }
    let stretch = Affine { m, t: Vec3::ZERO };
    let o = frame.origin;
    let stretch = Affine {
        t: o - stretch.vector(o),
        ..stretch
    };
    affine(&ball, &stretch)
}

/// The solid ring torus about the frame's z axis, its tube's centre circle `major` from the axis
/// and the tube of radius `minor`, which must be less: every point within `minor` of that circle.
/// Its one face is `tube`. A tube that reaches the axis is [`horn_torus`] or [`spindle_torus`].
pub fn torus(frame: &Frame, major: f64, minor: f64, feature: &str) -> Result<Brep> {
    if minor <= 0.0 || major <= minor {
        return invalid("a torus's tube must be positive and clear of its axis");
    }
    let b = turned(&tube(major, minor), frame, feature)?;
    finish_primitive(b, frame, &[minor, major - minor])
}

/// The solid horn torus about the frame's z axis: the tube of radius `radius` about a centre circle
/// of that radius, every point within `radius` of the circle. The tube touches the axis at the
/// frame's origin, where its one face `tube` pinches to a point.
pub fn horn_torus(frame: &Frame, radius: f64, feature: &str) -> Result<Brep> {
    if radius <= 0.0 {
        return invalid("a horn torus's radius must be positive");
    }
    finish(turned(&tube(radius, radius), frame, feature)?)
}

/// The solid spindle torus about the frame's z axis, its tube's centre circle `major` from the axis
/// and the tube of radius `minor`, which must be greater: every point within `minor` of that
/// circle, so the tube crosses the axis. The solid is bounded by the tube's outer arc alone,
/// turned, which meets the axis in a dimple above and below; its one face is `tube`.
pub fn spindle_torus(frame: &Frame, major: f64, minor: f64, feature: &str) -> Result<Brep> {
    if major <= 0.0 || minor < major + tol::LINEAR {
        return invalid("a spindle torus's tube must be wider than its centre circle");
    }
    // The outer arc meets the axis at ±(π − acos(major / minor)) about the tube's centre.
    let reach = PI - (major / minor).acos();
    let top = Vec2::new(0.0, (minor * minor - major * major).sqrt());
    let arc = Segment::Arc {
        center: Vec2::new(major, 0.0),
        radius: minor,
        start: -reach,
        sweep: 2.0 * reach,
    };
    let outline = one(vec![
        named(arc, "tube"),
        named(Segment::Line { a: top, b: -top }, "axis"),
    ]);
    finish(turned(&outline, frame, feature)?)
}

/// The meridian disk of a torus: the circle of radius `minor` about (`major`, 0).
fn tube(major: f64, minor: f64) -> Profile {
    one(vec![named(
        Segment::Circle {
            center: Vec2::new(major, 0.0),
            radius: minor,
            ccw: true,
        },
        "tube",
    )])
}

/// The frustum about the frame's z axis from its origin up by `height`, of radius `bottom` at the
/// origin and `top` at the far end. Either radius may be zero, for an apex, and equal radii give a
/// cylinder; its faces are `bottom`, `side` and `top`, less the one an apex has not.
pub fn cone(frame: &Frame, bottom: f64, top: f64, height: f64, feature: &str) -> Result<Brep> {
    if bottom < 0.0 || top < 0.0 || bottom + top <= 0.0 || height <= 0.0 {
        return invalid("a cone needs a positive height and radii that are not both zero");
    }
    let pts = [
        Vec2::new(0.0, 0.0),
        Vec2::new(bottom, 0.0),
        Vec2::new(top, height),
        Vec2::new(0.0, height),
    ];
    let names = ["bottom", "side", "top", "axis"];
    // A radius of zero is an apex: one point of the meridian, with no edge.
    let sides = (0..4).filter(|&i| pts[i] != pts[(i + 1) % 4]).map(|i| {
        let line = Segment::Line {
            a: pts[i],
            b: pts[(i + 1) % 4],
        };
        named(line, names[i])
    });
    finish(turned(&one(sides.collect()), frame, feature)?)
}

#[cfg(test)]
mod tests {
    use super::*;

    // The checker's search of a solid's faces leaves those that share an edge in `beside`. A ball
    // and a ring torus have one face each, so of them it shows nothing.
    fn searched(b: &Brep) -> bool {
        b.face_ids()
            .any(|f| !b.memo(f).beside.lock().unwrap().is_empty())
    }

    #[test]
    fn a_primitive_taken_as_sound_passes_a_full_check() {
        let mut state = 0x9e37_79b9_7f4a_7c15u64;
        let mut unit = || {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            (state >> 11) as f64 / (1u64 << 53) as f64
        };
        for _ in 0..60 {
            let mut size = || match (3.0 * unit()) as u32 {
                0 => 1.03 * check::REACH * tol::LINEAR,
                1 => 1e5,
                _ => 10f64.powf(10.0 * unit() - 5.0),
            };
            let (a, b, c) = (size(), size(), size());
            let mut dir = || Vec3::new(unit() - 0.5, unit() - 0.5, unit() - 0.5);
            let origin = dir() * 10f64.powf(5.0 * dir().x + 3.0);
            let f = Frame::new(origin, dir(), dir()).unwrap();
            for made in [
                block(&f, Vec3::new(a, b, c), "p"),
                cylinder(&f, a, b, "p"),
                sphere(&f, a, "p"),
                torus(&f, a + b, a, "p"),
            ] {
                let mut s = made.unwrap();
                assert!(!searched(&s), "{f:?} {a} {b} {c}");
                assert!(check::is_sound_solid(&s));
                // With new memos nothing is known of it, and the checker looks at everything.
                for f in s.face_ids() {
                    s.share_memo(f, Default::default());
                }
                let issues = check::check(&s);
                assert!(issues.is_empty(), "{f:?} {a} {b} {c}: {issues:?}");
            }
        }
        // Sides over the checker's reach that a short axis, or rounding far out, places under it.
        let short = Frame {
            z: Vec3::Z * 0.997,
            ..Frame::WORLD
        };
        let far = Frame::WORLD.translated(Vec3::Z * 1e5);
        let reach = check::REACH * tol::LINEAR;
        for (f, d) in [(short, 1.001 * reach), (far, reach.next_up())] {
            assert!(searched(&block(&f, Vec3::new(d, d, d), "p").unwrap()));
        }
    }
}
