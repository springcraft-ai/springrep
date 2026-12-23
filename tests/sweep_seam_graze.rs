//! Sweeps of round bodies whose seam lies on the line the motion grazes them along, or any
//! distance beside it. The seam is no part of the shape, so each has the volume of the same body
//! with its seam anywhere else, which is a closed form.

use springrep::math::{Frame, Vec2, Vec3};
use springrep::primitive::{cone, cylinder, sphere};
use springrep::profile::Profile;
use springrep::sweep::{Helix, Motion, revolve, solid};
use springrep::topo::Brep;
use springrep::{check, measure};
use std::f64::consts::{FRAC_PI_2, PI, TAU};

/// How far the seam is from the grazing line, in radians, to either side.
const OFF: [f64; 13] = [
    0.0, 1e-12, -1e-12, 1e-10, -1e-10, 1e-8, -1e-8, 1e-6, -1e-6, 1e-4, -1e-4, 1e-2, -1e-2,
];

/// How far each body is slid across its axis.
const FAR: f64 = 10.0;

/// The frame at the origin with z up and x at the angle `seam`.
fn frame(seam: f64) -> Frame {
    Frame::new(Vec3::ZERO, Vec3::Z, Vec3::new(seam.cos(), seam.sin(), 0.0)).unwrap()
}

/// Sweeps `body` and fails unless the result is valid and has the volume `expected`.
fn assert_swept(body: &Brep, motion: &Motion, expected: f64, what: &str) {
    let swept = solid(body, motion, "sweep").unwrap_or_else(|e| panic!("{what}: {e}"));
    let issues = check::check(&swept);
    assert!(issues.is_empty(), "{what}: {issues:?}");
    let volume = measure::volume(&swept);
    assert!(
        (volume / expected - 1.0).abs() < 1e-9,
        "{what}: {volume} for {expected}"
    );
}

/// The angle from x at which the band from radius `a` up to radius `b` over `height` grazes a push
/// along (1, 0, `lean`): its normal at `u` is along (`height`·cos u, `height`·sin u, `a − b`).
fn grazing(a: f64, b: f64, height: f64, lean: f64) -> f64 {
    (-lean * (a - b) / height).acos()
}

/// The volume a convex body of revolution sweeps when pushed by `FAR`·(1, 0, `lean`), `lean` not
/// negative: its own, and the push through each piece of its surface that faces it. The body's
/// bands are given as (bottom radius, top radius, height), from the bottom up.
fn pushed_volume(bands: &[(f64, f64, f64)], lean: f64) -> f64 {
    let mut own = 0.0;
    let mut through = PI * bands.last().unwrap().1.powi(2) * lean;
    for &(a, b, h) in bands {
        own += PI * h * (a * a + a * b + b * b) / 3.0;
        let u = grazing(a, b, h, lean);
        through += (a + b) * (h * u.sin() + (a - b) * lean * u);
    }
    own + FAR * through
}

fn push(lean: f64) -> Motion {
    Motion::Slide(Vec3::new(1.0, 0.0, lean) * FAR)
}

// Between the seam and the grazing line lies a sliver of the side, and a push nearly square to the
// axis sweeps a sheet from the sliver's rim that is thinner still.
#[test]
fn a_drum_or_a_frustum_is_pushed_with_its_seam_beside_its_grazing_line() {
    for (a, b) in [(1.0, 1.0), (1.0, 0.5)] {
        for lean in [0.0, 1e-6, 1e-4, 0.3] {
            let expected = pushed_volume(&[(a, b, 2.0)], lean);
            for off in OFF {
                let at = frame(grazing(a, b, 2.0, lean) + off);
                let body = if a == b {
                    cylinder(&at, a, 2.0, "body").unwrap()
                } else {
                    cone(&at, a, b, 2.0, "body").unwrap()
                };
                let what = format!("{a} to {b}, lean {lean}, seam off {off}");
                assert_swept(&body, &push(lean), expected, &what);
            }
        }
    }
}

// Both the seam and the grazing line run into the apex or the pole, at a small angle.
#[test]
fn a_pointed_cone_or_a_ball_is_pushed_with_its_seam_beside_its_grazing_line() {
    for lean in [0.0, 1e-6, 1e-4, 0.3] {
        let pointed = pushed_volume(&[(1.0, 0.0, 2.0)], lean);
        let capsule = 4.0 / 3.0 * PI + PI * FAR * (1.0 + lean * lean).sqrt();
        for off in OFF {
            let what = format!("lean {lean}, seam off {off}");
            let at = frame(grazing(1.0, 0.0, 2.0, lean) + off);
            let body = cone(&at, 1.0, 0.0, 2.0, "body").unwrap();
            assert_swept(&body, &push(lean), pointed, &format!("cone, {what}"));
            let body = sphere(&frame(FRAC_PI_2 + off), 1.0, "body").unwrap();
            assert_swept(&body, &push(lean), capsule, &format!("ball, {what}"));
        }
    }
}

// The seams of a drum and its chamfers meet at the circles between them, so they move together.
#[test]
fn a_chamfered_drum_is_pushed_with_its_seams_beside_its_grazing_line() {
    let outline = [
        (0.0, 0.0),
        (0.8, 0.0),
        (1.0, 0.2),
        (1.0, 1.8),
        (0.8, 2.0),
        (0.0, 2.0),
    ]
    .map(|(r, z)| Vec2::new(r, z));
    let names = ["bottom", "lower", "side", "upper", "top", "axis"];
    let bands = [(0.8, 1.0, 0.2), (1.0, 1.0, 1.6), (1.0, 0.8, 0.2)];
    for lean in [0.0, 0.3] {
        let expected = pushed_volume(&bands, lean);
        for off in OFF {
            let at = frame(FRAC_PI_2 + off);
            let half = Frame::new(Vec3::ZERO, -at.y, at.x).unwrap();
            let profile = Profile::polygon(&outline, &names);
            let body = revolve(&profile, &half, Vec3::ZERO, Vec3::Z, TAU, "body").unwrap();
            let what = format!("lean {lean}, seams off {off}");
            assert_swept(&body, &push(lean), expected, &what);
        }
    }
}

// Turned about a line along its axis, a drum grazes along the lines nearest that line and
// farthest from it, and each point of a disc across the axis stays in its plane: the disc sweeps
// itself and a ring's sector as wide as it. Screwed about that line it grazes along the same two,
// and its top sweeps its own area through the rise as well.
#[test]
fn a_drum_is_turned_or_screwed_with_its_seam_beside_its_grazing_line() {
    let (away, angle, rise) = (6.0, 1.0, 0.3);
    let origin = Vec3::new(0.0, -away, 0.0);
    let turn = Motion::Turn {
        origin,
        axis: Vec3::Z,
        from: 0.0,
        to: angle,
    };
    let screw = Motion::Screw {
        screw: Helix {
            origin,
            axis: Vec3::Z,
            rise,
            sign: 1.0,
        },
        from: 0.0,
        to: angle,
    };
    let turned = 2.0 * (PI + 2.0 * away * angle);
    for side in [FRAC_PI_2, -FRAC_PI_2] {
        for off in OFF {
            let body = cylinder(&frame(side + off), 1.0, 2.0, "body").unwrap();
            let what = format!("side {side}, seam off {off}");
            assert_swept(&body, &turn, turned, &format!("turn, {what}"));
            // A screw's faces are splines, slower to check.
            if off == 1e-8 && side > 0.0 {
                let expected = turned + PI * rise * angle;
                assert_swept(&body, &screw, expected, &format!("screw, {what}"));
            }
        }
    }
}
