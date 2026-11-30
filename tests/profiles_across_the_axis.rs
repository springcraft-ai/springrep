//! `revolve` refuses a profile that crosses its axis, reaching past the axis line on both sides
//! by more than the tolerance, whatever the angle, and turns one that touches the axis or stays
//! clear of it, by any angle. The near misses reach just past the axis between the points a sampled outline
//! of each segment would have, where a test by those points let a wrong solid through; each
//! crossing is shown by a point of the segment worked out in closed form.

use std::f64::consts::{FRAC_PI_2, PI, TAU};

use springrep::{
    Error, check,
    geom::BSpline,
    math::{Frame, Vec2, Vec3},
    measure,
    primitive::block,
    profile::{NamedSegment, Profile, Segment},
    sweep::revolve,
    tol,
    topo::Brep,
};

/// The sketch plane: sketch x is world y, the axis; sketch y is world z, the signed distance from
/// it.
fn plane() -> Frame {
    Frame::new(Vec3::ZERO, Vec3::X, Vec3::Y).unwrap()
}

fn turn(p: &Profile, angle: f64) -> springrep::Result<Brep> {
    revolve(p, &plane(), Vec3::ZERO, Vec3::Y, angle, "turn")
}

fn turned(p: &Profile, angle: f64, what: &str) -> Brep {
    let b = turn(p, angle).unwrap_or_else(|e| panic!("{what} turned by {angle}: {e}"));
    let issues = check::check(&b);
    assert!(issues.is_empty(), "{what} turned by {angle}: {issues:?}");
    b
}

fn close(got: f64, want: f64, what: &str) {
    assert!(
        (got - want).abs() <= 1e-9 * want.abs(),
        "{what}: {got} vs {want}"
    );
}

/// `seg` closed by the chord from its end back to its start.
fn closed(seg: Segment) -> Profile {
    let (a, b) = (seg.start(), seg.end());
    Profile::outline(vec![
        NamedSegment::new(seg, "skin"),
        NamedSegment::line(b, a, "chord"),
    ])
}

fn refused(p: &Profile, what: &str) {
    for angle in [FRAC_PI_2, PI, -FRAC_PI_2, 1.5 * PI, TAU] {
        match turn(p, angle) {
            Err(Error::InvalidInput(m)) => {
                assert_eq!(m, "revolve axis crosses the profile", "{what}")
            }
            Err(e) => panic!("{what} turned by {angle}: refused for another reason: {e}"),
            Ok(b) => panic!(
                "{what} turned by {angle}: built {} faces of volume {}",
                b.face_count(),
                measure::volume(&b)
            ),
        }
    }
}

/// A rectangle reaching 1 past the axis and 5.09 on its other side.
#[test]
fn a_rectangle_across_the_axis_is_refused() {
    refused(
        &Profile::rect(Vec2::new(1.5, 2.045), 3.0, 6.09),
        "rectangle",
    );
}

/// A disk of radius 20 centred 18 from the axis reaches 2 past it.
#[test]
fn a_disk_across_the_axis_is_refused() {
    refused(&Profile::circle(Vec2::new(0.0, 18.0), 40.0), "disk");
    refused(&Profile::circle(Vec2::new(5.0, -18.0), 40.0), "disk below");
}

/// Three quarters of a circle of radius 20, centred 19.95 from the axis, its lowest point 0.05
/// past the axis, half way between two of the 32 points a sampled outline of the arc has.
#[test]
fn an_arc_past_the_axis_between_its_samples_is_refused() {
    let sweep = 1.5 * PI;
    for s in [1.0, -1.0] {
        let arc = Segment::Arc {
            center: Vec2::new(0.0, 19.95),
            radius: 20.0,
            start: -FRAC_PI_2 - s * sweep / 64.0,
            sweep: s * sweep,
        };
        assert!(arc.start().y > 0.0 && arc.end().y > 0.0);
        refused(&closed(arc), "arc");
    }
}

/// An ellipse arc of semi-axes 30 and 20, its lowest point, at parameter −π/2, 0.05 past the
/// axis between the outline's points; and the same turned a quarter turn, its lowest point at
/// parameter 0 along the rotated major axis.
#[test]
fn an_ellipse_past_the_axis_between_its_samples_is_refused() {
    let sweep = 1.5 * PI;
    let arc = Segment::Ellipse {
        center: Vec2::new(0.0, 19.95),
        rotation: 0.0,
        major: 30.0,
        minor: 20.0,
        start: -FRAC_PI_2 - sweep / 64.0,
        sweep,
    };
    refused(&closed(arc), "ellipse");
    let arc = Segment::Ellipse {
        center: Vec2::new(0.0, 29.95),
        rotation: -FRAC_PI_2,
        major: 30.0,
        minor: 20.0,
        start: -sweep / 64.0,
        sweep,
    };
    refused(&closed(arc), "turned ellipse");
}

/// The quadratic of ordinates (4, −q, 6) from x = −10 to 10, y(s) = 4(1 − s)² − 2qs(1 − s) + 6s²,
/// is lowest at s* = (4 + q)/(10 + 2q), where it is 4 − (4 + q)²/(10 + 2q). With u = 4 + q, that is
/// −δ when u² = (4 + δ)(2u + 2), u = (4 + δ) + √((4 + δ)² + 2(4 + δ)).
fn dip(delta: f64) -> (f64, f64) {
    let k = 4.0 + delta;
    let q = k + (k * k + 2.0 * k).sqrt() - 4.0;
    (q, (4.0 + q) / (10.0 + 2.0 * q))
}

fn quadratic(q: f64) -> BSpline {
    let ctrl = vec![
        Vec3::new(-10.0, 4.0, 0.0),
        Vec3::new(0.0, -q, 0.0),
        Vec3::new(10.0, 6.0, 0.0),
    ];
    BSpline::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0], ctrl).unwrap()
}

/// The hyperbola from (−10, 5) to (10, 5) with apex (0, −q) of weight 2 is, at its middle,
/// (5/4 − q + 5/4)/(3/2), its lowest point. Weights (1, 2ρ, ρ²) give the same curve, its parameter
/// u = ρt/((1 − t) + ρt), so the middle u = ½ moves to t = 1/(1 + ρ).
fn hyperbola(q: f64, rho: f64) -> Segment {
    Segment::Bezier {
        ctrl: vec![
            Vec2::new(-10.0, 5.0),
            Vec2::new(0.0, -q),
            Vec2::new(10.0, 5.0),
        ],
        weights: vec![1.0, 2.0 * rho, rho * rho],
    }
}

/// A spline and a rational Bézier dipping 1e-4 past the axis, the spline's lowest point between
/// two of its 56 outline points and the Bézier's, moved to t = 24.5/48, between two of its 48.
#[test]
fn a_spline_or_a_bezier_past_the_axis_between_its_samples_is_refused() {
    let delta = 1e-4;
    let (q, s) = dip(delta);
    let spline = quadratic(q);
    assert!((spline.eval(s).y + delta).abs() < 1e-12 && -delta < -tol::LINEAR);
    assert!((s * 56.0 - (s * 56.0).round()).abs() > 0.1);
    refused(
        &closed(Segment::Spline {
            curve: spline,
            reversed: false,
        }),
        "spline",
    );
    let q = 2.5 + 1.5 * delta;
    let rho = 48.0 / 24.5 - 1.0;
    let seg = hyperbola(q, rho);
    assert!((seg.at(1.0 / (1.0 + rho)).y + delta).abs() < 1e-12);
    refused(&closed(seg), "Bézier");
}

/// Control points past the axis do not make a curve that stays clear of it cross it: the same
/// curves, their lowest points 1e-4 short of the axis, turn.
#[test]
fn a_spline_or_a_bezier_whose_control_points_alone_pass_the_axis_turns() {
    let (q, _) = dip(-1e-4);
    let spline = Segment::Spline {
        curve: quadratic(q),
        reversed: false,
    };
    assert_eq!(turned(&closed(spline), PI, "spline").face_count(), 4);
    let seg = hyperbola(2.5 - 1.5e-4, 48.0 / 24.5 - 1.0);
    assert_eq!(turned(&closed(seg), PI, "Bézier").face_count(), 4);
}

/// A half disk of radius r with its diameter on the axis, either half, turns into the ball,
/// 4πr³/3.
#[test]
fn a_half_disk_on_the_axis_turns_into_a_ball() {
    let r = 7.0;
    for start in [0.0, PI] {
        let arc = Segment::Arc {
            center: Vec2::new(1.0, 0.0),
            radius: r,
            start,
            sweep: PI,
        };
        let b = turned(&closed(arc), TAU, "half disk");
        close(measure::volume(&b), 4.0 * PI * r.powi(3) / 3.0, "ball");
    }
}

/// A disk of radius r touching the axis inside its circle, on either side, its centroid r from
/// the axis: turned by φ it sweeps φ·r·πr² and its circle φ·2πr·r, and a partial turn adds the
/// two caps, πr² each. The caps and the side meet in the one point where the circle touches the
/// axis, as at a cone's apex; a whole turn is the horn torus, 2π²r³.
#[test]
fn a_disk_touching_the_axis_turns_into_a_horn_torus_or_part_of_one() {
    let r = 6.0;
    for y in [r, -r] {
        let disk = Profile::circle(Vec2::new(2.0, y), 2.0 * r);
        for angle in [FRAC_PI_2, PI, 1.5 * PI, TAU, -FRAC_PI_2] {
            let b = turned(&disk, angle, "horn torus");
            let phi = angle.abs();
            close(measure::volume(&b), phi * r * PI * r * r, "volume");
            let caps = if phi < TAU { 2.0 * PI * r * r } else { 0.0 };
            close(measure::area(&b), caps + phi * 2.0 * PI * r * r, "area");
        }
    }
}

/// An ellipse of semi-axes a along the axis and b across it, touching the axis at the end of its
/// minor axis, is the tangent disk of radius b stretched by a/b: a quarter turn sweeps
/// (π/2)·b·πab. The parabola y = 5x²/w² over |x| ≤ w, closed by y = 5, touches the axis at its
/// vertex; as the quadratic spline of control points (−w, 5), (0, −5), (w, 5) a quarter turn
/// sweeps (π/2)·∫y dA = (π/2)·∫(25 − 25x⁴/w⁴)/2 dx = (π/2)·20w. The hyperbola of apex weight 2
/// touches the axis at its middle, (5/4 − 2.5 + 5/4)/(3/2) = 0, and half a turn sweeps twice
/// what a quarter does.
#[test]
fn an_ellipse_a_spline_or_a_bezier_touching_the_axis_turns_part_way() {
    let (a, b) = (9.0, 4.0);
    let half = |start: f64| {
        let e = Segment::Ellipse {
            center: Vec2::new(0.0, b),
            rotation: 0.0,
            major: a,
            minor: b,
            start,
            sweep: PI,
        };
        NamedSegment::new(e, "skin")
    };
    let p = Profile::outline(vec![half(0.0), half(PI)]);
    let s = turned(&p, FRAC_PI_2, "ellipse");
    close(measure::volume(&s), FRAC_PI_2 * b * PI * a * b, "ellipse");
    let w = 10.0;
    let ctrl = vec![
        Vec3::new(-w, 5.0, 0.0),
        Vec3::new(0.0, -5.0, 0.0),
        Vec3::new(w, 5.0, 0.0),
    ];
    let curve = BSpline::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0], ctrl).unwrap();
    let spline = Segment::Spline {
        curve,
        reversed: false,
    };
    close(
        measure::volume(&turned(&closed(spline), FRAC_PI_2, "spline")),
        FRAC_PI_2 * 20.0 * w,
        "spline",
    );
    let p = closed(hyperbola(2.5, 1.0));
    let quarter = measure::volume(&turned(&p, FRAC_PI_2, "Bézier"));
    close(
        measure::volume(&turned(&p, PI, "Bézier")),
        2.0 * quarter,
        "Bézier",
    );
}

/// The check that refused a part of a horn torus still refuses a solid that passes through
/// itself: two blocks overlapping, gathered into one arena.
#[test]
fn a_solid_passing_through_itself_is_still_refused() {
    let one = block(&Frame::WORLD, Vec3::new(2.0, 2.0, 2.0), "one").unwrap();
    let two = block(
        &Frame::WORLD.translated(Vec3::new(1.0, 1.0, 1.0)),
        Vec3::new(2.0, 2.0, 2.0),
        "two",
    )
    .unwrap();
    let mut both = one.clone();
    both.append(&two);
    assert!(!check::check(&both).is_empty());
}

/// A disk of radius 10 centred 18 from the axis, on either side, turns into a ring torus,
/// 2π·18·π·10², and a quarter turn into a quarter of it.
#[test]
fn a_disk_clear_of_the_axis_turns() {
    for y in [18.0, -18.0] {
        let disk = Profile::circle(Vec2::new(0.0, y), 20.0);
        let b = turned(&disk, TAU, "torus");
        close(measure::volume(&b), 2.0 * PI * 18.0 * PI * 100.0, "torus");
        let b = turned(&disk, FRAC_PI_2, "quarter torus");
        assert_eq!(b.face_count(), 3);
        close(
            measure::volume(&b),
            0.5 * PI * 18.0 * PI * 100.0,
            "quarter torus",
        );
    }
}
