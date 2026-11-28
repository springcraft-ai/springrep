//! Solids bounded by a surface of revolution whose meridian, a whole ellipse, crosses the axis at
//! its poles: each point of the surface has a pair of parameters from either half of the meridian,
//! and a face uses one half. Booleans and point containment are checked against closed forms.

use std::f64::consts::{FRAC_PI_2, PI, TAU};

use springrep::{
    boolean::difference,
    check,
    math::{Frame, Point3, Vec2, Vec3},
    measure,
    profile::{NamedSegment, Profile, ProfileLoop, Segment},
    rays::Rays,
    sweep::revolve,
    topo::Brep,
};

/// The spheroid of equatorial semi-axis `a` and polar semi-axis `c` about the z axis: the half
/// ellipse x²/a² + z²/c² ≤ 1, x ≥ 0, of the xz plane turned a whole turn.
fn spheroid(a: f64, c: f64) -> Brep {
    let (major, minor, rotation, start) = if a >= c {
        (a, c, 0.0, -FRAC_PI_2)
    } else {
        (c, a, FRAC_PI_2, PI)
    };
    let arc = Segment::Ellipse {
        center: Vec2::ZERO,
        rotation,
        major,
        minor,
        start,
        sweep: PI,
    };
    let axis = Segment::Line {
        a: Vec2::new(0.0, c),
        b: Vec2::new(0.0, -c),
    };
    let outline = Profile {
        loops: vec![ProfileLoop {
            segments: vec![
                NamedSegment::new(arc, "skin"),
                NamedSegment::new(axis, "axis"),
            ],
        }],
    };
    let xz = Frame::new(Vec3::ZERO, -Vec3::Y, Vec3::X).unwrap();
    revolve(&outline, &xz, Vec3::ZERO, Vec3::Z, TAU, "spheroid").unwrap()
}

#[test]
fn a_spheroid_less_a_spheroid_inside_it_keeps_the_cavity() {
    for ((a, c), (ia, ic)) in [
        ((6.0, 3.0), (4.0, 2.0)),
        ((3.0, 6.0), (2.0, 4.0)),
        ((3.0, 6.0), (2.0, 5.0)),
        ((3.0, 3.0), (2.0, 2.0)),
    ] {
        let hollow = difference(&spheroid(a, c), &spheroid(ia, ic)).unwrap();
        let issues = check::check(&hollow);
        assert!(issues.is_empty(), "{issues:?}");
        let want = 4.0 * PI / 3.0 * (a * a * c - ia * ia * ic);
        let got = measure::volume(&hollow);
        assert!(
            (got - want).abs() <= 1e-9 * want,
            "({a}, {c}) less ({ia}, {ic}): {got} vs {want}"
        );
    }
}

#[test]
fn a_spheroid_holds_the_points_inside_it_and_no_others() {
    for (a, c) in [(6.0, 3.0), (3.0, 6.0)] {
        let s = spheroid(a, c);
        let rays = Rays::new(&s).unwrap();
        // Inside where x²/a² + y²/a² + z²/c² < 1, outside where it is more.
        let points = [
            [0.0, 0.0, 0.0],
            [1.0, 0.5, 0.3],
            [0.5 * a, 0.0, 0.0],
            [0.0, 0.3 * a, -0.6 * c],
            [0.0, 0.0, 0.9 * c],
            [0.0, 0.0, 1.1 * c],
            [0.7 * a, 0.7 * a, 0.0],
            [2.0 * a, 0.0, 0.0],
        ];
        for [x, y, z] in points {
            let inside = (x * x + y * y) / (a * a) + z * z / (c * c) < 1.0;
            assert_eq!(
                rays.holds(Point3::new(x, y, z)),
                Some(inside),
                "({a}, {c}) at ({x}, {y}, {z})"
            );
        }
    }
}
