//! Spheroids, a half ellipse turned about its axis, grown, shrunk and hollowed, and a cube with a
//! spheroidal cavity grown and shrunk. The face is a surface of revolution whose meridian, a whole
//! ellipse, meets the axis at two points inside its own domain: its poles. Each result is checked
//! against Steiner's formula for parallel bodies: a convex body of volume V, area S and integrated
//! mean curvature M = ∫H dA, moved out by d, has volume V + Sd + Md² + 4πd³/3 and area
//! S + 2Md + 4πd², and moved in by d less than its least radius of curvature, V − Sd + Md² −
//! 4πd³/3 and S − 2Md + 4πd² (Steiner 1840; Santaló, *Integral Geometry and Geometric
//! Probability*, chapter 13).

use std::f64::consts::{FRAC_PI_2, PI, TAU};

use springrep::{
    boolean::difference,
    check, edit,
    edit::Wall,
    math::{Frame, Vec2, Vec3},
    measure,
    primitive::block,
    profile::{NamedSegment, Profile, ProfileLoop, Segment},
    sweep::revolve,
    topo::Brep,
};

/// The spheroid of equatorial semi-axis `a` and polar semi-axis `c` about the z axis: the half
/// ellipse x²/a² + z²/c² ≤ 1, x ≥ 0, of the xz plane turned a whole turn.
fn spheroid(a: f64, c: f64) -> Brep {
    let (major, minor, rotation, start) = if a >= c {
        (a, c, 0.0, -FRAC_PI_2)
    } else {
        // The major axis along the meridian's y (world z), the minor toward its −x: from t = π
        // the arc runs on x ≥ 0 from the bottom pole to the top.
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

/// A spheroid's volume, area and integrated mean curvature, in closed form: oblate (a > c) with
/// e = √(a² − c²), S = 2πa² + (πc²/ε) ln((1 + ε)/(1 − ε)) for ε = e/a and M = 2πc + (2πa²/e)
/// atan(e/c); prolate (c > a) with e = √(c² − a²), S = 2πa² (1 + (c/(aε)) asin ε) for ε = e/c and
/// M = 2πc + (2πa²/e) artanh(e/c).
fn spheroid_measures(a: f64, c: f64) -> (f64, f64, f64) {
    let v = 4.0 * PI * a * a * c / 3.0;
    if a > c {
        let e = (a * a - c * c).sqrt();
        let eps = e / a;
        let s = 2.0 * PI * a * a + PI * c * c / eps * ((1.0 + eps) / (1.0 - eps)).ln();
        let m = 2.0 * PI * c + 2.0 * PI * a * a / e * (e / c).atan();
        (v, s, m)
    } else {
        let e = (c * c - a * a).sqrt();
        let eps = e / c;
        let s = 2.0 * PI * a * a * (1.0 + c / (a * eps) * eps.asin());
        let m = 2.0 * PI * c + 2.0 * PI * a * a / e * (e / c).atanh();
        (v, s, m)
    }
}

/// Steiner's parallel body of a convex body with measures `(v, s, m)` moved out by `d`, or in by
/// `−d`: its volume and area.
fn parallel((v, s, m): (f64, f64, f64), d: f64) -> (f64, f64) {
    (
        v + s * d + m * d * d + 4.0 * PI * d * d * d / 3.0,
        s + 2.0 * m * d + 4.0 * PI * d * d,
    )
}

/// `b` is a valid solid of `volume` and `area`, to a part in 10⁹.
fn assert_solid(b: &Brep, volume: f64, area: f64) {
    let issues = check::check(b);
    assert!(issues.is_empty(), "{issues:?}");
    let (v, s) = (measure::volume(b), measure::area(b));
    assert!(
        (v - volume).abs() <= 1e-9 * volume,
        "volume {v} vs {volume}"
    );
    assert!((s - area).abs() <= 1e-9 * area, "area {s} vs {area}");
}

#[test]
fn an_oblate_spheroid_grows_and_shrinks_by_its_parallel_bodies() {
    // Its least radius of curvature is c²/a = 3/2, past 1 either way.
    let m = spheroid_measures(6.0, 3.0);
    for d in [1.0, -1.0] {
        let (volume, area) = parallel(m, d);
        assert_solid(
            &edit::offset(&spheroid(6.0, 3.0), d, "moved").unwrap(),
            volume,
            area,
        );
    }
}

#[test]
fn a_prolate_spheroid_grows_and_shrinks_by_its_parallel_bodies() {
    // Its least radius of curvature is a²/c = 3/2, past 1 either way.
    let m = spheroid_measures(3.0, 6.0);
    for d in [1.0, -1.0] {
        let (volume, area) = parallel(m, d);
        assert_solid(
            &edit::offset(&spheroid(3.0, 6.0), d, "moved").unwrap(),
            volume,
            area,
        );
    }
}

#[test]
fn spheroids_hollowed_keep_their_skin_less_the_inner_parallel_body() {
    for (a, c) in [(6.0, 3.0), (3.0, 6.0)] {
        let m = spheroid_measures(a, c);
        let (inner_v, inner_s) = parallel(m, -1.0);
        let shell = edit::shell(&spheroid(a, c), &[], 1.0, Wall::Inward, "shell").unwrap();
        assert_solid(&shell, m.0 - inner_v, m.1 + inner_s);
    }
}

#[test]
fn a_cube_with_a_spheroidal_cavity_grows_and_shrinks_as_both_do() {
    // The cube of side 20 about the origin less the oblate spheroid 6, 3 about it. Grown by 1, the
    // cube grows as a box does and the cavity shrinks by 1; shrunk by 1, the cube shrinks to side
    // 18 and the cavity grows by 1.
    let cube = block(
        &Frame::new(Vec3::new(-10.0, -10.0, -10.0), Vec3::Z, Vec3::X).unwrap(),
        Vec3::new(20.0, 20.0, 20.0),
        "cube",
    )
    .unwrap();
    let hollow = difference(&cube, &spheroid(6.0, 3.0)).unwrap();
    let m = spheroid_measures(6.0, 3.0);
    let (a, d) = (20.0f64, 1.0f64);

    let (cavity_v, cavity_s) = parallel(m, -d);
    let box_v = a.powi(3) + 6.0 * a * a * d + 3.0 * PI * a * d * d + 4.0 * PI * d.powi(3) / 3.0;
    let box_s = 6.0 * a * a + 6.0 * PI * a * d + 4.0 * PI * d * d;
    let grown = edit::offset(&hollow, d, "grown").unwrap();
    assert_solid(&grown, box_v - cavity_v, box_s + cavity_s);

    let (cavity_v, cavity_s) = parallel(m, d);
    let side = a - 2.0 * d;
    let shrunk = edit::offset(&hollow, -d, "shrunk").unwrap();
    assert_solid(
        &shrunk,
        side.powi(3) - cavity_v,
        6.0 * side * side + cavity_s,
    );
}

#[test]
fn a_spheroid_drawn_from_anywhere_on_its_ellipse_offsets_the_same() {
    // The oblate spheroid of `an_oblate_spheroid_grows_and_shrinks_by_its_parallel_bodies`, its
    // half ellipse drawn from the same pole but with its ellipse's parameters a whole turn on, or
    // the ellipse turned a half turn: the seam's points then have their parameters on either half
    // of the meridian, and the seam is still found on the half the face uses.
    let m = spheroid_measures(6.0, 3.0);
    for (rotation, start) in [(0.0, TAU - FRAC_PI_2), (PI, FRAC_PI_2)] {
        let arc = Segment::Ellipse {
            center: Vec2::ZERO,
            rotation,
            major: 6.0,
            minor: 3.0,
            start,
            sweep: PI,
        };
        let axis = Segment::Line {
            a: Vec2::new(0.0, 3.0),
            b: Vec2::new(0.0, -3.0),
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
        let s = revolve(&outline, &xz, Vec3::ZERO, Vec3::Z, TAU, "spheroid").unwrap();
        for d in [1.0, -1.0] {
            let (volume, area) = parallel(m, d);
            assert_solid(&edit::offset(&s, d, "moved").unwrap(), volume, area);
        }
    }
}
