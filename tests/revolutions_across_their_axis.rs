//! Solids bounded by a surface of revolution whose meridian, a whole ellipse, crosses the axis at
//! its poles: each point of the surface has a pair of parameters from either half of the meridian,
//! and a face uses one half. Booleans, point containment and the boundary's normal are checked
//! against closed forms.

use std::f64::consts::{FRAC_PI_2, PI, TAU};

use springrep::{
    boolean::difference,
    check,
    math::{Frame, Point3, Vec2, Vec3},
    measure,
    mesh::display::display,
    profile::{NamedSegment, Profile, ProfileLoop, Segment},
    rays::Rays,
    sweep::revolve,
    topo::Brep,
};

/// The spheroid of equatorial semi-axis `a` and polar semi-axis `c` about the z axis: the half
/// ellipse x²/a² + z²/c² ≤ 1, x ≥ 0, of the xz plane turned a whole turn.
fn spheroid(a: f64, c: f64) -> Brep {
    spheroid_on(a, c, &Frame::WORLD)
}

/// [`spheroid`] about the z axis of `frame`, centred on its origin.
fn spheroid_on(a: f64, c: f64, frame: &Frame) -> Brep {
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
    let o = frame.origin;
    let xz = Frame::new(o, -frame.y, frame.x).unwrap();
    revolve(&outline, &xz, o, frame.z, TAU, "spheroid").unwrap()
}

/// Each point's outward normal is the gradient of x²/a² + y²/a² + z²/c², at the poles ±z, and
/// the boundary gives it there however the point's parameters fall: from the half of the
/// meridian the face uses, which a projection may not give, and at a pole, inside the meridian,
/// from the face's side of it. So reads `measure::normal_at` at both poles and at points all
/// over, and the display mesh at every node, to f32 rounding.
#[test]
fn a_spheroid_faces_out_everywhere_and_at_its_poles() {
    let mut worst: f64 = 0.0;
    for (a, c) in [(3.0, 2.0), (2.0, 3.0), (1.5, 1.2)] {
        for j in 0..4 {
            let at = Vec3::new(1.0, -2.0, 0.5) * (0.61 * j as f64);
            let f =
                Frame::from_axis(at, Vec3::new(0.1 * j as f64, 0.2, 1.0).unit().unwrap()).unwrap();
            let s = spheroid_on(a, c, &f);
            let world = |l: Vec3| f.origin + f.x * l.x + f.y * l.y + f.z * l.z;
            let outward = |l: Vec3| {
                (f.x * (l.x / (a * a)) + f.y * (l.y / (a * a)) + f.z * (l.z / (c * c)))
                    .unit()
                    .unwrap()
            };
            let mut points = vec![Vec3::new(0.0, 0.0, c), Vec3::new(0.0, 0.0, -c)];
            for k in 0..40 {
                let (th, ph) = (0.37 * k as f64, -1.4 + 0.07 * k as f64);
                points.push(Vec3::new(
                    a * ph.cos() * th.cos(),
                    a * ph.cos() * th.sin(),
                    c * ph.sin(),
                ));
            }
            for l in points {
                let n = measure::normal_at(&s, world(l), 1e-6)
                    .unwrap_or_else(|| panic!("({a}, {c}) {j}: no normal at {l:?}"));
                worst = worst.max(n.dist(outward(l)));
                assert!(
                    n.dist(outward(l)) <= 1e-14,
                    "({a}, {c}) {j} at {l:?}: {n:?}"
                );
            }
            // The principal curvatures at the point of parametric latitude φ, (a cos φ, c sin φ)
            // in a meridian plane: a·c / w³ along the meridian and c / (a·w) along the parallel,
            // w² = a² sin² φ + c² cos² φ, both positive on a convex boundary.
            for k in 0..30 {
                let (th, ph) = (0.37 * k as f64, -1.4 + 0.09 * k as f64);
                let l = Vec3::new(
                    a * ph.cos() * th.cos(),
                    a * ph.cos() * th.sin(),
                    c * ph.sin(),
                );
                let w = (a * a * ph.sin().powi(2) + c * c * ph.cos().powi(2)).sqrt();
                let (m, p) = (a * c / (w * w * w), c / (a * w));
                let want = [m.max(p), m.min(p)];
                let got = measure::curvature(&s, world(l))
                    .unwrap_or_else(|| panic!("({a}, {c}) {j}: no curvature at {l:?}"));
                for i in 0..2 {
                    assert!(
                        (got[i] - want[i]).abs() <= 1e-8 * want[i],
                        "({a}, {c}) {j} at {l:?}: {got:?} against {want:?}"
                    );
                }
            }
            for face in display(&s).unwrap().faces {
                for (p, n) in face.positions.iter().zip(&face.normals) {
                    let l = f.to_local(Vec3::new(p[0] as f64, p[1] as f64, p[2] as f64));
                    let n = Vec3::new(n[0] as f64, n[1] as f64, n[2] as f64);
                    assert!(
                        n.dist(outward(l)) <= 1e-5,
                        "({a}, {c}) {j}: node at {l:?} has {n:?}"
                    );
                }
            }
        }
    }
    assert!(worst <= 1e-14, "{worst:e}");
}

/// A spheroid is one convex solid: its skin faces itself across material, and no empty space
/// lies between its faces however thin a gap is asked for. Read along the normal of the wrong
/// half of the meridian, a sample looked outward for the skin across it and found a gap.
#[test]
fn a_spheroid_has_no_empty_space_inside_it() {
    let s = spheroid(3.0, 2.0);
    let thin = springrep::probe::thin_places(&s, 7.5).unwrap();
    assert!(!thin.is_empty());
    for t in &thin {
        assert!(t.material, "{t:?}");
    }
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
