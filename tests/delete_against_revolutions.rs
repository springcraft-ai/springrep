//! Faces deleted from solids bounded by a surface of revolution whose meridian runs from the axis
//! back to it, or by an extrusion of a closed curve: the gap closes by running that surface on
//! over the whole of it, so the solid it bounded comes back whole.
//!
//! The expected figures are closed forms, or for a spline meridian the test's own integrals. A
//! spheroid x²/a² + y²/a² + z²/c² ≤ 1 has volume 4πa²c/3, and the zone of its surface between
//! heights z₀ and z₁ area 2π (a/c) ∫ √(c² − κz²) dz with κ = (c² − a²)/c², as
//! tests/spheroid_caps.rs works out. A solid turned from the region between a meridian
//! (ρ(t), z(t)) and the axis has volume π ∮ ρ² dz and area 2π ∫ ρ |(ρ′, z′)| dt (Pappus), taken
//! here by Gauss–Legendre quadrature over each span of the spline. The elliptic cylinder of
//! semi-axes a and b and height h has volume πab·h.

use std::f64::consts::{FRAC_PI_2, PI, TAU};

use springrep::{
    boolean::difference,
    check,
    edit::delete_faces,
    geom::BSpline,
    math::{Frame, Point3, Vec2, Vec3},
    measure,
    primitive::block,
    profile::{NamedSegment, Profile, ProfileLoop, Segment},
    sweep::{extrude, revolve},
    topo::{Brep, FaceId},
};

/// The spheroid of equatorial semi-axis `a` and polar semi-axis `c` about `f`'s z axis, as
/// tests/spheroid_caps.rs builds it: the half ellipse x²/a² + z²/c² ≤ 1, x ≥ 0, of `f`'s xz plane
/// turned a whole turn.
fn spheroid(f: &Frame, a: f64, c: f64) -> Brep {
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
    turned(f, vec![arc, axis])
}

/// The outline of `segments` in `f`'s xz plane turned a whole turn about `f`'s z axis.
fn turned(f: &Frame, segments: Vec<Segment>) -> Brep {
    let outline = Profile {
        loops: vec![ProfileLoop {
            segments: segments
                .into_iter()
                .enumerate()
                .map(|(i, s)| NamedSegment::new(s, format!("m{i}")))
                .collect(),
        }],
    };
    let xz = Frame::new(f.origin, -f.y, f.x).unwrap();
    revolve(&outline, &xz, f.origin, f.z, TAU, "body").unwrap()
}

/// The area of the zone of the spheroid's surface between heights `z0` and `z1`.
fn zone(a: f64, c: f64, z0: f64, z1: f64) -> f64 {
    let kappa = (c * c - a * a) / (c * c);
    let primitive = |z: f64| {
        if kappa > 0.0 {
            let k = kappa.sqrt();
            let s = k * z;
            (0.5 * s * (c * c - s * s).sqrt() + 0.5 * c * c * (s / c).asin()) / k
        } else if kappa < 0.0 {
            let k = (-kappa).sqrt();
            let s = k * z;
            (0.5 * s * (c * c + s * s).sqrt() + 0.5 * c * c * (s / c).asinh()) / k
        } else {
            c * z
        }
    };
    TAU * a / c * (primitive(z1) - primitive(z0))
}

/// The frames tried, for `j` in 0..4: moved off the origin and tilted.
fn frames() -> Vec<Frame> {
    (0..4)
        .map(|j| {
            let j = j as f64;
            let origin = Vec3::new(1.0, -2.0, 0.5) * (0.61 * j);
            Frame::new(origin, Vec3::new(0.1 * j, 0.2, 1.0), Vec3::X).unwrap()
        })
        .collect()
}

/// The 20 mm block standing on the plane through `f`'s point (0, 0, `h`) square to `n` (in `f`),
/// 10 mm either side of the axis, named `lid`.
fn lid(f: &Frame, h: f64, n: Vec3) -> Brep {
    let up = f.dir_to_world(n.unit().unwrap());
    let fr = Frame::new(f.to_world(Vec3::new(0.0, 0.0, h)), up, f.x).unwrap();
    let corner = Frame {
        origin: fr.to_world(Vec3::new(-10.0, -10.0, 0.0)),
        ..fr
    };
    block(&corner, Vec3::new(20.0, 20.0, 20.0), "lid").unwrap()
}

/// The faces of `b` that a feature named `feature` made.
fn of_feature(b: &Brep, feature: &str) -> Vec<FaceId> {
    let out: Vec<FaceId> = b
        .face_ids()
        .filter(|&f| b.face(f).names.iter().any(|n| n.feature == feature))
        .collect();
    assert!(!out.is_empty(), "no face of {feature}");
    out
}

/// `b` is a valid solid of `volume` and `area`, to a part in 10⁹; its relative errors.
fn assert_solid(b: &Brep, volume: f64, area: f64, what: &str) -> (f64, f64) {
    let issues = check::check(b);
    assert!(issues.is_empty(), "{what}: {issues:?}");
    let (v, s) = (measure::volume(b), measure::area(b));
    let (ev, es) = ((v - volume).abs() / volume, (s - area).abs() / area);
    assert!(ev <= 1e-9, "{what}: volume {v} vs {volume}");
    assert!(es <= 1e-9, "{what}: area {s} vs {area}");
    (ev, es)
}

/// The spheroids tried: oblate, prolate and round, in each frame.
fn spheroids() -> Vec<(Frame, f64, f64)> {
    let mut out = Vec::new();
    for f in frames() {
        for (a, c) in [(3.0, 2.0), (2.0, 3.0), (2.5, 2.5)] {
            out.push((f, a, c));
        }
    }
    out
}

/// Each spheroid with the cap past a plane through height `h·c` square to `n` cut off by a
/// block, the flat face the cut leaves deleted: the whole spheroid comes back.
fn spheroid_restored(h: f64, n: Vec3) {
    let mut worst = (0.0_f64, 0.0_f64);
    for (f, a, c) in spheroids() {
        let what = format!("a = {a}, c = {c}, origin {:?}, n {n:?}", f.origin);
        let cut = difference(&spheroid(&f, a, c), &lid(&f, h * c, n))
            .unwrap_or_else(|e| panic!("{what}: {e}"));
        let flat = of_feature(&cut, "lid");
        assert_eq!(flat.len(), 1, "{what}");
        let out = delete_faces(&cut, &flat).unwrap_or_else(|e| panic!("{what}: {e}"));
        let (ev, es) = assert_solid(&out, 4.0 * PI * a * a * c / 3.0, zone(a, c, -c, c), &what);
        worst = (worst.0.max(ev), worst.1.max(es));
    }
    println!(
        "worst relative errors: volume {:.1e}, area {:.1e}",
        worst.0, worst.1
    );
}

#[test]
fn deleting_the_flat_face_a_cap_cut_leaves_restores_a_spheroid() {
    spheroid_restored(0.5, Vec3::Z);
}

#[test]
fn deleting_a_flat_face_not_square_to_its_axis_restores_a_spheroid() {
    spheroid_restored(0.4, Vec3::new(0.3, -0.2, 1.0));
}

/// The Gauss–Legendre rule of `n` points on [−1, 1]: each node a root of the Legendre polynomial
/// Pₙ, found by Newton's method from the estimate cos(π(i − ¼)/(n + ½)), its weight
/// 2 / ((1 − x²) Pₙ′(x)²) (Davis and Rabinowitz, Methods of Numerical Integration, 2nd ed., §2.7).
fn gauss_legendre(n: usize) -> Vec<(f64, f64)> {
    (1..=n)
        .map(|i| {
            let mut x = (PI * (i as f64 - 0.25) / (n as f64 + 0.5)).cos();
            let mut dp = 0.0;
            for _ in 0..100 {
                // P_n(x) and P_n′(x) by the three-term recurrence.
                let (mut p0, mut p1) = (1.0, x);
                for k in 2..=n {
                    let k = k as f64;
                    (p0, p1) = (p1, ((2.0 * k - 1.0) * x * p1 - (k - 1.0) * p0) / k);
                }
                dp = n as f64 * (x * p1 - p0) / (x * x - 1.0);
                let step = p1 / dp;
                x -= step;
                if step.abs() <= 1e-16 {
                    break;
                }
            }
            (x, 2.0 / ((1.0 - x * x) * dp * dp))
        })
        .collect()
}

/// The volume and area of the solid a meridian (ρ, z) turns a whole turn about the z axis, with
/// the axis closing it, by `n` Gauss–Legendre points over each span of the spline.
fn pappus(m: &BSpline, n: usize) -> (f64, f64) {
    let rule = gauss_legendre(n);
    let mut knots: Vec<f64> = m.knots().to_vec();
    knots.dedup();
    let (mut volume, mut area) = (0.0, 0.0);
    for w in knots.windows(2) {
        let (t0, t1) = (w[0], w[1]);
        let half = 0.5 * (t1 - t0);
        for &(x, wt) in &rule {
            let t = t0 + half * (x + 1.0);
            let [p, d, _] = m.eval_ders(t, 1);
            // ρ along the sketch's x, z along its y.
            volume += wt * half * PI * p.x * p.x * d.y;
            area += wt * half * TAU * p.x * d.x.hypot(d.y);
        }
    }
    (volume.abs(), area)
}

#[test]
fn deleting_a_slice_restores_a_solid_turned_from_a_spline_pole_to_pole() {
    // A cubic meridian from the pole at z = −2 out to ρ ≈ 2.4 with a waist, and in to the pole at
    // z = 3, its control points off the axis but for its ends, so it keeps to ρ ≥ 0.
    let ctrl = [
        (0.0, -2.0),
        (1.5, -2.0),
        (2.6, -1.0),
        (1.2, 0.5),
        (2.2, 2.0),
        (1.0, 3.0),
        (0.0, 3.0),
    ]
    .map(|(x, y)| Vec3::new(x, y, 0.0));
    let knots = vec![0.0, 0.0, 0.0, 0.0, 0.25, 0.5, 0.75, 1.0, 1.0, 1.0, 1.0];
    let m = BSpline::new(3, knots, ctrl.to_vec()).unwrap();
    let (volume, area) = pappus(&m, 24);
    let (fine_v, fine_a) = pappus(&m, 48);
    // The volume's integrand is a polynomial the rule takes exactly; the area's converges.
    assert!((volume - fine_v).abs() <= 1e-13 * volume);
    assert!((area - fine_a).abs() <= 1e-13 * area);
    let mut worst = (0.0_f64, 0.0_f64);
    for f in frames() {
        for (h, n) in [(2.2, Vec3::Z), (-1.6, Vec3::new(0.2, 0.1, -1.0))] {
            let what = format!("origin {:?}, h {h}, n {n:?}", f.origin);
            let body = turned(
                &f,
                vec![
                    Segment::Spline {
                        curve: m.clone(),
                        reversed: false,
                    },
                    Segment::Line {
                        a: Vec2::new(0.0, 3.0),
                        b: Vec2::new(0.0, -2.0),
                    },
                ],
            );
            assert_solid(&body, volume, area, &what);
            let cut = difference(&body, &lid(&f, h, n)).unwrap_or_else(|e| panic!("{what}: {e}"));
            let flat = of_feature(&cut, "lid");
            let out = delete_faces(&cut, &flat).unwrap_or_else(|e| panic!("{what}: {e}"));
            let (ev, es) = assert_solid(&out, volume, area, &what);
            worst = (worst.0.max(ev), worst.1.max(es));
        }
    }
    println!(
        "worst relative errors: volume {:.1e}, area {:.1e}",
        worst.0, worst.1
    );
}

/// The elliptic cylinder of semi-axes `a` along `f`'s x and `b` along its y, `h` tall up its z:
/// the ellipse drawn in two halves.
fn elliptic_cylinder(f: &Frame, a: f64, b: f64, h: f64) -> Brep {
    let half = |start: f64| {
        NamedSegment::new(
            Segment::Ellipse {
                center: Vec2::ZERO,
                rotation: 0.0,
                major: a,
                minor: b,
                start,
                sweep: PI,
            },
            "side",
        )
    };
    let outline = Profile {
        loops: vec![ProfileLoop {
            segments: vec![half(0.0), half(PI)],
        }],
    };
    extrude(&outline, f, h, "body").unwrap()
}

/// The elliptic cylinder's whole area: its two ends and its side, the ellipse's perimeter
/// 4a E(e) (e² = 1 − b²/a²) by the arithmetic–geometric mean (Abramowitz and Stegun 17.6) times
/// the height.
fn elliptic_cylinder_area(a: f64, b: f64, h: f64) -> f64 {
    let (mut x, mut y) = (a, b);
    let mut sum = 0.5 * (a * a - b * b);
    let mut scale = 0.5;
    while (x - y).abs() > 1e-16 * x {
        let (nx, ny) = (0.5 * (x + y), (x * y).sqrt());
        scale *= 2.0;
        let c = 0.5 * (x - y);
        sum += scale * c * c;
        (x, y) = (nx, ny);
    }
    let perimeter = TAU / x * (a * a - sum);
    2.0 * PI * a * b + perimeter * h
}

#[test]
fn the_perimeter_by_the_mean_is_a_circles_for_a_circle() {
    let r: f64 = 1.7;
    let want = 2.0 * PI * r * r + TAU * r * 2.0;
    assert!((elliptic_cylinder_area(r, r, 2.0) - want).abs() <= 1e-13 * want);
    // Near a circle, the perimeter's series 2πa (1 − e²/4 − 3e⁴/64 − 5e⁶/256 − …).
    let (a, b): (f64, f64) = (1.0, 0.9999);
    let e2 = 1.0 - b * b;
    let series = TAU * a * (1.0 - e2 / 4.0 - 3.0 * e2 * e2 / 64.0 - 5.0 * e2.powi(3) / 256.0);
    let got = elliptic_cylinder_area(a, b, 1.0) - 2.0 * PI * a * b;
    assert!((got - series).abs() <= 1e-14, "{got} vs {series}");
}

#[test]
fn deleting_a_notch_or_a_chamfer_restores_an_elliptic_cylinder() {
    let (a, b, h) = (3.0, 1.8, 2.5);
    let volume = PI * a * b * h;
    let area = elliptic_cylinder_area(a, b, h);
    let mut worst = (0.0_f64, 0.0_f64);
    for f in frames() {
        let body = elliptic_cylinder(&f, a, b, h);
        assert_solid(&body, volume, area, "the elliptic cylinder");
        // A slot across the side at the end of the major axis, through the whole height; and a
        // chamfer plane across the side and the top near the end of the minor axis.
        let slot = {
            let corner = Frame {
                origin: f.to_world(Vec3::new(2.2, -0.5, -1.0)),
                ..f
            };
            block(&corner, Vec3::new(5.0, 1.0, h + 2.0), "cut").unwrap()
        };
        let chamfer = {
            let n = f.dir_to_world(Vec3::new(0.0, 1.0, 1.0).unit().unwrap());
            let fr = Frame::new(f.to_world(Vec3::new(0.0, 1.2, h)), n, f.x).unwrap();
            let corner = Frame {
                origin: fr.to_world(Vec3::new(-10.0, -10.0, 0.0)),
                ..fr
            };
            block(&corner, Vec3::new(20.0, 20.0, 20.0), "cut").unwrap()
        };
        for (cutter, what) in [(slot, "a slot"), (chamfer, "a chamfer")] {
            let what = format!("{what}, origin {:?}", f.origin);
            let cut = difference(&body, &cutter).unwrap_or_else(|e| panic!("{what}: {e}"));
            let faces = of_feature(&cut, "cut");
            let out = delete_faces(&cut, &faces).unwrap_or_else(|e| panic!("{what}: {e}"));
            let (ev, es) = assert_solid(&out, volume, area, &what);
            worst = (worst.0.max(ev), worst.1.max(es));
        }
    }
    println!(
        "worst relative errors: volume {:.1e}, area {:.1e}",
        worst.0, worst.1
    );
}

#[test]
fn a_revolution_whose_meridian_does_not_reach_its_axis_is_refused() {
    // A spool: a spline side bulging out between two discs off the axis, from (1, 0) to (1, 3).
    let side = BSpline::new(
        3,
        vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
        [(1.0, 0.0), (2.5, 1.0), (2.5, 2.0), (1.0, 3.0)]
            .map(|(x, y)| Vec3::new(x, y, 0.0))
            .to_vec(),
    )
    .unwrap();
    let f = Frame::WORLD;
    let body = turned(
        &f,
        vec![
            Segment::Line {
                a: Vec2::new(0.0, 0.0),
                b: Vec2::new(1.0, 0.0),
            },
            Segment::Spline {
                curve: side,
                reversed: false,
            },
            Segment::Line {
                a: Vec2::new(1.0, 3.0),
                b: Vec2::new(0.0, 3.0),
            },
            Segment::Line {
                a: Vec2::new(0.0, 3.0),
                b: Vec2::new(0.0, 0.0),
            },
        ],
    );
    let slot = block(
        &Frame {
            origin: Point3::new(1.6, -0.5, 1.0),
            ..Frame::WORLD
        },
        Vec3::new(5.0, 1.0, 1.0),
        "cut",
    )
    .unwrap();
    let cut = difference(&body, &slot).unwrap();
    let faces = of_feature(&cut, "cut");
    let err = delete_faces(&cut, &faces).expect_err("the spool's side cannot be run on");
    let msg = err.to_string();
    assert!(
        msg.contains("meridian does not reach its axis at both ends")
            && msg.contains("cannot be run on exactly past its curve's ends"),
        "{msg}"
    );
}
