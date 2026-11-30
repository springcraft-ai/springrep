//! A spheroid, a half ellipse turned a whole turn about its axis, with the cap above a plane
//! square to its axis taken off by a block, kept by it, and joined to it. The face is a surface of
//! revolution whose meridian, a whole ellipse, crosses the axis, so it covers each of its points
//! twice: once from the half of the meridian the face uses, and once from the other half turned
//! half a turn. The plane meets it in a circle about the axis that crosses the face's seam.
//!
//! The expected volumes and areas are closed forms. Of the spheroid x²/a² + y²/a² + z²/c² ≤ 1, the
//! slice at height z is a disc of radius ρ(z) = a√(1 − z²/c²), so the cap above z = h has volume
//! πa² ∫ₕᶜ (1 − z²/c²) dz = πa² (2c/3 − h + h³/(3c²)). The zone of its surface between heights z₀
//! and z₁ has area 2π ∫ ρ √(1 + ρ′²) dz = 2π (a/c) ∫ √(c² − κz²) dz with κ = (c² − a²)/c²: an
//! arcsine for a prolate spheroid (κ > 0), an inverse hyperbolic sine for an oblate one (κ < 0),
//! and 2πa (z₁ − z₀) for a sphere.

use std::f64::consts::{FRAC_PI_2, PI, TAU};

use springrep::{
    boolean::{difference, intersection, union},
    check,
    math::{Frame, Vec2, Vec3},
    measure,
    primitive::block,
    profile::{NamedSegment, Profile, ProfileLoop, Segment},
    sweep::revolve,
    topo::Brep,
};

/// The spheroid of equatorial semi-axis `a` and polar semi-axis `c` about `f`'s z axis: the half
/// ellipse x²/a² + z²/c² ≤ 1, x ≥ 0, of `f`'s xz plane turned a whole turn.
fn spheroid(f: &Frame, a: f64, c: f64) -> Brep {
    let (major, minor, rotation, start) = if a >= c {
        (a, c, 0.0, -FRAC_PI_2)
    } else {
        // The major axis along the meridian's y (the frame's z), the minor toward its −x: from
        // t = π the arc runs on x ≥ 0 from the bottom pole to the top.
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
    let xz = Frame::new(f.origin, -f.y, f.x).unwrap();
    revolve(&outline, &xz, f.origin, f.z, TAU, "spheroid").unwrap()
}

/// The area of the zone of the spheroid's surface between heights `z0` and `z1`.
fn zone(a: f64, c: f64, z0: f64, z1: f64) -> f64 {
    let kappa = (c * c - a * a) / (c * c);
    let primitive = |z: f64| {
        if kappa > 0.0 {
            // ∫ √(c² − s²) ds for s = √κ z.
            let k = kappa.sqrt();
            let s = k * z;
            (0.5 * s * (c * c - s * s).sqrt() + 0.5 * c * c * (s / c).asin()) / k
        } else if kappa < 0.0 {
            // ∫ √(c² + s²) ds for s = √−κ z.
            let k = (-kappa).sqrt();
            let s = k * z;
            (0.5 * s * (c * c + s * s).sqrt() + 0.5 * c * c * (s / c).asinh()) / k
        } else {
            c * z
        }
    };
    TAU * a / c * (primitive(z1) - primitive(z0))
}

/// The cap of the spheroid above z = h: its volume, the area of its curved zone, and the area of
/// the disc it stands on.
fn cap(a: f64, c: f64, h: f64) -> (f64, f64, f64) {
    let volume = PI * a * a * (2.0 * c / 3.0 - h + h * h * h / (3.0 * c * c));
    let disc = PI * a * a * (1.0 - h * h / (c * c));
    (volume, zone(a, c, h, c), disc)
}

/// The placements tried: the spheroid's frame for `j`, and its semi-axes.
fn placements() -> Vec<(Frame, f64, f64)> {
    let mut out = Vec::new();
    for j in 0..4 {
        let j = j as f64;
        let origin = Vec3::new(1.0, -2.0, 0.5) * (0.61 * j);
        let f = Frame::new(origin, Vec3::new(0.1 * j, 0.2, 1.0), Vec3::X).unwrap();
        for (a, c) in [(3.0, 2.0), (2.0, 3.0)] {
            out.push((f, a, c));
        }
    }
    out
}

/// The 20 mm block on the spheroid's frame from the plane z = `h` up, its sides 10 mm either
/// side of the axis, so it covers the cap above the plane.
fn lid(f: &Frame, h: f64) -> Brep {
    let corner = Frame {
        origin: f.to_world(Vec3::new(-10.0, -10.0, h)),
        ..*f
    };
    block(&corner, Vec3::new(20.0, 20.0, 20.0), "lid").unwrap()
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

#[test]
fn the_zones_of_a_spheroid_make_up_its_area() {
    // The whole surface's closed forms: oblate 2πa² + (πc²/ε) ln((1 + ε)/(1 − ε)) for
    // ε = √(a² − c²)/a, prolate 2πa² (1 + (c/(aε)) asin ε) for ε = √(c² − a²)/c.
    let oblate = {
        let (a, c) = (3.0_f64, 2.0_f64);
        let eps = (a * a - c * c).sqrt() / a;
        2.0 * PI * a * a + PI * c * c / eps * ((1.0 + eps) / (1.0 - eps)).ln()
    };
    let prolate = {
        let (a, c) = (2.0_f64, 3.0_f64);
        let eps = (c * c - a * a).sqrt() / c;
        2.0 * PI * a * a * (1.0 + c / (a * eps) * eps.asin())
    };
    assert!((zone(3.0, 2.0, -2.0, 2.0) - oblate).abs() <= 1e-12 * oblate);
    assert!((zone(2.0, 3.0, -3.0, 3.0) - prolate).abs() <= 1e-12 * prolate);
    assert!((zone(2.0, 2.0, -2.0, 2.0) - 16.0 * PI).abs() <= 1e-12 * 16.0 * PI);
}

#[test]
fn a_block_takes_the_cap_off_a_spheroid_above_a_plane_square_to_its_axis() {
    let mut worst = (0.0_f64, 0.0_f64);
    for (f, a, c) in placements() {
        let h = 0.5 * c;
        let what = format!("a = {a}, c = {c}, origin {:?}", f.origin);
        let (cap_volume, _, disc) = cap(a, c, h);
        let whole = 4.0 * PI * a * a * c / 3.0;
        let out =
            difference(&spheroid(&f, a, c), &lid(&f, h)).unwrap_or_else(|e| panic!("{what}: {e}"));
        let (ev, es) = assert_solid(&out, whole - cap_volume, zone(a, c, -c, h) + disc, &what);
        worst = (worst.0.max(ev), worst.1.max(es));
    }
    println!(
        "worst relative errors: volume {:.1e}, area {:.1e}",
        worst.0, worst.1
    );
}

#[test]
fn a_block_keeps_the_cap_of_a_spheroid_above_a_plane_square_to_its_axis() {
    let mut worst = (0.0_f64, 0.0_f64);
    for (f, a, c) in placements() {
        let h = 0.5 * c;
        let what = format!("a = {a}, c = {c}, origin {:?}", f.origin);
        let (cap_volume, cap_zone, disc) = cap(a, c, h);
        let out = intersection(&spheroid(&f, a, c), &lid(&f, h))
            .unwrap_or_else(|e| panic!("{what}: {e}"));
        let (ev, es) = assert_solid(&out, cap_volume, cap_zone + disc, &what);
        worst = (worst.0.max(ev), worst.1.max(es));
    }
    println!(
        "worst relative errors: volume {:.1e}, area {:.1e}",
        worst.0, worst.1
    );
}

#[test]
fn a_block_joined_to_a_spheroid_over_its_cap_covers_the_cap() {
    let mut worst = (0.0_f64, 0.0_f64);
    for (f, a, c) in placements() {
        let h = 0.5 * c;
        let what = format!("a = {a}, c = {c}, origin {:?}", f.origin);
        let (cap_volume, _, disc) = cap(a, c, h);
        let whole = 4.0 * PI * a * a * c / 3.0;
        let out = union(&spheroid(&f, a, c), &lid(&f, h)).unwrap_or_else(|e| panic!("{what}: {e}"));
        // The block's 8000 mm³ and 2400 mm², less the disc where the spheroid's zone below the
        // plane takes over.
        let (ev, es) = assert_solid(
            &out,
            8000.0 + whole - cap_volume,
            2400.0 - disc + zone(a, c, -c, h),
            &what,
        );
        worst = (worst.0.max(ev), worst.1.max(es));
    }
    println!(
        "worst relative errors: volume {:.1e}, area {:.1e}",
        worst.0, worst.1
    );
}

/// The cap of the spheroid on the side `n` points to of the plane through `p` square to `n`, both
/// in the spheroid's frame: its volume and the area of the ellipse it stands on. The map
/// (x/a, y/a, z/c) takes the spheroid to the unit ball, whose volume it divides by a²c, and the
/// plane to the plane (an, an, cn)·x′ = n·p, at distance d = n·p/|(an, an, cn)| from the centre.
/// The ball's cap beyond it has volume π(1 − d)²(2 + d)/3 and stands on a disc of area π(1 − d²);
/// a flat region of unit normal m maps to area |det M| |M⁻ᵀm| times its own under the map back, M
/// = diag(a, a, c).
fn oblique_cap(a: f64, c: f64, p: Vec3, n: Vec3) -> (f64, f64) {
    let scaled = Vec3::new(a * n.x, a * n.y, c * n.z).norm();
    let d = n.dot(p) / scaled;
    let volume = a * a * c * PI * (1.0 - d) * (1.0 - d) * (2.0 + d) / 3.0;
    let ellipse = PI * (1.0 - d * d) * a * a * c * n.norm() / scaled;
    (volume, ellipse)
}

/// Takes the cap off the spheroid of `f`, `a` and `c` beyond the plane through `p` square to `n`
/// (both in the spheroid's frame) with a block, and keeps it with another, and checks both
/// against [`oblique_cap`]: each volume, and their areas together, which are the spheroid's skin
/// and the ellipse twice. The plane meets the spheroid in an ellipse traced between the two
/// surfaces, not in closed form, so the measures agree to the trace's accuracy, a part in 10⁸ of
/// the spheroid's. The relative errors.
fn cut_aslant(f: &Frame, a: f64, c: f64, p: Vec3, n: Vec3) -> (f64, f64) {
    let what = format!("a = {a}, c = {c}, origin {:?}, p {p:?}, n {n:?}", f.origin);
    let whole = 4.0 * PI * a * a * c / 3.0;
    let s = spheroid(f, a, c);
    let (cap_volume, ellipse) = oblique_cap(a, c, p, n);
    let plane = Frame::new(f.to_world(p), f.dir_to_world(n), f.x).unwrap();
    let corner = Frame {
        origin: plane.to_world(Vec3::new(-10.0, -10.0, 0.0)),
        ..plane
    };
    let lid = block(&corner, Vec3::new(20.0, 20.0, 20.0), "lid").unwrap();
    let rest = difference(&s, &lid).unwrap_or_else(|e| panic!("{what}: {e}"));
    let kept = intersection(&s, &lid).unwrap_or_else(|e| panic!("{what}: {e}"));
    let mut ev: f64 = 0.0;
    for (b, volume) in [(&rest, whole - cap_volume), (&kept, cap_volume)] {
        let issues = check::check(b);
        assert!(issues.is_empty(), "{what}: {issues:?}");
        let v = measure::volume(b);
        // Measured against the whole spheroid: the trace is off the ellipse by a length, which
        // changes a thin cap's volume by that much however small the cap is.
        let e = (v - volume).abs() / whole;
        assert!(e <= 1e-8, "{what}: volume {v} vs {volume}");
        ev = ev.max(e);
    }
    let (area, want) = (
        measure::area(&rest) + measure::area(&kept),
        zone(a, c, -c, c) + 2.0 * ellipse,
    );
    let es = (area - want).abs() / want;
    assert!(es <= 1e-8, "{what}: areas {area} vs {want}");
    (ev, es)
}

#[test]
fn a_block_takes_a_cap_off_a_spheroid_above_a_plane_aslant_its_axis() {
    let mut worst = (0.0_f64, 0.0_f64);
    for (f, a, c) in placements() {
        for (k, tilt) in [0.1, 0.7, 1.5].into_iter().enumerate() {
            let p = Vec3::new(0.2, 0.1, 0.3 * c);
            let n = Vec3::new(tilt, 0.3 * k as f64, 1.0);
            let (ev, es) = cut_aslant(&f, a, c, p, n);
            worst = (worst.0.max(ev), worst.1.max(es));
        }
    }
    println!(
        "worst relative errors: volume {:.1e}, area {:.1e}",
        worst.0, worst.1
    );
}

#[test]
fn a_block_takes_a_cap_holding_a_pole_off_a_spheroid_above_a_plane_aslant_its_axis() {
    // The plane passes a hair below the pole, so the ellipse rounds the axis close beside it.
    let mut worst = (0.0_f64, 0.0_f64);
    for (f, a, c) in placements() {
        for (k, tilt) in [0.4, 1.2, 2.5].into_iter().enumerate() {
            let n = Vec3::new(tilt, 0.3 * k as f64 - 0.3, 1.0);
            let p = Vec3::new(0.0, 0.0, c - 0.01);
            let (ev, es) = cut_aslant(&f, a, c, p, n);
            worst = (worst.0.max(ev), worst.1.max(es));
        }
    }
    println!(
        "worst relative errors: volume {:.1e}, area {:.1e}",
        worst.0, worst.1
    );
}
