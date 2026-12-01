//! The cap of a spheroid above a plane square to its axis, edited: its flat face moved out along
//! the axis, and its rim rounded by a rolling ball. The spheroid is a half ellipse turned a whole
//! turn, so its face is a surface of revolution whose meridian, the whole ellipse, crosses the
//! axis: it covers each point twice, once from the half of the meridian the face uses and once
//! from the other half turned half a turn, where the natural normal is the other way, and a point
//! projected onto it without a hint may land on either.
//!
//! The expected volumes and areas are closed forms. Of the spheroid x²/a² + y²/a² + z²/c² ≤ 1,
//! the cap above z = h has volume πa²(2c/3 − h + h³/(3c²)) and stands on a disc of radius
//! a√(1 − h²/c²); the zone of its surface between heights z₀ and z₁ has area
//! 2π(a/c)∫√(c² − κz²)dz with κ = (c² − a²)/c². A solid turned about the axis has volume 2π∮x²/2 dz
//! round its section in the half plane (Green's theorem with Pappus's), and a surface turned
//! about it area 2π∫x ds along its meridian.

// `move_faces` and `offset_faces` take a standard map.
#![allow(clippy::disallowed_types)]

use std::collections::HashMap;
use std::f64::consts::{FRAC_PI_2, PI, TAU};

use springrep::{
    blend::fillet_edges,
    boolean::intersection,
    check,
    edit::{move_faces_by, offset_faces},
    geom::{Curve, Surface},
    math::{Frame, Transform, Vec2, Vec3},
    measure,
    primitive::block,
    profile::{NamedSegment, Profile, ProfileLoop, Segment},
    sweep::revolve,
    topo::{Brep, FaceId},
};

/// The spheroid of equatorial semi-axis `a` and polar semi-axis `c` about `f`'s z axis: the half
/// ellipse x²/a² + z²/c² ≤ 1, x ≥ 0, of `f`'s xz plane turned a whole turn.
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

/// The cap above z = `h`: its volume and area.
fn cap_measures(a: f64, c: f64, h: f64) -> (f64, f64) {
    let volume = PI * a * a * (2.0 * c / 3.0 - h + h * h * h / (3.0 * c * c));
    (
        volume,
        zone(a, c, h, c) + PI * a * a * (1.0 - h * h / (c * c)),
    )
}

/// The cap of the spheroid on `f` above z = `h`, kept by a block.
fn cap(f: &Frame, a: f64, c: f64, h: f64) -> Brep {
    let corner = Frame {
        origin: f.to_world(Vec3::new(-10.0, -10.0, h)),
        ..*f
    };
    let lid = block(&corner, Vec3::new(20.0, 20.0, 20.0), "lid").unwrap();
    intersection(&spheroid(f, a, c), &lid).unwrap()
}

/// The cap's flat face.
fn disc(b: &Brep) -> FaceId {
    b.face_ids()
        .find(|&g| matches!(b.face(g).surface, Surface::Plane(_)))
        .unwrap()
}

/// Spheroids on frames aslant the world's and away from its origin, of the semi-axes given.
fn placements(shapes: &[(f64, f64)]) -> Vec<(Frame, f64, f64)> {
    let mut out = Vec::new();
    for j in 0..4 {
        let j = j as f64;
        let origin = Vec3::new(1.0, -2.0, 0.5) * (0.61 * j);
        let f = Frame::new(origin, Vec3::new(0.1 * j, 0.2, 1.0), Vec3::X).unwrap();
        for &(a, c) in shapes {
            out.push((f, a, c));
        }
    }
    out
}

/// `b` is a valid solid of `volume` and `area` to `rel`; its relative errors.
fn assert_solid(b: &Brep, volume: f64, area: f64, rel: f64, what: &str) -> (f64, f64) {
    let issues = check::check(b);
    assert!(issues.is_empty(), "{what}: {issues:?}");
    let (v, s) = (measure::volume(b), measure::area(b));
    let (ev, es) = ((v - volume).abs() / volume, (s - area).abs() / area);
    assert!(ev <= rel, "{what}: volume {v} vs {volume}");
    assert!(es <= rel, "{what}: area {s} vs {area}");
    (ev, es)
}

#[test]
fn a_spheroid_caps_flat_face_moved_out_along_the_axis_lowers_the_cap() {
    // Moved down by d, by an offset or by a translation, the flat face meets the skin carried on
    // below the old rim: the cap above z = h − d. The new rim's pcurve is followed on the face's
    // own half of the meridian.
    let mut worst = (0.0_f64, 0.0_f64);
    for (f, a, c) in placements(&[(3.0, 2.0), (2.0, 3.0), (2.0, 2.0)]) {
        let (h, d) = (0.5 * c, 0.4);
        let what = format!("a = {a}, c = {c}, origin {:?}", f.origin);
        let b = cap(&f, a, c, h);
        let flat = disc(&b);
        let (volume, area) = cap_measures(a, c, h - d);
        let offset =
            offset_faces(&b, &HashMap::from([(flat, d)])).unwrap_or_else(|e| panic!("{what}: {e}"));
        let moved = move_faces_by(&b, &[flat], &Transform::translation(f.z * -d))
            .unwrap_or_else(|e| panic!("{what}: {e}"));
        for out in [offset, moved] {
            let (ev, es) = assert_solid(&out, volume, area, 1e-9, &what);
            worst = (worst.0.max(ev), worst.1.max(es));
        }
    }
    println!(
        "worst relative errors: volume {:.1e}, area {:.1e}",
        worst.0, worst.1
    );
}

#[test]
fn a_spheroid_caps_rim_rounded_by_a_ball_loses_the_corner_the_ball_leaves() {
    // A ball of radius r inside the cap touches the flat face from above, its centre at height
    // h + r, and the skin from inside, its centre r in along the skin's normal from the point at
    // parametric latitude φ, (a cos φ, c sin φ) in the half plane: φ solves c sin φ − r n_z = h + r,
    // which the test bisects. The corner cut off is the region of the half plane bounded by the
    // flat face, the ellipse and the ball's circle.
    let mut worst = (0.0_f64, 0.0_f64);
    for (f, a, c) in placements(&[(3.0, 2.0), (2.0, 3.0), (2.0, 2.0)]) {
        let (h, r) = (0.5 * c, 0.3);
        let what = format!("a = {a}, c = {c}, origin {:?}", f.origin);
        let b = cap(&f, a, c, h);
        let rim: Vec<_> = b
            .edge_ids()
            .filter(|&e| matches!(b.edge(e).curve, Some(Curve::Circle(_))))
            .collect();
        assert_eq!(rim.len(), 1, "{what}");
        let out = fillet_edges(&b, &rim, r, "round").unwrap_or_else(|e| panic!("{what}: {e}"));
        // The outward normal at latitude φ, and the ball's centre there.
        let normal = |ph: f64| {
            let g = Vec2::new(ph.cos() / a, ph.sin() / c);
            g * (1.0 / g.norm())
        };
        let centre = |ph: f64| Vec2::new(a * ph.cos(), c * ph.sin()) - normal(ph) * r;
        let ph_h = (h / c).asin();
        let (mut lo, mut hi) = (ph_h, FRAC_PI_2);
        for _ in 0..200 {
            let mid = 0.5 * (lo + hi);
            if centre(mid).y < h + r {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        let ph = 0.5 * (lo + hi);
        let k = centre(ph);
        let rho = a * ph_h.cos();
        let n = normal(ph);
        let top = n.y.atan2(n.x);
        // ∮ x²/2 dz anticlockwise round the corner: along the ellipse from the rim up to the
        // contact, then round the circle back down to the flat face (the flat stretch adds none).
        let ellipse = |t: f64| 0.5 * a * a * c * (t.sin() - t.sin().powi(3) / 3.0);
        let circle = |t: f64| {
            0.5 * r
                * (k.x * k.x * t.sin()
                    + 2.0 * k.x * r * (0.5 * t + 0.25 * (2.0 * t).sin())
                    + r * r * (t.sin() - t.sin().powi(3) / 3.0))
        };
        let corner = (ellipse(ph) - ellipse(ph_h)) + (circle(-FRAC_PI_2) - circle(top));
        let (volume, area) = cap_measures(a, c, h);
        let volume = volume - TAU * corner;
        // The disc shrinks to radius k.x, the zone loses its stretch below the contact, and the
        // ball's circle turned about the axis is added: 2π r ∫(k.x + r cos t) dt.
        let swept = TAU * r * (k.x * (top + FRAC_PI_2) + r * (top.sin() + 1.0));
        let area = area - PI * (rho * rho - k.x * k.x) - zone(a, c, h, c * ph.sin()) + swept;
        let (ev, es) = assert_solid(&out, volume, area, 1e-9, &what);
        worst = (worst.0.max(ev), worst.1.max(es));
    }
    println!(
        "worst relative errors: volume {:.1e}, area {:.1e}",
        worst.0, worst.1
    );
}
