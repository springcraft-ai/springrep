//! Spheroids that touch other solids, or themselves, without crossing them: along the equator, at
//! a pole, and all over where two spheroids are one surface turned about its axis. Each spheroid
//! is a half ellipse turned a whole turn, so its face is a surface of revolution whose meridian,
//! the whole ellipse, crosses the axis: it covers each point twice, once from the half of the
//! meridian the face uses and once from the other half turned half a turn, where the natural
//! normal is the other way, and a point projected onto it may land on either.
//!
//! The expected volumes and areas are closed forms. The spheroid x²/a² + y²/a² + z²/c² ≤ 1 has
//! volume 4πa²c/3; the zone of its surface between heights z₀ and z₁ has area
//! 2π(a/c)∫√(c² − κz²)dz with κ = (c² − a²)/c², an arcsine for a prolate spheroid (κ > 0), an
//! inverse hyperbolic sine for an oblate one (κ < 0), and 2πa(z₁ − z₀) for a sphere.

use std::f64::consts::{FRAC_PI_2, PI, TAU};

use springrep::{
    boolean::{difference, intersection, union},
    check,
    math::{Frame, Vec2, Vec3},
    measure,
    primitive::{block, cylinder},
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

/// The spheroid's volume.
fn volume(a: f64, c: f64) -> f64 {
    4.0 * PI * a * a * c / 3.0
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

/// The spheroid's whole area.
fn skin(a: f64, c: f64) -> f64 {
    zone(a, c, -c, c)
}

/// Oblate, prolate and round spheroids on frames aslant the world's and away from its origin.
fn placements() -> Vec<(Frame, f64, f64)> {
    let mut out = Vec::new();
    for j in 0..4 {
        let j = j as f64;
        let origin = Vec3::new(1.0, -2.0, 0.5) * (0.61 * j);
        let f = Frame::new(origin, Vec3::new(0.1 * j, 0.2, 1.0), Vec3::X).unwrap();
        for (a, c) in [(3.0, 2.0), (2.0, 3.0), (2.0, 2.0)] {
            out.push((f, a, c));
        }
    }
    out
}

/// `f` moved to the point `l` of its own.
fn at(f: &Frame, l: Vec3) -> Frame {
    Frame {
        origin: f.to_world(l),
        ..*f
    }
}

/// Tracks the worst relative errors of the results checked.
#[derive(Default)]
struct Worst(f64, f64);

impl Worst {
    /// `b` is a valid solid of `volume` and `area`, to a part in 10⁹.
    fn check(&mut self, b: &Brep, volume: f64, area: f64, what: &str) {
        let issues = check::check(b);
        assert!(issues.is_empty(), "{what}: {issues:?}");
        let (v, s) = (measure::volume(b), measure::area(b));
        let (ev, es) = ((v - volume).abs() / volume, (s - area).abs() / area);
        assert!(ev <= 1e-9, "{what}: volume {v} vs {volume}");
        assert!(es <= 1e-9, "{what}: area {s} vs {area}");
        self.0 = self.0.max(ev);
        self.1 = self.1.max(es);
    }

    fn print(&self) {
        println!(
            "worst relative errors: volume {:.1e}, area {:.1e}",
            self.0, self.1
        );
    }
}

#[test]
fn a_cylinder_less_a_spheroid_that_touches_its_wall_round_the_equator_keeps_both_ends() {
    // The cylinder of the spheroid's equatorial radius about its axis, past both poles: what is
    // left touches itself round the equator, an edge four faces use.
    let mut worst = Worst::default();
    for (f, a, c) in placements() {
        let what = format!("a = {a}, c = {c}, origin {:?}", f.origin);
        let h = 2.0 * c + 2.0;
        let tube = cylinder(&at(&f, Vec3::new(0.0, 0.0, -c - 1.0)), a, h, "tube").unwrap();
        let out = difference(&tube, &spheroid(&f, a, c)).unwrap_or_else(|e| panic!("{what}: {e}"));
        worst.check(
            &out,
            PI * a * a * h - volume(a, c),
            TAU * a * a + TAU * a * h + skin(a, c),
            &what,
        );
    }
    worst.print();
}

#[test]
fn a_spheroids_upper_half_joined_to_a_ring_round_its_equator_touches_it_there() {
    // The ring below the equator's plane, its hole the equator: the two share the equator alone,
    // an edge four faces use.
    let mut worst = Worst::default();
    for (f, a, c) in placements() {
        let what = format!("a = {a}, c = {c}, origin {:?}", f.origin);
        let lid = block(
            &at(&f, Vec3::new(-10.0, -10.0, 0.0)),
            Vec3::new(20.0, 20.0, 20.0),
            "lid",
        )
        .unwrap();
        let top = intersection(&spheroid(&f, a, c), &lid).unwrap();
        let ring = difference(
            &cylinder(&at(&f, Vec3::new(0.0, 0.0, -1.0)), a + 2.0, 1.0, "rim").unwrap(),
            &cylinder(&at(&f, Vec3::new(0.0, 0.0, -2.0)), a, 3.0, "hole").unwrap(),
        )
        .unwrap();
        let annulus = PI * ((a + 2.0) * (a + 2.0) - a * a);
        let out = union(&top, &ring).unwrap_or_else(|e| panic!("{what}: {e}"));
        worst.check(
            &out,
            0.5 * volume(a, c) + annulus,
            zone(a, c, 0.0, c) + PI * a * a + 2.0 * annulus + TAU * (a + 2.0) + TAU * a,
            &what,
        );
    }
    worst.print();
}

#[test]
fn spheroids_stacked_pole_to_pole_join_at_the_point_they_touch() {
    let mut worst = Worst::default();
    for (f, a, c) in placements() {
        for (a2, c2) in [(a, c), (1.0, 1.5), (2.5, 1.0)] {
            let what = format!("a = {a}, c = {c} under {a2}, {c2}, origin {:?}", f.origin);
            let upper = spheroid(&at(&f, Vec3::new(0.0, 0.0, c + c2)), a2, c2);
            let out = union(&spheroid(&f, a, c), &upper).unwrap_or_else(|e| panic!("{what}: {e}"));
            worst.check(
                &out,
                volume(a, c) + volume(a2, c2),
                skin(a, c) + skin(a2, c2),
                &what,
            );
        }
    }
    worst.print();
}

#[test]
fn a_spheroid_less_a_smaller_one_touching_it_inside_at_a_pole_keeps_the_cavity() {
    // The inner spheroid's semi-axes are 0.6a and 0.5c, its top pole the outer one's: its radius
    // of curvature there, 0.72a²/c, is less than the outer's a²/c, so it lies inside.
    let mut worst = Worst::default();
    for (f, a, c) in placements() {
        let what = format!("a = {a}, c = {c}, origin {:?}", f.origin);
        let (ia, ic) = (0.6 * a, 0.5 * c);
        let inner = spheroid(&at(&f, Vec3::new(0.0, 0.0, c - ic)), ia, ic);
        let outer = spheroid(&f, a, c);
        let out = difference(&outer, &inner).unwrap_or_else(|e| panic!("{what}: {e}"));
        worst.check(
            &out,
            volume(a, c) - volume(ia, ic),
            skin(a, c) + skin(ia, ic),
            &what,
        );
        let out = union(&outer, &inner).unwrap_or_else(|e| panic!("{what}: {e}"));
        worst.check(&out, volume(a, c), skin(a, c), &what);
    }
    worst.print();
}

/// The spheroid's frame turned about its axis by about a radian: the same spheroid, its seam
/// elsewhere.
fn turned(f: &Frame) -> Frame {
    Frame::new(f.origin, f.z, f.x * 0.54 + f.y * 0.84).unwrap()
}

#[test]
fn a_spheroid_and_itself_turned_about_its_axis_are_one_solid() {
    // One surface in two parametrizations: each face's seam, a meridian through both poles, is cut
    // into the other.
    let mut worst = Worst::default();
    for (f, a, c) in placements() {
        let what = format!("a = {a}, c = {c}, origin {:?}", f.origin);
        let (s, t) = (spheroid(&f, a, c), spheroid(&turned(&f), a, c));
        let joined = union(&s, &t).unwrap_or_else(|e| panic!("{what}: {e}"));
        worst.check(&joined, volume(a, c), skin(a, c), &what);
        let common = intersection(&s, &t).unwrap_or_else(|e| panic!("{what}: {e}"));
        worst.check(&common, volume(a, c), skin(a, c), &what);
    }
    worst.print();
}

#[test]
fn the_halves_of_two_turnings_of_a_spheroid_join_into_one_face() {
    // The upper half of the spheroid and the lower half of it turned about its axis: the discs
    // between them cancel, and the halves of the skin, on one surface facing one way, merge.
    let mut worst = Worst::default();
    for (f, a, c) in placements() {
        let what = format!("a = {a}, c = {c}, origin {:?}", f.origin);
        let lid = block(
            &at(&f, Vec3::new(-10.0, -10.0, 0.0)),
            Vec3::new(20.0, 20.0, 20.0),
            "lid",
        )
        .unwrap();
        let top = intersection(&spheroid(&f, a, c), &lid).unwrap();
        let bottom = difference(&spheroid(&turned(&f), a, c), &lid).unwrap();
        let out = union(&top, &bottom).unwrap_or_else(|e| panic!("{what}: {e}"));
        worst.check(&out, volume(a, c), skin(a, c), &what);
        assert_eq!(out.face_ids().count(), 1, "{what}");
    }
    worst.print();
}
