//! Sweeps of solids under a motion whose velocity changes over the body: two turns about skew
//! axes, so the body tumbles as it goes round.

use std::f64::consts::PI;

use springrep::{
    boolean::{intersection, union},
    check,
    math::{Frame, Point3, Vec3},
    measure,
    primitive::torus,
    sweep::{Motion, solid},
    topo::Brep,
};

/// A ring of major radius 1 tumbling: turned by `rate` times the angle about the z axis through
/// (2, 0, 0), then by minus the angle about an axis through (0, h·cos λ, h·sin λ) leaning `tilt`
/// off x in the plane at `lean` λ, for the angle from `from` to `to` degrees.
struct Tumble {
    centre: Vec3,
    minor: f64,
    rate: f64,
    lean: f64,
    tilt: f64,
    h: f64,
}

/// A thin ring turning as fast about z as it tumbles about an axis a degree off square to it.
const SQUARE: Tumble = Tumble {
    centre: Vec3::new(2.02, 0.0, 1.0),
    minor: 0.08,
    rate: 1.01,
    lean: 1.0,
    tilt: 89.0,
    h: 0.0,
};

impl Tumble {
    fn motion(&self, from: f64, to: f64) -> Motion {
        let (lean, tilt, h) = (self.lean.to_radians(), self.tilt.to_radians(), self.h);
        let (from, to) = (from.to_radians(), to.to_radians());
        Motion::Then(
            Box::new(Motion::Turn {
                origin: Point3::new(2.0, 0.0, 0.0),
                axis: Vec3::Z,
                from: self.rate * from,
                to: self.rate * to,
            }),
            Box::new(Motion::Turn {
                origin: Point3::new(0.0, h * lean.cos(), h * lean.sin()),
                axis: Vec3::new(tilt.cos(), tilt.sin() * lean.cos(), tilt.sin() * lean.sin()),
                from: -from,
                to: -to,
            }),
        )
    }

    fn ring(&self) -> Brep {
        torus(
            &Frame::WORLD.translated(self.centre),
            1.0,
            self.minor,
            "ring",
        )
        .unwrap()
    }

    /// The ring's volume, 2π²·R·r².
    fn ring_volume(&self) -> f64 {
        2.0 * PI * PI * self.minor * self.minor
    }

    fn sweep(&self, from: f64, to: f64, what: &str) -> Brep {
        let b = solid(&self.ring(), &self.motion(from, to), "tumble").unwrap();
        valid(&b, what);
        b
    }

    /// The sweeps over the two halves of a whole tumble. Each ends, or starts, with the ring where
    /// the halves meet, so their boundaries there are the two sides of the ring's grazing curve,
    /// and the envelopes either side meet along it tangent to each other, as one surface.
    fn halves(&self) -> (Brep, Brep) {
        (
            self.sweep(-180.0, 0.0, "first half"),
            self.sweep(0.0, 180.0, "second half"),
        )
    }
}

fn valid(b: &Brep, what: &str) {
    let issues = check::check(b);
    assert!(issues.is_empty(), "{what}: {issues:?}");
}

// The halves of a thin ring's tumble about nearly square axes. Each ends, or starts, with the ring
// where they meet, and their envelopes continue each other there, tangent along the ring's grazing
// curve; they cross elsewhere at a shallow angle, across the seams of their parameters, and an edge
// of one pierces the other a few hundredths of a micrometre from an edge of the other's. Both hold
// the ring where they meet, so their union holds each and no more than both less the ring; and
// their union and intersection together measure what the halves do, to the fit of their faces,
// each fitted to a tenth of the tolerance.
#[test]
fn halves_of_a_ring_tumbling_about_nearly_square_axes_unite() {
    let (a, b) = SQUARE.halves();
    let u = union(&a, &b).unwrap();
    valid(&u, "union");
    let i = intersection(&a, &b).unwrap();
    valid(&i, "intersection");
    let (va, vb, vu, vi) = (
        measure::volume(&a),
        measure::volume(&b),
        measure::volume(&u),
        measure::volume(&i),
    );
    assert!(
        vu >= va.max(vb) && vu <= va + vb - SQUARE.ring_volume(),
        "{vu} {va} {vb}"
    );
    let books = (vu + vi - va - vb).abs() / (va + vb);
    assert!(books <= 1e-8, "volume off by {books}");
    let (sa, sb, su, si) = (
        measure::area(&a),
        measure::area(&b),
        measure::area(&u),
        measure::area(&i),
    );
    let books = (su + si - sa - sb).abs() / (sa + sb);
    assert!(books <= 1e-8, "area off by {books}");
}
