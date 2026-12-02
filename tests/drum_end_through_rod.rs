//! A rod threaded by a drum's flat end, the drum carried along a screw about the rod's axis
//! (issue #252). The drum's far end lies far from the axis and nearly slides in its own plane, so
//! the sheets the two halves of its rim sweep cross each other along an orbit of the screw.
//!
//! The volumes are derived from the screw's orbits. A screw rising `c` a radian about the z axis
//! keeps a point's distance `r` from the axis and `ψ = z − c·φ`, `φ` its angle, so it carries each
//! point along the helix `(r, ψ)`, and in the coordinates `(r, ψ, φ)` the volume element is still
//! `r dr dψ dφ`: Pappus's centroid theorem in the screw's coordinates. The drum's section by the
//! cylinder of radius `r`, drawn in `(φ, z)`, is `|z| ≤ g(φ) = √(R² − r² sin² φ)` over the angles
//! where the drum's ends let it be, a helix is a line `z = ψ + c·φ` there, and `g` is concave over
//! those angles (they are within a quarter turn), so each piece of the section is convex.

use std::f64::consts::PI;

use springrep::{
    boolean::difference,
    check,
    math::{Frame, Point3, Vec3},
    measure,
    primitive::cylinder,
    sweep::{Helix, Motion, solid},
    topo::Brep,
};

/// The rod: its radius and length, on the z axis from z = 0.
const ROD_RADIUS: f64 = 5.0;
const ROD_LENGTH: f64 = 20.0;
/// The drum: its radius, and how far out along the x axis its flat end and its far end lie.
const DRUM_RADIUS: f64 = 1.2;
const DRUM_END: f64 = 4.0;
const DRUM_FAR: f64 = 12.0;
/// The screw: how far it rises a turn, and the turns it runs from and to. At −90° the drum lies
/// wholly below the rod (its axis at z = −1.5), at 1350° wholly above it (z = 22.5).
const LEAD: f64 = 6.0;
const FROM: f64 = -0.5 * PI;
const TO: f64 = 7.5 * PI;

/// The screw's rise a radian.
const RISE: f64 = LEAD / (2.0 * PI);

fn screw() -> Motion {
    Motion::Screw {
        screw: Helix {
            origin: Point3::ZERO,
            axis: Vec3::Z,
            rise: RISE,
            sign: 1.0,
        },
        from: FROM,
        to: TO,
    }
}

fn drum() -> Brep {
    let end = Frame::new(Vec3::new(DRUM_END, 0.0, 0.0), Vec3::X, Vec3::Y).unwrap();
    cylinder(&end, DRUM_RADIUS, DRUM_FAR - DRUM_END, "mill").unwrap()
}

/// The nodes and weights of `n`-point Gauss–Legendre quadrature on [−1, 1]: the nodes are the
/// roots of the Legendre polynomial, found by Newton's method from Tricomi's estimates, its values
/// by the three-term recurrence (Davis and Rabinowitz, Methods of Numerical Integration, 2nd ed.,
/// 1984, §2.7).
fn gauss_legendre(n: usize) -> Vec<(f64, f64)> {
    let legendre = |x: f64| {
        let (mut p0, mut p1) = (1.0, x);
        for k in 2..=n {
            let k = k as f64;
            (p0, p1) = (p1, ((2.0 * k - 1.0) * x * p1 - (k - 1.0) * p0) / k);
        }
        // P_n and its derivative.
        (p1, n as f64 * (x * p1 - p0) / (x * x - 1.0))
    };
    (1..=n)
        .map(|i| {
            let mut x = (PI * (i as f64 - 0.25) / (n as f64 + 0.5)).cos();
            for _ in 0..100 {
                let (p, dp) = legendre(x);
                let dx = p / dp;
                x -= dx;
                if dx.abs() < 1e-16 {
                    break;
                }
            }
            let (_, dp) = legendre(x);
            (x, 2.0 / ((1.0 - x * x) * dp * dp))
        })
        .collect()
}

/// `f` integrated over `[a, b]` in `panels` pieces of 20 Gauss–Legendre points.
fn integrate(f: &dyn Fn(f64) -> f64, a: f64, b: f64, panels: usize) -> f64 {
    let rule = gauss_legendre(20);
    let h = (b - a) / panels as f64;
    (0..panels)
        .map(|i| {
            let m = a + (i as f64 + 0.5) * h;
            rule.iter()
                .map(|&(x, w)| w * f(m + 0.5 * h * x))
                .sum::<f64>()
                * 0.5
                * h
        })
        .sum()
}

/// `f`, integrated from `a` to `b` where it rises as `√(x − a)` from `a`: in `s`, `x = a + s²`.
fn integrate_from_root(f: &dyn Fn(f64) -> f64, a: f64, b: f64, panels: usize) -> f64 {
    integrate(&|s| f(a + s * s) * 2.0 * s, 0.0, (b - a).sqrt(), panels)
}

/// The place in `(lo, hi)` where `up` stops holding, holding below it and not above it.
fn bisect(up: &dyn Fn(f64) -> bool, mut lo: f64, mut hi: f64) -> f64 {
    for _ in 0..200 {
        let m = 0.5 * (lo + hi);
        if up(m) {
            lo = m;
        } else {
            hi = m;
        }
    }
    0.5 * (lo + hi)
}

/// Where the concave `f` is greatest over `[lo, hi]`, by golden-section search (Kiefer,
/// "Sequential minimax search for a maximum", Proc. AMS 4, 1953).
fn argmax(f: &dyn Fn(f64) -> f64, mut lo: f64, mut hi: f64) -> f64 {
    let q = 0.5 * (5f64.sqrt() - 1.0);
    for _ in 0..200 {
        let (x1, x2) = (hi - q * (hi - lo), lo + q * (hi - lo));
        if f(x1) < f(x2) {
            lo = x1;
        } else {
            hi = x2;
        }
    }
    0.5 * (lo + hi)
}

/// The greatest value of the concave `f` over `[lo, hi]`.
fn greatest(f: &dyn Fn(f64) -> f64, lo: f64, hi: f64) -> f64 {
    f(argmax(f, lo, hi)).max(f(lo)).max(f(hi))
}

/// Half the height of the drum's section by the cylinder of radius `r`, at angle `p`.
fn half(r: f64, p: f64) -> f64 {
    (DRUM_RADIUS * DRUM_RADIUS - (r * p.sin()).powi(2))
        .max(0.0)
        .sqrt()
}

/// The angles of the piece of the section on the side `φ ≥ 0` where it is in two pieces, past the
/// far end's radius, or of the whole section where it is one. The flat end closes it at
/// `r cos φ = 4`, the far end opens it at `r cos φ = 12`, and the side closes it at `r sin φ = R`.
fn lobe(r: f64) -> (f64, f64) {
    let side = (DRUM_RADIUS / r).min(1.0).asin();
    if r <= DRUM_FAR {
        let e = (DRUM_END / r).acos().min(side);
        (-e, e)
    } else {
        ((DRUM_FAR / r).acos(), side)
    }
}

/// The highest `ψ` on the piece [`lobe`] of the section, and less the lowest.
fn psi_range(r: f64) -> (f64, f64) {
    let (lo, hi) = lobe(r);
    let top = greatest(&|p| half(r, p) - RISE * p, lo, hi);
    let bottom = greatest(&|p| half(r, p) + RISE * p, lo, hi);
    (top, bottom)
}

/// The width in `ψ` the section spans: of the helices that meet the drum at radius `r`. Past the
/// far end's radius the section is two pieces, the one on `φ ≥ 0` turned over onto the other by
/// `(φ, z) ↦ (−φ, −z)`, so their spans in `ψ` are `[−b, t]` and `[−t, b]`.
fn width(r: f64) -> f64 {
    let (t, b) = psi_range(r);
    if r <= DRUM_FAR {
        return t + b;
    }
    let both = (t.min(b) + t.min(b)).max(0.0);
    2.0 * (t + b) - both
}

/// Where a helix `ψ` first meets the piece of the section on `φ ≥ 0` past the far end's radius,
/// if it does: the region is convex, so it lies on the helix's line from there to where it leaves.
fn enters(r: f64, psi: f64) -> Option<f64> {
    let (lo, hi) = lobe(r);
    let inside = |p: f64| half(r, p) - (psi + RISE * p).abs();
    if inside(lo) >= 0.0 {
        return Some(lo);
    }
    let deepest = argmax(&inside, lo, hi);
    (inside(deepest) >= 0.0).then(|| bisect(&|p| inside(p) < 0.0, lo, deepest))
}

/// The radius up to which the section's greatest `ψ` lies on its edge at the flat end, where the
/// slope of `g(φ) + c·φ` is still positive: below it `width` rises as `√(r − 4)`, and there it
/// has a corner.
fn end_parts() -> f64 {
    let slope = |r: f64, p: f64| match half(r, p) {
        0.0 => f64::NEG_INFINITY,
        h => RISE - r * r * p.sin() * p.cos() / h,
    };
    bisect(
        &|r| slope(r, lobe(r).1) >= 0.0,
        DRUM_END * (1.0 + 1e-12),
        DRUM_FAR,
    )
}

/// The radius past which the section's two pieces span apart in `ψ`: no helix meets both.
fn far_parts() -> f64 {
    let rmax = DRUM_FAR.hypot(DRUM_RADIUS);
    bisect(
        &|r| {
            let (t, b) = psi_range(r);
            t.min(b) > 0.0
        },
        DRUM_FAR * (1.0 + 1e-12),
        rmax,
    )
}

/// The volume of the rod the screwed drum cuts away, by quadrature in `panels` pieces a stretch.
/// The drum meets each helix in one stretch, and starts wholly below the rod and ends wholly above
/// it, so of each helix it meets it sweeps all the rod holds, `L/c` of `φ`: the volume is
/// `(L/c)·∫ r·width(r) dr` over the radii from 4 to 5.
fn cut_volume(panels: usize) -> f64 {
    let f = |r: f64| r * width(r);
    let r0 = end_parts();
    let inner = integrate_from_root(&f, DRUM_END, r0, panels);
    let outer = integrate(&f, r0, ROD_RADIUS, panels);
    ROD_LENGTH / RISE * (inner + outer)
}

/// The volume the screwed drum sweeps, by quadrature in `panels` pieces a stretch. The motion turns
/// it through `θ`, so along each helix it meets it sweeps the angles from where it first meets it
/// to `θ` past where it last does, and within the far end's radius those are one stretch of the
/// section. Past it, a helix meeting both pieces is swept across the gap between them too, from
/// where it leaves the one on `φ < 0` to where it enters the one on `φ ≥ 0`, the first where the
/// helix `−ψ` enters that one, turned over. So the volume is `θ·∫ r·width(r) dr` and the drum's
/// own volume, and `∫ r·gap dψ dr` over the helices meeting both pieces.
fn swept_volume(panels: usize) -> f64 {
    let turn = TO - FROM;
    let rmax = DRUM_FAR.hypot(DRUM_RADIUS);
    let (r0, r1) = (end_parts(), far_parts());
    let f = |r: f64| r * width(r);
    let spans = integrate_from_root(&f, DRUM_END, r0, panels)
        + integrate(&f, r0, DRUM_FAR, panels)
        + integrate_from_root(&f, DRUM_FAR, r1, panels)
        + integrate(&f, r1, rmax, panels);
    let gap = |r: f64| {
        let (t, b) = psi_range(r);
        let m = t.min(b);
        let across = |psi: f64| match (enters(r, psi), enters(r, -psi)) {
            (Some(x), Some(y)) => x + y,
            _ => 0.0,
        };
        r * integrate(&across, -m, m, panels)
    };
    let gaps = integrate_from_root(&gap, DRUM_FAR, r1, panels);
    let drum = PI * DRUM_RADIUS * DRUM_RADIUS * (DRUM_FAR - DRUM_END);
    turn * spans + drum + gaps
}

// The quadratures the expected volumes are read from have converged: twice the panels change them
// by rounding alone.
#[test]
fn the_volumes_the_orbits_give_have_converged() {
    let (a, b) = (cut_volume(4), cut_volume(8));
    assert!((a - b).abs() <= 1e-12 * a, "{a} vs {b}");
    assert!(
        a > 0.0 && a < PI * ROD_RADIUS * ROD_RADIUS * ROD_LENGTH,
        "{a}"
    );
    let (a, b) = (swept_volume(4), swept_volume(8));
    assert!((a - b).abs() <= 1e-10 * a, "{a} vs {b}");
}

// The far rim's two halves sweep sheets that cross along an orbit, and part of each lies inside
// what the drum sweeps. The sweep is built, sound, of the volume the orbits give, and cuts from the
// rod what they give. Bounding the overlap twice, it was 0.7% too large.
#[test]
fn a_drum_end_screwed_through_a_rod_cuts_what_its_orbits_give() {
    let swept = solid(&drum(), &screw(), "screw").unwrap();
    let issues = check::check(&swept);
    assert!(issues.is_empty(), "{issues:?}");
    let want = swept_volume(8);
    let got = measure::volume(&swept);
    assert!((got - want).abs() <= 1e-6 * want, "{got} vs {want}");
    let rod = cylinder(&Frame::WORLD, ROD_RADIUS, ROD_LENGTH, "rod").unwrap();
    let cut = difference(&rod, &swept).unwrap();
    let issues = check::check(&cut);
    assert!(issues.is_empty(), "{issues:?}");
    let want = PI * ROD_RADIUS * ROD_RADIUS * ROD_LENGTH - cut_volume(8);
    let got = measure::volume(&cut);
    assert!((got - want).abs() <= 1e-9 * want, "{got} vs {want}");
}
