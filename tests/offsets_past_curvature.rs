//! Faces moved past their radius of curvature, where the moved face would loop over itself: an
//! extrusion's curve and a revolution's meridian are moved along their normals in their own plane,
//! the parallel trimmed where it crosses itself, and the side built from what is left (T. Maekawa,
//! "An overview of offset curves and surfaces", Computer-Aided Design 31, 1999; Farouki and Neff,
//! "Analytic properties of plane offset curves", Computer Aided Geometric Design 7, 1990).
//!
//! Every expected figure is worked out here from the exact parallel `q = p + d·n`, whose derivative
//! is `q′ = p′·(1 − d·k)`, `k` the curvature toward `n`: the trim points by a Newton solve of the
//! test's own, and lengths, areas and volumes by Gauss–Legendre quadrature of `q` between them,
//! each checked against the rule on twice as many panels.

// `move_faces` and `offset_faces` take a standard map.
#![allow(clippy::disallowed_types)]

use std::collections::HashMap;
use std::f64::consts::{FRAC_PI_2, PI, TAU};

use springrep::{
    Error, check, edit,
    geom::Surface,
    math::{Frame, Point3, Vec2, Vec3},
    measure,
    primitive::ellipsoid,
    profile::{NamedSegment, Profile, ProfileLoop, Segment},
    sweep::{extrude, revolve},
    topo::{Brep, FaceId},
};

/// The 8-point Gauss–Legendre rule's nodes and weights on [−1, 1], the positive half.
const GAUSS: [(f64, f64); 4] = [
    (0.183_434_642_495_649_8, 0.362_683_783_378_362),
    (0.525_532_409_916_329, 0.313_706_645_877_887_3),
    (0.796_666_477_413_626_7, 0.222_381_034_453_374_5),
    (0.960_289_856_497_536_3, 0.101_228_536_290_376_3),
];

/// `∫ f` over each range, by the 8-point rule on `panels` even panels of each.
fn rule(f: &dyn Fn(f64) -> f64, ranges: &[(f64, f64)], panels: usize) -> f64 {
    let mut sum = 0.0;
    for &(lo, hi) in ranges {
        let h = (hi - lo) / panels as f64;
        for k in 0..panels {
            let mid = lo + h * (k as f64 + 0.5);
            for &(x, w) in &GAUSS {
                sum += 0.5 * h * w * (f(mid - 0.5 * h * x) + f(mid + 0.5 * h * x));
            }
        }
    }
    sum
}

/// `∫ f` over the ranges on 200 panels each, held to the rule on 400 to rounding.
fn integral(f: &dyn Fn(f64) -> f64, ranges: &[(f64, f64)]) -> f64 {
    let (coarse, fine) = (rule(f, ranges, 200), rule(f, ranges, 400));
    assert!(
        (coarse - fine).abs() <= 1e-13 * fine.abs().max(1.0),
        "the rule has not settled: {coarse} vs {fine}"
    );
    fine
}

/// The ellipse `(cx + a cos t, b sin t)` moved `d` toward its inside, `q(t)` and `q′(t)`: its unit
/// outward normal is `(b cos t, a sin t)/w`, `w = √(b² cos² t + a² sin² t)`, and its curvature
/// `ab/w³`.
fn inner(cx: f64, a: f64, b: f64, d: f64) -> impl Fn(f64) -> (Vec2, Vec2) {
    move |t: f64| {
        let (s, c) = t.sin_cos();
        let w = (b * b * c * c + a * a * s * s).sqrt();
        let p = Vec2::new(cx + a * c, b * s);
        let dp = Vec2::new(-a * s, b * c);
        let n = Vec2::new(b * c, a * s) * (1.0 / w);
        (p - n * d, dp * (1.0 + d * (-a * b / (w * w * w))))
    }
}

/// Where the parallel of [`inner`] crosses the ellipse's long axis `a` (`b < a`), past its least
/// radius of curvature `b²/a`: the `t` in (0, π/2) where `q`'s second coordinate, `sin t·(b −
/// da/w)`, vanishes, so `w = da/b`; bracketed by bisection, then closed by Newton's method.
fn crossing(a: f64, b: f64, d: f64) -> f64 {
    let f = |t: f64| {
        let (s, c) = t.sin_cos();
        let w = (b * b * c * c + a * a * s * s).sqrt();
        let dw = (a * a - b * b) * s * c / w;
        (b - d * a / w, d * a * dw / (w * w))
    };
    let (mut lo, mut hi) = (0.0, FRAC_PI_2);
    assert!(f(lo).0 < 0.0 && f(hi).0 > 0.0, "no crossing to find");
    for _ in 0..30 {
        let mid = 0.5 * (lo + hi);
        if f(mid).0 < 0.0 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let mut t = 0.5 * (lo + hi);
    for _ in 0..8 {
        let (g, dg) = f(t);
        t -= g / dg;
    }
    assert!(f(t).0.abs() <= 1e-14, "Newton's method did not close");
    t
}

/// The parameter ranges of the ellipse's inner parallel at `d` that bound the shrunk region: the
/// whole ellipse within its least radius of curvature, and past it the stretches between the
/// crossings on the long axis, `t* ≤ t ≤ π − t*` and `π + t* ≤ t ≤ 2π − t*`.
fn kept(a: f64, b: f64, d: f64) -> Vec<(f64, f64)> {
    if d <= b * b / a {
        return vec![(0.0, TAU)];
    }
    let t = crossing(a, b, d);
    vec![(t, PI - t), (PI + t, TAU - t)]
}

/// The area the inner parallel of the ellipse `a × b` at `d` bounds, trimmed, and its length.
fn shrunk_ellipse(a: f64, b: f64, d: f64) -> (f64, f64) {
    let q = inner(0.0, a, b, d);
    let ranges = kept(a, b, d);
    let area = integral(
        &|t| {
            let (p, dp) = q(t);
            0.5 * p.cross(dp)
        },
        &ranges,
    );
    let length = integral(&|t| q(t).1.norm(), &ranges);
    (area, length)
}

/// The relative difference of `got` from `want`, printed with what it measures.
fn relative(what: &str, got: f64, want: f64) -> f64 {
    let e = (got - want).abs() / want.abs();
    eprintln!("measured {what}: {got} vs {want}, relative error {e:.2e}");
    e
}

/// Checks `b` is valid with volume and area within `bound` of the figures given, relatively.
fn assert_solid(what: &str, b: &Brep, volume: f64, area: f64, bound: f64) {
    let issues = check::check(b);
    assert!(issues.is_empty(), "{what}: {issues:?}");
    let v = relative(&format!("{what} volume"), measure::volume(b), volume);
    let s = relative(&format!("{what} area"), measure::area(b), area);
    assert!(v <= bound, "{what}: volume off by {v:.2e}");
    assert!(s <= bound, "{what}: area off by {s:.2e}");
}

/// The fitted sides lie within a tenth of the tolerance, 1e-8 mm, of the exact parallel: the
/// measures of parts a few millimetres across are held to a part in 10⁷ of themselves.
const FIT: f64 = 1e-7;

/// The ellipse x²/a² + y²/b² ≤ 1 of `frame`'s xy plane, its major axis turned `rotation` from x,
/// drawn in two halves and extruded `h` along the frame's z.
fn elliptic_cylinder(a: f64, b: f64, rotation: f64, h: f64, frame: &Frame) -> Brep {
    let half = |start: f64| {
        NamedSegment::new(
            Segment::Ellipse {
                center: Vec2::ZERO,
                rotation,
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
    extrude(&outline, frame, h, "drum").unwrap()
}

fn faces_on(b: &Brep, pick: impl Fn(&Surface) -> bool) -> Vec<FaceId> {
    b.face_ids().filter(|&f| pick(&b.face(f).surface)).collect()
}

fn extrusions(b: &Brep) -> Vec<FaceId> {
    faces_on(b, |s| matches!(s, Surface::Extrusion(_)))
}

/// An elliptic cylinder's measures shrunk by `d` every way the kernel moves faces in: shrunk
/// whole (`edit::offset`), every face moved in (`offset_faces`), and its side alone thickened
/// inward (`thicken`), the wall between the side and its trimmed parallel.
fn check_shrunk_every_way(c: &Brep, a: f64, b: f64, h: f64, d: f64) {
    let (section, rim) = shrunk_ellipse(a, b, d);
    let outer = integral(
        &|t| Vec2::new(a * t.sin(), b * t.cos()).norm(),
        &[(0.0, TAU)],
    );
    let tall = h - 2.0 * d;
    let (volume, area) = (section * tall, 2.0 * section + rim * tall);
    let shrunk = edit::offset(c, -d, "shrunk").unwrap();
    assert_solid(&format!("shrunk by {d}"), &shrunk, volume, area, FIT);
    let every: HashMap<FaceId, f64> = c.face_ids().map(|f| (f, -d)).collect();
    let moved = edit::offset_faces(c, &every).unwrap();
    assert_solid(
        &format!("every face moved {d} in"),
        &moved,
        volume,
        area,
        FIT,
    );
    let wall = edit::thicken(c, &extrusions(c), -d).unwrap();
    let volume = PI * a * b * h - section * h;
    let area = (outer + rim) * h + 2.0 * (PI * a * b - section);
    assert_solid(&format!("side thickened {d} in"), &wall, volume, area, FIT);
}

#[test]
fn an_elliptic_cylinder_shrunk_past_its_bend_meets_itself_in_sharp_edges_every_way() {
    // The ellipse 5 × 3 has its least radius of curvature b²/a = 1.8 at the ends of its long axis.
    // Shrunk by 2.5 or 2.0 the side's parallel loops there in a swallowtail, trimmed where it
    // crosses the long axis: the side meets itself in a sharp vertical edge at each end, from
    // z = d to z = 10 − d. Shrunk by 1.5 nothing folds.
    let c = elliptic_cylinder(5.0, 3.0, 0.0, 10.0, &Frame::WORLD);
    for d in [2.5, 2.0, 1.5] {
        check_shrunk_every_way(&c, 5.0, 3.0, 10.0, d);
    }
}

#[test]
fn an_elliptic_sheet_drawn_in_two_halves_is_thickened_past_its_bend_as_one() {
    // The side of the elliptic cylinder 5 × 3, two half faces, copied as a sheet and thickened 2.5
    // behind it, inward: each half's parallel is cut away at its ends, where the swallowtails at
    // the ends of the long axis sit, so the halves take one slab, the whole ellipse's, trimmed
    // where its parallel crosses the long axis. The wall is the solid's side thickened inward,
    // with either kind of corner (the sheet has no crease to round).
    let (a, b, h, d) = (5.0, 3.0, 10.0, 2.5);
    let c = elliptic_cylinder(a, b, 0.0, h, &Frame::WORLD);
    let side = springrep::sheet::from_faces(&c, &extrusions(&c)).unwrap();
    assert_eq!(side.face_count(), 2);
    let (section, rim) = shrunk_ellipse(a, b, d);
    let outer = integral(
        &|t| Vec2::new(a * t.sin(), b * t.cos()).norm(),
        &[(0.0, TAU)],
    );
    let volume = PI * a * b * h - section * h;
    let area = (outer + rim) * h + 2.0 * (PI * a * b - section);
    for corners in [
        springrep::sheet::Corners::Rounded,
        springrep::sheet::Corners::Sharp,
    ] {
        let started = std::time::Instant::now();
        let wall = springrep::sheet::thicken(&side, 0.0, d, corners, "wall").unwrap();
        eprintln!(
            "measured sheet thickened {corners:?} in {:?}",
            started.elapsed()
        );
        let what = format!("sheet thickened {d} behind, {corners:?}");
        assert_solid(&what, &wall, volume, area, FIT);
    }
}

#[test]
fn an_elliptic_cylinder_lying_the_other_way_in_a_turned_frame_is_shrunk_the_same() {
    // The ellipse with its long axis along the sketch's y, drawn as an ellipse of major axis 5 turned
    // a quarter turn, on a frame turned and moved off every axis.
    let frame = Frame::new(
        Point3::new(1.0, -2.0, 3.0),
        Vec3::new(1.0, 2.0, 2.0),
        Vec3::new(2.0, -1.0, 0.0),
    )
    .unwrap();
    let c = elliptic_cylinder(5.0, 3.0, FRAC_PI_2, 10.0, &frame);
    check_shrunk_every_way(&c, 5.0, 3.0, 10.0, 2.5);
}

fn line(a: [f64; 2], b: [f64; 2]) -> Segment {
    Segment::Line {
        a: Vec2::new(a[0], a[1]),
        b: Vec2::new(b[0], b[1]),
    }
}

/// The solid of revolution whose meridian, in the half plane (ρ, h), runs from the axis along
/// h = −b to ρ = r, round the half ellipse (r + a cos t, b sin t), −π/2 ≤ t ≤ π/2, and back along
/// h = b: a puck whose rim is an elliptic bead, its least radius of curvature b²/a at its waist.
fn puck(r: f64, a: f64, b: f64) -> Brep {
    turned_puck(r, a, b, TAU)
}

/// [`puck`] turned `turn` about its axis from its sketch plane.
fn turned_puck(r: f64, a: f64, b: f64, turn: f64) -> Brep {
    let segments = vec![
        NamedSegment::new(line([0.0, -b], [r, -b]), "bottom"),
        NamedSegment::new(
            Segment::Ellipse {
                center: Vec2::new(r, 0.0),
                rotation: 0.0,
                major: a,
                minor: b,
                start: -FRAC_PI_2,
                sweep: PI,
            },
            "rim",
        ),
        NamedSegment::new(line([r, b], [0.0, b]), "top"),
        NamedSegment::new(line([0.0, b], [0.0, -b]), "axis"),
    ];
    let outline = Profile {
        loops: vec![ProfileLoop { segments }],
    };
    revolve(&outline, &Frame::WORLD, Point3::ZERO, Vec3::Y, turn, "puck").unwrap()
}

/// The solid turned from the meridian region whose curved boundary is the inner parallel at `d` of
/// the half ellipse (r + a cos t, b sin t), trimmed where it crosses the waist h = 0, and whose
/// other boundaries are horizontal or on the axis: its volume π∮ρ² dh (Pappus, by Green's
/// theorem; the horizontal and axial sides add nothing) and the area the curve turns, 2π∫ρ|q′|.
fn turned_inner(r: f64, a: f64, b: f64, d: f64) -> (f64, f64) {
    let q = inner(r, a, b, d);
    let ranges = if d <= b * b / a {
        vec![(-FRAC_PI_2, FRAC_PI_2)]
    } else {
        let t = crossing(a, b, d);
        vec![(-FRAC_PI_2, -t), (t, FRAC_PI_2)]
    };
    let volume = integral(
        &|t| {
            let (p, dp) = q(t);
            PI * p.x * p.x * dp.y
        },
        &ranges,
    );
    let area = integral(
        &|t| {
            let (p, dp) = q(t);
            TAU * p.x * dp.norm()
        },
        &ranges,
    );
    (volume, area)
}

#[test]
fn a_puck_with_an_elliptic_bead_shrunk_past_its_bend_turns_a_sharp_waist() {
    // The bead 5 × 3 about ρ = 4 has its least radius of curvature 1.8 at its waist. Shrunk by 2.5
    // its meridian's parallel loops there, trimmed where it crosses the waist: a sharp ridge round
    // the shrunk puck. The flat ends move in to h = ±0.5 and keep a disk of radius 4 each.
    let p = puck(4.0, 5.0, 3.0);
    for d in [2.5, 1.5] {
        let (volume, side) = turned_inner(4.0, 5.0, 3.0, d);
        let shrunk = edit::offset(&p, -d, "shrunk").unwrap();
        let area = side + 2.0 * PI * 16.0;
        assert_solid(&format!("puck shrunk by {d}"), &shrunk, volume, area, FIT);
    }
}

/// The measures of [`turned_puck`] turned `alpha`, at most a half turn, shrunk by `d`: the points
/// of the whole puck shrunk (its meridian region `M′` of [`turned_inner`], turned) at least `d`
/// from each end's half plane. A point at `(ρ, h)` and angle `φ` from the first end lies `ρ sin φ`
/// from it and `ρ sin(α − φ)` from the other, its foot inside each end's meridian region, so the
/// part kept at radius `ρ` is the arc `ρ(α − 2 asin(d/ρ))`, from `ρ₀ = d / sin(α/2)` out.
/// Integrated over `ρ` that is `F(ρ) = [α s²/2 − s² asin(d/s) − d √(s² − d²)]` from `ρ₀` to `ρ`,
/// and by Green's theorem the volume is `∮ F dh` round `M′`, whose flat ends and axis add nothing;
/// the area the rim's parallel turns is `∫ ρ(α − 2 asin(d/ρ)) |q′|`, each flat end's `F(r)`, and
/// each end's face, the points `d` from its half plane and farther from the other's, lies at
/// `t = ρ cos φ` from `t₀ = d cot(α/2)` to `√(ρ² − d²)`, of area `∮ (√(ρ² − d²) − t₀) dh`.
fn shrunk_turned_puck(r: f64, a: f64, b: f64, d: f64, alpha: f64) -> (f64, f64) {
    let q = inner(r, a, b, d);
    let ranges = if d <= b * b / a {
        vec![(-FRAC_PI_2, FRAC_PI_2)]
    } else {
        let t = crossing(a, b, d);
        vec![(-FRAC_PI_2, -t), (t, FRAC_PI_2)]
    };
    let rho0 = d / (0.5 * alpha).sin();
    let t0 = d / (0.5 * alpha).tan();
    let big_f = |rho: f64| {
        let at = |s: f64| 0.5 * alpha * s * s - s * s * (d / s).asin() - d * (s * s - d * d).sqrt();
        at(rho) - at(rho0)
    };
    // The rim's parallel runs no nearer the axis than the flat ends' rims, at r, past ρ₀.
    assert!(r > rho0);
    let volume = integral(
        &|t| {
            let (p, dp) = q(t);
            assert!(p.x >= r - 1e-12);
            big_f(p.x) * dp.y
        },
        &ranges,
    );
    let rim = integral(
        &|t| {
            let (p, dp) = q(t);
            p.x * (alpha - 2.0 * (d / p.x).asin()) * dp.norm()
        },
        &ranges,
    );
    let ends = integral(
        &|t| {
            let (p, dp) = q(t);
            ((p.x * p.x - d * d).sqrt() - t0) * dp.y
        },
        &ranges,
    );
    (volume, rim + 2.0 * big_f(r) + 2.0 * ends)
}

#[test]
fn a_puck_turned_part_of_a_turn_shrunk_past_its_bend_keeps_clear_of_its_ends() {
    // The puck of the test above turned a half and a quarter turn: its rim's slab is the bead's
    // trimmed meridian region turned between the two ends' half planes, and the shrunk part keeps
    // `d` from each end as well.
    let (r, a, b, d) = (4.0, 5.0, 3.0, 2.5);
    for alpha in [PI, FRAC_PI_2] {
        let part = turned_puck(r, a, b, alpha);
        let (volume, area) = shrunk_turned_puck(r, a, b, d, alpha);
        let start = std::time::Instant::now();
        let shrunk = edit::offset(&part, -d, "shrunk").unwrap();
        eprintln!(
            "measured puck turned {alpha} shrunk in {:?}",
            start.elapsed()
        );
        let what = format!("puck turned {alpha} shrunk by {d}");
        assert_solid(&what, &shrunk, volume, area, FIT);
    }
}

/// A clamped cubic B-spline's point and first two derivatives at `t`, by de Boor's algorithm on
/// its control polygon and on its derivatives' polygons, `p(Pᵢ₊₁ − Pᵢ)/(uᵢ₊ₚ₊₁ − uᵢ₊₁)` (C. de
/// Boor, A Practical Guide to Splines, 1978, ch. X).
fn spline_at(ctrl: &[Vec2], knots: &[f64], t: f64) -> (Vec2, Vec2, Vec2) {
    fn de_boor(ctrl: &[Vec2], knots: &[f64], p: usize, t: f64) -> Vec2 {
        // The span u_k ≤ t < u_{k+1} inside the domain, the last one at its end.
        let n = ctrl.len();
        let k = (p..n).rev().find(|&k| knots[k] <= t).unwrap_or(p);
        let mut d: Vec<Vec2> = (0..=p).map(|j| ctrl[j + k - p]).collect();
        for r in 1..=p {
            for j in (r..=p).rev() {
                let lo = knots[j + k - p];
                let a = (t - lo) / (knots[j + 1 + k - r] - lo);
                d[j] = d[j - 1] * (1.0 - a) + d[j] * a;
            }
        }
        d[p]
    }
    let derived = |ctrl: &[Vec2], knots: &[f64], p: usize| -> Vec<Vec2> {
        (0..ctrl.len() - 1)
            .map(|i| (ctrl[i + 1] - ctrl[i]) * (p as f64 / (knots[i + p + 1] - knots[i + 1])))
            .collect()
    };
    let first = derived(ctrl, knots, 3);
    let second = derived(&first, &knots[1..knots.len() - 1], 2);
    (
        de_boor(ctrl, knots, 3, t),
        de_boor(&first, &knots[1..knots.len() - 1], 2, t),
        de_boor(&second, &knots[2..knots.len() - 2], 1, t),
    )
}

#[test]
fn a_spline_bead_cut_across_its_top_is_shrunk_past_its_bend() {
    // A puck whose rim is a clamped cubic B-spline bead, its least radius of curvature 1.63 at its
    // waist h = 0, its top cut off at h = 2.6: the rim is a face on part of its spline meridian.
    // Shrunk by 2 the bead's parallel is trimmed where it crosses the waist, and runs up to where
    // it crosses the cut's own parallel h = 0.6; the bottom is the base's parallel h = −1, which
    // the bead's meets tangentially at ρ = 4.
    let ctrl = [
        Vec2::new(4.0, -3.0),
        Vec2::new(7.0, -3.0),
        Vec2::new(9.5, -1.2),
        Vec2::new(9.5, 1.2),
        Vec2::new(7.0, 3.0),
        Vec2::new(4.0, 3.0),
    ];
    let knots = [0.0, 0.0, 0.0, 0.0, 1.0, 2.0, 3.0, 3.0, 3.0, 3.0];
    let spline = springrep::geom::BSpline::new(
        3,
        knots.to_vec(),
        ctrl.iter().map(|p| Vec3::new(p.x, p.y, 0.0)).collect(),
    )
    .unwrap();
    let segments = vec![
        NamedSegment::new(line([0.0, -3.0], [4.0, -3.0]), "bottom"),
        NamedSegment::new(
            Segment::Spline {
                curve: spline,
                reversed: false,
            },
            "rim",
        ),
        NamedSegment::new(line([4.0, 3.0], [0.0, 3.0]), "top"),
        NamedSegment::new(line([0.0, 3.0], [0.0, -3.0]), "axis"),
    ];
    let outline = Profile {
        loops: vec![ProfileLoop { segments }],
    };
    let whole = revolve(&outline, &Frame::WORLD, Point3::ZERO, Vec3::Y, TAU, "bead").unwrap();
    let (cut, d) = (2.6, 2.0);
    let above = springrep::primitive::block(
        &Frame::new(Point3::new(-20.0, cut, 20.0), Vec3::Y, Vec3::X).unwrap(),
        Vec3::new(40.0, 40.0, 5.0),
        "cap",
    )
    .unwrap();
    let part = springrep::boolean::difference(&whole, &above).unwrap();
    // The bead runs counter-clockwise round the meridian region; its parallel inside is
    // `p + d·n`, `n` its unit left normal, and `q′ = p′·(1 − d·k)`.
    let q = |t: f64| {
        let (p, dp, ddp) = spline_at(&ctrl, &knots, t);
        let n = dp.perp() * (1.0 / dp.norm());
        let k = n.dot(ddp) / dp.dot(dp);
        (p + n * d, dp * (1.0 - d * k))
    };
    // Where the parallel's h is `h`, by bisection on [lo, hi] closed by Newton's method.
    let at_height = |h: f64, (mut lo, mut hi): (f64, f64)| {
        let up = q(lo).0.y < h;
        assert!(up != (q(hi).0.y < h), "no height {h} to find");
        for _ in 0..40 {
            let mid = 0.5 * (lo + hi);
            if (q(mid).0.y < h) == up {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        let mut t = 0.5 * (lo + hi);
        for _ in 0..8 {
            let (p, dp) = q(t);
            t -= (p.y - h) / dp.y;
        }
        assert!((q(t).0.y - h).abs() <= 1e-13);
        t
    };
    // The spline is symmetric across h = 0 under t ↦ 3 − t, so the parallel's two runs either side
    // of the waist cross on it: below the waist the run that rises to h = 0 before t = 1.5, where
    // the parallel turns back (its cusps lie either side of the waist, past t = 1.1).
    let waist = at_height(0.0, (1.0, 1.4));
    let top = at_height(cut - d, (2.0, 3.0));
    let ranges = [(0.0, 1.0), (1.0, waist), (3.0 - waist, 2.0), (2.0, top)];
    let volume = integral(
        &|t| {
            let (p, dp) = q(t);
            PI * p.x * p.x * dp.y
        },
        &ranges,
    );
    let rho_top = q(top).0.x;
    let area = integral(
        &|t| {
            let (p, dp) = q(t);
            TAU * p.x * dp.norm()
        },
        &ranges,
    ) + PI * 16.0
        + PI * rho_top * rho_top;
    let shrunk = edit::offset(&part, -d, "shrunk").unwrap();
    assert_solid("spline bead shrunk by 2", &shrunk, volume, area, FIT);
}

#[test]
fn an_oblate_spheroid_shrunk_past_its_bend_turns_a_sharp_waist() {
    // The half ellipse 5 × 3 turned about its short axis: its least radius of curvature, 1.8, is
    // round its equator. Shrunk by 2.5 the meridian's parallel is trimmed where it crosses the
    // equator, and runs from pole to pole: a lens with a sharp rim.
    let arc = Segment::Ellipse {
        center: Vec2::ZERO,
        rotation: 0.0,
        major: 5.0,
        minor: 3.0,
        start: -FRAC_PI_2,
        sweep: PI,
    };
    let outline = Profile {
        loops: vec![ProfileLoop {
            segments: vec![
                NamedSegment::new(arc, "skin"),
                NamedSegment::new(line([0.0, 3.0], [0.0, -3.0]), "axis"),
            ],
        }],
    };
    let xz = Frame::new(Point3::ZERO, -Vec3::Y, Vec3::X).unwrap();
    let spheroid = revolve(&outline, &xz, Point3::ZERO, Vec3::Z, TAU, "spheroid").unwrap();
    let (volume, area) = turned_inner(0.0, 5.0, 3.0, 2.5);
    let shrunk = edit::offset(&spheroid, -2.5, "shrunk").unwrap();
    assert_solid("spheroid shrunk by 2.5", &shrunk, volume, area, FIT);
}

#[test]
fn a_free_form_face_moved_past_its_bend_is_still_refused() {
    // An ellipsoid 5 × 4 × 3 is one rational B-spline face, its least radius of curvature
    // 3²/5 = 1.8; its offset is no plane curve moved in its plane, and past that it stays refused.
    let e = ellipsoid(&Frame::WORLD, Vec3::new(5.0, 4.0, 3.0), "egg").unwrap();
    let out = edit::offset(&e, -2.5, "shrunk");
    assert!(
        matches!(&out, Err(Error::Unsupported(why))
            if why.contains("offsetting a face past its radius of curvature")),
        "{:?}",
        out.map(|b| b.face_count())
    );
}

/// The peanut's control polygon: two lobes about x = ±5 joined by a neck through (0, ±0.8).
const PEANUT: [(f64, f64); 12] = [
    (10.0, 0.0),
    (9.0, 4.0),
    (5.0, 5.0),
    (0.0, 0.8),
    (-5.0, 5.0),
    (-9.0, 4.0),
    (-10.0, 0.0),
    (-9.0, -4.0),
    (-5.0, -5.0),
    (0.0, -0.8),
    (5.0, -5.0),
    (9.0, -4.0),
];

/// The closed uniform cubic B-spline on [`PEANUT`], its point and first two derivatives: on the
/// span `j ≤ u < j + 1` the blend of control points `j … j + 3` by the uniform cubic B-spline
/// basis `(1 − s)³/6, (3s³ − 6s² + 4)/6, (−3s³ + 3s² + 3s + 1)/6, s³/6`, `s = u − j` (de Boor
/// 1978, ch. IX), its derivatives the basis's.
fn peanut_at(u: f64) -> (Vec2, Vec2, Vec2) {
    let n = PEANUT.len() as i64;
    let j = u.floor();
    let s = u - j;
    let basis = [
        (1.0 - s).powi(3) / 6.0,
        (3.0 * s.powi(3) - 6.0 * s * s + 4.0) / 6.0,
        (-3.0 * s.powi(3) + 3.0 * s * s + 3.0 * s + 1.0) / 6.0,
        s.powi(3) / 6.0,
    ];
    let first = [
        -(1.0 - s).powi(2) / 2.0,
        (9.0 * s * s - 12.0 * s) / 6.0,
        (-9.0 * s * s + 6.0 * s + 3.0) / 6.0,
        s * s / 2.0,
    ];
    let second = [1.0 - s, 3.0 * s - 2.0, 1.0 - 3.0 * s, s];
    let blend = |w: [f64; 4]| {
        (0..4).fold(Vec2::ZERO, |acc, i| {
            let (x, y) = PEANUT[(j as i64 + i as i64).rem_euclid(n) as usize];
            acc + Vec2::new(x, y) * w[i]
        })
    };
    (blend(basis), blend(first), blend(second))
}

#[test]
fn a_peanut_shrunk_through_its_neck_parts_in_two_with_sharp_edges() {
    // The neck is 4.4 across at its narrowest, the lobes' least radius of curvature 2.9: shrunk by
    // 2.5 the parallels of the neck's two sides cross each other, not themselves, and the shrunk
    // prism is two lobes, each meeting itself in a sharp vertical edge on the long axis.
    let ctrl: Vec<Point3> = PEANUT
        .iter()
        .map(|&(x, y)| Point3::new(x, y, 0.0))
        .collect();
    let spline = springrep::geom::BSpline::periodic_uniform(3, &ctrl).unwrap();
    let outline = Profile {
        loops: vec![ProfileLoop {
            segments: vec![NamedSegment::new(
                Segment::Spline {
                    curve: spline,
                    reversed: false,
                },
                "side",
            )],
        }],
    };
    let (h, d) = (10.0, 2.5);
    let peanut = extrude(&outline, &Frame::WORLD, h, "peanut").unwrap();
    // The spline runs counter-clockwise; its parallel inside is `q = p + d·n`, `n` its unit left
    // normal, and `q′ = p′·(1 − d·k)`.
    let q = |u: f64| {
        let (p, dp, ddp) = peanut_at(u);
        let n = dp.perp() * (1.0 / dp.norm());
        let k = n.dot(ddp) / dp.dot(dp);
        (p + n * d, dp * (1.0 - d * k))
    };
    // The parallel of the neck's upper side crosses the long axis at u₁ between 1 and 2 (the
    // neck's middle is u = 2); the spline is symmetric across the long axis under u ↦ −2 − u, so
    // the right lobe's parallel runs from −2 − u₁ to u₁ and closes there.
    let (mut lo, mut hi) = (1.0, 2.0);
    assert!(q(lo).0.y > 0.0 && q(hi).0.y < 0.0);
    for _ in 0..30 {
        let mid = 0.5 * (lo + hi);
        if q(mid).0.y > 0.0 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let mut u1 = 0.5 * (lo + hi);
    for _ in 0..8 {
        let (p, dp) = q(u1);
        u1 -= p.y / dp.y;
    }
    assert!(q(u1).0.y.abs() <= 1e-13 && q(-2.0 - u1).0.dist(q(u1).0) <= 1e-12);
    // Cut at the knots, where the curvature, so `q′`, has a kink.
    let mut cuts = vec![-2.0 - u1];
    cuts.extend((-3..=1).map(f64::from));
    cuts.push(u1);
    let lobe: Vec<(f64, f64)> = cuts.windows(2).map(|w| (w[0], w[1])).collect();
    let area = integral(
        &|u| {
            let (p, dp) = q(u);
            0.5 * p.cross(dp)
        },
        &lobe,
    );
    let length = integral(&|u| q(u).1.norm(), &lobe);
    let tall = h - 2.0 * d;
    let (volume, skin) = (2.0 * area * tall, 2.0 * (2.0 * area + length * tall));
    let shrunk = edit::offset(&peanut, -d, "shrunk").unwrap();
    assert_eq!(shrunk.solid_ids().count(), 2, "two lobes");
    assert_solid("peanut shrunk by 2.5", &shrunk, volume, skin, FIT);
}

/// The solid turned from a cylinder of radius 6 and length 12 round which runs a groove: its
/// meridian's side drops at h = 4.5 into the half ellipse (6 + 3 cos t, 6 + 1.5 sin t),
/// π/2 ≤ t ≤ 3π/2, 3 deep and 3 wide, whose least radius of curvature, 0.75, is at its bottom.
fn grooved() -> Brep {
    let segments = vec![
        NamedSegment::new(line([0.0, 0.0], [6.0, 0.0]), "bottom"),
        NamedSegment::new(line([6.0, 0.0], [6.0, 4.5]), "low"),
        NamedSegment::new(
            Segment::Ellipse {
                center: Vec2::new(6.0, 6.0),
                rotation: 0.0,
                major: 3.0,
                minor: 1.5,
                start: -FRAC_PI_2,
                sweep: -PI,
            },
            "groove",
        ),
        NamedSegment::new(line([6.0, 7.5], [6.0, 12.0]), "high"),
        NamedSegment::new(line([6.0, 12.0], [0.0, 12.0]), "top"),
        NamedSegment::new(line([0.0, 12.0], [0.0, 0.0]), "axis"),
    ];
    let outline = Profile {
        loops: vec![ProfileLoop { segments }],
    };
    revolve(
        &outline,
        &Frame::WORLD,
        Point3::ZERO,
        Vec3::Y,
        TAU,
        "grooved",
    )
    .unwrap()
}

#[test]
fn a_groove_grown_past_its_bend_fills_to_a_sharp_crease() {
    // Grown by 1.2, past the groove's radius 0.75 at its bottom, the groove's parallel loops there
    // and is trimmed where it crosses h = 6: the grown groove ends in a crease. Grown by 0.5
    // nothing folds, and the faces are moved and rounded. The rest is the part grown: each end out by d, the side out to radius 6 + d,
    // and the four corners (two at the ends, two at the groove's mouth) rounded at d. A point's
    // distance from a solid of revolution is its distance in its own half plane, so the grown part
    // is the grown meridian region turned (its mirror across the axis lies 12 away).
    let part = grooved();
    for d in [1.2, 0.5] {
        // The grown meridian region's boundary counter-clockwise in (ρ, h), off the axis: each
        // piece's π∫ρ² dh and 2π∫ρ ds.
        let (mut volume, mut area) = (0.0, 0.0);
        let mut add = |f: &dyn Fn(f64) -> (Vec2, Vec2), ranges: &[(f64, f64)]| {
            volume += integral(
                &|t| {
                    let (p, dp) = f(t);
                    PI * p.x * p.x * dp.y
                },
                ranges,
            );
            area += integral(
                &|t| {
                    let (p, dp) = f(t);
                    TAU * p.x * dp.norm()
                },
                ranges,
            );
        };
        let arc = |c: Vec2| {
            move |s: f64| {
                let (sn, cs) = s.sin_cos();
                (c + Vec2::new(cs, sn) * d, Vec2::new(-sn, cs) * d)
            }
        };
        let segment = |a: Vec2, b: Vec2| move |s: f64| (a + (b - a) * s, b - a);
        let v = Vec2::new;
        add(&segment(v(0.0, -d), v(6.0, -d)), &[(0.0, 1.0)]);
        add(&arc(v(6.0, 0.0)), &[(-FRAC_PI_2, 0.0)]);
        add(&segment(v(6.0 + d, 0.0), v(6.0 + d, 4.5)), &[(0.0, 1.0)]);
        add(&arc(v(6.0, 4.5)), &[(0.0, FRAC_PI_2)]);
        // The groove's parallel lies inside its ellipse; up the region's side the ellipse's `t`
        // falls from 3π/2 to π/2, so the parallel runs along `s = 2π − t` from π/2 to 3π/2, and
        // past the bend skips the swallowtail between π ∓ t*.
        let groove = inner(6.0, 3.0, 1.5, d);
        let up = |s: f64| {
            let (p, dp) = groove(TAU - s);
            (p + v(0.0, 6.0), -dp)
        };
        if d > 1.5 * 1.5 / 3.0 {
            let t = crossing(3.0, 1.5, d);
            add(&up, &[(FRAC_PI_2, PI - t), (PI + t, 3.0 * FRAC_PI_2)]);
        } else {
            add(&up, &[(FRAC_PI_2, 3.0 * FRAC_PI_2)]);
        }
        add(&arc(v(6.0, 7.5)), &[(-FRAC_PI_2, 0.0)]);
        add(&segment(v(6.0 + d, 7.5), v(6.0 + d, 12.0)), &[(0.0, 1.0)]);
        add(&arc(v(6.0, 12.0)), &[(0.0, FRAC_PI_2)]);
        add(&segment(v(6.0, 12.0 + d), v(0.0, 12.0 + d)), &[(0.0, 1.0)]);
        let start = std::time::Instant::now();
        let grown = edit::offset(&part, d, "grown").unwrap();
        eprintln!("measured groove grown by {d} in {:?}", start.elapsed());
        assert_solid(&format!("groove grown by {d}"), &grown, volume, area, FIT);
    }
}

/// The arch's cubic Bézier, from (1, 0) up and round to (−1, 0), its point and first two
/// derivatives by the Bernstein basis.
const ARCH: [(f64, f64); 4] = [(1.0, 0.0), (10.0, 12.0), (-10.0, 12.0), (-1.0, 0.0)];

fn arch_at(t: f64) -> (Vec2, Vec2) {
    let s = 1.0 - t;
    let basis = [s * s * s, 3.0 * t * s * s, 3.0 * t * t * s, t * t * t];
    let first = [
        -3.0 * s * s,
        3.0 * s * s - 6.0 * t * s,
        6.0 * t * s - 3.0 * t * t,
        3.0 * t * t,
    ];
    let blend = |w: [f64; 4]| {
        (0..4).fold(Vec2::ZERO, |acc, i| {
            acc + Vec2::new(ARCH[i].0, ARCH[i].1) * w[i]
        })
    };
    (blend(basis), blend(first))
}

#[test]
fn an_arch_whose_legs_offsets_cross_is_shrunk_to_its_trimmed_parallel() {
    // A tall arch, one cubic Bézier face from (1, 0) round to (−1, 0), closed by a line along its
    // foot: its legs stand 2 apart at the foot, and its least radius of curvature, 3.03, is more
    // than 2.5. Shrunk by 2.5 nothing folds, but the parallels of the two legs cross each other on
    // the arch's axis, above the foot's own parallel: a face moved onto the whole parallel would
    // run through itself there. The shrunk prism is the arch's parallel between those crossings;
    // the foot's face, nearer than 2.5 everywhere, is gone.
    let outline = Profile {
        loops: vec![ProfileLoop {
            segments: vec![
                NamedSegment::new(line([-1.0, 0.0], [1.0, 0.0]), "foot"),
                NamedSegment::new(
                    Segment::Bezier {
                        ctrl: ARCH.iter().map(|&(x, y)| Vec2::new(x, y)).collect(),
                        weights: vec![1.0; 4],
                    },
                    "arch",
                ),
            ],
        }],
    };
    let (h, d) = (10.0, 2.5);
    let arch = extrude(&outline, &Frame::WORLD, h, "arch").unwrap();
    // The arch runs counter-clockwise round the region; its parallel inside is `p + d·n`, `n` its
    // unit left normal, and the arch is symmetric under t ↦ 1 − t across x = 0, so the legs'
    // parallels cross on x = 0, at the t* near the foot where the parallel's x vanishes.
    let q = |t: f64| {
        let (p, dp) = arch_at(t);
        let n = dp.perp() * (1.0 / dp.norm());
        p + n * d
    };
    let x = |t: f64| q(t).x;
    let (mut lo, mut hi) = (0.0, 0.25);
    assert!(x(lo) < 0.0 && x(hi) > 0.0);
    for _ in 0..30 {
        let mid = 0.5 * (lo + hi);
        if x(mid) < 0.0 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    // Newton's method on x(t), its derivative by the parallel's own, q′ = p′·(1 − d·k).
    let mut t = 0.5 * (lo + hi);
    let dq = |t: f64| {
        let s = 1.0 - t;
        let second = [6.0 * s, 6.0 * t - 12.0 * s, 6.0 * s - 12.0 * t, 6.0 * t];
        let ddp = (0..4).fold(Vec2::ZERO, |acc, i| {
            acc + Vec2::new(ARCH[i].0, ARCH[i].1) * second[i]
        });
        let (_, dp) = arch_at(t);
        let n = dp.perp() * (1.0 / dp.norm());
        dp * (1.0 - d * n.dot(ddp) / dp.dot(dp))
    };
    for _ in 0..8 {
        t -= x(t) / dq(t).x;
    }
    assert!(
        x(t).abs() <= 1e-13 && q(t).y > d,
        "the legs' parallels cross above the foot's"
    );
    let ranges = [(t, 0.5), (0.5, 1.0 - t)];
    let area = integral(&|t| 0.5 * q(t).cross(dq(t)), &ranges);
    let length = integral(&|t| dq(t).norm(), &ranges);
    let tall = h - 2.0 * d;
    let shrunk = edit::offset(&arch, -d, "shrunk").unwrap();
    let (volume, skin) = (area * tall, 2.0 * area + length * tall);
    assert_solid("arch shrunk by 2.5", &shrunk, volume, skin, FIT);
    // The same outline 20 off the y axis, turned about it: a ring whose meridian's arch meets
    // itself the same way. Its volume π∮ρ² dh and the area 2π∫ρ|q′| the parallel turns.
    let off = |p: Vec2| p + Vec2::new(20.0, 0.0);
    let ring_outline = Profile {
        loops: vec![ProfileLoop {
            segments: vec![
                NamedSegment::new(line([19.0, 0.0], [21.0, 0.0]), "foot"),
                NamedSegment::new(
                    Segment::Bezier {
                        ctrl: ARCH.iter().map(|&(x, y)| off(Vec2::new(x, y))).collect(),
                        weights: vec![1.0; 4],
                    },
                    "arch",
                ),
            ],
        }],
    };
    let ring = revolve(
        &ring_outline,
        &Frame::WORLD,
        Point3::ZERO,
        Vec3::Y,
        TAU,
        "ring",
    )
    .unwrap();
    let volume = integral(
        &|t| {
            let (p, dp) = (off(q(t)), dq(t));
            PI * p.x * p.x * dp.y
        },
        &ranges,
    );
    let skin = integral(&|t| TAU * off(q(t)).x * dq(t).norm(), &ranges);
    let shrunk = edit::offset(&ring, -d, "shrunk").unwrap();
    assert_solid("arched ring shrunk by 2.5", &shrunk, volume, skin, FIT);
}

/// The tower's spline, right to left along the top of its base: straight along h = 0 from
/// (14, 0), up a leg into a round head, down the other leg 2 or so from the first at its foot, and
/// straight again to (−14, 0). Its knots crowd the tower into the parameters 0.503 to 0.56.
const TOWER: [(f64, f64); 13] = [
    (14.0, 0.0),
    (10.0, 0.0),
    (6.0, 0.0),
    (3.0, 0.0),
    (1.6, 0.6),
    (5.5, 9.0),
    (0.0, 12.5),
    (-5.5, 9.0),
    (-1.6, 0.6),
    (-3.0, 0.0),
    (-6.0, 0.0),
    (-10.0, 0.0),
    (-14.0, 0.0),
];

const TOWER_KNOTS: [f64; 17] = [
    0.0,
    0.0,
    0.0,
    0.0,
    0.25,
    0.502_929_687_5,
    0.511_718_75,
    0.521_484_375,
    0.531_25,
    0.541_015_625,
    0.550_781_25,
    0.559_570_312_5,
    0.8125,
    1.0,
    1.0,
    1.0,
    1.0,
];

#[test]
fn a_tower_whose_legs_offsets_cross_within_a_sixteenth_of_its_spline_is_shrunk_to_two_parts() {
    // A base 28 × 8 whose top is one cubic B-spline face with a tower on it: the tower's legs stand
    // about 2 apart at their feet and its head's least radius of curvature is 3.36. Shrunk by 2.5
    // nothing folds, but the parallels of the two legs cross each other twice, above and below
    // their feet: the head is left as a part of its own, the base below meets itself in a sharp
    // edge, and the lens between the crossings is gone. Both crossings lie within the sixteenth of
    // the spline's parameters from 1/2 to 9/16, which halving the face's stretch four times did
    // not part; it is cut between each crossing's two parameters instead.
    let ctrl: Vec<Vec2> = TOWER.iter().map(|&(x, y)| Vec2::new(x, y)).collect();
    let spline = springrep::geom::BSpline::new(
        3,
        TOWER_KNOTS.to_vec(),
        ctrl.iter().map(|p| Vec3::new(p.x, p.y, 0.0)).collect(),
    )
    .unwrap();
    let outline = Profile {
        loops: vec![ProfileLoop {
            segments: vec![
                NamedSegment::new(line([-14.0, -8.0], [14.0, -8.0]), "bottom"),
                NamedSegment::new(line([14.0, -8.0], [14.0, 0.0]), "right"),
                NamedSegment::new(
                    Segment::Spline {
                        curve: spline,
                        reversed: false,
                    },
                    "top",
                ),
                NamedSegment::new(line([-14.0, 0.0], [-14.0, -8.0]), "left"),
            ],
        }],
    };
    let (h, d) = (10.0, 2.5);
    let tower = extrude(&outline, &Frame::WORLD, h, "tower").unwrap();
    // The spline runs counter-clockwise round the base; its parallel inside is `p + d·n`, `n` its
    // unit left normal, and `q′ = p′·(1 − d·k)`.
    let q = |t: f64| {
        let (p, dp, ddp) = spline_at(&ctrl, &TOWER_KNOTS, t);
        let n = dp.perp() * (1.0 / dp.norm());
        let k = n.dot(ddp) / dp.dot(dp);
        (p + n * d, dp * (1.0 - d * k))
    };
    // Where the parallel's x is `x`, by bisection on [lo, hi] closed by Newton's method.
    let at_x = |x: f64, (mut lo, mut hi): (f64, f64)| {
        let below = q(lo).0.x < x;
        assert!(below != (q(hi).0.x < x), "no x = {x} to find");
        for _ in 0..40 {
            let mid = 0.5 * (lo + hi);
            if (q(mid).0.x < x) == below {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        let mut t = 0.5 * (lo + hi);
        for _ in 0..8 {
            let (p, dp) = q(t);
            t -= (p.x - x) / dp.x;
        }
        assert!((q(t).0.x - x).abs() <= 1e-12);
        t
    };
    // The mirror image of parameter `t`; the legs' parallels cross on x = 0, at `t` and its mirror.
    // Where the legs' parallels cross, `q(a) = q(b)`, by Newton's method on the two parameters
    // from starts read off a plot of the parallel: `q′(a)·Δa − q′(b)·Δb = q(b) − q(a)`.
    let crossing = |(mut a, mut b): (f64, f64)| {
        for _ in 0..30 {
            let ((pa, da), (pb, db)) = (q(a), q(b));
            let f = pb - pa;
            let det = da.cross(-db);
            (a, b) = (a + f.cross(-db) / det, b + da.cross(f) / det);
        }
        let apart = q(a).0.dist(q(b).0);
        assert!(apart <= 1e-12, "Newton's method did not close: {apart}");
        (a, b)
    };
    let low = crossing((0.504, 0.5585));
    let high = crossing((0.512, 0.5503));
    assert!(
        q(low.0).0.y < 0.0 && q(high.0).0.y > 2.5 && high.0 > low.0 && high.1 < low.1,
        "the crossings either side of the feet, one inside the other"
    );
    // Both crossings' parameters lie in the sixteenth [1/2, 9/16] of the spline's.
    for t in [low.0, low.1, high.0, high.1] {
        assert!((t * 16.0).floor() == 8.0, "{t}");
    }
    // The base's shrunk corners are where the straight runs' parallel h = −2.5 meets the sides'.
    let start = at_x(11.5, (0.0, 0.25));
    let end = at_x(-11.5, (0.8125, 1.0));
    // Each run between knots, where the parallel's derivative has a kink, integrated apart.
    let runs = |a: f64, b: f64| -> Vec<(f64, f64)> {
        let mut cuts = vec![a];
        cuts.extend(TOWER_KNOTS.iter().copied().filter(|&k| k > a && k < b));
        cuts.push(b);
        cuts.dedup();
        cuts.windows(2).map(|w| (w[0], w[1])).collect()
    };
    let mut base = runs(start, low.0);
    base.extend(runs(low.1, end));
    let head = runs(high.0, high.1);
    let green = |ranges: &[(f64, f64)]| {
        integral(
            &|t| {
                let (p, dp) = q(t);
                0.5 * p.cross(dp)
            },
            ranges,
        )
    };
    let length = |ranges: &[(f64, f64)]| integral(&|t| q(t).1.norm(), ranges);
    // The base's straight sides: the bottom's parallel from (−11.5, −5.5) to (11.5, −5.5), the
    // right's up to (11.5, −2.5), the left's down from (−11.5, −2.5): ½∮(x dy − y dx) along them.
    let sides = 0.5 * (23.0 * 5.5) + 0.5 * (11.5 * 3.0) + 0.5 * (11.5 * 3.0);
    let section = green(&base) + sides + green(&head);
    let rim = length(&base) + 23.0 + 3.0 + 3.0 + length(&head);
    let tall = h - 2.0 * d;
    let (volume, area) = (section * tall, 2.0 * section + rim * tall);
    let started = std::time::Instant::now();
    let shrunk = edit::offset(&tower, -d, "shrunk").unwrap();
    eprintln!("measured tower shrunk in {:?}", started.elapsed());
    assert_eq!(
        shrunk.solid_ids().count(),
        2,
        "the head apart from the base"
    );
    assert_solid("tower shrunk by 2.5", &shrunk, volume, area, FIT);
}
