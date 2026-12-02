//! A fillet whose edge runs on tangentially into a rounded edge: a lug's root, or a step's rim,
//! along a straight wall that a waist of the plate leaves along its tangent. The waist's cylinder
//! touches the fillet's end section along the wall, so it takes in the whole section at the
//! vertex: the fillet stops there and the waist, carried on past its face, cuts it back. A round
//! that runs round the waist the other way, onto a wall the waist leaves along its tangent, stops
//! there the same way, cut back by that wall's plane. Each result is measured against a volume
//! and an area worked from its sections. A round whose faces come to touch where its edge ends,
//! so that it would shrink to nothing there, is refused.

use std::f64::consts::{FRAC_PI_2, PI};

use springrep::{
    Error,
    blend::{EdgeName, fillet, fillet_edges, fillet_named},
    boolean::{difference, union},
    check,
    geom::Surface,
    math::{Frame, Point3, Vec2, Vec3},
    measure,
    mesh::{self, MeshOptions},
    profile::{NamedSegment, Profile},
    sweep::extrude,
    topo::Brep,
};

/// The fillet's radius, the waists' radius, and half the length of the edge between them.
const R: f64 = 2.0;
const WAIST: f64 = 5.0;
const HALF: f64 = 15.0;

fn up(z: f64) -> Frame {
    Frame::new(Vec3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap()
}

fn line(a: (f64, f64), b: (f64, f64), name: &str) -> NamedSegment {
    NamedSegment::line(Vec2::new(a.0, a.1), Vec2::new(b.0, b.1), name)
}

/// A plate 10 thick from z = `z`: an end on x in [−30, 0], y in [−20, 20], and a bridge on to
/// x = 40 for |y| ≤ 10, its two reflex corners rounded by the waists about (5, ±15). Each waist
/// leaves the end's inner side x = 0 along its tangent at y = ±15.
fn plate(z: f64) -> Brep {
    let profile = Profile::outline(vec![
        line((-30.0, -20.0), (0.0, -20.0), "side"),
        line((0.0, -20.0), (0.0, -HALF), "inner"),
        NamedSegment::arc(Vec2::new(WAIST, -HALF), WAIST, PI, -FRAC_PI_2, "waist"),
        line((WAIST, -10.0), (40.0, -10.0), "front"),
        line((40.0, -10.0), (40.0, 10.0), "tip"),
        line((40.0, 10.0), (WAIST, 10.0), "back"),
        NamedSegment::arc(
            Vec2::new(WAIST, HALF),
            WAIST,
            -FRAC_PI_2,
            -FRAC_PI_2,
            "waist",
        ),
        line((0.0, HALF), (0.0, 20.0), "inner"),
        line((0.0, 20.0), (-30.0, 20.0), "side"),
        line((-30.0, 20.0), (-30.0, -20.0), "side"),
    ]);
    extrude(&profile, &up(z), 10.0, "plate").unwrap()
}

/// The end's footprint, x in [−30, 0] and y in [−20, 20], its side x = 0 named `inner`, 10 tall
/// from z = `z`.
fn end_block(z: f64, id: &str) -> Brep {
    let profile = Profile::outline(vec![
        line((-30.0, -20.0), (0.0, -20.0), "side"),
        line((0.0, -20.0), (0.0, 20.0), "inner"),
        line((0.0, 20.0), (-30.0, 20.0), "side"),
        line((-30.0, 20.0), (-30.0, -20.0), "side"),
    ]);
    extrude(&profile, &up(z), 10.0, id).unwrap()
}

/// The plate on z in [0, 10] with a lug under its end, z in [−10, 0]: the lug's inner side meets
/// the plate's underside in a concave edge from y = −15 to 15.
fn lugged() -> Brep {
    union(&plate(0.0), &end_block(-10.0, "lug")).unwrap()
}

/// The plate on z in [0, 10] with its end cut down to z = 5: the step's wall x = 0 meets the
/// bridge's top in a convex edge from y = −15 to 15.
fn stepped() -> Brep {
    difference(&plate(0.0), &end_block(5.0, "step")).unwrap()
}

/// The composite Simpson's rule for `f` over [a, b] in `n` (even) steps (Davis and Rabinowitz,
/// Methods of Numerical Integration, 2nd ed., 1984).
fn simpson(f: impl Fn(f64) -> f64, a: f64, b: f64, n: usize) -> f64 {
    let h = (b - a) / n as f64;
    let inner: f64 = (1..n)
        .map(|i| [2.0, 4.0][i % 2] * f(a + h * i as f64))
        .sum();
    (f(a) + inner + f(b)) * h / 3.0
}

/// What the fillet adds or takes away; how it changes the area but for the waists; and the patch
/// of each waist its end lies on.
///
/// In the section square to the edge, `x` from the wall and the depth from the other face, the
/// fillet's spandrel at `x` in [0, R] is `w(x) = R − √(x(2R − x))` deep. Along the edge, a point
/// `x` from the wall lies inside a waist's cylinder within `√(x(2·WAIST − x))` of either end, so
/// the length kept is `L(x) = 2·HALF − 2√(x(2·WAIST − x))`. The volume is ∫ w·L dx over [0, R].
/// The area loses the strip `R × 2·HALF` on the wall and ∫ L dx on the face, and gains the
/// fillet's face, `R·∫ L dψ` along its arc. On each waist, the patch past the face it bounds,
/// `WAIST·∫ w dφ` round the waist from its tangent line to where it meets the fillet's contact,
/// is the fillet's end: a fillet that adds material adds the patch to the waist, and one that
/// takes material away takes it from the waist.
///
/// The fillet meets each waist on a curve the kernel holds to its tolerance, not in closed form,
/// so the results are good to that.
///
/// Every integral is taken over an angle, on which its integrand is smooth: along the fillet's
/// arc `x = R(1 − cos ψ)`, so `√x = √(2R)·sin(ψ/2)` and `√(x(2R − x)) = R·sin ψ`; round the waist
/// `x = WAIST(1 − cos φ)`, so `√x = √(2·WAIST)·sin(φ/2)`.
fn expected() -> (f64, f64, f64) {
    let length = |x: f64, sqrt_x: f64| 2.0 * HALF - 2.0 * sqrt_x * (2.0 * WAIST - x).sqrt();
    let on_arc = |psi: f64| {
        let x = R * (1.0 - psi.cos());
        let sqrt_x = (2.0 * R).sqrt() * (psi / 2.0).sin();
        (x, sqrt_x, R - R * psi.sin(), R * psi.sin())
    };
    let n = 2000;
    // ∫ w·L dx with dx = R·sin ψ dψ, and ∫ L dx likewise
    let volume = simpson(
        |psi| {
            let (x, sx, w, dx) = on_arc(psi);
            w * length(x, sx) * dx
        },
        0.0,
        FRAC_PI_2,
        n,
    );
    let face = simpson(
        |psi| {
            let (x, sx, _, dx) = on_arc(psi);
            length(x, sx) * dx
        },
        0.0,
        FRAC_PI_2,
        n,
    );
    let round = R * simpson(
        |psi| {
            let (x, sx, _, _) = on_arc(psi);
            length(x, sx)
        },
        0.0,
        FRAC_PI_2,
        n,
    );
    let reach = (1.0 - R / WAIST).acos();
    let patch = WAIST
        * simpson(
            |phi| {
                let x = WAIST * (1.0 - phi.cos());
                let sqrt_x = (2.0 * WAIST).sqrt() * (phi / 2.0).sin();
                R - sqrt_x * (2.0 * R - x).max(0.0).sqrt()
            },
            0.0,
            reach,
            n,
        );
    (volume, round - R * 2.0 * HALF - face, patch)
}

/// Whether the result is valid and closed.
fn sound(b: &Brep) {
    let issues = check::check(b);
    assert!(issues.is_empty(), "{issues:?}");
    let m = mesh::tessellate(b, &MeshOptions::new(0.05, 0.3)).unwrap();
    for s in b.solid_ids() {
        assert!(mesh::report(b, &m, s).watertight());
    }
}

/// The relative error of `got` against `want`, printed, and held under `rel`.
fn near(what: &str, got: f64, want: f64, rel: f64) {
    let err = (got - want).abs() / want.abs();
    println!("{what}: {got} against {want}, relative error {err:.1e}");
    assert!(err < rel, "{what}: {got} against {want}");
}

/// The lowest vertex of any face on a cylinder of the waists' radius: how far a waist runs down.
fn waist_floor(b: &Brep) -> f64 {
    let mut low = f64::INFINITY;
    for f in b.face_ids() {
        let Surface::Cylinder(c) = &b.face(f).surface else {
            continue;
        };
        if (c.radius - WAIST).abs() > 1e-9 {
            continue;
        }
        for &lp in &b.face(f).loops {
            for &c in &b.lp(lp).coedges {
                low = low.min(b.vertex(b.coedge_start(c)).point.z);
            }
        }
    }
    low
}

#[test]
fn a_lug_root_fillet_ending_where_the_plate_s_waists_leave_its_side_is_cut_off_by_them() {
    // The lug's root, R 2, runs along x = 0 from y = −15 to 15, where the plate's underside
    // narrows to nothing between the root and each waist. The waists, carried down past the
    // underside, cut the fillet off: they run down to its contact on the lug, 2 below.
    let body = lugged();
    let (volume, area, patch) = expected();
    let root = [EdgeName {
        a: "lug.inner",
        b: "plate.start",
        exact: true,
    }];
    let named = fillet_named(&body, &root, R, "root").unwrap();
    let plain = fillet(&body, &[("lug.inner", "plate.start")], R, "root").unwrap();
    for b in [&named, &plain] {
        sound(b);
        near(
            "volume added",
            measure::volume(b) - measure::volume(&body),
            volume,
            1e-8,
        );
        near(
            "area gained",
            measure::area(b) - measure::area(&body),
            area + 2.0 * patch,
            1e-8,
        );
        assert_eq!(b.face_count(), body.face_count() + 1);
        assert_eq!(b.name_counts().get("root.round_0").copied(), Some(1));
        near("waists' foot", waist_floor(b), -R, 1e-6);
    }
}

#[test]
fn a_step_s_rim_round_ending_where_the_waists_leave_its_wall_dies_into_them() {
    // The convex twin: the plate's end cut down to z = 5 leaves a step whose wall x = 0 meets
    // the bridge's top at z = 10 from y = −15 to 15. Its round, R 2, takes away what the root
    // fillet adds, mirrored: it dies into the waists, and their top edges dip down to its
    // contact on the wall.
    let body = stepped();
    let (volume, area, patch) = expected();
    let (rim, d) = measure::edge_at(&body, Point3::new(0.0, 0.0, 10.0)).unwrap();
    assert!(d < 1e-9);
    let b = fillet_edges(&body, &[rim], R, "rim").unwrap();
    sound(&b);
    near(
        "volume taken",
        measure::volume(&body) - measure::volume(&b),
        volume,
        1e-8,
    );
    near(
        "area gained",
        measure::area(&b) - measure::area(&body),
        area - 2.0 * patch,
        1e-8,
    );
    assert_eq!(b.face_count(), body.face_count() + 1);
    assert_eq!(b.name_counts().get("rim.round_0").copied(), Some(1));
}

/// A lug under the plate's end on its back half only, x in [−30, 0] and y in [10, 20], 10 tall
/// from z = −10: its side y = 10, `cut`, lies on the plane of the bridge's back, so its inner side
/// x = 0 meets the plate's underside only under the waist, from y = 10 to 15.
fn half_lugged() -> Brep {
    let profile = Profile::outline(vec![
        line((-30.0, 10.0), (0.0, 10.0), "cut"),
        line((0.0, 10.0), (0.0, 20.0), "inner"),
        line((0.0, 20.0), (-30.0, 20.0), "side"),
        line((-30.0, 20.0), (-30.0, 10.0), "side"),
    ]);
    let lug = extrude(&profile, &up(-10.0), 10.0, "lug").unwrap();
    union(&plate(0.0), &lug).unwrap()
}

#[test]
fn a_lug_root_fillet_lying_wholly_under_the_waist_is_cut_off_by_it() {
    // The lug's roots, R 2: along its side y = 10 from x = −30 to 0, and along its inner side
    // x = 0 from y = 10 to 15, where the plate's underside narrows to nothing between the root
    // and the waist. The two meet round the lug's corner in a mitre on the plane x + y = 10. The
    // inner root lies wholly past the plane of the back, which the waist is tangent to, so the
    // waist is a round of the corner between the back and the lug's inner side; no root runs out
    // to its end there, and the inner root is cut off by the waist as the whole lug's is.
    let body = half_lugged();
    let roots = [("lug.cut", "plate.start"), ("lug.inner", "plate.start")];
    let named: Vec<EdgeName> = roots
        .iter()
        .map(|&(a, b)| EdgeName { a, b, exact: true })
        .collect();
    // In the section square to a root, `x` from the wall: its spandrel is w(x) = R − √(x(2R − x))
    // deep. The side's root is 30 long and its section (1 − π/4)·R². Each root runs on past the
    // lug's corner to the mitre, the point `x` from its wall a further `x`: ∫ x·w dx over [0, R],
    // with x = R(1 − cos ψ), is R³(5/6 − π/4), and its round there R²(π/2 − 1). The inner root
    // keeps L(x) = WAIST − √(x(2·WAIST − x)) of its length, as in `expected`, and adds its patch
    // to the waist.
    let section = (1.0 - PI / 4.0) * R * R;
    let past = R.powi(3) * (5.0 / 6.0 - PI / 4.0);
    let on_arc = |psi: f64| {
        let x = R * (1.0 - psi.cos());
        let sqrt_x = (2.0 * R).sqrt() * (psi / 2.0).sin();
        let length = WAIST - sqrt_x * (2.0 * WAIST - x).sqrt();
        (length, R - R * psi.sin(), R * psi.sin())
    };
    let n = 2000;
    let inner = simpson(
        |psi| {
            let (l, w, dx) = on_arc(psi);
            w * l * dx
        },
        0.0,
        FRAC_PI_2,
        n,
    );
    let face = simpson(
        |psi| {
            let (l, _, dx) = on_arc(psi);
            l * dx
        },
        0.0,
        FRAC_PI_2,
        n,
    );
    let round = R * simpson(|psi| on_arc(psi).0, 0.0, FRAC_PI_2, n);
    let (_, _, patch) = expected();
    let volume = 30.0 * section + inner + 2.0 * past;
    // The side's round, its strips on the lug and the underside, and its end on the plate's side
    // x = −30; the corner's rounds and the square of underside under them; the inner root's
    // round and strips; and the waist's patch.
    let area = 30.0 * (FRAC_PI_2 * R - 2.0 * R) + section + 2.0 * R * R * (FRAC_PI_2 - 1.0) - R * R
        + round
        - R * WAIST
        - face
        + patch;
    let b = fillet_named(&body, &named, R, "root").unwrap();
    sound(&b);
    near(
        "volume added",
        measure::volume(&b) - measure::volume(&body),
        volume,
        1e-8,
    );
    near(
        "area gained",
        measure::area(&b) - measure::area(&body),
        area,
        1e-8,
    );
    assert_eq!(b.name_counts().get("root.round_1").copied(), Some(1));
    near("waist's foot", waist_floor(&b), -R, 1e-6);
}

#[test]
fn a_round_running_round_the_waist_onto_the_lug_s_inner_side_is_cut_off_by_it() {
    // The bridge's back, y = 10, meets the underside in a convex edge from x = 40 to the waist,
    // whose own edge runs on round it to (0, 15) and there leaves the lug's inner side x = 0
    // along its tangent. Its round, r 1.5, runs round the waist and stops there: the lug's side,
    // carried up past the underside into the plate's end, cuts it off.
    let r = 1.5;
    let body = half_lugged();
    let (back, d) = measure::edge_at(&body, Point3::new(20.0, 10.0, 0.0)).unwrap();
    assert!(d < 1e-9);
    // Along the back, from x = 5 to 40, the round's spandrel, (1 − π/4)·r², is taken away, and
    // its end on the tip x = 40 with it. Round the waist, the point `u` out from its edge at
    // ρ = WAIST + u from its axis lies past the plane x = 0 beyond the turn asin(WAIST/ρ) from
    // the back; with ρ = WAIST·sec β that turn is π/2 − β. The spandrel is w(u) = r − √(u(2r − u))
    // deep at `u`, so the ring takes away ∫ ρ·(π/2 − β)·w dρ. The underside loses ∫ ρ·(π/2 − β)
    // dρ, the waist WAIST·(π/2)·r, and the back r on each of its faces; the round gains, at the
    // point θ round its arc, `u` = r(1 − cos θ), r·ρ·(π/2 − β) dθ, and the lug's side gains the
    // section the plane cuts, ∫ w(WAIST·sec β − WAIST)·WAIST·sec²β dβ along y.
    let spandrel = (1.0 - PI / 4.0) * r * r;
    let reach = (WAIST / (WAIST + r)).acos();
    let w = |sqrt_u: f64, u: f64| r - sqrt_u * (2.0 * r - u).max(0.0).sqrt();
    // in β: u = WAIST(sec β − 1), √u = √(2·WAIST)·sin(β/2)/√cos β, dρ = WAIST·sec β·tan β dβ
    let in_beta = |b: f64| {
        let u = WAIST * (1.0 / b.cos() - 1.0);
        let sqrt_u = (2.0 * WAIST).sqrt() * (b / 2.0).sin() / b.cos().sqrt();
        let rho = WAIST / b.cos();
        (u, sqrt_u, rho, WAIST * b.tan() / b.cos())
    };
    let n = 2000;
    let ring = simpson(
        |b| {
            let (u, su, rho, d) = in_beta(b);
            rho * (FRAC_PI_2 - b) * w(su, u) * d
        },
        0.0,
        reach,
        n,
    );
    let underside = simpson(
        |b| {
            let (_, _, rho, d) = in_beta(b);
            rho * (FRAC_PI_2 - b) * d
        },
        0.0,
        reach,
        n,
    );
    let cap = simpson(
        |b| {
            let (u, su, _, _) = in_beta(b);
            w(su, u) * WAIST / (b.cos() * b.cos())
        },
        0.0,
        reach,
        n,
    );
    // in θ: √u = √(2r)·sin(θ/2), and β = atan(√(u(2·WAIST + u))/WAIST)
    let round = simpson(
        |t| {
            let u = r * (1.0 - t.cos());
            let sqrt_u = (2.0 * r).sqrt() * (t / 2.0).sin();
            let b = (sqrt_u * (2.0 * WAIST + u).sqrt()).atan2(WAIST);
            r * (WAIST + u) * (FRAC_PI_2 - b)
        },
        0.0,
        FRAC_PI_2,
        n,
    );
    let straight = 40.0 - WAIST;
    let volume = straight * spandrel + ring;
    let area =
        straight * (FRAC_PI_2 * r - 2.0 * r) - spandrel + round - WAIST * FRAC_PI_2 * r - underside
            + cap;
    let b = fillet_edges(&body, &[back], r, "rim").unwrap();
    sound(&b);
    near(
        "volume taken",
        measure::volume(&body) - measure::volume(&b),
        volume,
        1e-8,
    );
    near(
        "area gained",
        measure::area(&b) - measure::area(&body),
        area,
        1e-8,
    );
}

#[test]
fn a_round_whose_faces_become_tangent_where_its_chain_ends_is_refused_for_that() {
    // Named by their surfaces, the lug's roots pick the bridge's back as well: its edge with the
    // underside lies on the plane of the lug's side y = 10. The roots are filleted first, and the
    // back's round then runs on round the waist and down the curve where the waist meets the
    // inner root, to the root's contact on the lug at (0, 15, −2). There the waist, the root and
    // the lug's side all touch, and the round would have to shrink to nothing.
    let body = half_lugged();
    let roots = [("lug.cut", "plate.start"), ("lug.inner", "plate.start")];
    let Err(Error::Unsupported(why)) = fillet(&body, &roots, R, "root") else {
        panic!("a round shrinking to nothing is refused");
    };
    assert!(why.contains("become tangent where its chain ends"), "{why}");
    assert!(why.contains("(0.000000, 15.000000, -2.000000)"), "{why}");
}
