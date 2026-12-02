//! Offsets of convex solids, each measured against a closed form. The points within `d` of a convex
//! body `K` are its Minkowski sum with a ball, whose volume is Steiner's polynomial
//! `V + S·d + M·d² + 4π/3·d³` and whose area is its derivative `S + 2M·d + 4π·d²`, `S` the area of
//! `K` and, for a polyhedron, `M = ½ Σ Lₑ θₑ` over its edges, `Lₑ` an edge's length and `θₑ` the
//! angle between its two faces' outward normals (Schneider, *Convex Bodies: The Brunn–Minkowski
//! Theory*, 2nd ed., 2014, §4.2). The test works `M` out from the solid's own edges; for a solid
//! of revolution `M` adds each smooth face's integral of mean curvature. Shrinking a convex solid
//! keeps its edges sharp, and a torus grown past its hole is measured by Pappus's theorem.

use std::collections::BTreeMap;
use std::f64::consts::PI;

use springrep::{
    blend::chamfer,
    boolean::{intersection, split},
    check, edit,
    geom::Surface,
    math::{Frame, Transform, Vec2, Vec3},
    measure, primitive,
    profile::Profile,
    sweep::extrude,
    topo::{Brep, FaceId},
};

fn names(b: &Brep) -> BTreeMap<String, usize> {
    b.name_counts()
}

fn assert_close(what: &str, got: f64, want: f64) {
    assert!(
        (got - want).abs() <= 1e-9 * want.abs().max(1.0),
        "{what}: {got} against {want}"
    );
}

/// The outward normal of plane face `f`.
fn normal(b: &Brep, f: FaceId) -> Vec3 {
    let face = b.face(f);
    let Surface::Plane(p) = &face.surface else {
        panic!("a polyhedron's faces are planes");
    };
    if face.reversed { -p.frame.z } else { p.frame.z }
}

/// `½ Σ Lₑ θₑ` over the edges of polyhedron `b`.
fn mean_width_term(b: &Brep) -> f64 {
    b.edge_ids()
        .map(|e| {
            let edge = b.edge(e);
            let len = b.vertex(edge.start).point.dist(b.vertex(edge.end).point);
            let [c, d] = b.edge_uses(e)[..] else {
                panic!("an edge between two faces");
            };
            let (n, m) = (normal(b, b.coedge_face(c)), normal(b, b.coedge_face(d)));
            0.5 * len * n.cross(m).norm().atan2(n.dot(m))
        })
        .sum()
}

/// Checks `out`, `k` grown by `d`, against Steiner's polynomial for `k`.
fn steiner(k: &Brep, d: f64, out: &Brep) {
    assert!(check::check(out).is_empty(), "{:?}", check::check(out));
    let (v, s, m) = (measure::volume(k), measure::area(k), mean_width_term(k));
    let ball = 4.0 * PI / 3.0 * d.powi(3);
    assert_close("volume", measure::volume(out), v + s * d + m * d * d + ball);
    assert_close(
        "area",
        measure::area(out),
        s + 2.0 * m * d + 4.0 * PI * d * d,
    );
}

#[test]
fn a_box_grows_into_a_rounded_box() {
    let (a, b, c, d) = (
        2.340426859741334,
        6.41763502787706,
        5.014499200387082,
        1.0192668401626408,
    );
    let bx = primitive::block(&Frame::WORLD, Vec3::new(a, b, c), "b").unwrap();
    let out = edit::offset(&bx, d, "o").unwrap();
    assert!(check::check(&out).is_empty(), "{:?}", check::check(&out));
    let volume = a * b * c
        + 2.0 * d * (a * b + b * c + c * a)
        + PI * d * d * (a + b + c)
        + 4.0 * PI / 3.0 * d.powi(3);
    let area = 2.0 * (a * b + b * c + c * a) + 2.0 * PI * d * (a + b + c) + 4.0 * PI * d * d;
    assert_close("volume", measure::volume(&out), volume);
    assert_close("area", measure::area(&out), area);

    // Each face moved out keeps its names; each edge's round and each corner's ball patch is
    // named as moving the faces and rounding the edges names them.
    assert_eq!(out.face_count(), 26);
    let got = names(&out);
    for f in bx.face_ids() {
        for n in &bx.face(f).names {
            assert_eq!(got.get(&n.to_string()), Some(&1), "{n}");
        }
    }
    for i in 0..12 {
        assert_eq!(got.get(&format!("o.round_{i}")), Some(&1), "round_{i}");
    }
    assert_eq!(got.get("o.corner"), Some(&8));
    let kinds = |kind: &str| {
        out.face_ids()
            .filter(|&f| out.face(f).surface.kind() == kind)
            .count()
    };
    assert_eq!(
        (kinds("plane"), kinds("cylinder"), kinds("sphere")),
        (6, 12, 8)
    );
}

#[test]
fn a_box_turned_and_moved_grows_the_same() {
    let (a, b, c, d) = (
        4.968785321839837,
        2.9694791815014847,
        3.9742092346834514,
        0.75,
    );
    let mut bx = primitive::block(&Frame::WORLD, Vec3::new(a, b, c), "b").unwrap();
    bx.transform(&Transform::rotation(
        Vec3::new(1.0, -2.0, 0.5),
        Vec3::new(0.3, -0.8, 0.52),
        1.1,
    ));
    bx.transform(&Transform::translation(Vec3::new(-7.1, -36.3, -40.4)));
    let out = edit::offset(&bx, d, "o").unwrap();
    steiner(&bx, d, &out);
    assert_eq!(out.face_count(), 26);
}

#[test]
fn a_triangular_prism_grows_by_steiner_s_polynomial() {
    let tri = Profile::polygon(
        &[
            Vec2::new(0.0, 0.0),
            Vec2::new(5.0, 0.0),
            Vec2::new(1.0, 3.0),
        ],
        &["a", "b", "c"],
    );
    let prism = extrude(&tri, &Frame::WORLD, 2.5, "p").unwrap();
    for d in [0.1, 1.0, 4.0] {
        let out = edit::offset(&prism, d, "o").unwrap();
        steiner(&prism, d, &out);
        // 5 faces, 9 rounds, 6 corners.
        assert_eq!(out.face_count(), 20, "d = {d}");
        assert_eq!(names(&out).get("o.corner"), Some(&6));
    }
}

/// A hip roof on the `len × 2` rectangle about the origin: its long sides rise at `long` and its
/// ends at `end` (radians) from the base.
fn hip_roof(len: f64, long: f64, end: f64) -> Brep {
    let mut out = primitive::block(
        &Frame::WORLD.translated(Vec3::new(-len, -2.0, 0.0)),
        Vec3::new(2.0 * len, 4.0, 10.0),
        "roof",
    )
    .unwrap();
    // The half-space below each roof plane, as a large block whose top is the plane.
    let planes = [
        (Vec3::new(0.0, 1.0, 0.0), long, 1.0),
        (Vec3::new(0.0, -1.0, 0.0), long, 1.0),
        (Vec3::new(1.0, 0.0, 0.0), end, len / 2.0),
        (Vec3::new(-1.0, 0.0, 0.0), end, len / 2.0),
    ];
    for (side, slope, reach) in planes {
        let n = side * slope.sin() + Vec3::Z * slope.cos();
        let on = side * reach;
        let fr = Frame::new(on, n, Vec3::Z.cross(side)).unwrap();
        let big = 100.0;
        let origin = on - fr.x * (big / 2.0) - fr.y * (big / 2.0) - n * big;
        let half =
            primitive::block(&Frame { origin, ..fr }, Vec3::new(big, big, big), "cut").unwrap();
        out = intersection(&out, &half).unwrap();
    }
    out
}

#[test]
fn a_hip_roof_grows_by_steiner_s_polynomial_whether_its_ridge_keeps_or_shrinks() {
    // Ends shallower than the long sides: the ridge, 2 long, shortens by about 2.9 per unit grown,
    // and closes at about 0.68.
    let roof = hip_roof(8.0, PI / 3.0, PI / 6.0);
    assert!(check::check(&roof).is_empty());
    assert_eq!(roof.face_count(), 5);
    for d in [0.1, 0.5, 1.0] {
        let out = edit::offset(&roof, d, "o").unwrap();
        steiner(&roof, d, &out);
    }
}

#[test]
fn an_l_shaped_block_still_grows() {
    let l = Profile::polygon(
        &[
            Vec2::new(0.0, 0.0),
            Vec2::new(4.0, 0.0),
            Vec2::new(4.0, 1.0),
            Vec2::new(1.0, 1.0),
            Vec2::new(1.0, 3.0),
            Vec2::new(0.0, 3.0),
        ],
        &["a", "b", "c", "d", "e", "f"],
    );
    let block = extrude(&l, &Frame::WORLD, 2.0, "l").unwrap();
    let d = 0.25;
    let out = edit::offset(&block, d, "o").unwrap();
    assert!(check::check(&out).is_empty());
    // The L is the union of a 4 × 1 × 2 block A and a 1 × 3 × 2 block B overlapping in a
    // 1 × 1 × 2 block C, so grown it is A grown united with B grown. Those two overlap in at least
    // C grown, and they overlap beyond it in the inside corner, where the moved faces meet
    // sharply: by a square of side `d` less its quarter disc, through the height, at least.
    let grown = |a: f64, b: f64, c: f64| {
        a * b * c
            + 2.0 * d * (a * b + b * c + c * a)
            + PI * d * d * (a + b + c)
            + 4.0 * PI / 3.0 * d.powi(3)
    };
    let most = grown(4.0, 1.0, 2.0) + grown(1.0, 3.0, 2.0) - grown(1.0, 1.0, 2.0);
    let corner = (d * d - PI * d * d / 4.0) * 2.0;
    let v = measure::volume(&out);
    assert!(v < most - 0.99 * corner && v > grown(4.0, 1.0, 2.0), "{v}");
}

#[test]
fn a_cylinder_grows_by_steiner_s_polynomial() {
    let (r, h, d) = (2.0, 5.0, 1.0);
    let cyl = primitive::cylinder(&Frame::WORLD, r, h, "c").unwrap();
    let out = edit::offset(&cyl, d, "o").unwrap();
    assert!(check::check(&out).is_empty(), "{:?}", check::check(&out));
    // The side's mean curvature integrates to π·h, and each rim, a quarter turn, adds π·r·π/2.
    let (v, s, m) = (PI * r * r * h, 2.0 * PI * r * (r + h), PI * h + PI * PI * r);
    let ball = 4.0 * PI / 3.0 * d.powi(3);
    assert_close(
        "volume",
        measure::volume(&out),
        v + s * d + m * d * d + ball,
    );
    assert_close(
        "area",
        measure::area(&out),
        s + 2.0 * m * d + 4.0 * PI * d * d,
    );
    let got = names(&out);
    for n in ["c.start", "c.end", "c.side", "o.round_0", "o.round_1"] {
        assert_eq!(got.get(n), Some(&1), "{n}");
    }
}

#[test]
fn a_cone_grows_round_its_apex_by_steiner_s_polynomial() {
    let (r, h, d): (f64, f64, f64) = (3.2242466270112637, 4.844536770214603, 1.25);
    let mut cone = primitive::cone(&Frame::WORLD, r, 0.0, h, "c").unwrap();
    // The side's mean curvature integrates to π·h, the rim adds π·r·(π/2 + a), `a` the half angle
    // at the apex, and the apex adds only to the ball.
    let slant = r.hypot(h);
    let a = r.atan2(h);
    let (v, s, m) = (
        PI * r * r * h / 3.0,
        PI * r * (r + slant),
        PI * h + PI * r * (PI / 2.0 + a),
    );
    let ball = 4.0 * PI / 3.0 * d.powi(3);
    cone.transform(&Transform::rotation(
        Vec3::new(1.0, 2.0, 3.0),
        Vec3::new(0.3, 0.5, -0.8),
        2.0,
    ));
    let out = edit::offset(&cone, d, "o").unwrap();
    assert!(check::check(&out).is_empty(), "{:?}", check::check(&out));
    assert_close(
        "volume",
        measure::volume(&out),
        v + s * d + m * d * d + ball,
    );
    assert_close(
        "area",
        measure::area(&out),
        s + 2.0 * m * d + 4.0 * PI * d * d,
    );
    // The round about the rim, the cone's one convex edge, and the ball's cap about the apex.
    let got = names(&out);
    assert_eq!(got.get("o.round_0"), Some(&1));
    assert_eq!(got.get("o.corner"), Some(&1));
    assert_eq!(
        (got.get("c.bottom"), got.get("c.side")),
        (Some(&1), Some(&1))
    );
}

#[test]
fn a_torus_grown_past_its_hole_is_a_spindle_torus() {
    let (major, minor, d) = (3.2105578371652257, 1.3985792714543483, 2.5);
    let t = primitive::torus(&Frame::WORLD, major, minor, "t").unwrap();
    let out = edit::offset(&t, d, "o").unwrap();
    assert!(check::check(&out).is_empty(), "{:?}", check::check(&out));
    // The disc of radius b about (a, 0) on the meridian, cut at the axis and turned:
    // 4π ∫₋ₐᵇ (x + a)·√(b² − x²) dx.
    let (a, b) = (major, minor + d);
    let w = (b * b - a * a).sqrt();
    let integral = w.powi(3) / 3.0 + a / 2.0 * (PI * b * b / 2.0 + a * w + b * b * (a / b).asin());
    assert_close("volume", measure::volume(&out), 4.0 * PI * integral);
    assert_eq!(names(&out).get("t.tube"), Some(&1));
    assert_eq!(out.face_count(), 1);
}

/// The block `a × b × h` with its edge between `u_max` and `v_max` chamfered `c` back on both.
fn bevelled(a: f64, b: f64, h: f64, c: f64) -> Brep {
    let bx = primitive::block(&Frame::WORLD, Vec3::new(a, b, h), "b").unwrap();
    chamfer(&bx, &[("b.u_max", "b.v_max")], c, "ch").unwrap()
}

#[test]
fn a_convex_polyhedron_shrinks_with_its_edges_sharp() {
    let (a, b, h, c) = (4.0, 3.0, 2.5, 0.6);
    let block = bevelled(a, b, h, c);
    // Moved in by t the bevel, 135° to each side, narrows by 2(√2 − 1)·t along its section, and
    // closes at t = c / (2 − √2), past which the shrunk block is the shrunk box.
    for t in [0.3, 0.9] {
        let out = edit::offset(&block, -t, "o").unwrap();
        assert!(check::check(&out).is_empty(), "{:?}", check::check(&out));
        let leg = (c - (2.0 - 2f64.sqrt()) * t).max(0.0);
        let want = ((a - 2.0 * t) * (b - 2.0 * t) - leg * leg / 2.0) * (h - 2.0 * t);
        assert_close("volume", measure::volume(&out), want);
        let faces = if leg > 0.0 { 7 } else { 6 };
        assert_eq!(out.face_count(), faces, "t = {t}");
        for n in [
            "b.start", "b.end", "b.u_min", "b.v_min", "b.u_max", "b.v_max",
        ] {
            assert!(names(&out).contains_key(n), "{n}");
        }
    }
    // Moved in past half its height, the block's top passes its bottom.
    let deep = edit::offset(&block, -1.5, "o");
    assert!(deep.is_err() || deep.unwrap().solid_ids().next().is_none());
}

/// The cylinder of radius 3 about the z axis from z = −10 up to the plane z = x·tan α, which
/// crosses the axis at z = 0: its top is the ellipse that plane cuts from the cylinder.
fn slant_cut_cylinder(alpha: f64) -> Brep {
    let at = Frame::new(Vec3::new(0.0, 0.0, -10.0), Vec3::Z, Vec3::X).unwrap();
    let drum = primitive::cylinder(&at, 3.0, 20.0, "c").unwrap();
    let up = Vec3::new(-alpha.sin(), 0.0, alpha.cos());
    split(&drum, Vec3::ZERO, up).unwrap().1
}

/// `J = ∫₀^{2π} θ(φ)·3√(1 + tan²α sin²φ) dφ`, the turning angle `θ = arccos(−sin α cos φ)` between
/// the slanted top's outward normal and the side's at the point `(3 cos φ, 3 sin φ, 3 cos φ tan α)`
/// of the ellipse, times the ellipse's length element there. It has no elementary closed form;
/// its integrand is analytic and 2π-periodic, where the trapezoidal rule converges exponentially
/// (Trefethen and Weideman, *The exponentially convergent trapezoidal rule*, SIAM Review 56,
/// 2014), and the rule is held to the one twice as fine.
fn ellipse_turning(alpha: f64) -> f64 {
    let rule = |n: usize| {
        let h = 2.0 * PI / n as f64;
        (0..n)
            .map(|k| {
                let phi = k as f64 * h;
                let theta = (-alpha.sin() * phi.cos()).acos();
                theta * 3.0 * (1.0 + (alpha.tan() * phi.sin()).powi(2)).sqrt() * h
            })
            .sum::<f64>()
    };
    let (coarse, fine) = (rule(256), rule(512));
    assert!(
        (coarse - fine).abs() <= 1e-14 * fine,
        "{coarse} against {fine}"
    );
    fine
}

/// Checks the cylinder cut at `degrees` and grown by `d` against Steiner's polynomial. The cut
/// solid holds `V₀ = 90π` (the drum's mean height is 10); its area is the bottom's 9π, the side's
/// 60π and the top ellipse's 9π/cos α; and its integrated mean curvature `M` is the side's 10π (its
/// area times the mean curvature 1/6), the bottom rim's 3π²/2 (half a right angle along 6π) and
/// half the ellipse's [`ellipse_turning`]. The round about the ellipse is the pipe of radius `d`
/// about it, round its whole period, one B-spline face; the bottom rim's round is a torus, and the
/// bottom, the top and the side stay a plane, a plane and a cylinder.
fn slant_cut_cylinder_grows_by_steiner_s_polynomial(degrees: f64, d: f64) {
    let alpha = degrees.to_radians();
    let out = edit::offset(&slant_cut_cylinder(alpha), d, "o").unwrap();
    assert!(check::check(&out).is_empty(), "{:?}", check::check(&out));
    let mut kinds = BTreeMap::new();
    for f in out.face_ids() {
        *kinds.entry(out.face(f).surface.kind()).or_insert(0) += 1;
    }
    let want = BTreeMap::from([("cylinder", 1), ("nurbs", 1), ("plane", 2), ("torus", 1)]);
    assert_eq!(kinds, want, "the grown solid's faces");
    let v = 90.0 * PI;
    let s = 69.0 * PI + 9.0 * PI / alpha.cos();
    let m = 10.0 * PI + 1.5 * PI * PI + 0.5 * ellipse_turning(alpha);
    let ball = 4.0 * PI / 3.0 * d.powi(3);
    assert_close(
        "volume",
        measure::volume(&out),
        v + s * d + m * d * d + ball,
    );
    assert_close(
        "area",
        measure::area(&out),
        s + 2.0 * m * d + 4.0 * PI * d * d,
    );
}

#[test]
fn a_cylinder_cut_at_thirty_degrees_grows_by_steiner_s_polynomial() {
    slant_cut_cylinder_grows_by_steiner_s_polynomial(30.0, 1.0);
}

#[test]
fn a_cylinder_cut_at_forty_five_degrees_grows_by_steiner_s_polynomial() {
    slant_cut_cylinder_grows_by_steiner_s_polynomial(45.0, 1.0);
}

#[test]
fn a_cylinder_cut_at_forty_five_degrees_grows_by_a_half_by_steiner_s_polynomial() {
    slant_cut_cylinder_grows_by_steiner_s_polynomial(45.0, 0.5);
}

/// Grown by 1.5 or by 2, the ball's sections square to the moved ellipse reach past its centre of
/// curvature at the ends of its long axis, where the top meets the side at 135°, and fold; those
/// square to the ellipse the centres run along do not, and the round is the pipe all the same.
#[test]
fn a_cylinder_cut_at_forty_five_degrees_grows_by_one_and_a_half_by_steiner_s_polynomial() {
    slant_cut_cylinder_grows_by_steiner_s_polynomial(45.0, 1.5);
}

#[test]
fn a_cylinder_cut_at_forty_five_degrees_grows_by_two_by_steiner_s_polynomial() {
    slant_cut_cylinder_grows_by_steiner_s_polynomial(45.0, 2.0);
}
