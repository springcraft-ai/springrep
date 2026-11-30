//! A conic section blend set back by its own distance on each face, `fillet_conic_two_edges`: at
//! `rho = √2 − 1` and a square corner the section is the quarter ellipse with the two setbacks as
//! its semi-axes, on straight edges and rings, convex and concave.

use std::f64::consts::{PI, SQRT_2};

use springrep::{
    Error,
    blend::{fillet_conic, fillet_conic_two_edges},
    boolean::union,
    check,
    math::{Frame, Point3, Vec2, Vec3},
    measure,
    primitive::{block, cylinder},
    profile::Profile,
    sweep::extrude,
    topo::{Brep, EdgeId, FaceId},
};

/// The quarter ellipse's `rho`: middle weight `√2/2 = rho/(1 − rho)`.
const QUARTER: f64 = SQRT_2 - 1.0;

fn edge(b: &Brep, at: Point3) -> EdgeId {
    let (e, d) = measure::edge_at(b, at).unwrap();
    assert!(d < 1e-9, "no edge at {at:?}");
    e
}

fn face(b: &Brep, at: Point3) -> FaceId {
    let (f, d) = measure::face_at(b, at).unwrap();
    assert!(d < 1e-9, "no face at {at:?}");
    f
}

fn valid(b: &Brep) {
    let issues = check::check(b);
    assert!(issues.is_empty(), "{issues:?}");
}

/// The relative error of `got` against `want`, printed, and held under `rel`.
fn near(what: &str, got: f64, want: f64, rel: f64) {
    let err = (got - want).abs() / want.abs();
    println!("{what}: {got} against {want}, relative error {err:.1e}");
    assert!(err < rel, "{what}: {got} against {want}");
}

/// The complete elliptic integral `E(m) = ∫₀^{π/2} √(1 − m·sin²θ) dθ`, by the arithmetic-geometric
/// mean: `E = K·(1 − Σ 2ⁿ⁻¹·cₙ²)`, `K = π/(2·AGM(1, √(1 − m)))`, `c₀² = m`.
fn ellipe(m: f64) -> f64 {
    let (mut a, mut g, mut sum, mut pow) = (1.0f64, (1.0 - m).sqrt(), m / 2.0, 0.5);
    for _ in 0..40 {
        let c = (a - g) / 2.0;
        let (an, gn) = ((a + g) / 2.0, (a * g).sqrt());
        pow *= 2.0;
        sum += pow * c * c;
        a = an;
        g = gn;
        if c.abs() < 1e-17 {
            break;
        }
    }
    PI / (2.0 * a) * (1.0 - sum)
}

/// A quarter ellipse at a square corner of the half plane through an axis, `x` from it: the corner
/// at distance `cx`, the ellipse's semi-axis `a` across (`sign` +1 toward larger `x`, −1 toward the
/// axis) and `b` along the axis. The region between the corner and the arc, the rectangle `a × b`
/// less the quarter ellipse, and turned about the axis its volume by Pappus, with the quarter
/// ellipse's centroid `4a/3π` from its centre; and the arc's area `2π∫x ds`, `x = eₓ − sign·a·cos θ`
/// from the ellipse's centre `eₓ = cx + sign·a`: `eₓ·b·E(1 − a²/b²)` less
/// `sign·a·∫₀¹ √(b² − (b² − a²)v²) dv`, which is `½(a + b²/c·asin(c/b))`, `c² = b² − a²`.
fn quarter_rim(cx: f64, a: f64, b: f64, sign: f64) -> (f64, f64, f64) {
    let region = a * b * (1.0 - PI / 4.0);
    let ex = cx + sign * a;
    let moment =
        a * b * (cx + sign * a / 2.0) - PI * a * b / 4.0 * (ex - sign * 4.0 * a / (3.0 * PI));
    let c = (b * b - a * a).sqrt();
    let face = 2.0
        * PI
        * (ex * b * ellipe(c * c / (b * b)) - sign * a * 0.5 * (a + b * b / c * (c / b).asin()));
    (region, 2.0 * PI * moment, face)
}

#[test]
fn a_cylinder_s_rim_takes_a_quarter_ellipse_at_any_size() {
    // The cylinder of radius 5, 10 tall, its top rim rounded 1 across the top and 3 down the side
    // by the quarter ellipse, and the same at a hundredth of the size.
    for k in [1.0, 0.01] {
        let c = cylinder(&Frame::WORLD, 5.0 * k, 10.0 * k, "c").unwrap();
        let rim = edge(&c, Point3::new(5.0 * k, 0.0, 10.0 * k));
        let top = face(&c, Point3::new(0.0, 0.0, 10.0 * k));
        let out = fillet_conic_two_edges(&c, rim, top, 1.0 * k, 3.0 * k, QUARTER, "k").unwrap();
        valid(&out);
        let (_, taken, face) = quarter_rim(5.0, 1.0, 3.0, -1.0);
        near(
            &format!("volume at {k}"),
            measure::volume(&out),
            (250.0 * PI - taken) * k.powi(3),
            1e-12,
        );
        let area = (150.0 * PI - 9.0 * PI - 30.0 * PI + face) * k * k;
        near(&format!("area at {k}"), measure::area(&out), area, 1e-12);
        let names = out.name_counts();
        assert_eq!(names.get("k.round"), Some(&1), "{names:?}");
    }
}

#[test]
fn a_block_s_edge_takes_a_quarter_ellipse() {
    // A 20 × 20 × 10 block's edge between its top and a side, 20 long, rounded 1 across the top
    // and 3 down the side: it loses 3(1 − π/4) along its length, the faces their strips, and the
    // ends the same corner; it gains the quarter ellipse's arc, 3·E(8/9), 20 long.
    let b = block(&Frame::WORLD, Vec3::new(20.0, 20.0, 10.0), "b").unwrap();
    let e = edge(&b, Point3::new(10.0, 20.0, 10.0));
    let top = face(&b, Point3::new(10.0, 10.0, 10.0));
    let out = fillet_conic_two_edges(&b, e, top, 1.0, 3.0, QUARTER, "k").unwrap();
    valid(&out);
    let corner = 3.0 * (1.0 - PI / 4.0);
    near(
        "volume",
        measure::volume(&out),
        4000.0 - 20.0 * corner,
        1e-12,
    );
    let area = 1600.0 - 20.0 - 60.0 + 20.0 * 3.0 * ellipe(8.0 / 9.0) - 2.0 * corner;
    near("area", measure::area(&out), area, 1e-12);
    // The face first named takes the first setback, whichever it is.
    let side = face(&b, Point3::new(10.0, 20.0, 5.0));
    let swapped = fillet_conic_two_edges(&b, e, side, 3.0, 1.0, QUARTER, "k").unwrap();
    near(
        "swapped volume",
        measure::volume(&swapped),
        4000.0 - 20.0 * corner,
        1e-12,
    );
    near("swapped area", measure::area(&swapped), area, 1e-12);
    // With the two setbacks equal it is the conic of one setback.
    let equal = fillet_conic_two_edges(&b, e, top, 2.0, 2.0, 0.5, "k").unwrap();
    let one = fillet_conic(&b, &[e], 2.0, 0.5, "k").unwrap();
    near(
        "equal setbacks",
        measure::volume(&equal),
        measure::volume(&one),
        1e-14,
    );
}

#[test]
fn an_l_s_inside_edge_gains_a_quarter_ellipse() {
    // The L, the square of side 6 less its corner square beyond (3, 3), 4 tall: its inside edge
    // filled 1 out along the wall y = 3 and 2 along the wall x = 3. It gains 2(1 − π/4) along its
    // 4, the walls lose their strips, the top and bottom gain the region, and the blend face is
    // the quarter ellipse's arc, 2·E(3/4), 4 long.
    let pts: Vec<Vec2> = [
        [0.0, 0.0],
        [6.0, 0.0],
        [6.0, 3.0],
        [3.0, 3.0],
        [3.0, 6.0],
        [0.0, 6.0],
    ]
    .iter()
    .map(|p| Vec2::new(p[0], p[1]))
    .collect();
    let names = ["a", "b", "c", "d", "e", "f"];
    let l = extrude(&Profile::polygon(&pts, &names), &Frame::WORLD, 4.0, "l").unwrap();
    let e = edge(&l, Point3::new(3.0, 3.0, 2.0));
    let wall = face(&l, Point3::new(4.5, 3.0, 2.0));
    let out = fillet_conic_two_edges(&l, e, wall, 1.0, 2.0, QUARTER, "k").unwrap();
    valid(&out);
    let region = 2.0 * (1.0 - PI / 4.0);
    near("volume", measure::volume(&out), 108.0 + 4.0 * region, 1e-12);
    let area = 150.0 - 4.0 - 8.0 + 4.0 * 2.0 * ellipe(0.75) + 2.0 * region;
    near("area", measure::area(&out), area, 1e-12);
}

#[test]
fn a_boss_s_foot_gains_a_quarter_ellipse() {
    // A boss of radius 3 standing 5 on a 20 × 20 plate 4 thick, its foot filled 1 out across the
    // plate and 3 up the boss: in the half plane through its axis the corner is (3, 4) and the
    // ellipse's centre (4, 7), the region between them turned about the axis.
    let plate = block(&Frame::WORLD, Vec3::new(20.0, 20.0, 4.0), "p").unwrap();
    let on = Frame::new(Point3::new(10.0, 10.0, 4.0), Vec3::Z, Vec3::X).unwrap();
    let boss = union(&plate, &cylinder(&on, 3.0, 5.0, "b").unwrap()).unwrap();
    let foot = edge(&boss, Point3::new(13.0, 10.0, 4.0));
    let top = face(&boss, Point3::new(18.0, 18.0, 4.0));
    let out = fillet_conic_two_edges(&boss, foot, top, 1.0, 3.0, QUARTER, "k").unwrap();
    valid(&out);
    let (_, added, face) = quarter_rim(3.0, 1.0, 3.0, 1.0);
    near(
        "volume",
        measure::volume(&out),
        1600.0 + 45.0 * PI + added,
        1e-12,
    );
    let area = 1120.0 + 30.0 * PI - PI * (16.0 - 9.0) - 2.0 * PI * 3.0 * 3.0 + face;
    near("area", measure::area(&out), area, 1e-12);
}

#[test]
fn a_conic_of_two_setbacks_refuses_what_it_cannot_build() {
    let b = block(&Frame::WORLD, Vec3::new(20.0, 20.0, 10.0), "b").unwrap();
    let e = edge(&b, Point3::new(10.0, 20.0, 10.0));
    let top = face(&b, Point3::new(10.0, 10.0, 10.0));
    let bottom = face(&b, Point3::new(10.0, 10.0, 0.0));
    let refused = |r: Result<Brep, Error>, why: &str| match r {
        Err(Error::InvalidInput(m)) => assert!(m.contains(why), "{m}"),
        other => panic!("{why}: {:?}", other.map(|b| measure::volume(&b))),
    };
    // A face the edge does not lie on.
    refused(
        fillet_conic_two_edges(&b, e, bottom, 1.0, 3.0, QUARTER, "k"),
        "one of the edge's",
    );
    // Down the side, 10 tall, by 11.
    refused(
        fillet_conic_two_edges(&b, e, top, 1.0, 11.0, QUARTER, "k"),
        "runs past",
    );
    // No setback, and a rho out of its range.
    refused(
        fillet_conic_two_edges(&b, e, top, 0.0, 3.0, QUARTER, "k"),
        "positive",
    );
    refused(
        fillet_conic_two_edges(&b, e, top, 1.0, 3.0, 1.0, "k"),
        "rho",
    );
    // A cylinder's rim set back across the top to its axis.
    let c = cylinder(&Frame::WORLD, 5.0, 10.0, "c").unwrap();
    let rim = edge(&c, Point3::new(5.0, 0.0, 10.0));
    let cap = face(&c, Point3::new(0.0, 0.0, 10.0));
    refused(
        fillet_conic_two_edges(&c, rim, cap, 5.0, 1.0, QUARTER, "k"),
        "axis",
    );
}
