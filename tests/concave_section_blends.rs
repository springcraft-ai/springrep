//! Section blends on concave edges: the region between the edge's corner and the section is added
//! to the solid, as a prism along a straight edge ended on the faces at its ends, or turned about
//! a ring's axis.

use std::f64::consts::PI;

use springrep::{
    Error,
    blend::{fillet_conic, fillet_g2},
    boolean::{difference, union},
    check,
    math::{Frame, Point3, Vec2, Vec3},
    measure,
    primitive::{block, cylinder, sphere},
    profile::Profile,
    sweep::extrude,
    topo::{Brep, EdgeId},
};

fn edge(b: &Brep, at: Point3) -> EdgeId {
    let (e, d) = measure::edge_at(b, at).unwrap();
    assert!(d < 1e-9, "no edge at {at:?}");
    e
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

/// `∫ √(u² + ¼)` and `∫ u²·√(u² + ¼)` over `u` in [−½, ½], in closed form.
fn root_integrals() -> (f64, f64) {
    let q: f64 = 0.5;
    let f0 = |u: f64| 0.5 * (u * (u * u + q * q).sqrt() + q * q * (u / q).asinh());
    let f2 = |u: f64| {
        u * (2.0 * u * u + q * q) * (u * u + q * q).sqrt() / 8.0 - q.powi(4) * (u / q).asinh() / 8.0
    };
    (f0(0.5) - f0(-0.5), f2(0.5) - f2(-0.5))
}

/// The conic of rho ½, a parabola, at a square corner `c` of the half plane through an axis (`x`
/// from it, `y` along it), its legs `a` and `b` square to each other and `d` long. The fan between
/// the corner and the arc is `d²/6`, its centroid `(a + b)/5` from the corner (a third of the
/// triangle, `∫₀^∞ s/(1 + s)⁴ ds` and `∫₀^∞ s/(1 + s)⁶ ds` in `s = t/(1 − t)`). Turned about the
/// axis: the fan's volume by Pappus, and the arc's area, `2π∫x ds` with speed `2√2·d·√(u² + ¼)`
/// and `x`, less its odd part, `cₓ + (¼ + u²)(aₓ + bₓ)` in `u = t − ½`.
fn parabola_rim(c: Vec2, a: Vec2, b: Vec2) -> (f64, f64, f64) {
    let d = a.norm();
    let fan = d * d / 6.0;
    let volume = 2.0 * PI * (c.x + (a.x + b.x) / 5.0) * fan;
    let (i0, i2) = root_integrals();
    let sum = a.x + b.x;
    let face = 2.0 * PI * 2.0 * 2f64.sqrt() * d * ((c.x + 0.25 * sum) * i0 + sum * i2);
    (fan, volume, face)
}

/// An L, the square of side 6 less its corner square of side 3 beyond (3, 3), 4 tall, and its
/// inside edge at (3, 3).
fn ell() -> (Brep, EdgeId) {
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
    (l, e)
}

#[test]
fn a_conic_fills_an_l_s_inside_edge() {
    // The conic of rho ½ set back 1 in the L's inside corner adds the fan between the corner and
    // the parabola, 1/6, along the edge's 4. The walls lose 1 × 4 each to the blend face, the
    // parabola's length 4 long, and the top and bottom gain the fan.
    let (l, e) = ell();
    let out = fillet_conic(&l, &[e], 1.0, 0.5, "k").unwrap();
    valid(&out);
    let (i0, _) = root_integrals();
    let length = 2.0 * 2f64.sqrt() * i0;
    near("volume", measure::volume(&out), 108.0 + 4.0 / 6.0, 1e-12);
    let area = 150.0 - 8.0 + 4.0 * length + 2.0 / 6.0;
    near("area", measure::area(&out), area, 1e-12);
    let names = out.name_counts();
    assert_eq!(names.get("k.round"), Some(&1), "{names:?}");
}

#[test]
fn a_g2_section_fills_an_l_s_inside_edge_as_it_rounds_a_block_s_outside_one() {
    // The G2 section in a square corner bounds the same region whether the corner is the block's
    // or the L's: what it takes from a 4 long edge of a block 6 × 6 × 4 it adds to the L, and the
    // faces' area changes by the same, but for the two ends' fans, lost from the block's end
    // faces and gained on the L's.
    let (l, e) = ell();
    let out = fillet_g2(&l, &[e], 1.0, 0.9, "k").unwrap();
    valid(&out);
    let b = block(&Frame::WORLD, Vec3::new(6.0, 6.0, 4.0), "b").unwrap();
    let outside = edge(&b, Point3::new(6.0, 6.0, 2.0));
    let rounded = fillet_g2(&b, &[outside], 1.0, 0.9, "k").unwrap();
    let fan = (144.0 - measure::volume(&rounded)) / 4.0;
    near("volume", measure::volume(&out), 108.0 + 4.0 * fan, 1e-12);
    let block_change = measure::area(&rounded) - 168.0;
    near(
        "area",
        measure::area(&out),
        150.0 + block_change + 4.0 * fan,
        1e-12,
    );
}

/// A 20 × 20 plate 4 thick with a boss of radius 3 standing 5 on its middle, and the boss's foot.
fn boss() -> (Brep, EdgeId) {
    let plate = block(&Frame::WORLD, Vec3::new(20.0, 20.0, 4.0), "p").unwrap();
    let on = Frame::new(Point3::new(10.0, 10.0, 4.0), Vec3::Z, Vec3::X).unwrap();
    let b = union(&plate, &cylinder(&on, 3.0, 5.0, "b").unwrap()).unwrap();
    let foot = edge(&b, Point3::new(13.0, 10.0, 4.0));
    (b, foot)
}

#[test]
fn a_conic_turns_round_a_boss_s_foot() {
    // The conic of rho ½ set back 1 round the foot: in the half plane through the boss's axis
    // the corner is (3, 4), the legs run out along the plate to (4, 4) and up the boss to (3, 5),
    // and the fan between them and the parabola is added turned about the axis.
    let (b, foot) = boss();
    let out = fillet_conic(&b, &[foot], 1.0, 0.5, "k").unwrap();
    valid(&out);
    let (_, added, face) = parabola_rim(
        Vec2::new(3.0, 4.0),
        Vec2::new(1.0, 0.0),
        Vec2::new(0.0, 1.0),
    );
    near(
        "volume",
        measure::volume(&out),
        1600.0 + 45.0 * PI + added,
        1e-12,
    );
    let area = 1120.0 + 30.0 * PI - PI * (16.0 - 9.0) - 2.0 * PI * 3.0 + face;
    near("area", measure::area(&out), area, 1e-12);
}

#[test]
fn a_conic_turns_round_a_blind_hole_s_floor() {
    // A hole of radius 3 sunk 2 into the plate's top: its floor at z = 2 meets its wall in a
    // concave ring. The conic of rho ½ set back 1 there has its corner at (3, 2) and its legs in
    // along the floor to (2, 2) and up the wall to (3, 3).
    let plate = block(&Frame::WORLD, Vec3::new(20.0, 20.0, 4.0), "p").unwrap();
    let at = Frame::new(Point3::new(10.0, 10.0, 2.0), Vec3::Z, Vec3::X).unwrap();
    let holed = difference(&plate, &cylinder(&at, 3.0, 3.0, "h").unwrap()).unwrap();
    let floor = edge(&holed, Point3::new(13.0, 10.0, 2.0));
    let out = fillet_conic(&holed, &[floor], 1.0, 0.5, "k").unwrap();
    valid(&out);
    let (_, added, face) = parabola_rim(
        Vec2::new(3.0, 2.0),
        Vec2::new(-1.0, 0.0),
        Vec2::new(0.0, 1.0),
    );
    near(
        "volume",
        measure::volume(&out),
        1600.0 - 18.0 * PI + added,
        1e-12,
    );
    let area = 1120.0 + 12.0 * PI - PI * (9.0 - 4.0) - 2.0 * PI * 3.0 + face;
    near("area", measure::area(&out), area, 1e-12);
}

#[test]
fn a_g2_section_turns_round_a_boss_s_foot() {
    // The G2 section round the foot adds its fan turned about the axis: between the fan turned at
    // the contacts' radii, 3 and 4, by Pappus, its area the block's edge's loss per unit length.
    let (b, foot) = boss();
    let out = fillet_g2(&b, &[foot], 1.0, 0.9, "k").unwrap();
    valid(&out);
    let cube = block(&Frame::WORLD, Vec3::new(10.0, 10.0, 10.0), "c").unwrap();
    let top = edge(&cube, Point3::new(10.0, 5.0, 10.0));
    let fan = (1000.0 - measure::volume(&fillet_g2(&cube, &[top], 1.0, 0.9, "k").unwrap())) / 10.0;
    let added = measure::volume(&out) - 1600.0 - 45.0 * PI;
    let (lo, hi) = (2.0 * PI * 3.0 * fan, 2.0 * PI * 4.0 * fan);
    assert!(added > lo && added < hi, "{added} not in ({lo}, {hi})");
}

#[test]
fn a_section_blend_on_a_tangent_edge_is_refused() {
    // A cylinder of radius 5 capped by the half ball of radius 5: the rim between them is an edge
    // between faces meeting at a half turn, neither convex nor concave, and no section fits.
    let c = cylinder(&Frame::WORLD, 5.0, 10.0, "c").unwrap();
    let cap = Frame::new(Point3::new(0.0, 0.0, 10.0), Vec3::Z, Vec3::X).unwrap();
    let capped = union(&c, &sphere(&cap, 5.0, "s").unwrap()).unwrap();
    let rim = edge(&capped, Point3::new(5.0, 0.0, 10.0));
    for r in [
        fillet_conic(&capped, &[rim], 1.0, 0.5, "k"),
        fillet_g2(&capped, &[rim], 1.0, 0.9, "k"),
    ] {
        match r {
            Err(Error::InvalidInput(m)) => assert!(m.contains("tangentially"), "{m}"),
            other => panic!("{:?}", other.map(|b| measure::volume(&b))),
        }
    }
}
