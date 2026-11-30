//! A section blend ends where its edge does: other parts of the solid on along the edge's line,
//! or round the rest of its ring, keep their edges, and the blend's section stops on the face at
//! each end of its edge, whether it runs out there into air or into a wall.

use std::f64::consts::PI;

use springrep::{
    Error,
    blend::{fillet_conic, fillet_g2},
    boolean::difference,
    check,
    math::{Frame, Point3, Vec2, Vec3},
    measure,
    primitive::{block, cylinder},
    profile::{NamedSegment, Profile, ProfileLoop, Segment},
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

/// The profile `pts` in the xz plane, run 20 along y from y = 0.
fn upright(pts: &[[f64; 2]]) -> Brep {
    let pts: Vec<Vec2> = pts.iter().map(|p| Vec2::new(p[0], p[1])).collect();
    let names: Vec<String> = (0..pts.len()).map(|i| format!("s{i}")).collect();
    let names: Vec<&str> = names.iter().map(String::as_str).collect();
    let xz = Frame::new(Point3::ZERO, -Vec3::Y, Vec3::X).unwrap();
    extrude(&Profile::polygon(&pts, &names), &xz, 20.0, "u").unwrap()
}

/// The conic of rho ½ set back `d` at a square corner, a parabola: the fan it takes from the
/// corner, `d²/6` (a third of the triangle on its legs), and its length, `2√2·d·∫√(u² + ¼)` over
/// `u` in [−½, ½] for the parabola `(1 − t)²a + t²b` about the corner.
fn parabola(d: f64) -> (f64, f64) {
    let q: f64 = 0.5;
    let f0 = |u: f64| 0.5 * (u * (u * u + q * q).sqrt() + q * q * (u / q).asinh());
    (d * d / 6.0, 2.0 * 2f64.sqrt() * d * (f0(0.5) - f0(-0.5)))
}

#[test]
fn a_section_blend_leaves_the_far_side_of_a_slot_alone() {
    // A U, two blocks 10 wide and 10 tall either side of a slot 10 wide and 5 deep, 20 long.
    // The left block's front top edge, 10 long, takes the conic of rho ½ set back 1, which ran on
    // across the slot and took the right block's edge too: now only its own 10. Its ends lose
    // the fan, on the block's left side and on the slot's wall.
    let u = upright(&[
        [0.0, 0.0],
        [30.0, 0.0],
        [30.0, 10.0],
        [20.0, 10.0],
        [20.0, 5.0],
        [10.0, 5.0],
        [10.0, 10.0],
        [0.0, 10.0],
    ]);
    let e = edge(&u, Point3::new(5.0, 0.0, 10.0));
    let out = fillet_conic(&u, &[e], 1.0, 0.5, "k").unwrap();
    valid(&out);
    let (fan, length) = parabola(1.0);
    near("volume", measure::volume(&out), 5000.0 - 10.0 * fan, 1e-12);
    let area = 2300.0 - 10.0 - 10.0 + 10.0 * length - 2.0 * fan;
    near("area", measure::area(&out), area, 1e-12);
    edge(&out, Point3::new(25.0, 0.0, 10.0));
    // A G2 section there takes what it takes from a lone block's edge of the same length.
    let lone = block(&Frame::WORLD, Vec3::new(10.0, 20.0, 10.0), "b").unwrap();
    let own = edge(&lone, Point3::new(5.0, 0.0, 10.0));
    let g2 = fillet_g2(&u, &[e], 1.0, 1.2, "k").unwrap();
    valid(&g2);
    let want = 2000.0 - measure::volume(&fillet_g2(&lone, &[own], 1.0, 1.2, "k").unwrap());
    near("G2 taken", 5000.0 - measure::volume(&g2), want, 1e-12);
    edge(&g2, Point3::new(25.0, 0.0, 10.0));
}

#[test]
fn a_section_blend_running_into_a_wall_stops_on_it() {
    // Two steps, the lower 10 tall from x = 0 to 10, the upper 20 tall from 10 to 20, 20 long:
    // the lower step's front top edge runs into the upper step's wall. Its conic, rho ½ set back
    // 1, cut a groove on into the upper step; now it stops on the wall's plane, the fan it takes
    // from the lower step's left side opened up on the upper step as a new face.
    let steps = upright(&[
        [0.0, 0.0],
        [20.0, 0.0],
        [20.0, 20.0],
        [10.0, 20.0],
        [10.0, 10.0],
        [0.0, 10.0],
    ]);
    let e = edge(&steps, Point3::new(5.0, 0.0, 10.0));
    let out = fillet_conic(&steps, &[e], 1.0, 0.5, "k").unwrap();
    valid(&out);
    let (fan, length) = parabola(1.0);
    near("volume", measure::volume(&out), 6000.0 - 10.0 * fan, 1e-12);
    let area = 2200.0 - 10.0 - 10.0 + 10.0 * length - fan + fan;
    near("area", measure::area(&out), area, 1e-12);
    // The upper step's front is whole: its corner at (10, 0, 10) to (10, 0, 20) is still there.
    edge(&out, Point3::new(10.0, 0.0, 15.0));
}

#[test]
fn an_arc_of_a_ring_ends_on_the_walls_of_a_notch() {
    // The cylinder of radius 5, 10 tall, with the quarter x < 0, y < 0 cut 2 deep from its top:
    // the rim left is three quarters of the circle, ending on the notch's two walls, planes
    // through the axis. The conic of rho ½ set back 2 on it takes three quarters of what it takes
    // from the whole rim, and each wall loses the section's fan.
    let c = cylinder(&Frame::WORLD, 5.0, 10.0, "c").unwrap();
    let notch = block(
        &Frame::new(Point3::new(-6.0, -6.0, 8.0), Vec3::Z, Vec3::X).unwrap(),
        Vec3::new(6.0, 6.0, 3.0),
        "n",
    )
    .unwrap();
    let notched = difference(&c, &notch).unwrap();
    let rim = edge(&notched, Point3::new(5.0, 0.0, 10.0));
    let out = fillet_conic(&notched, &[rim], 2.0, 0.5, "k").unwrap();
    valid(&out);
    // The section's fan from the corner (5, 10) is 2²/6, its centroid (2, 2)/5 in from the
    // corner; the blend face is the parabola's length times its centroid's radius, as in the
    // whole rim's case.
    let (fan, _) = parabola(2.0);
    let taken = 2.0 * PI * (5.0 - 0.4) * fan;
    near(
        "volume",
        measure::volume(&out),
        250.0 * PI - 12.5 * PI - 0.75 * taken,
        1e-10,
    );
    let q: f64 = 0.5;
    let f0 = |u: f64| 0.5 * (u * (u * u + q * q).sqrt() + q * q * (u / q).asinh());
    let f2 = |u: f64| {
        u * (2.0 * u * u + q * q) * (u * u + q * q).sqrt() / 8.0 - q.powi(4) * (u / q).asinh() / 8.0
    };
    let (i0, i2) = (f0(0.5) - f0(-0.5), f2(0.5) - f2(-0.5));
    // x = 5 − 2(¼ + u²)·… along the parabola (3, 10) → (5, 8) about the corner (5, 10).
    let face = 2.0 * PI * 2.0 * 2f64.sqrt() * 2.0 * ((5.0 - 0.5) * i0 - 2.0 * i2);
    let before = 25.0 * PI + 0.75 * 25.0 * PI + 0.25 * 25.0 * PI + 95.0 * PI + 20.0;
    let area = before - 0.75 * (16.0 * PI + 20.0 * PI) + 0.75 * face - 2.0 * fan;
    near("area", measure::area(&out), area, 1e-10);
}

#[test]
fn an_arc_of_a_ring_ends_on_the_walls_of_a_groove() {
    // The cylinder of radius 5, 10 tall, with a groove 2 wide and 2 deep across its top between
    // x = −1 and 1: two arcs of its rim either side, ending on the groove's walls, planes beside
    // the axis. The conic of rho ½ set back 1 on the arc at x > 1 took the other arc too; now it
    // takes only the ring's part beyond x = 1: the section region R turned through the angle
    // 2·acos(1/r) at each radius r, `∬_R 2r·acos(1/r) dr dz`, by Green's theorem the integral of
    // `F(r) = r²·acos(1/r) − √(r² − 1)` along R's outline, `dz` along it: on the side r = 5 in
    // closed form, along the parabola by Gauss–Legendre to rounding.
    let c = cylinder(&Frame::WORLD, 5.0, 10.0, "c").unwrap();
    let groove = block(
        &Frame::new(Point3::new(-1.0, -6.0, 8.0), Vec3::Z, Vec3::X).unwrap(),
        Vec3::new(2.0, 12.0, 3.0),
        "g",
    )
    .unwrap();
    let grooved = difference(&c, &groove).unwrap();
    let before = measure::volume(&grooved);
    let rim = edge(&grooved, Point3::new(5.0, 0.0, 10.0));
    let out = fillet_conic(&grooved, &[rim], 1.0, 0.5, "k").unwrap();
    valid(&out);
    edge(&out, Point3::new(-5.0, 0.0, 10.0));
    let big_f = |r: f64| r * r * (1.0 / r).acos() - (r * r - 1.0).sqrt();
    // Down the side from (5, 10) to (5, 9), then the parabola from (5, 9) back to (4, 10).
    let side = big_f(5.0) * (9.0 - 10.0);
    let gauss = [
        (0.0, 0.568_888_888_888_888_9),
        (-0.538_469_310_105_683_1, 0.478_628_670_499_366_5),
        (0.538_469_310_105_683_1, 0.478_628_670_499_366_5),
        (-0.906_179_845_938_664, 0.236_926_885_056_189_1),
        (0.906_179_845_938_664, 0.236_926_885_056_189_1),
    ];
    let n = 400;
    let mut along = 0.0;
    for k in 0..n {
        for (x, w) in gauss {
            let t = (k as f64 + 0.5 + 0.5 * x) / n as f64;
            // (1 − t)²·(5, 9) + 2t(1 − t)·(5, 10) + t²·(4, 10).
            let r = 5.0 - t * t;
            let dz = 2.0 * (1.0 - t);
            along += w * 0.5 / n as f64 * big_f(r) * dz;
        }
    }
    let taken = (side + along).abs();
    // The blend face meets the groove's walls on curves the kernel holds to its tolerance, not in
    // closed form, so the volume is good to that.
    near("volume taken", before - measure::volume(&out), taken, 1e-8);
}

#[test]
fn a_section_blend_ending_on_a_curved_face_is_refused() {
    // A stadium, the straight sides from x = 0 to 10 at y = ±3 and a half disc of radius 3 at
    // each end, 4 tall. The top edge along the side y = 3 ends where the side runs on into the
    // round end, a face that is not flat: the prism its conic was cut with ran on along y = 3 and
    // grooved the round end beyond the edge. It is refused.
    let arc = |cx: f64, start: f64| {
        NamedSegment::new(
            Segment::Arc {
                center: Vec2::new(cx, 0.0),
                radius: 3.0,
                start,
                sweep: PI,
            },
            "end",
        )
    };
    let line = |a: [f64; 2], b: [f64; 2]| {
        NamedSegment::new(
            Segment::Line {
                a: Vec2::new(a[0], a[1]),
                b: Vec2::new(b[0], b[1]),
            },
            "side",
        )
    };
    let stadium = Profile {
        loops: vec![ProfileLoop {
            segments: vec![
                line([0.0, -3.0], [10.0, -3.0]),
                arc(10.0, -PI / 2.0),
                line([10.0, 3.0], [0.0, 3.0]),
                arc(0.0, PI / 2.0),
            ],
        }],
    };
    let s = extrude(&stadium, &Frame::WORLD, 4.0, "s").unwrap();
    let e = edge(&s, Point3::new(5.0, 3.0, 4.0));
    match fillet_conic(&s, &[e], 1.0, 0.5, "k") {
        Err(Error::Unsupported(m)) => assert!(m.contains("not flat"), "{m}"),
        other => panic!("{:?}", other.map(|b| measure::volume(&b))),
    }
}
