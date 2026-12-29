//! Offsets beside a face narrower than the distance: the riser of a low step, a shoulder's ring.
//! The round is about the edge as it was before the move, cut off by the face past the narrow one,
//! however little of the narrow face there is for it to touch.
//!
//! About an edge a distance `d` below a side `u` higher, `u < d`, the circle of radius `d` meets
//! the side moved in by `d` at `t = √(d² − (d − u)²)` across from the edge. With
//! `G(z) = ½(z·√(d² − z²) + d²·asin(z/d))`, whose derivative is `√(d² − z²)`, the points under
//! the moved side and outside the circle, over the lower side moved in, are
//! `d·t − G(t) + u·(d − t)` of the section.

use std::f64::consts::PI;

use springrep::{
    boolean::{difference, union},
    check::check,
    distance::Nearest,
    edit::{Wall, offset, shell_rounded},
    geom::Surface,
    math::{Frame, Vec2, Vec3},
    measure::{face_samples, volume},
    primitive::{block, cylinder},
    profile::Profile,
    sweep::extrude,
    topo::{Brep, FaceId},
};

fn prism(pts: &[(f64, f64)], frame: &Frame, h: f64) -> Brep {
    let pts: Vec<Vec2> = pts.iter().map(|&(x, y)| Vec2::new(x, y)).collect();
    let names: Vec<String> = (0..pts.len()).map(|i| format!("e{i}")).collect();
    let names: Vec<&str> = names.iter().map(String::as_str).collect();
    extrude(&Profile::polygon(&pts, &names), frame, h, "s").unwrap()
}

/// A plate 20 wide whose upper side steps up by `u` at x = 10, the riser leaning `lean` across.
fn step(u: f64, lean: f64) -> [(f64, f64); 6] {
    let top = 10.0 + u;
    [
        (0.0, 0.0),
        (20.0, 0.0),
        (20.0, 10.0),
        (10.0, 10.0),
        (10.0 + lean, top),
        (0.0, top),
    ]
}

fn named(b: &Brep, name: &str) -> Vec<FaceId> {
    b.face_ids()
        .filter(|&f| b.face(f).names.iter().any(|n| n.to_string() == name))
        .collect()
}

fn close(got: f64, want: f64) {
    assert!(
        (got - want).abs() <= 1e-9 * want.abs().max(1.0),
        "{got:.12} against {want:.12}: off by {:e}",
        got - want
    );
}

/// `s` offset by `by`, valid, and every point sampled on it `|by|` from the outside of `s`.
fn moved(s: &Brep, by: f64) -> Brep {
    let out = offset(s, by, "o").unwrap();
    let issues = check(&out);
    assert!(issues.is_empty(), "{issues:?}");
    let from = Nearest::boundary(s).unwrap();
    for f in out.face_ids() {
        for (p, _) in face_samples(&out, f, 5) {
            let d = from.to(p).unwrap().distance;
            assert!((d - by.abs()).abs() <= 1e-7, "{d} from {p:?}, not {by}");
        }
    }
    out
}

/// `G` above.
fn half_disc(z: f64, d: f64) -> f64 {
    0.5 * (z * (d * d - z * z).max(0.0).sqrt() + d * d * (z / d).min(1.0).asin())
}

/// How far across from the edge its circle meets the side `u` above, moved in by `d`.
fn reach(u: f64, d: f64) -> f64 {
    let w = (d - u).max(0.0);
    (d * d - w * w).sqrt()
}

/// The section between the lower side moved in, the higher one and the circle.
fn beside(u: f64, d: f64) -> f64 {
    let (u, t) = (u.min(d), reach(u, d));
    d * t - half_disc(t, d) + u * (d - t)
}

/// `π∫(ρ ± √(d² − z²))² dz` from 0 to `t`: a round about a circle of radius `ρ`, turned.
fn turned(rho: f64, side: f64, t: f64, d: f64) -> f64 {
    PI * (rho * rho * t + 2.0 * side * rho * half_disc(t, d) + d * d * t - t.powi(3) / 3.0)
}

#[test]
fn a_plate_shrunk_past_a_step_s_height_keeps_the_round_about_its_edge() {
    let tilted = Frame::new(
        Vec3::new(3.0, -40.0, 7.0),
        Vec3::new(0.36, 0.48, 0.8),
        Vec3::new(0.8, -0.6, 0.0),
    )
    .unwrap();
    for d in [1.0, 2.5] {
        for u in [3.0, 1.2, 1.0, 0.999, 0.9, 0.5, 0.1, 0.001] {
            for frame in [Frame::WORLD, tilted] {
                let out = moved(&prism(&step(u, 0.0), &frame, 10.0), -d);
                // The lower part, the higher one left of the moved riser, and the round.
                let section =
                    (20.0 - 2.0 * d) * (10.0 - 2.0 * d) + (10.0 - 2.0 * d) * u + beside(u, d);
                close(volume(&out), (10.0 - 2.0 * d) * section);
                let round = named(&out, "o.round_0");
                assert_eq!(round.len(), 1, "d = {d}, u = {u}");
                let Surface::Cylinder(c) = &out.face(round[0]).surface else {
                    panic!("d = {d}, u = {u}: {:?}", out.face(round[0]).surface);
                };
                let edge = frame.to_world(Vec3::new(10.0, 10.0, 0.0));
                assert!((c.radius - d).abs() <= 1e-9);
                assert!((edge - c.frame.origin).cross(c.frame.z).norm() <= 1e-9);
            }
        }
    }
}

#[test]
fn a_step_as_high_as_the_distance_keeps_its_round_under_a_side_that_barely_slopes() {
    // The higher side rises to the right by `slope`, from as high over the edge as the plate is
    // shrunk: moved in, it cuts the moved riser that much below where the circle touches it, for
    // the smaller slopes too little for the two to part by the tolerance.
    let d = 1.0f64;
    let tilted = Frame::from_axis(Vec3::X, Vec3::new(1.0, 2.0, 2.0)).unwrap();
    for slope in [1e-6, 1e-5, 1e-4, 4e-4, 5e-4, 1e-3, 1e-2] {
        let mut pts = step(d, 0.0);
        pts[5].1 -= 10.0 * slope;
        let down = d * slope.hypot(1.0);
        // The section under the moved side at `x`, over the moved lower one.
        let over = |x: f64| 10.0 + d - slope * (10.0 - x) - down - (10.0 - d);
        // Beside the riser the side leaves off a wedge under it, `h³/6` to the leading order.
        let h = d - over(10.0 - d);
        let wedge = h.powi(3) / 6.0;
        let section = 18.0 * 8.0 + 8.0 * over(5.0) + (1.0 - PI / 4.0) * d * d - wedge;
        for frame in [Frame::WORLD, tilted] {
            let out = moved(&prism(&pts, &frame, 10.0), -d);
            let got = volume(&out);
            assert!((got - 8.0 * section).abs() <= 1e-6, "slope {slope}: {got}");
        }
    }
}

#[test]
fn a_low_step_s_other_faces_keep_their_names_and_only_the_riser_goes() {
    let s = prism(&step(0.5, 0.0), &Frame::WORLD, 10.0);
    let out = moved(&s, -1.0);
    let mut names: Vec<String> = out
        .face_ids()
        .flat_map(|f| out.face(f).names.iter().map(|n| n.to_string()))
        .collect();
    names.sort();
    let want = [
        "o.round_0",
        "s.e0",
        "s.e1",
        "s.e2",
        "s.e4",
        "s.e5",
        "s.end",
        "s.start",
    ];
    assert_eq!(names, want);
}

#[test]
fn a_low_riser_leaning_either_way_leaves_the_same_round() {
    // The circle meets the moved upper side before it could touch the moved riser, so how the
    // riser leans changes nothing, leaning out over the lower side included.
    let (d, u) = (1.0f64, 0.4);
    for degrees in [-20.0f64, 0.0, 20.0, 45.0] {
        let lean = u * degrees.to_radians().tan();
        let out = moved(&prism(&step(u, lean), &Frame::WORLD, 10.0), -d);
        close(volume(&out), 8.0 * (144.0 + 8.0 * u + beside(u, d)));
    }
}

#[test]
fn low_steps_in_a_row_leave_the_rounds_cut_by_one_another() {
    // Three risers `u` high, each `w` further left, narrower than the circles about their feet at
    // (12 − i·w, 10 + i·u) are wide: two in a row cross on the line half way between them.
    let d = 1.0f64;
    for (u, w) in [(0.5, 0.5), (0.3, 0.4), (0.4, 0.3)] {
        let mut pts = vec![(0.0, 0.0), (20.0, 0.0), (20.0, 10.0)];
        let edges: Vec<(f64, f64)> = (0..3)
            .map(|i| (12.0 - w * f64::from(i), 10.0 + u * f64::from(i)))
            .collect();
        for &(x, y) in &edges {
            pts.extend([(x, y), (x, y + u)]);
        }
        let top = 10.0 + 3.0 * u;
        pts.push((0.0, top));
        let out = moved(&prism(&pts, &Frame::WORLD, 10.0), -d);
        let apart = u.hypot(w);
        let crossing = |x: f64| {
            let down = (d * d - 0.25 * apart * apart).sqrt();
            x - 0.5 * w - down * u / apart
        };
        // Under the first lower side, then under each circle from its right end to its left.
        let mut section = 8.0 * (19.0 - edges[0].0);
        let mut right = edges[0].0;
        for (i, &(x, y)) in edges.iter().enumerate() {
            let left = if i < 2 { crossing(x) } else { x - reach(u, d) };
            section +=
                (right - left) * (y - 1.0) - half_disc(x - left, d) + half_disc(x - right, d);
            right = left;
        }
        section += (right - 1.0) * (top - 2.0);
        close(volume(&out), 8.0 * section);
    }
}

#[test]
fn low_steps_further_apart_leave_both_rounds_whole() {
    // Two risers `u` high, from a few distances apart to well out of each other's way. Near ten
    // apart one's round only just reaches where the other's face is run on.
    let (u, d) = (0.5, 1.0);
    for apart in [3.0, 7.0, 9.6, 10.0, 10.4, 12.0] {
        let pts = [
            (0.0, 0.0),
            (30.0, 0.0),
            (30.0, 10.0),
            (24.0, 10.0),
            (24.0, 10.0 + u),
            (24.0 - apart, 10.0 + u),
            (24.0 - apart, 10.0 + 2.0 * u),
            (0.0, 10.0 + 2.0 * u),
        ];
        let out = moved(&prism(&pts, &Frame::WORLD, 10.0), -d);
        let section = 28.0 * 8.0 + (22.0 + 22.0 - apart) * u + 2.0 * beside(u, d);
        close(volume(&out), 8.0 * section);
    }
}

#[test]
fn a_low_boss_shrinks_to_a_neck_flaring_from_its_foot() {
    // A boss of radius 4 standing `u` out of a plate: at `h` over the plate's moved top, up to
    // `u`, the circle about its foot has taken `√(d² − (d − h)²)` off its radius.
    let (d, r) = (1.0f64, 4.0);
    for u in [0.9, 0.5, 0.2] {
        let plate = block(&Frame::WORLD, Vec3::new(20.0, 16.0, 8.0), "plate").unwrap();
        let foot = Frame::WORLD.translated(Vec3::new(10.0, 8.0, 5.0));
        let boss = cylinder(&foot, r, 3.0 + u, "boss").unwrap();
        let out = moved(&union(&plate, &boss).unwrap(), -d);
        let neck = turned(r, -1.0, d, d) - turned(r, -1.0, d - u, d);
        close(volume(&out), 18.0 * 14.0 * 6.0 + neck);
    }
}

#[test]
fn a_shaft_with_a_narrow_shoulder_keeps_the_round_about_its_edge_both_ways() {
    // A shaft of radius 6 up to z = 8 and `u` less up to 14, a shoulder `u` wide. Shrunk, the
    // round is about the shoulder's inner edge and ends on the wide part's side; grown, about its
    // outer edge and on the narrow part's.
    let d = 1.0f64;
    for u in [0.9, 0.5, 0.2, 0.05] {
        let wide = cylinder(&Frame::WORLD, 6.0, 8.0, "wide").unwrap();
        let slim = cylinder(&Frame::WORLD, 6.0 - u, 14.0, "slim").unwrap();
        let shaft = union(&wide, &slim).unwrap();
        let (t, r) = (reach(u, d), 6.0 - u);
        close(
            volume(&moved(&shaft, -d)),
            PI * 25.0 * (7.0 - t) + turned(r, -1.0, t, d) + PI * (r - d).powi(2) * 5.0,
        );
        close(
            volume(&moved(&shaft, d)),
            turned(6.0, 1.0, d, d)
                + PI * 49.0 * 8.0
                + turned(6.0, 1.0, t, d)
                + PI * (r + d).powi(2) * (6.0 - t)
                + turned(r, 1.0, d, d),
        );
    }
}

#[test]
fn a_shallow_groove_round_a_shaft_grows_and_shrinks_about_its_edges() {
    // A shaft of radius 6, 20 long, its middle 4 turned down by `u`.
    let d = 1.0f64;
    for u in [0.9, 0.5, 0.2] {
        let shaft = cylinder(&Frame::WORLD, 6.0, 20.0, "shaft").unwrap();
        let at = |z: f64| Frame::WORLD.translated(Vec3::Z * z);
        let ring = difference(
            &cylinder(&at(8.0), 9.0, 4.0, "ring").unwrap(),
            &cylinder(&at(7.0), 6.0 - u, 6.0, "hole").unwrap(),
        )
        .unwrap();
        let grooved = difference(&shaft, &ring).unwrap();
        let (t, r) = (reach(u, d), 6.0 - u);
        // Shrunk, the groove is wider by a round at each end, about its floor's edges.
        close(
            volume(&moved(&grooved, -d)),
            2.0 * (PI * 25.0 * (7.0 - t) + turned(r, -1.0, t, d)) + PI * (r - d).powi(2) * 4.0,
        );
        // Grown, it is narrower by one, about its mouth's.
        close(
            volume(&moved(&grooved, d)),
            2.0 * (turned(6.0, 1.0, d, d) + PI * 49.0 * 8.0 + turned(6.0, 1.0, t, d))
                + PI * (r + d).powi(2) * (4.0 - 2.0 * t),
        );
    }
}

#[test]
fn a_round_shell_s_wall_beside_a_low_step_is_round_about_its_edge() {
    // The cavity is the section shrunk by 1, open at the top or `10 − 2` tall inside.
    let (u, d) = (0.5, 1.0);
    let s = prism(&step(u, 0.0), &Frame::WORLD, 10.0);
    let section = 144.0 + 8.0 * u + beside(u, d);
    for (open, deep) in [(named(&s, "s.end"), 9.0), (vec![], 8.0)] {
        let out = shell_rounded(&s, &open, d, Wall::Inward, "w").unwrap();
        let issues = check(&out);
        assert!(issues.is_empty(), "{issues:?}");
        close(volume(&out), 10.0 * (200.0 + 10.0 * u) - deep * section);
    }
}

#[test]
fn a_round_shell_outside_a_low_boss_is_round_about_its_top_edge() {
    // A boss of radius 4 standing `u` out of a plate 40 square and 8 high, open below. Outside,
    // over the plate's moved top, is what the circle about the boss's top edge leaves.
    let (d, r) = (1.0f64, 4.0);
    let plate = block(&Frame::WORLD, Vec3::new(40.0, 40.0, 8.0), "plate").unwrap();
    let foot = Frame::WORLD.translated(Vec3::new(20.0, 20.0, 5.0));
    for u in [0.8, 0.5, 0.2] {
        let boss = cylinder(&foot, r, 3.0 + u, "boss").unwrap();
        let s = union(&plate, &boss).unwrap();
        let out = shell_rounded(&s, &named(&s, "plate.start"), d, Wall::Outward, "w").unwrap();
        let issues = check(&out);
        assert!(issues.is_empty(), "{issues:?}");
        // The plate's top and sides, and the quarter rounds and eighths of a ball between them.
        let wall = 1600.0 + 160.0 * 8.0 + PI / 4.0 * (160.0 + 4.0 * 8.0) + 2.0 * PI / 3.0;
        let over = turned(r, 1.0, d, d) - turned(r, 1.0, d - u, d);
        close(volume(&out), wall + over - PI * r * r * u);
    }
}
