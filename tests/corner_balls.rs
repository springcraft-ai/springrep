//! Fillets meeting at a corner where three faces meet, planes or curved, closed with the ball that
//! touches all three, against volume and area the tests derive in closed form.

use std::f64::consts::PI;

use springrep::{
    Error,
    blend::{fillet, fillet_edges},
    boolean::{difference, union},
    check,
    math::{Frame, Vec2, Vec3},
    measure,
    mesh::{self, MeshOptions},
    profile::{NamedSegment, Profile, ProfileLoop, Segment},
    sweep::extrude,
    topo::{Brep, EdgeId},
};

fn at_z(z: f64) -> Frame {
    Frame::new(Vec3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap()
}

fn arc(center: Vec2, radius: f64, start: f64, sweep: f64, name: &str) -> NamedSegment {
    NamedSegment::new(
        Segment::Arc {
            center,
            radius,
            start,
            sweep,
        },
        name,
    )
}

fn outline(segments: Vec<NamedSegment>) -> Profile {
    Profile {
        loops: vec![ProfileLoop { segments }],
    }
}

/// The half disc of `radius` on y ≥ 0: its arc `round` and its diameter `flat`.
fn half_disc(radius: f64) -> Profile {
    outline(vec![
        arc(Vec2::ZERO, radius, 0.0, PI, "round"),
        NamedSegment::new(
            Segment::Line {
                a: Vec2::new(-radius, 0.0),
                b: Vec2::new(radius, 0.0),
            },
            "flat",
        ),
    ])
}

fn kinds(b: &Brep, kind: &str) -> usize {
    b.face_ids()
        .filter(|&f| b.face(f).surface.kind() == kind)
        .count()
}

fn assert_solid(b: &Brep, volume: f64, area: f64) {
    let issues = check::check(b);
    assert!(issues.is_empty(), "{issues:?}");
    let (v, a) = (measure::volume(b), measure::area(b));
    eprintln!(
        "volume {v} against {volume} ({:.1e}), area {a} against {area} ({:.1e})",
        (v - volume).abs() / volume,
        (a - area).abs() / area
    );
    assert!(
        (v - volume).abs() <= 1e-9 * volume,
        "volume {v} against {volume}"
    );
    assert!((a - area).abs() <= 1e-9 * area, "area {a} against {area}");
    let m = mesh::tessellate(b, &MeshOptions::new(0.2, 0.5)).unwrap();
    for s in b.solid_ids() {
        assert!(mesh::report(b, &m, s).watertight());
    }
}

/// The circular segment of the disc of radius `rho` about the origin on y ≥ `y`: its area and
/// perimeter. The chord subtends θ = 2·acos(y/ρ) at the centre.
fn segment(rho: f64, y: f64) -> (f64, f64) {
    let theta = 2.0 * (y / rho).acos();
    (
        rho * rho * (theta - theta.sin()) / 2.0,
        rho * theta + 2.0 * (rho * rho - y * y).sqrt(),
    )
}

/// The volume and area of a convex prism over a section of area `a` and perimeter `p`, `length`
/// long, grown by `r`: Steiner's formula V + S·r + M·r² + 4πr³/3 and S + 2M·r + 4πr², where S =
/// 2a + p·length and M, the integral of mean curvature, is π·length from the side (its turning,
/// a whole turn, times half the length, whether at an edge or over a curved side) and πp/2 from
/// the two rims, which turn a quarter turn each.
fn grown_prism(a: f64, p: f64, length: f64, r: f64) -> (f64, f64) {
    let s = 2.0 * a + p * length;
    let m = PI * length + PI * p / 2.0;
    (
        a * length + s * r + m * r * r + 4.0 * PI * r.powi(3) / 3.0,
        s + 2.0 * m * r + 4.0 * PI * r * r,
    )
}

#[test]
fn every_edge_of_a_half_cylinder_rounds_to_its_inner_segment_grown() {
    // A half cylinder of radius 5 and length 10 has at each of its four corners a plane end, the
    // plane through the axis and the cylinder, and its rounds there run along a semicircle, a
    // diameter and a side line. A convex body rounded at r along every edge is the body of the
    // points r in from all its faces, grown by r (its morphological opening): here the prism over
    // the segment of the disc of radius 5 − r on y ≥ r, from r to 10 − r along the axis. Its
    // volume and area follow from Steiner's formula ([`grown_prism`]). Taken piece by piece they
    // are the half cylinder less each round's material, (1 − π/4)·r² a unit of length along a
    // straight edge and that section turned about the axis (Pappus) along a semicircle, each
    // stopped at the section through its corner ball's centre, less the material the four corner
    // patches take, each a spherical triangle of the ball: Steiner's terms sum all of these at
    // once, the patches' areas to the 4πr² of one whole ball.
    let body = extrude(&half_disc(5.0), &at_z(0.0), 10.0, "h").unwrap();
    let edges: Vec<EdgeId> = body.edge_ids().collect();
    // Up to just under 2.5, where the balls at the ends of a diameter meet.
    for r in [1.0, 0.25, 2.0, 2.4, 2.49] {
        let out = fillet_edges(&body, &edges, r, "f").unwrap();
        let (a, p) = segment(5.0 - r, r);
        let (volume, area) = grown_prism(a, p, 10.0 - 2.0 * r, r);
        assert_solid(&out, volume, area);
        assert_eq!(kinds(&out, "sphere"), 4);
    }
    // The same by the faces' names.
    let pairs = [
        ("h.round", "h.start"),
        ("h.round", "h.end"),
        ("h.flat", "h.start"),
        ("h.flat", "h.end"),
        ("h.round", "h.flat"),
    ];
    let named = fillet(&body, &pairs, 1.0, "f").unwrap();
    let (a, p) = segment(4.0, 1.0);
    let (volume, area) = grown_prism(a, p, 8.0, 1.0);
    assert_solid(&named, volume, area);
}

#[test]
fn every_edge_of_a_lens_prism_rounds_to_its_inner_lens_grown() {
    // The prism over the lens where the discs of radius 5 about (±3, 0) overlap, 8 long: each
    // corner is a plane end and both cylinders, its rounds two arcs and the line where the
    // cylinders meet. The points r in lie over the lens of the discs of radius ρ = 5 − r about the
    // same centres, each arc of which turns through 2α about its centre, cos α = 3/ρ: of area
    // 2ρ²(α − sin α·cos α) and perimeter 4ρα, from r to 8 − r along the prism.
    let (radius, gap) = (5.0f64, 3.0f64);
    let half = (gap / radius).acos();
    let profile = outline(vec![
        arc(Vec2::new(-gap, 0.0), radius, -half, 2.0 * half, "right"),
        arc(Vec2::new(gap, 0.0), radius, PI - half, 2.0 * half, "left"),
    ]);
    let body = extrude(&profile, &at_z(0.0), 8.0, "lens").unwrap();
    let edges: Vec<EdgeId> = body.edge_ids().collect();
    // Up to just under 2, where the balls at the ends of the line between the cylinders meet.
    for r in [1.0, 0.25, 1.5, 1.9] {
        let out = fillet_edges(&body, &edges, r, "f").unwrap();
        let rho = radius - r;
        let alpha = (gap / rho).acos();
        let a = 2.0 * rho * rho * (alpha - alpha.sin() * alpha.cos());
        let p = 4.0 * rho * alpha;
        let (volume, area) = grown_prism(a, p, 8.0 - 2.0 * r, r);
        assert_solid(&out, volume, area);
        assert_eq!(kinds(&out, "sphere"), 4);
    }
}

/// A block 20 × 20 × 10 with a pocket over `profile` 6 deep down from its top, its floor and
/// upright edges rounded at r. Rounding adds material at every one, and each bottom corner is
/// concave. The pocket left is the pocket's opening: the prism over S', the points of the convex
/// `profile` r in from its sides, of area `a` and perimeter `p`, from r over the floor up, grown by
/// r and cut at the top. Above the height r its section is S' grown by r, of area a + p·r + πr²
/// and perimeter p + 2πr. At the height z < r it is S' grown by s = √(r² − (r − z)²), of area
/// a + p·s + πs², so over the bottom r the pocket holds a·r + p·πr²/4 + 2πr³/3 (the integrals of s
/// and s² being πr²/4 and 2r³/3), and its surface there is the floor a, the quarter rounds p·πr/2
/// and the lower half ball 2πr² (Steiner's terms for the normals that point down).
fn assert_pocket(profile: &Profile, pairs: &[(&str, &str)], r: f64, a: f64, p: f64) {
    let depth = 6.0;
    let block = extrude(
        &Profile::rect(Vec2::new(0.0, 0.0), 20.0, 20.0),
        &at_z(0.0),
        10.0,
        "block",
    )
    .unwrap();
    let cut = extrude(profile, &at_z(10.0 - depth), depth + 1.0, "pocket").unwrap();
    let body = difference(&block, &cut).unwrap();
    let out = fillet(&body, pairs, r, "f").unwrap();
    let opening = a + p * r + PI * r * r;
    let pocket = (depth - r) * opening + a * r + p * PI * r * r / 4.0 + 2.0 * PI * r.powi(3) / 3.0;
    let walls = (depth - r) * (p + 2.0 * PI * r) + a + PI * p * r / 2.0 + 2.0 * PI * r * r;
    let volume = 4000.0 - pocket;
    let area = 2.0 * 400.0 + 4.0 * 200.0 - opening + walls;
    assert_solid(&out, volume, area);
}

#[test]
fn a_half_cylinder_pocket_rounded_inside_fills_to_its_inner_segment_grown() {
    // The pocket over the half disc of radius 5: each bottom corner is of the floor, the flat
    // wall and the curved one, and S' is the segment of the disc of radius 5 − r on y ≥ r.
    let pairs = [
        ("pocket.round", "pocket.start"),
        ("pocket.flat", "pocket.start"),
        ("pocket.round", "pocket.flat"),
    ];
    for r in [1.0, 0.25, 2.0, 2.4] {
        let (a, p) = segment(5.0 - r, r);
        assert_pocket(&half_disc(5.0), &pairs, r, a, p);
    }
}

#[test]
fn a_sharp_triangular_pocket_near_the_block_s_side_rounded_inside() {
    // The pocket over the triangle (−3, −5), (3, −5), (0, 9), its apex 1 from the block's side
    // and sharp: the ball there stands far back from the corner, its end sections spread wide.
    // S' is the triangle shrunk about its incentre by (ρ − r)/ρ, ρ = 2A/p its inradius.
    let corners = [
        Vec2::new(-3.0, -5.0),
        Vec2::new(3.0, -5.0),
        Vec2::new(0.0, 9.0),
    ];
    let profile = Profile::polygon(&corners, &["base", "right", "left"]);
    let pairs = [
        ("pocket.base", "pocket.start"),
        ("pocket.right", "pocket.start"),
        ("pocket.left", "pocket.start"),
        ("pocket.base", "pocket.right"),
        ("pocket.right", "pocket.left"),
        ("pocket.left", "pocket.base"),
    ];
    let (area, perimeter) = (6.0 * 14.0 / 2.0, 6.0 + 2.0 * (9.0 + 196.0f64).sqrt());
    let inradius = 2.0 * area / perimeter;
    for r in [0.5, 1.0, 1.5, 2.0] {
        let k = (inradius - r) / inradius;
        assert_pocket(&profile, &pairs, r, area * k * k, perimeter * k);
    }
}

#[test]
fn every_edge_of_a_sharp_triangular_prism_rounds_to_its_inner_prism_grown() {
    // The prism 4 long over the triangle (−3, −5), (3, −5), (0, 9): at its sharp end the corner
    // balls stand far back, their end sections spread wide. The points r in lie over the triangle
    // shrunk about its incentre by (ρ − r)/ρ, from r to 4 − r along the prism ([`grown_prism`]).
    let corners = [
        Vec2::new(-3.0, -5.0),
        Vec2::new(3.0, -5.0),
        Vec2::new(0.0, 9.0),
    ];
    let body = extrude(
        &Profile::polygon(&corners, &["base", "right", "left"]),
        &at_z(0.0),
        4.0,
        "p",
    )
    .unwrap();
    let edges: Vec<EdgeId> = body.edge_ids().collect();
    let (area, perimeter) = (6.0 * 14.0 / 2.0, 6.0 + 2.0 * (9.0 + 196.0f64).sqrt());
    let inradius = 2.0 * area / perimeter;
    for r in [0.5, 1.0, 1.5, 1.9] {
        let out = fillet_edges(&body, &edges, r, "f").unwrap();
        let k = (inradius - r) / inradius;
        let (volume, area) = grown_prism(area * k * k, perimeter * k, 4.0 - 2.0 * r, r);
        assert_solid(&out, volume, area);
    }
}

#[test]
fn rounds_meeting_at_a_curved_corner_no_ball_closes_are_refused() {
    // Every edge of a half cylinder of radius 5 at r = 2.5, half its radius: the half disc's
    // section closes to the one circle of radius 2.5 touching both its diameter and its arc, so
    // the rounds of the two side lines are one round, their strips meeting along the top of the
    // cylinder and taking all of it and the flat face, and the balls at the two ends of each
    // diameter are one, on the axis. The result would be a cylinder of radius 2.5 with
    // hemispherical ends, every face of the body gone: refused, as strips that meet. At
    // 2.6 the round of a side line touches neither face, its centre r off the flat face and r in
    // from the cylinder at (5 − r)² = x² + r² with x² < 0.
    let body = extrude(&half_disc(5.0), &at_z(0.0), 10.0, "h").unwrap();
    let edges: Vec<EdgeId> = body.edge_ids().collect();
    // The first is refused naming the face as the caller does, not by the name the blend ran on.
    let refused = fillet_edges(&body, &edges, 2.5, "f");
    assert!(
        matches!(&refused, Err(Error::Unsupported(why))
            if why.contains("meet or overlap on face h.round") && !why.contains("edge.")),
        "{refused:?}"
    );
    for r in [2.5, 2.6] {
        let refused = fillet_edges(&body, &edges, r, "f");
        assert!(
            matches!(refused, Err(Error::Unsupported(_) | Error::InvalidInput(_))),
            "{r}: {:?}",
            refused.map(|b| measure::volume(&b))
        );
    }
    // A half-disc boss on a block, its flat face flush with the block's side: at each end of the
    // boss's foot its concave round meets the convex rounds up its side and along the block's
    // top edge. Those are made one after the other, the convex ones as a chain round the concave
    // round, which they do not run on along.
    let block = extrude(
        &Profile::rect(Vec2::new(0.0, 5.0), 20.0, 10.0),
        &at_z(-5.0),
        5.0,
        "block",
    )
    .unwrap();
    let boss = extrude(&half_disc(3.0), &at_z(0.0), 4.0, "boss").unwrap();
    let body = union(&block, &boss).unwrap();
    let foot = |e: EdgeId| {
        let x = body.edge(e);
        [x.start, x.end].iter().any(|&v| {
            let p = body.vertex(v).point;
            p.y.abs() < 1e-9 && p.z.abs() < 1e-9 && (p.x.abs() - 3.0).abs() < 1e-9
        })
    };
    let edges: Vec<EdgeId> = body.edge_ids().filter(|&e| foot(e)).collect();
    assert_eq!(edges.len(), 5);
    let refused = fillet_edges(&body, &edges, 1.0, "f");
    assert!(
        matches!(refused, Err(Error::Unsupported(_))),
        "{:?}",
        refused.map(|b| measure::volume(&b))
    );
    // The same boss standing against a wall that rises past it from the floor: each corner of its
    // foot is concave, of the floor, the wall and the boss, and the boss's cylinder bends into the
    // material the corner's ball adds, round behind which no plane separates it from the air the
    // corner keeps. Refused, the corner named.
    let floor = extrude(
        &Profile::rect(Vec2::new(0.0, 5.0), 20.0, 10.0),
        &at_z(0.0),
        5.0,
        "floor",
    )
    .unwrap();
    let wall = extrude(
        &Profile::rect(Vec2::new(0.0, -2.5), 20.0, 5.0),
        &at_z(0.0),
        10.0,
        "wall",
    )
    .unwrap();
    let boss = extrude(&half_disc(3.0), &at_z(5.0), 3.0, "boss").unwrap();
    let body = union(&union(&floor, &wall).unwrap(), &boss).unwrap();
    let foot = |e: EdgeId| {
        let x = body.edge(e);
        [x.start, x.end].iter().any(|&v| {
            let p = body.vertex(v).point;
            p.y.abs() < 1e-9 && (p.z - 5.0).abs() < 1e-9 && (p.x.abs() - 3.0).abs() < 1e-9
        })
    };
    let edges: Vec<EdgeId> = body.edge_ids().filter(|&e| foot(e)).collect();
    assert_eq!(edges.len(), 5);
    let refused = fillet_edges(&body, &edges, 1.0, "f");
    assert!(
        matches!(&refused, Err(Error::Unsupported(why)) if why.contains("bends into")),
        "{:?}",
        refused.map(|b| measure::volume(&b))
    );
}
