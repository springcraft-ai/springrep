//! Fillets meeting at a corner where three faces meet, closed with the ball that touches all
//! three, against volume and area the tests derive in closed form.

use std::f64::consts::PI;

use springrep::{
    blend::{fillet, fillet_edges},
    boolean::difference,
    check,
    math::{Frame, Vec2, Vec3},
    measure,
    mesh::{self, MeshOptions},
    profile::Profile,
    sweep::extrude,
    topo::{Brep, EdgeId},
};

fn at_z(z: f64) -> Frame {
    Frame::new(Vec3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap()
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
