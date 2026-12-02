//! Fillets that pick concave and convex corners and a rim together, where the rim's ball rolls
//! round a concave corner no constant section sweeps: a drafted L-shaped block, every upright
//! corner and both rims rounded in one call, as a drafted tub's are. The edges are no one chain:
//! three meet at each corner. Each result is held to Steiner's formula for the block rounded so
//! (its concave corner filled, shrunk by the radius and grown back by it), worked in the test.

use std::f64::consts::PI;

use springrep::{
    blend::fillet,
    check,
    edit::draft,
    math::{Frame, Vec2, Vec3},
    measure,
    mesh::{self, MeshOptions},
    pick::faces_named,
    profile::Profile,
    sweep::extrude,
    topo::Brep,
};

/// The L's outline at its top, z = 0, anticlockwise: the concave corner is at (40, 40).
const L: [(f64, f64); 6] = [
    (0.0, 0.0),
    (100.0, 0.0),
    (100.0, 40.0),
    (40.0, 40.0),
    (40.0, 100.0),
    (0.0, 100.0),
];
/// Its sides' names, side i from corner i to corner i + 1.
const SIDES: [&str; 6] = ["s", "e", "step", "riser", "n", "w"];
/// The L's bottom.
const BOTTOM: f64 = -60.0;

fn watertight(b: &Brep) -> bool {
    let opt = MeshOptions::new(0.01, 0.2);
    let mesh = mesh::tessellate(b, &opt).expect("the result meshes");
    let solid = b.solid_ids().next().expect("one solid");
    mesh::report(b, &mesh, solid).watertight()
}

/// The L from its bottom up to z = 0, every side drafted `degrees` about the top so that it
/// narrows downward: its bottom is `l.start` and its top `l.end`.
fn drafted_l(degrees: f64) -> Brep {
    let pts: Vec<Vec2> = L.iter().map(|&(x, y)| Vec2::new(x, y)).collect();
    let up = Frame::new(Vec3::new(0.0, 0.0, BOTTOM), Vec3::Z, Vec3::X).unwrap();
    let b = extrude(&Profile::polygon(&pts, &SIDES), &up, -BOTTOM, "l").unwrap();
    let faces: Vec<_> = SIDES
        .iter()
        .flat_map(|s| faces_named(&b, &format!("l.{s}")))
        .collect();
    let top = Frame::new(Vec3::ZERO, -Vec3::Z, Vec3::X).unwrap();
    draft(&b, &faces, &top, degrees.to_radians()).unwrap()
}

fn owned(v: &[(String, String)]) -> Vec<(&str, &str)> {
    v.iter().map(|(a, b)| (a.as_str(), b.as_str())).collect()
}

/// Upright corner `i`, between side `i` and the next: corner 2 is the concave one.
fn upright(i: usize) -> (String, String) {
    (
        format!("l.{}", SIDES[i]),
        format!("l.{}", SIDES[(i + 1) % 6]),
    )
}

/// The rim where `end` meets every side.
fn rim(end: &str) -> Vec<(String, String)> {
    SIDES
        .iter()
        .map(|s| (end.to_string(), format!("l.{s}")))
        .collect()
}

/// Composite Simpson's rule for `f` over [a, b] in `n` (even) intervals.
fn simpson(f: impl Fn(f64) -> f64, a: f64, b: f64, n: usize) -> f64 {
    let h = (b - a) / n as f64;
    let mut s = f(a) + f(b);
    for i in 1..n {
        s += f(a + h * i as f64) * if i % 2 == 1 { 4.0 } else { 2.0 };
    }
    s * h / 3.0
}

/// Where the plane z = `z` meets the line through `p` along `d`.
fn at_height(p: Vec3, d: Vec3, z: f64) -> Vec3 {
    p + d * ((z - p.z) / d.z)
}

/// Where the planes n_i·p = c_i meet, for three planes.
fn meet(n: [Vec3; 3], c: [f64; 3]) -> Vec3 {
    let det = n[0].dot(n[1].cross(n[2]));
    (n[1].cross(n[2]) * c[0] + n[2].cross(n[0]) * c[1] + n[0].cross(n[1]) * c[2]) * (1.0 / det)
}

/// The volume and area of the L drafted `degrees`, every upright corner and both rims rounded
/// `r`.
///
/// Rounded so, the L is its concave corner filled by the round of radius r, shrunk by r and grown
/// back by r: the rounds are where the ball of radius r, rolling inside, cannot reach. The shrunk
/// body E has the L's walls moved in by r, its bottom moved up and its top down by r, and its
/// concave corner a cylinder of radius 2r about the filling round's axis. That is no tighter than
/// r, so Steiner's formula holds for E as for a convex body (Federer, "Curvature measures", 1959,
/// for sets of positive reach): V + S·r + M·r² + 4πr³/3 and S + 2M·r + 4πr², M the integral of
/// the mean curvature over E's faces and of half the angle between the normals along its edges.
fn expected(degrees: f64, r: f64) -> (f64, f64) {
    let (sa, ca) = degrees.to_radians().sin_cos();
    let (z0, z1) = (BOTTOM + r, -r);
    let h = z1 - z0;
    let n = 6;
    let corner = |i: usize| Vec3::new(L[i % n].0, L[i % n].1, 0.0);
    // Each wall's outward normal, leaning down by the draft, and E's wall n·p = c.
    let normal: Vec<Vec3> = (0..n)
        .map(|i| {
            let d = corner(i + 1) - corner(i);
            let out = Vec3::new(d.y, -d.x, 0.0).unit().unwrap();
            Vec3::new(out.x * ca, out.y * ca, -sa)
        })
        .collect();
    let c: Vec<f64> = (0..n).map(|i| normal[i].dot(corner(i)) - r).collect();
    // E's corner where walls i − 1 and i meet, at height z.
    let vertex = |i: usize, z: f64| {
        let j = (i + n - 1) % n;
        meet([normal[j], normal[i % n], Vec3::Z], [c[j], c[i % n], z])
    };
    // E's concave corner: the cylinder of radius 2r about the line 2r outside walls 2 and 3.
    let big_r = 2.0 * r;
    let (na, nb) = (normal[2], normal[3]);
    let axis_dir = na.cross(nb).unit().unwrap();
    let axis = meet([na, nb, Vec3::Z], [c[2] + big_r, c[3] + big_r, 0.0]);
    // The angle the round turns through, π less the air's wedge at the corner.
    let turn = na.dot(nb).acos();
    let wedge = PI - turn;
    // Its sides touch walls 2 and 3 along lines 2r in from the axis; the length each wall loses
    // to it along a level line, from the sharp corner, is the same at every height.
    let lost = |nw: Vec3| at_height(axis - nw * big_r, axis_dir, 0.0).dist(vertex(3, 0.0));
    let (lost_a, lost_b) = (lost(na), lost(nb));
    // The fill between the sharp corner and the round, the same at every height: the section
    // square to the axis over the level one's foreshortening.
    let fill = big_r * big_r * (1.0 / (0.5 * wedge).tan() - 0.5 * turn) / axis_dir.z.abs();

    let polygon_area = |z: f64| {
        let p: Vec<Vec3> = (0..n).map(|i| vertex(i, z)).collect();
        (0..n)
            .map(|i| 0.5 * (p[i].x * p[(i + 1) % n].y - p[(i + 1) % n].x * p[i].y))
            .sum::<f64>()
    };
    let area = |z: f64| polygon_area(z) + fill;
    // Wall i's level length at height z, less what the round takes.
    let side = |i: usize, z: f64| {
        vertex(i, z).dist(vertex(i + 1, z))
            - match i {
                2 => lost_a,
                3 => lost_b,
                _ => 0.0,
            }
    };
    // Each section's area is quadratic in z and each side's length linear: Simpson's rule on one
    // interval is exact.
    let volume_e = simpson(area, z0, z1, 2);
    // The round's generators all run from bottom to top, each h / |axis·z| long.
    let generator = h / axis_dir.z.abs();
    let round_area = big_r * turn * generator;
    let walls: f64 = (0..n)
        .map(|i| simpson(|z| side(i, z), z0, z1, 2) / ca)
        .sum();
    let surface_e = area(z0) + area(z1) + walls + round_area;

    // M: the round is concave, its mean curvature −1/(2·2r); each upright convex edge turns
    // between its walls' normals; the walls' top and bottom edges turn π/2 ± the draft; along
    // the round's top and bottom edges the angle turns with the round's normal, by quadrature.
    let mut m_e = -round_area / (2.0 * big_r);
    for i in (0..n).filter(|&i| i != 3) {
        let j = (i + n - 1) % n;
        let length = vertex(i, z0).dist(vertex(i, z1));
        m_e += 0.5 * normal[j].dot(normal[i]).acos() * length;
    }
    let level = |z: f64| (0..n).map(|i| side(i, z)).sum::<f64>();
    let alpha = degrees.to_radians();
    m_e += 0.5 * ((PI / 2.0 + alpha) * level(z1) + (PI / 2.0 - alpha) * level(z0));
    // The round's point at turn φ from wall 2's line: u(φ) out from the axis, from −n_a turning
    // to −n_b; E's outward normal there is −u. At height z it lies on the generator through
    // axis + 2r·u(φ), and the edge's length element is |d/dφ| of that point.
    let k = (-nb - (-na) * (-nb).dot(-na)).unit().unwrap();
    let u = |phi: f64| -na * phi.cos() + k * phi.sin();
    let du = |phi: f64| na * phi.sin() + k * phi.cos();
    let round_rim = |up: f64| {
        let f = |phi: f64| {
            let (w, dw) = (u(phi), du(phi));
            // The point axis + 2r·u + t·axis_dir at a height moves by 2r·u' − (2r·u'_z/a_z)·a.
            let speed = (dw * big_r - axis_dir * (big_r * dw.z / axis_dir.z)).norm();
            0.5 * (-w).dot(Vec3::Z * up).acos() * speed
        };
        simpson(f, 0.0, turn, 2000)
    };
    m_e += round_rim(1.0) + round_rim(-1.0);

    let volume = volume_e + surface_e * r + m_e * r * r + 4.0 * PI * r.powi(3) / 3.0;
    let surface = surface_e + 2.0 * m_e * r + 4.0 * PI * r * r;
    (volume, surface)
}

fn assert_expected(b: &Brep, degrees: f64, r: f64) {
    assert!(check::check(b).is_empty(), "{:?}", check::check(b));
    assert!(watertight(b));
    let (volume, area) = expected(degrees, r);
    let (v, a) = (measure::volume(b), measure::area(b));
    assert!(
        (v - volume).abs() <= 1e-9 * volume,
        "volume {v} against {volume}"
    );
    assert!((a - area).abs() <= 1e-9 * area, "area {a} against {area}");
}

#[test]
fn concave_and_convex_corners_and_both_rims_round_in_one_fillet() {
    // Every upright corner, the concave one included, and the bottom's rim and the top's, in one
    // call. The concave corner is rounded first; the bottom's rim then runs round its round, which
    // the draft tilts, on an ellipse that the rolling ball takes, and meets the convex corners
    // three edges at a vertex: those corners are rounded first, and the rims then run on round
    // them.
    let (degrees, r) = (2.0, 5.0);
    let mut pairs: Vec<(String, String)> = (0..6).map(upright).collect();
    pairs.extend(rim("l.start"));
    pairs.extend(rim("l.end"));
    let b = fillet(&drafted_l(degrees), &owned(&pairs), r, "round").unwrap();
    assert_expected(&b, degrees, r);
}

#[test]
fn convex_corners_and_both_rims_round_in_one_fillet_after_the_concave_corner() {
    // The concave corner rounded first, then the convex corners and both rims, the rims running
    // on round the concave corner's round: the same solid.
    let (degrees, r) = (5.0, 4.0);
    let b = fillet(&drafted_l(degrees), &owned(&[upright(2)]), r, "inner").unwrap();
    let mut pairs: Vec<(String, String)> = [0, 1, 3, 4, 5].into_iter().map(upright).collect();
    pairs.extend(rim("l.start"));
    pairs.extend(rim("l.end"));
    let b = fillet(&b, &owned(&pairs), r, "round").unwrap();
    assert_expected(&b, degrees, r);
}
