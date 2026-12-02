//! The roof of a house whose upright corners are rounded, made in the order a bench boat's
//! reference has it: the eaves, fillets where the house's walls and corner rounds meet the roof's
//! underside, go round the house as one loop under a roof whose rims are still sharp; then the
//! rim's round is rolled along the roof's outline, its contact running from the roof's side onto
//! the eave rounds, no strip of the underside left between them. A box house under a roof whose
//! outline is the house's grown is held to a volume worked by Pappus's centroid theorem, and to
//! the ball that touches the roof's side and the eave's round at every point.
use std::f64::consts::TAU;

use springrep::{
    blend::{fillet, fillet_edges},
    boolean::union,
    check,
    geom::Surface,
    math::{Frame, Vec2, Vec3},
    measure,
    mesh::{self, MeshOptions},
    primitive::block,
    profile::{NamedSegment, Profile},
    sweep::extrude,
    topo::{Brep, EdgeId},
};

/// A corner of an outline, and the centre of the short arc on to the next corner where there is
/// one (else a line).
type Corner = ([f64; 2], Option<[f64; 2]>);

/// The arc about `center` from `from` to `to`, anticlockwise if `ccw` and else clockwise.
fn arc_to(center: Vec2, from: Vec2, to: Vec2, ccw: bool, name: &str) -> NamedSegment {
    let angle = |p: Vec2| (p.y - center.y).atan2(p.x - center.x);
    let start = angle(from);
    let mut sweep = (angle(to) - start).rem_euclid(TAU);
    if !ccw {
        sweep -= TAU;
    }
    NamedSegment::arc(center, (from - center).norm(), start, sweep, name)
}

/// The closed outline through `corners`, each joined to the next by a line or by the short arc
/// about the centre it gives, the next segment starting where the arc ends.
fn outline(corners: &[Corner]) -> Vec<NamedSegment> {
    let v2 = |[x, y]: [f64; 2]| Vec2::new(x, y);
    let n = corners.len();
    let mut from = v2(corners[0].0);
    let mut out = Vec::new();
    for k in 0..n {
        let to = v2(corners[(k + 1) % n].0);
        match corners[k].1 {
            None => out.push(NamedSegment::line(from, to, "side")),
            Some(c) => {
                let c = v2(c);
                let turn = (from - c).x * (to - c).y - (from - c).y * (to - c).x;
                out.push(arc_to(c, from, to, turn > 0., "round"));
                from = c + (to - c) * ((from - c).norm() / (to - c).norm());
                continue;
            }
        }
        from = to;
    }
    out
}

/// The roof's lower rim: its underside against its straight sides and its rounded corners.
const RIMS: [(&str, &str); 2] = [("roof.start", "roof.side"), ("roof.start", "roof.round")];

/// The edges where the roof's underside meets a wall of the house: back, front and the two sides.
fn eave_edges(body: &Brep) -> Vec<EdgeId> {
    let under = springrep::pick::faces_named(body, "roof.start");
    let roofish = |f| {
        body.face(f)
            .names
            .iter()
            .any(|n| n.feature == "roof" || n.feature == "rim")
    };
    let mut edges = Vec::new();
    for id in body.edge_ids() {
        let uses: Vec<_> = body
            .coedge_ids()
            .filter(|&c| body.coedge(c).edge == id)
            .collect();
        let [cf, cg] = uses[..] else { continue };
        let (f, g) = (body.coedge_face(cf), body.coedge_face(cg));
        if (under.contains(&f) && !roofish(g)) || (under.contains(&g) && !roofish(f)) {
            edges.push(id);
        }
    }
    edges
}

/// The eaves' radius.
const R: f64 = 0.75;
/// The radius of the round on the roof's rim.
const RIM: f64 = 0.4;
/// The radius of the rounds on the house's upright corners.
const CORNER: f64 = 0.5;

/// The house's upright corners as edges of `body`: each edge between faces on the planes of the
/// back or the front wall and of a side wall.
fn corner_edges(body: &Brep, planes: &[(Vec3, f64)], pairs: &[(usize, usize)]) -> Vec<EdgeId> {
    let on = |f, k: usize| {
        let Surface::Plane(p) = &body.face(f).surface else {
            return false;
        };
        let (n, d) = planes[k];
        p.frame.z.cross(n).norm() < 1e-12 && (p.frame.origin.dot(n) - d).abs() < 1e-9
    };
    let mut out = Vec::new();
    for id in body.edge_ids() {
        let uses: Vec<_> = body
            .coedge_ids()
            .filter(|&c| body.coedge(c).edge == id)
            .map(|c| body.coedge_face(c))
            .collect();
        let [f, g] = uses[..] else { continue };
        for &(a, b) in pairs {
            if (on(f, a) && on(g, b)) || (on(f, b) && on(g, a)) {
                out.push(id);
            }
        }
    }
    out
}

fn watertight(b: &Brep) -> bool {
    let opt = MeshOptions::new(0.01, 0.2);
    let mesh = mesh::tessellate(b, &opt).expect("the result meshes");
    let solid = b.solid_ids().next().expect("one solid");
    mesh::report(b, &mesh, solid).watertight()
}

/// The centre of the ball of `RIM` at each of a grid of points of every face of `feature`, from
/// the point along its normal into the material, with the count of faces.
fn rim_centres(b: &Brep, feature: &str, inside: impl Fn(Vec3) -> bool) -> (Vec<Vec3>, usize) {
    let mut out = Vec::new();
    let mut faces = 0;
    for f in b.face_ids() {
        if !b.face(f).names.iter().any(|n| n.feature == feature) {
            continue;
        }
        faces += 1;
        let s = &b.face(f).surface;
        let Surface::Nurbs(fitted) = s else {
            panic!("a rolled round is a NURBS surface");
        };
        let ((u0, u1), (v0, v1)) = fitted.domain();
        for i in 0..=24 {
            for j in 0..=6 {
                let (u, v) = (
                    u0 + (u1 - u0) * i as f64 / 24.0,
                    v0 + (v1 - v0) * j as f64 / 6.0,
                );
                let (p, n) = (s.eval(u, v), s.normal(u, v));
                let c = [p + n * RIM, p - n * RIM]
                    .into_iter()
                    .find(|&c| inside(c))
                    .expect("one side of the round is the material");
                out.push(c);
            }
        }
    }
    (out, faces)
}

/// How far `(x, y)` lies from the rectangle |x| ≤ `a`, |y| ≤ `b`, zero inside it.
fn off_rect(a: f64, b: f64, x: f64, y: f64) -> f64 {
    (x.abs() - a).max(0.0).hypot((y.abs() - b).max(0.0))
}

/// `∮ (x dy − y dx)/2` and `∮ x²/2 dy` along the arc about `c` of radius `r` from angle `t0` to
/// `t1`: by Green's theorem, what it adds to the area and to the moment `∫ x dA` of the region it
/// bounds.
fn arc_terms(c: Vec2, r: f64, t0: f64, t1: f64) -> (f64, f64) {
    let (s0, s1) = (t0.sin(), t1.sin());
    let area = 0.5 * (r * r * (t1 - t0) + c.x * r * (s1 - s0) - c.y * r * (t1.cos() - t0.cos()));
    let cos2 = 0.5 * (t1 - t0) + 0.25 * ((2.0 * t1).sin() - (2.0 * t0).sin());
    let cos3 = (s1 - s1.powi(3) / 3.0) - (s0 - s0.powi(3) / 3.0);
    let moment = 0.5 * r * (c.x * c.x * (s1 - s0) + 2.0 * c.x * r * cos2 + r * r * cos3);
    (area, moment)
}

/// The same along the line from `a` to `b`.
fn line_terms(a: Vec2, b: Vec2) -> (f64, f64) {
    (
        0.5 * (a.x * b.y - b.x * a.y),
        (b.y - a.y) / 6.0 * (a.x * a.x + a.x * b.x + b.x * b.x),
    )
}

#[test]
fn a_rim_rolled_over_eaves_round_a_rounded_box_house_takes_one_section_all_round() {
    // A box house, its upright corners rounded, under a flat roof whose outline is the house's
    // grown by `GAP`, its corners' arcs about the corner rounds' axes. The eaves go round the
    // house as one loop, and the rim's round after them, its strip on the underside wider than
    // what the eaves leave of it, touches the roof's side and the eave's round all round.
    // Square to the outline every section is the same: in the wall's frame, `x` out from the
    // wall and `y` up from the underside, the eave's round is the circle of `R` about (R, −R)
    // and the side the line x = GAP; the rim's ball, `RIM` from both, takes what lies between
    // its arc and the corner: the side up to its contact, the underside from the corner to the
    // eave's contact line, and the eave's arc on to the ball's contact. That section runs
    // straight along each wall and turns a quarter turn about each corner's axis, `CORNER` in
    // from both walls, so by Pappus's centroid theorem the rim takes the section's area times
    // the walls' straight lengths and the whole turn of its centroid about the axes.
    const GAP: f64 = 0.9;
    const UNDER: f64 = 9.0;
    let at = Frame::new(Vec3::new(-6., -4., 0.), Vec3::Z, Vec3::X).unwrap();
    let house = block(&at, Vec3::new(12., 8., 10.), "b").unwrap();
    let walls = [
        (Vec3::X, 6.0),
        (-Vec3::X, 6.0),
        (Vec3::Y, 4.0),
        (-Vec3::Y, 4.0),
    ];
    let upright = corner_edges(&house, &walls, &[(0, 2), (0, 3), (1, 2), (1, 3)]);
    assert_eq!(upright.len(), 4);
    let house = fillet_edges(&house, &upright, CORNER, "corner").unwrap();
    let (cx, cy) = (6.0 - CORNER, 4.0 - CORNER);
    let rho = CORNER + GAP;
    #[rustfmt::skip]
    let plan: [Corner; 8] = [
        ([-cx - rho, -cy], Some([-cx, -cy])), ([-cx, -cy - rho], None),
        ([cx, -cy - rho], Some([cx, -cy])), ([cx + rho, -cy], None),
        ([cx + rho, cy], Some([cx, cy])), ([cx, cy + rho], None),
        ([-cx, cy + rho], Some([-cx, cy])), ([-cx - rho, cy], None),
    ];
    let under = Frame::new(Vec3::new(0., 0., UNDER), Vec3::Z, Vec3::X).unwrap();
    let roof = extrude(&Profile::outline(outline(&plan)), &under, 3., "roof").unwrap();
    let body = union(&house, &roof).unwrap();
    let edges = eave_edges(&body);
    assert_eq!(edges.len(), 8);
    let eaved = fillet_edges(&body, &edges, R, "eave").unwrap();
    let b = fillet(&eaved, &RIMS, RIM, "rim").unwrap();
    assert!(check::check(&b).is_empty(), "{:?}", check::check(&b));
    assert!(watertight(&b));
    assert!(springrep::pick::faces_named(&b, "roof.start").is_empty());

    // Every point of the rim's round on a ball `RIM` inside the roof's side and `R + RIM` from
    // the path of the eave's ball, `R` under the underside and `CORNER + R` off the corners'
    // axes, which lie at the corners of the rectangle |x| ≤ cx, |y| ≤ cy.
    let inside = |c: Vec3| c.z > UNDER && off_rect(cx, cy, c.x, c.y) < rho;
    let (centres, faces) = rim_centres(&b, "rim", inside);
    assert!(faces > 0);
    for c in centres {
        let off = off_rect(cx, cy, c.x, c.y);
        assert!((rho - off - RIM).abs() < 1e-6, "{c:?}");
        let eave = (off - CORNER - R).hypot(c.z - (UNDER - R));
        assert!((eave - R - RIM).abs() < 1e-6, "{c:?}");
    }

    // The section, by Green's theorem round its boundary: its area and its moment about the wall.
    let v2 = Vec2::new;
    let yc = -R + ((R + RIM).powi(2) - (GAP - RIM - R).powi(2)).sqrt();
    let (ball, eave) = (v2(GAP - RIM, yc), v2(R, -R));
    let to_eave = (eave.y - ball.y).atan2(eave.x - ball.x);
    let to_ball = (ball.y - eave.y).atan2(ball.x - eave.x);
    let terms = [
        line_terms(v2(GAP, 0.0), v2(GAP, yc)),
        arc_terms(ball, RIM, 0.0, to_eave),
        arc_terms(eave, R, to_ball, TAU / 4.0),
        line_terms(v2(R, 0.0), v2(GAP, 0.0)),
    ];
    let area: f64 = terms.iter().map(|t| t.0).sum();
    let moment: f64 = terms.iter().map(|t| t.1).sum();
    let centroid = moment / area;
    let straight = 2.0 * (12.0 - 2.0 * CORNER) + 2.0 * (8.0 - 2.0 * CORNER);
    let expected = area.abs() * (straight + TAU * (CORNER + centroid));
    let taken = measure::volume(&eaved) - measure::volume(&b);
    assert!((taken - expected).abs() < 1e-6, "{taken} {expected}");
}
