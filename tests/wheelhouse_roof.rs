//! The roof of a house whose upright corners are rounded, made in the order a bench boat's
//! reference has it: the eaves, fillets where the house's walls and corner rounds meet the roof's
//! underside, go round the house as one loop under a roof whose rims are still sharp; then the
//! rim's round is rolled along the roof's outline, its contact running from the roof's side onto
//! the eave rounds, no strip of the underside left between them. A box house under a roof whose
//! outline is the house's grown is held to a volume worked by Pappus's centroid theorem; the
//! wheelhouse of a public-domain bench boat, by its planes and outline, to the ball that touches
//! the roof's side and the eave's round at every point, worked in the test from its planes.
use std::f64::consts::TAU;

use springrep::{
    blend::{fillet, fillet_edges},
    boolean::{half_space, intersection, union},
    check,
    geom::Surface,
    math::{Frame, Vec2, Vec3},
    measure,
    mesh::{self, MeshOptions},
    primitive::block,
    profile::{NamedSegment, Profile},
    sweep::extrude,
    topo::{Brep, EdgeId, FaceId},
};

/// A corner of an outline, and the centre of the short arc on to the next corner where there is
/// one (else a line).
type Corner = ([f64; 2], Option<[f64; 2]>);

/// The roof's outline in its plane, its corners rounded to 1.4.
#[rustfmt::skip]
const EAVES: [Corner; 8] = [
    ([-5.288448, -7.284383], Some([-3.888448, -7.284383])), ([-3.969252, -8.68205], None),
    ([16.229302, -9.849796], Some([16.310106, -8.45213])), ([17.710106, -8.45213], None),
    ([17.710106, 8.45213], Some([16.310106, 8.45213])), ([16.229302, 9.849796], None),
    ([-3.969252, 8.68205], Some([-3.888448, 7.284383])), ([-5.288448, 7.284383], None)];
/// The sines and cosines of the leans: the wheelhouse's back 1.5°, its front 4.5°, the roof 5.5°.
const S15: f64 = 0.02618;
const C15: f64 = 0.99966;
const S45: f64 = 0.07846;
const C45: f64 = 0.99692;
const S55: f64 = 0.09585;
const C55: f64 = 0.99540;
/// The wheelhouse's planes, each a·x + b·y + c·z ≤ d on the solid's side: its back, front, floor,
/// sides and top.
#[rustfmt::skip]
const HOUSE: [[f64; 4]; 6] = [
    [-C15, 0., -S15, 6.7751], [C45, 0., -S45, 10.2992], [0., 0., -1., -8.],
    [-0.05545, 0.99812, -0.02618, 7.1525], [-0.05545, -0.99812, -0.02618, 7.1525], [0., 0., 1., 38.]];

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

/// The common part of the half-spaces a·x + b·y + c·z ≤ d and the box |x|, |y|, |z| ≤ 60.
fn convex(planes: &[[f64; 4]]) -> Brep {
    let at = Frame::new(Vec3::new(-60., -60., -60.), Vec3::Z, Vec3::X).unwrap();
    let mut body = block(&at, Vec3::new(120., 120., 120.), "house").unwrap();
    for &[a, b, c, d] in planes {
        let n = Vec3::new(a, b, c);
        let keep = half_space(&body, n * (d / n.dot(n)), -n).unwrap();
        body = intersection(&body, &keep).unwrap();
    }
    body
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

/// The roof's frame: its underside's plane, x up the slope, z into the roof.
fn roof_frame() -> Frame {
    let n = Vec3::new(-S55, 0., C55);
    Frame::new(n * 35.7974, n, Vec3::new(C55, 0., S55)).unwrap()
}

/// The roof, a slab 3 thick leaning 5.5°, its rims sharp.
fn roof() -> Brep {
    extrude(
        &Profile::outline(outline(&EAVES)),
        &roof_frame(),
        3.,
        "roof",
    )
    .unwrap()
}

/// The centres of the roof outline's corner arcs: the outline is the quadrilateral through them
/// grown by the arcs' radius, 1.4.
fn corners() -> [Vec2; 4] {
    [1, 3, 5, 7].map(|k| {
        let [x, y] = EAVES[(k + 7) % 8].1.expect("an arc's centre");
        Vec2::new(x, y)
    })
}

/// How far `at` lies from the convex polygon `q`, zero inside it.
fn off_polygon(q: &[Vec2], at: Vec2) -> f64 {
    let n = q.len();
    let mut inside = true;
    let mut best = f64::INFINITY;
    for i in 0..n {
        let (a, b) = (q[i], q[(i + 1) % n]);
        let along = (b - a) * (1.0 / (b - a).norm());
        if (at - a).cross(along) * (q[(i + 2) % n] - a).cross(along) < 0.0 {
            inside = false;
        }
        let t = (at - a).dot(along).clamp(0.0, (b - a).norm());
        best = best.min((a + along * t - at).norm());
    }
    if inside { 0.0 } else { best }
}

/// Wall `k` of the wheelhouse (0 the back, 1 the front, 3 and 4 the sides): its unit normal out
/// of the house and its distance from the origin.
fn wall(k: usize) -> (Vec3, f64) {
    let [a, b, c, d] = HOUSE[k];
    let n = Vec3::new(a, b, c);
    (n * (1.0 / n.norm()), d / n.norm())
}

/// How far `p` lies outside the convex region `n·x ≤ d` of `planes`, each `n` a unit vector: the
/// nearest of the feet on single planes and on the lines where two meet that lie in the region.
fn off_convex(planes: &[(Vec3, f64)], p: Vec3) -> f64 {
    let within = |q: Vec3| planes.iter().all(|&(n, d)| n.dot(q) - d <= 1e-9);
    if within(p) {
        return 0.0;
    }
    let mut best = f64::INFINITY;
    for (i, &(n, d)) in planes.iter().enumerate() {
        let foot = p - n * (n.dot(p) - d);
        if within(foot) {
            best = best.min((p - foot).norm());
        }
        for &(m, e) in &planes[i + 1..] {
            let dir = n.cross(m);
            let w = dir.dot(dir);
            if w < 1e-12 {
                continue;
            }
            // The point of the line on both planes nearest the origin, then the foot of `p`.
            let o = (m.cross(dir) * d + dir.cross(n) * e) * (1.0 / w);
            let u = dir * (1.0 / w.sqrt());
            let foot = o + u * (p - o).dot(u);
            if within(foot) {
                best = best.min((p - foot).norm());
            }
        }
    }
    best
}

/// The core of the house whose upright corners are rounded `CORNER`: its four walls moved in by
/// that, so the house about the eaves is every point within `CORNER` of the core.
fn core() -> Vec<(Vec3, f64)> {
    [0, 1, 3, 4]
        .into_iter()
        .map(|k| {
            let (n, d) = wall(k);
            (n, d - CORNER)
        })
        .collect()
}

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

/// A grid of `nu` by `nv` steps over face `f`, each point with the surface's normal there: over a
/// fitted face's whole domain, and over the rectangle of parameters between a closed-form face's
/// corners, which a rolled round's cylinder or torus covers, its edges on parameter lines.
fn face_grid(b: &Brep, f: FaceId, nu: usize, nv: usize) -> Vec<(Vec3, Vec3)> {
    let s = &b.face(f).surface;
    let ((u0, u1), (v0, v1)) = match s {
        Surface::Nurbs(fitted) => fitted.domain(),
        Surface::Cylinder(_) | Surface::Torus(_) => {
            let corners: Vec<Vec3> = b
                .face(f)
                .loops
                .iter()
                .flat_map(|&lp| b.lp(lp).coedges.clone())
                .map(|c| b.vertex(b.coedge_start(c)).point)
                .collect();
            let first = s.project(corners[0]);
            let uv: Vec<Vec2> = corners.iter().map(|&p| s.project_near(p, first)).collect();
            let lo = |g: fn(&Vec2) -> f64| uv.iter().map(g).fold(f64::INFINITY, f64::min);
            let hi = |g: fn(&Vec2) -> f64| uv.iter().map(g).fold(f64::NEG_INFINITY, f64::max);
            ((lo(|q| q.x), hi(|q| q.x)), (lo(|q| q.y), hi(|q| q.y)))
        }
        other => panic!("a rolled round is fitted, a cylinder or a torus, not {other:?}"),
    };
    let mut out = Vec::new();
    for i in 0..=nu {
        for j in 0..=nv {
            let (u, v) = (
                u0 + (u1 - u0) * i as f64 / nu as f64,
                v0 + (v1 - v0) * j as f64 / nv as f64,
            );
            out.push((s.eval(u, v), s.normal(u, v)));
        }
    }
    out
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
        for (p, n) in face_grid(b, f, 24, 6) {
            let c = [p + n * RIM, p - n * RIM]
                .into_iter()
                .find(|&c| inside(c))
                .expect("one side of the round is the material");
            out.push(c);
        }
    }
    (out, faces)
}

/// Halving: the root of `f` between `lo`, where it is negative, and `hi`, where it is not.
fn halve(f: impl Fn(f64) -> f64, mut lo: f64, mut hi: f64) -> f64 {
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        if f(mid) < 0.0 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    0.5 * (lo + hi)
}

/// The least of `f` over [`lo`, `hi`], where it falls and then rises: golden-section search
/// (Kiefer 1953).
fn least(f: impl Fn(f64) -> f64, mut lo: f64, mut hi: f64) -> f64 {
    let g = 0.5 * (5f64.sqrt() - 1.0);
    let (mut x1, mut x2) = (hi - g * (hi - lo), lo + g * (hi - lo));
    let (mut f1, mut f2) = (f(x1), f(x2));
    for _ in 0..200 {
        if f1 < f2 {
            hi = x2;
            (x2, f2) = (x1, f1);
            x1 = hi - g * (hi - lo);
            f1 = f(x1);
        } else {
            lo = x1;
            (x1, f1) = (x2, f2);
            x2 = lo + g * (hi - lo);
            f2 = f(x2);
        }
    }
    f1.min(f2)
}

#[test]
fn a_rim_rolled_over_the_wheelhouse_s_eaves_round_its_rounded_corners_touches_the_side_and_eaves() {
    // The house's upright corners are rounded first, so its edges under the roof run on into
    // each other, and the eaves go round them as one loop: a straight round along each wall and
    // a round about each corner's. Every wall stands nearer the roof's outline than the eave's
    // round and the rim's together are wide, so the rim's round asked for after them touches the
    // roof's side and the eave round all the way round, and no strip of the underside is left.
    // Its chain, the roof's outline, runs on from each straight side into each corner's arc,
    // tangent only to within the outline's six figures.
    let house = convex(&HOUSE);
    let walls: Vec<(Vec3, f64)> = (0..6).map(wall).collect();
    let upright = corner_edges(&house, &walls, &[(0, 3), (0, 4), (1, 3), (1, 4)]);
    assert_eq!(upright.len(), 4);
    let house = fillet_edges(&house, &upright, CORNER, "corner").unwrap();
    let body = union(&house, &roof()).unwrap();
    let edges = eave_edges(&body);
    assert_eq!(edges.len(), 8);
    let eaved = fillet_edges(&body, &edges, R, "eave").unwrap();
    let b = fillet(&eaved, &RIMS, RIM, "rim").unwrap();
    assert!(check::check(&b).is_empty(), "{:?}", check::check(&b));
    assert!(watertight(&b));
    assert!(springrep::pick::faces_named(&b, "roof.start").is_empty());
    let roof = roof_frame();
    let q = corners();
    let core = core();
    // In the roof's frame, the eave's ball runs `R` under the underside and `R` off the house:
    // `R + CORNER` off the core. A point of that plane along the ray from inside the house at
    // angle `phi`.
    let o = roof.to_local(Vec3::new(1.75, 0.0, 35.0));
    let path = |phi: f64| {
        let ray = |t: f64| roof.to_world(Vec3::new(o.x + t * phi.cos(), o.y + t * phi.sin(), -R));
        let t = halve(|t| off_convex(&core, ray(t)) - (R + CORNER), 0.0, 40.0);
        ray(t)
    };
    let inside = |c: Vec3| {
        let l = roof.to_local(c);
        l.z > 0.0 && off_polygon(&q, Vec2::new(l.x, l.y)) < 1.4
    };
    let (centres, faces) = rim_centres(&b, "rim", inside);
    assert!(faces > 0);
    for c in centres {
        // `RIM` inside the roof's side, the quadrilateral of arc centres grown by 1.4.
        let l = roof.to_local(c);
        let side = 1.4 - off_polygon(&q, Vec2::new(l.x, l.y));
        assert!((side - RIM).abs() < 1e-6, "{c:?} {side}");
        // `RIM` off the eave's round: `R + RIM` from the nearest point of its ball's path.
        let toward = (l.y - o.y).atan2(l.x - o.x);
        let near = least(|phi| (path(phi) - c).norm(), toward - 0.5, toward + 0.5);
        assert!((near - R - RIM).abs() < 1e-6, "{c:?} {near}");
    }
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
    assert!(
        (taken - expected).abs() < 1e-12 * expected,
        "{taken} {expected}"
    );

    // The section the same all along each wall and turned about each corner's axis, the rim is
    // built outright, no face of it fitted: along each wall the cylinder of `RIM` about the line
    // of the ball's centres, `rho − RIM` out from the core's side and `yc` above the underside,
    // and about each corner the torus of that circle about the corner's axis.
    let (mut cylinders, mut tori) = (0, 0);
    let height = UNDER + yc;
    for f in b.face_ids() {
        if !b.face(f).names.iter().any(|n| n.feature == "rim") {
            continue;
        }
        match &b.face(f).surface {
            Surface::Cylinder(c) => {
                cylinders += 1;
                let (o, z) = (c.frame.origin, c.frame.z);
                assert!((c.radius - RIM).abs() < 1e-12);
                assert!(z.z.abs() < 1e-12 && (o.z - height).abs() < 1e-12, "{c:?}");
                let along_y = z.x.abs() < 1e-12 && (o.x.abs() - (cx + rho - RIM)).abs() < 1e-12;
                let along_x = z.y.abs() < 1e-12 && (o.y.abs() - (cy + rho - RIM)).abs() < 1e-12;
                assert!(along_x || along_y, "{c:?}");
            }
            Surface::Torus(t) => {
                tori += 1;
                let o = t.frame.origin;
                assert!((t.minor - RIM).abs() < 1e-12 && (t.major - (rho - RIM)).abs() < 1e-12);
                assert!(t.frame.z.cross(Vec3::Z).norm() < 1e-12, "{t:?}");
                assert!((o.x.abs() - cx).abs() < 1e-12 && (o.y.abs() - cy).abs() < 1e-12);
                assert!((o.z - height).abs() < 1e-12, "{t:?}");
            }
            other => panic!("the rim is fitted: {other:?}"),
        }
    }
    assert_eq!((cylinders, tori), (4, 4));
}
