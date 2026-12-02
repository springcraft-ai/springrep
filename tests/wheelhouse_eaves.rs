//! The eaves of a wheelhouse: fillets where its leaning walls meet the underside of a tilted roof
//! whose outline's corners and rims are rounded, each wall nearer the rim than its fillet is
//! wide. The ball rolls on the rim's rounds, straight along the roof's sides and tori round its
//! corners. The house and the roof are those of a public-domain bench boat, by their planes and
//! outline. Each result is held to the ball that touches its wall and the rounded roof at every
//! point, and to a volume worked by hand from the planes square to the path the ball's centre
//! runs on.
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
    topo::{Brep, EdgeId},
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

/// The wheelhouse under its roof, a slab 3 thick leaning 5.5°: with `rims`, the roof's lower rim
/// rounded 0.4 first.
fn wheelhouse(rims: bool) -> Brep {
    let n = Vec3::new(-S55, 0., C55);
    let plane = Frame::new(n * 35.7974, n, Vec3::new(C55, 0., S55)).unwrap();
    let roof = extrude(&Profile::outline(outline(&EAVES)), &plane, 3., "roof").unwrap();
    let roof = if rims {
        fillet(&roof, &RIMS, 0.4, "rim").unwrap()
    } else {
        roof
    };
    union(&convex(&HOUSE), &roof).unwrap()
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

/// The roof's frame: its underside's plane, x up the slope, z into the roof.
fn roof_frame() -> Frame {
    let n = Vec3::new(-S55, 0., C55);
    Frame::new(n * 35.7974, n, Vec3::new(C55, 0., S55)).unwrap()
}

/// The centres of the roof outline's corner arcs: the outline is the quadrilateral through them
/// grown by the arcs' radius, 1.4.
fn corners() -> [Vec2; 4] {
    [1, 3, 5, 7].map(|k| {
        let [x, y] = EAVES[(k + 7) % 8].1.expect("an arc's centre");
        Vec2::new(x, y)
    })
}

/// How far `p` lies outside the roof with its rims rounded, and which part of it is nearest: the
/// flat underside (0), or the round along side `1 + i` or about corner `5 + i` of the outline.
/// The rounded roof is every point within `RIM` of its core, the outline shrunk by `RIM` and
/// lifted `RIM` off the underside: the quadrilateral of arc centres grown by 1.4 − `RIM`.
fn off_roof(p: Vec3) -> (f64, usize) {
    let l = roof_frame().to_local(p);
    let q = corners();
    let at = Vec2::new(l.x, l.y);
    // The nearest point of the quadrilateral, if `at` lies outside it.
    let mut out: Option<(f64, usize)> = None;
    let mut inside = true;
    for i in 0..4 {
        let (a, b) = (q[i], q[(i + 1) % 4]);
        let along = (b - a) * (1.0 / (b - a).norm());
        if (at - a).cross(along) * (q[(i + 2) % 4] - a).cross(along) < 0.0 {
            inside = false;
        }
        let t = (at - a).dot(along);
        let (d, part) = if t <= 0.0 {
            ((at - a).norm(), 5 + i)
        } else if t >= (b - a).norm() {
            ((at - b).norm(), 5 + (i + 1) % 4)
        } else {
            ((at - a).cross(along).abs(), 1 + i)
        };
        if out.is_none_or(|o| d < o.0) {
            out = Some((d, part));
        }
    }
    let (flat, part) = out.expect("four sides");
    let flat = if inside {
        0.0
    } else {
        (flat - (1.4 - RIM)).max(0.0)
    };
    let below = (RIM - l.z).max(0.0);
    (below.hypot(flat) - RIM, if flat > 0.0 { part } else { 0 })
}

/// Wall `k` of the wheelhouse (0 the back, 1 the front, 3 and 4 the sides): its unit normal out
/// of the house and its distance from the origin.
fn wall(k: usize) -> (Vec3, f64) {
    let [a, b, c, d] = HOUSE[k];
    let n = Vec3::new(a, b, c);
    (n * (1.0 / n.norm()), d / n.norm())
}

/// The `n` nodes and weights of Gauss–Legendre quadrature on [−1, 1], each node by Newton steps
/// on the Legendre polynomial from the usual cosine estimate (Abramowitz and Stegun 1964, 25.4.29).
fn gauss_legendre(n: usize) -> Vec<(f64, f64)> {
    (0..n)
        .map(|i| {
            let mut x = (std::f64::consts::PI * (i as f64 + 0.75) / (n as f64 + 0.5)).cos();
            let mut dp = 1.0;
            for _ in 0..100 {
                let (mut p0, mut p1) = (1.0, x);
                for k in 2..=n {
                    let k = k as f64;
                    (p0, p1) = (p1, ((2.0 * k - 1.0) * x * p1 - (k - 1.0) * p0) / k);
                }
                dp = n as f64 * (x * p1 - p0) / (x * x - 1.0);
                let step = p1 / dp;
                x -= step;
                if step.abs() <= 1e-16 {
                    break;
                }
            }
            (x, 2.0 / ((1.0 - x * x) * dp * dp))
        })
        .collect()
}

/// Where `kind` changes between `lo` and `hi`, whose kinds are `at_lo` and `at_hi`: every change
/// halving finds, each to within 1e-12.
fn changes<K: PartialEq>(
    kind: &impl Fn(f64) -> K,
    (lo, at_lo): (f64, K),
    (hi, at_hi): (f64, K),
    out: &mut Vec<f64>,
) {
    if at_lo == at_hi {
        return;
    }
    let mid = 0.5 * (lo + hi);
    if hi - lo <= 1e-12 {
        out.push(mid);
        return;
    }
    let at_mid = kind(mid);
    if at_mid == at_lo {
        changes(kind, (mid, at_mid), (hi, at_hi), out);
    } else if at_mid == at_hi {
        changes(kind, (lo, at_lo), (mid, at_mid), out);
    } else {
        changes(kind, (lo, at_lo), (mid, kind(mid)), out);
        changes(kind, (mid, at_mid), (hi, at_hi), out);
    }
}

/// `∫ f` over [`a`, `b`] cut wherever `kind` changes, looked for between each of `steps` even
/// steps, each piece by `rule` on `panels` panels: `f` is smooth where `kind` is constant.
fn pieced<K: PartialEq>(
    (a, b): (f64, f64),
    steps: usize,
    panels: usize,
    rule: &[(f64, f64)],
    kind: impl Fn(f64) -> K,
    f: impl Fn(f64) -> f64,
) -> f64 {
    let at = |m: usize| a + (b - a) * m as f64 / steps as f64;
    let mut cuts = vec![a];
    for m in 0..steps {
        changes(
            &kind,
            (at(m), kind(at(m))),
            (at(m + 1), kind(at(m + 1))),
            &mut cuts,
        );
    }
    cuts.push(b);
    let mut sum = 0.0;
    for w in cuts.windows(2) {
        let h = (w[1] - w[0]) / panels as f64;
        for p in 0..panels {
            let mid = w[0] + h * (p as f64 + 0.5);
            sum += rule
                .iter()
                .map(|&(x, wt)| 0.5 * h * wt * f(mid + 0.5 * h * x))
                .sum::<f64>();
        }
    }
    sum
}

/// The path the centre of the ball of `R` runs on beside wall `k`: `R` off the wall's plane and
/// `R` off the rounded roof. With `e` along the eave and `m` down the wall, the centre over `t`
/// is `o + e·t + m·λ(t)`, λ where the roof lies `R` off, found by halving.
struct Path {
    o: Vec3,
    e: Vec3,
    m: Vec3,
}

impl Path {
    fn of(k: usize) -> Path {
        let (n, d) = wall(k);
        let up = roof_frame().z;
        let e = n.cross(up).unit().unwrap();
        let m = n.cross(e);
        let m = if m.dot(up) < 0.0 { m } else { -m };
        // A point of the plane `R` off the wall.
        Path {
            o: n * (d + R),
            e,
            m,
        }
    }

    /// The centre over `t`, or none where the roof does not reach over the wall there.
    fn at(&self, t: f64) -> Option<Vec3> {
        let p = |l: f64| self.o + self.e * (t - self.o.dot(self.e)) + self.m * l;
        // From the underside's level down to well under it.
        let roof = roof_frame();
        let level = -roof.to_local(p(0.0)).z / self.m.dot(roof.z);
        let (mut lo, mut hi) = (level, level + 4.0 * R);
        if off_roof(p(lo)).0 >= R {
            return None;
        }
        for _ in 0..60 {
            let mid = 0.5 * (lo + hi);
            if off_roof(p(mid)).0 < R {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        Some(p(0.5 * (lo + hi)))
    }
}

/// What bounds a ray from the ball's centre: the ball, the wall, the roof's part `.0`, or the
/// plane of a wall the eave ends on.
#[derive(Clone, Copy, PartialEq)]
enum Bound {
    Ball,
    Wall,
    Roof(usize),
    End,
}

/// The volume the fillet adds beside wall `k`, between the planes of the walls `ends` it ends on:
/// what lies between the wall, the roof and the ball's sweep.
///
/// The ball's contacts are its centre's feet on the wall and the roof, both square to the path
/// the centre runs on, so the plane square to the path at each centre `c` holds the ball's arc
/// between them, and those planes fill the added volume once over. In the plane at `c`, with `b`
/// the unit direction to the wall and `m` the path's unit normal in its own plane (the path lies
/// in the plane `R` from the wall), the added material is the points `c + ρ(b cos θ + m sin θ)`
/// for `θ` from the wall's contact to the roof's and `ρ` from `R` out to the wall or the roof,
/// kept on the house's side of each end's plane. The path's curvature `κ` towards `m` spreads the
/// planes by `1 − κρ sin θ`, so the volume is `∫ |c′| ∫ ∫ (1 − κρ sin θ) ρ dρ dθ dt`: in `ρ` in
/// closed form, in `θ` and `t` by Gauss–Legendre quadrature on pieces cut wherever what bounds
/// the ray changes.
fn added_volume(k: usize, ends: [usize; 2], span: (f64, f64)) -> f64 {
    let rule = gauss_legendre(8);
    let path = Path::of(k);
    let (n, _) = wall(k);
    let b = -n;
    let h = 1e-4;
    // The plane square to the path at `t`: the centre, the path's normal, speed and curvature,
    // and the angle of the roof's contact.
    let plane = |t: f64| -> Option<(Vec3, Vec3, f64, f64, f64, usize)> {
        let (c0, c, c1) = (path.at(t - h)?, path.at(t)?, path.at(t + h)?);
        let (d1, d2) = ((c1 - c0) * (0.5 / h), (c1 - c * 2.0 + c0) * (1.0 / (h * h)));
        let speed = d1.norm();
        let m = b.cross(d1 * (1.0 / speed));
        let m = if m.dot(roof_frame().z) < 0.0 { -m } else { m };
        // Towards the roof: against the gradient of the distance from it.
        let g = |v: Vec3| (off_roof(c + v * 1e-6).0 - off_roof(c - v * 1e-6).0) / 2e-6;
        let to_roof = -Vec3::new(g(Vec3::X), g(Vec3::Y), g(Vec3::Z));
        let last = to_roof.dot(m).atan2(to_roof.dot(b));
        Some((
            c,
            m,
            speed,
            d2.dot(m) / (speed * speed),
            last,
            off_roof(c).1,
        ))
    };
    let ray = |c: Vec3, m: Vec3, theta: f64| -> ((f64, Bound), (f64, Bound)) {
        let d = b * theta.cos() + m * theta.sin();
        let mut far = (R / theta.cos().max(1e-300), Bound::Wall);
        // The roof, where the ray reaches it before the wall.
        let off = |rho: f64| off_roof(c + d * rho);
        if off(far.0).0 < 0.0 {
            let (mut lo, mut hi) = (R, far.0);
            for _ in 0..48 {
                let mid = 0.5 * (lo + hi);
                if off(mid).0 > 0.0 {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            far = (0.5 * (lo + hi), Bound::Roof(off(hi).1));
        }
        let mut near = (R, Bound::Ball);
        for e in ends {
            let (ne, de) = wall(e);
            // Kept where ne·p ≤ de.
            let (rate, at) = (ne.dot(d), de - ne.dot(c));
            if rate.abs() < 1e-300 {
                if at < 0.0 {
                    far = (0.0, Bound::End);
                }
            } else if rate > 0.0 {
                if at / rate < far.0 {
                    far = (at / rate, Bound::End);
                }
            } else if at / rate > near.0 {
                near = (at / rate, Bound::End);
            }
        }
        (near, far)
    };
    const STEPS: usize = 48;
    let slice = |t: f64| -> f64 {
        let Some((c, m, speed, curvature, last, _)) = plane(t) else {
            return 0.0;
        };
        let across = |theta: f64| {
            let ((lo, _), (hi, _)) = ray(c, m, theta);
            if hi <= lo {
                return 0.0;
            }
            let part = |rho: f64| rho * rho / 2.0 - curvature * theta.sin() * rho.powi(3) / 3.0;
            part(hi) - part(lo)
        };
        let kind = |theta: f64| {
            let (near, far) = ray(c, m, theta);
            (near.1, far.1, far.0 > near.0)
        };
        speed * pieced((0.0, last), STEPS, 2, &rule, kind, across)
    };
    let bounds = |t: f64| {
        let Some((c, m, .., last, part)) = plane(t) else {
            return (Vec::new(), 0);
        };
        let mut all: Vec<_> = (0..=STEPS)
            .map(|i| {
                let (near, far) = ray(c, m, last * i as f64 / STEPS as f64);
                (near.1, far.1, far.0 > near.0)
            })
            .collect();
        all.dedup();
        (all, part)
    };
    pieced(span, 60, 6, &rule, bounds, slice)
}

fn watertight(b: &Brep) -> bool {
    let opt = MeshOptions::new(0.01, 0.2);
    let mesh = mesh::tessellate(b, &opt).expect("the result meshes");
    let solid = b.solid_ids().next().expect("one solid");
    mesh::report(b, &mesh, solid).watertight()
}

/// Every point of each face of `feature` lies on a ball of radius `R` that touches wall `k` and
/// the rounded roof: `R` along the face's normal from the point, a centre `R` off both.
fn assert_ball_touches(b: &Brep, feature: &str, k: usize) {
    let (n, d) = wall(k);
    let mut faces = 0;
    for f in b.face_ids() {
        if !b.face(f).names.iter().any(|name| name.feature == feature) {
            continue;
        }
        faces += 1;
        let s = &b.face(f).surface;
        let Surface::Nurbs(fitted) = s else {
            panic!("a rolled fillet is a NURBS surface");
        };
        let ((u0, u1), (v0, v1)) = fitted.domain();
        for i in 0..=64 {
            for j in 0..=8 {
                let (u, v) = (
                    u0 + (u1 - u0) * i as f64 / 64.0,
                    v0 + (v1 - v0) * j as f64 / 8.0,
                );
                let (p, nrm) = (s.eval(u, v), s.normal(u, v));
                let c = [p + nrm * R, p - nrm * R]
                    .into_iter()
                    .max_by(|x, y| x.dot(n).total_cmp(&y.dot(n)))
                    .unwrap();
                assert!((c.dot(n) - d - R).abs() < 1e-6, "{p:?}");
                assert!((off_roof(c).0 - R).abs() < 1e-6, "{p:?}");
            }
        }
    }
    assert!(faces > 0);
}

/// The wheelhouse's four eaves as [`eave_edges`] finds them: each one's wall, and the walls it
/// ends on.
const EAVE_WALLS: [(usize, [usize; 2]); 4] = [(0, [3, 4]), (1, [3, 4]), (3, [0, 1]), (4, [0, 1])];

/// The stretch of wall `k`'s eave `edge`, along its path, with the ball's reach past each end.
fn span_of(body: &Brep, edge: EdgeId, k: usize) -> (f64, f64) {
    let x = body.edge(edge);
    let e = Path::of(k).e;
    let (a, b) = (
        body.vertex(x.start).point.dot(e),
        body.vertex(x.end).point.dot(e),
    );
    (a.min(b) - 2.0 * R, a.max(b) + 2.0 * R)
}

#[test]
fn an_eave_under_a_roof_whose_rim_turns_its_corners_rolls_from_one_round_onto_the_next() {
    // Each wall of the wheelhouse stands 0.6 or less from the rim's round, and its eave's
    // fillet would touch the flat 0.63 to 0.8 from it: the ball rolls on the round all along.
    // Towards each end of the wall the roof's outline turns its corner, and the rim's round
    // with it, a torus there: the contact passes from the straight round onto the torus over
    // the edge between them, the flat's corner under the strip.
    let body = wheelhouse(true);
    let edges = eave_edges(&body);
    assert_eq!(edges.len(), 4);
    for (i, (k, ends)) in EAVE_WALLS.into_iter().enumerate() {
        let b = fillet_edges(&body, &[edges[i]], R, "eave").unwrap();
        assert!(check::check(&b).is_empty(), "{:?}", check::check(&b));
        assert!(watertight(&b));
        assert_ball_touches(&b, "eave", k);
        let added = measure::volume(&b) - measure::volume(&body);
        let expected = added_volume(k, ends, span_of(&body, edges[i], k));
        assert!(
            (added - expected).abs() < 2e-6,
            "eave {i}: {added} {expected}"
        );
    }
}
