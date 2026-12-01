//! Fillets wider than the face they roll on, where that face runs on tangentially into the next:
//! a wall under a roof slab whose rim is rounded, so near the rim that the ball leaves the slab's
//! flat underside for the rim's round. The ball carries on rolling, its contact sliding over the
//! tangent edge. Each result is held to the curve the ball's centre runs on and to a volume
//! worked by hand from the body's sections.

use std::f64::consts::{FRAC_PI_2, PI};

use springrep::{
    blend::fillet,
    boolean::union,
    check,
    geom::Surface,
    math::{Frame, Vec2, Vec3},
    measure,
    mesh::{self, MeshOptions},
    profile::Profile,
    sweep::extrude,
    topo::{Brep, FaceId},
};

/// The fillet's radius.
const R: f64 = 0.75;
/// The radius of the round on the roof's rim.
const RIM: f64 = 0.4;
/// The rim round's axis beside the wall: the line x = `AXIS.0`, z = `AXIS.1`, along y.
const AXIS: (f64, f64) = (-4.6, 3.4);
/// The roof's underside.
const UNDER: f64 = 3.0;

fn up(z: f64) -> Frame {
    Frame::new(Vec3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap()
}

/// A 10 × 10 × 3 roof slab on the plane z = 3 with its four bottom edges rounded 0.4, on a house
/// 3 high whose wall `house.a` runs from (`x0`, −3) to (`x1`, 3), 0.4 to 2 from the roof's edge
/// x = −5. The wall's top edge is concave, its ends on the planes y = ∓3 of the walls `b` and `d`.
fn eaves(x0: f64, x1: f64) -> Brep {
    let roof = extrude(
        &Profile::rect(Vec2::ZERO, 10.0, 10.0),
        &up(UNDER),
        3.0,
        "roof",
    )
    .unwrap();
    let rim = ["u_min", "u_max", "v_min", "v_max"].map(|side| format!("roof.{side}"));
    let edges = rim.each_ref().map(|side| ("roof.start", side.as_str()));
    let roof = fillet(&roof, &edges, RIM, "rim").unwrap();
    let corners = [
        Vec2::new(x1, 3.0),
        Vec2::new(x0, -3.0),
        Vec2::new(3.0, -3.0),
        Vec2::new(3.0, 3.0),
    ];
    let house = Profile::polygon(&corners, &["a", "b", "c", "d"]);
    union(&roof, &extrude(&house, &up(0.0), UNDER, "house").unwrap()).unwrap()
}

fn watertight(b: &Brep) -> bool {
    let opt = MeshOptions::new(0.01, 0.2);
    let mesh = mesh::tessellate(b, &opt).expect("the result meshes");
    let solid = b.solid_ids().next().expect("one solid");
    mesh::report(b, &mesh, solid).watertight()
}

fn rounds(b: &Brep) -> Vec<FaceId> {
    b.face_ids()
        .filter(|&f| b.face(f).names.iter().any(|n| n.feature == "eave"))
        .collect()
}

/// The wall from (`x0`, −3) to (`x1`, 3): its unit normal out of the house, and the centre of the
/// ball of radius `R` against it and the roof at `y`, with the centre's first two derivatives in
/// `y`. The centre lies `R` from the wall's plane, so over (x(y), y) with x linear in y; and `R`
/// under the underside while x ≥ `AXIS.0`, where the ball touches the flat, or `RIM + R` from the
/// rim round's axis past there, where it touches the round.
fn centre(x0: f64, x1: f64, y: f64) -> (Vec3, [Vec3; 3]) {
    let len = (x1 - x0).hypot(6.0);
    let n = Vec3::new(-6.0 / len, (x1 - x0) / len, 0.0);
    let slope = -n.y / n.x;
    let x = x0 + (R - n.y * (y + 3.0)) / n.x;
    let (u, a) = (x - AXIS.0, RIM + R);
    if u >= 0.0 {
        let c = Vec3::new(x, y, UNDER - R);
        return (n, [c, Vec3::new(slope, 1.0, 0.0), Vec3::ZERO]);
    }
    let q = (a * a - u * u).sqrt();
    (
        n,
        [
            Vec3::new(x, y, AXIS.1 - q),
            Vec3::new(slope, 1.0, u * slope / q),
            Vec3::new(0.0, 0.0, slope * slope * a * a / (q * q * q)),
        ],
    )
}

/// How far `p` lies from the curve the ball's centre runs on, searched either side of `p`'s own y.
fn from_centres(x0: f64, x1: f64, p: Vec3) -> f64 {
    let d = |y: f64| centre(x0, x1, y).1[0].dist(p);
    let (mut lo, mut hi) = (p.y - 0.5, p.y + 0.5);
    for _ in 0..200 {
        let (a, c) = (lo + (hi - lo) / 3.0, hi - (hi - lo) / 3.0);
        if d(a) < d(c) {
            hi = c;
        } else {
            lo = a;
        }
    }
    d(0.5 * (lo + hi))
}

/// The `n` nodes and weights of Gauss–Legendre quadrature on [−1, 1], each node by Newton steps
/// on the Legendre polynomial from the usual cosine estimate (Abramowitz and Stegun 1964, 25.4.29).
fn gauss_legendre(n: usize) -> Vec<(f64, f64)> {
    (0..n)
        .map(|i| {
            let mut x = (PI * (i as f64 + 0.75) / (n as f64 + 0.5)).cos();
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
/// halving finds, each to within 1e-13.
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
    if hi - lo <= 1e-13 {
        out.push(mid);
        return;
    }
    changes(kind, (lo, at_lo), (mid, kind(mid)), out);
    changes(kind, (mid, kind(mid)), (hi, at_hi), out);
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

/// What bounds a ray from the ball's centre: the ball, the wall, the roof's flat underside, its
/// rim round, or one of the planes y = ±3 the wall ends on.
#[derive(Clone, Copy, PartialEq)]
enum Bound {
    Ball,
    Wall,
    Flat,
    Round,
    End,
}

/// The volume the fillet adds beside the wall from (`x0`, −3) to (`x1`, 3), between the planes
/// y = ±3: what lies between the wall, the roof and the ball's sweep.
///
/// The ball's contacts are its centre's feet on the wall and the roof, both square to the path
/// the centre runs on, so the plane square to the path at each centre `c` holds the ball's arc
/// between them, and those planes fill the added volume once over. In the plane at `c`, with `b`
/// the unit direction to the wall and `m` the path's unit normal in its own plane (the path lies
/// in the plane `R` from the wall), the added material is the points `c + ρ(b cos θ + m sin θ)`
/// for `θ` from the wall's contact to the roof's and `ρ` from `R` out to the wall or the roof,
/// kept between y = ±3. The path's curvature `κ` towards `m` spreads the planes by
/// `1 − κρ sin θ`, so the volume is `∫ |c′| ∫ ∫ (1 − κρ sin θ) ρ dρ dθ dy`: in `ρ` in closed
/// form, in `θ` and `y` by Gauss–Legendre quadrature on pieces cut wherever what bounds the ray
/// changes, and in `y` where the ball leaves the flat for the round.
fn added_volume(x0: f64, x1: f64) -> f64 {
    let rule = gauss_legendre(16);
    // The plane square to the path at the centre over `y`: the centre, the directions to the
    // wall and along the path's normal, the path's speed in `y` and curvature, and the angle of
    // the roof's contact.
    let plane = |y: f64| -> (Vec3, Vec3, Vec3, f64, f64, f64) {
        let (n, [c, d1, d2]) = centre(x0, x1, y);
        let speed = d1.norm();
        let b = -n;
        let m = b.cross(d1 / speed);
        let m = if m.z < 0.0 { -m } else { m };
        let to_roof = if c.x >= AXIS.0 {
            Vec3::Z
        } else {
            Vec3::new(AXIS.0 - c.x, 0.0, AXIS.1 - c.z).unit().unwrap()
        };
        let last = to_roof.dot(m).atan2(to_roof.dot(b));
        (c, b, m, speed, d2.dot(m) / (speed * speed), last)
    };
    // The ray at `theta` in that plane: where it starts and ends, and what bounds it at each.
    let ray = |(c, b, m): (Vec3, Vec3, Vec3), theta: f64| -> ((f64, Bound), (f64, Bound)) {
        let d = b * theta.cos() + m * theta.sin();
        let mut far = (R / theta.cos().max(1e-300), Bound::Wall);
        if d.z > 0.0 {
            let flat = (UNDER - c.z) / d.z;
            if c.x + flat * d.x >= AXIS.0 {
                if flat < far.0 {
                    far = (flat, Bound::Flat);
                }
            } else {
                // The first point of the ray on the circle about the round's axis.
                let (px, pz) = (c.x - AXIS.0, c.z - AXIS.1);
                let (qa, qb) = (d.x * d.x + d.z * d.z, px * d.x + pz * d.z);
                let disc = qb * qb - qa * (px * px + pz * pz - RIM * RIM);
                if disc >= 0.0 && (-qb - disc.sqrt()) / qa < far.0 {
                    far = ((-qb - disc.sqrt()) / qa, Bound::Round);
                }
            }
        }
        let mut near = (R, Bound::Ball);
        if d.y != 0.0 {
            let (ra, rb) = ((-3.0 - c.y) / d.y, (3.0 - c.y) / d.y);
            if ra.min(rb) > near.0 {
                near = (ra.min(rb), Bound::End);
            }
            if ra.max(rb) < far.0 {
                far = (ra.max(rb), Bound::End);
            }
        } else if c.y.abs() > 3.0 {
            far = (0.0, Bound::End);
        }
        (near, far)
    };
    let kind = |at: (Vec3, Vec3, Vec3), theta: f64| {
        let (near, far) = ray(at, theta);
        (near.1, far.1, far.0 > near.0)
    };
    const STEPS: usize = 256;
    let slice = |y: f64| -> f64 {
        let (c, b, m, speed, curvature, last) = plane(y);
        let across = |theta: f64| {
            let ((lo, _), (hi, _)) = ray((c, b, m), theta);
            if hi <= lo {
                return 0.0;
            }
            let part = |rho: f64| rho * rho / 2.0 - curvature * theta.sin() * rho.powi(3) / 3.0;
            part(hi) - part(lo)
        };
        let kind = |theta: f64| kind((c, b, m), theta);
        speed * pieced((0.0, last), STEPS, 2, &rule, kind, across)
    };
    // The slice is smooth in `y` while the same bounds follow one another round its plane, and
    // the ball stays on the flat or on the round.
    let bounds = |y: f64| {
        let (c, b, m, .., last) = plane(y);
        let mut all: Vec<_> = (0..=STEPS)
            .map(|i| kind((c, b, m), last * i as f64 / STEPS as f64))
            .collect();
        all.dedup();
        (all, c.x >= AXIS.0)
    };
    pieced((-4.5, 4.5), 90, 8, &rule, bounds, slice)
}

/// The area between a wall `gap` from the rim round's tangent edge, the roof and the ball, in
/// the section square to a wall that runs along the roof's edge, where `gap < R`: the ball
/// touches the wall and the round.
///
/// With the round's centre `A`, the ball's centre `C` lies `R` from the wall and `RIM + R` from
/// `A`, so `h = √((RIM + R)² − (R − gap)²)` below it. The area is the pentagon through the
/// tangent edge's point, the wall's top, the ball's contact on the wall, `C` and `A`, less the
/// ball's sector between its contacts and the round's sector from the tangent edge to its
/// contact. The line of centres leans `φ = asin((R − gap)/(RIM + R))` from the vertical, so the
/// round's sector turns `φ` and the ball's `π/2 − φ`.
fn slid_section(gap: f64) -> f64 {
    let reach = R - gap;
    let h = ((RIM + R).powi(2) - reach * reach).sqrt();
    let phi = (reach / (RIM + R)).asin();
    // The pentagon: the rectangle `gap` wide from the underside down to the contact on the wall,
    // and the triangle beside it under the line of centres.
    let pentagon = gap * (h - RIM) + 0.5 * reach * h;
    pentagon - 0.5 * R * R * (FRAC_PI_2 - phi) - 0.5 * RIM * RIM * phi
}

/// Every point of each of `rounds` lies `R` from the centres' path, and each edge along it lies
/// on the wall, the underside or the rim round, the fillet tangent to that face there.
fn assert_rolled(b: &Brep, x0: f64, x1: f64) {
    let (n, [at, ..]) = centre(x0, x1, 0.0);
    let wall = at + n * -R;
    let mut touched = [false; 3];
    for f in rounds(b) {
        let Surface::Nurbs(s) = &b.face(f).surface else {
            panic!("a rolled fillet is a NURBS surface");
        };
        let ((u0, u1), (v0, v1)) = s.domain();
        for i in 0..=64 {
            let u = u0 + (u1 - u0) * i as f64 / 64.0;
            for j in 0..=8 {
                let v = v0 + (v1 - v0) * j as f64 / 8.0;
                let p = s.eval(u, v);
                assert!((from_centres(x0, x1, p) - R).abs() < 1e-7, "{p:?}");
                if j != 0 && j != 8 {
                    continue;
                }
                // A contact: on the wall, the flat or the round, the fillet's normal the face's.
                let nrm = b.face(f).surface.normal(u, v);
                let faces = [((p - wall).dot(n), n), (p.z - UNDER, -Vec3::Z), {
                    let out = Vec3::new(p.x - AXIS.0, 0.0, p.z - AXIS.1);
                    (out.norm() - RIM, out.unit().unwrap())
                }];
                let on = (0..3)
                    .find(|&k| {
                        let flat = k != 1 || p.x >= AXIS.0 - 1e-7;
                        let round = k != 2 || p.x <= AXIS.0 + 1e-7;
                        faces[k].0.abs() < 1e-7 && flat && round
                    })
                    .unwrap_or_else(|| panic!("a contact off every face at {p:?}"));
                touched[on] = true;
                let crease = nrm.cross(faces[on].1).norm();
                assert!(crease < 1e-6, "a crease of {crease} rad at {p:?}");
            }
        }
    }
    assert!(touched[0] && touched[2]);
}

#[test]
fn a_fillet_too_wide_for_the_flat_beside_a_round_rolls_on_onto_the_round() {
    // The wall stands 0.4 from the tangent edge between the roof's flat underside and its rim's
    // round, and the fillet would touch the flat 0.75 from the wall: there is no flat there. The
    // ball rolls on the round instead, all along the wall, and the flat strip between is covered.
    let plain = eaves(-4.2, -4.2);
    let b = fillet(&plain, &[("house.a", "roof.start")], R, "eave").unwrap();
    assert!(check::check(&b).is_empty(), "{:?}", check::check(&b));
    assert!(watertight(&b));
    assert_eq!(rounds(&b).len(), 1);
    assert_rolled(&b, -4.2, -4.2);

    let added = measure::volume(&b) - measure::volume(&plain);
    assert!((added - 6.0 * slid_section(0.4)).abs() < 1e-8, "{added}");
    // The quadrature the skewed walls are held to gives the closed form here.
    assert!((added_volume(-4.2, -4.2) - 6.0 * slid_section(0.4)).abs() < 1e-9);
}

#[test]
fn a_fillet_that_fits_on_the_flat_beside_a_round_is_swept_as_before() {
    // 1.1 from the tangent edge the fillet lies on the flat: a quarter cylinder, exactly.
    let plain = eaves(-3.5, -3.5);
    let b = fillet(&plain, &[("house.a", "roof.start")], R, "eave").unwrap();
    assert!(check::check(&b).is_empty());
    let [f] = rounds(&b)[..] else {
        panic!("one face");
    };
    assert_eq!(b.face(f).surface.kind(), "cylinder");
    let added = measure::volume(&b) - measure::volume(&plain);
    assert!(
        (added - 6.0 * (1.0 - PI / 4.0) * R * R).abs() < 1e-9,
        "{added}"
    );
    assert!((added_volume(-3.5, -3.5) - added).abs() < 1e-9);
}

#[test]
fn a_fillet_beside_a_skewed_wall_rolls_from_the_flat_onto_the_round_partway() {
    // The wall closes on the roof's edge as it goes: at its near end the fillet lies on the
    // flat, at its far end the flat is too narrow and it lies on the round. Where the ball's
    // centre passes under the tangent edge the contact crosses it, and the fillet is cut there:
    // a cylinder's worth beside the flat, and the ball's sweep along the round past it.
    for (x0, x1) in [(-3.0, -4.3), (-3.8, -4.3), (-4.3, -3.4)] {
        let plain = eaves(x0, x1);
        let b = fillet(&plain, &[("house.a", "roof.start")], R, "eave").unwrap();
        assert!(check::check(&b).is_empty(), "{:?}", check::check(&b));
        assert!(watertight(&b));
        assert_eq!(rounds(&b).len(), 2, "{x0} {x1}");
        assert_rolled(&b, x0, x1);

        let added = measure::volume(&b) - measure::volume(&plain);
        let expected = added_volume(x0, x1);
        assert!((added - expected).abs() < 1e-8, "{added} {expected}");
        // Less than the fillet takes on a flat with no round beside it, along the same wall.
        let flat = (1.0 - PI / 4.0) * R * R * (x1 - x0).hypot(6.0);
        assert!(added < flat - 1e-3);
    }
}
