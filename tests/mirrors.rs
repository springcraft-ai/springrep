//! Solids mirrored, and the same solids built mirrored: a recess like NIST CTC-02's, its rim
//! swept round the line of its corners' axes, a drafted cutter rounded into its floor cut to it.
//!
//! A reflection keeps every volume and area, and takes a centroid to its mirror image; each
//! expected figure is the solid's own before it is mirrored.

use std::f64::consts::FRAC_PI_2;

use springrep::{
    blend::fillet,
    boolean::{intersection, union},
    check,
    edit::{Affine, affine, draft},
    math::{Frame, Point3, Vec2, Vec3},
    measure,
    mesh::{self, MeshOptions},
    pick::faces_named,
    profile::{NamedSegment, Profile},
    sweep::{Leg, along, extrude},
    topo::Brep,
};

fn p(x: f64, y: f64) -> Vec2 {
    Vec2::new(x, y)
}

/// The anticlockwise polygon `pts` with each side moved `d` inward, as the corners of the lines.
fn inset(pts: &[Vec2], d: f64) -> Vec<Vec2> {
    let n = pts.len();
    let line = |i: usize| {
        let (a, b) = (pts[i], pts[(i + 1) % n]);
        let t = (b - a) * (1. / (b - a).norm());
        (a + p(-t.y, t.x) * d, t)
    };
    (0..n)
        .map(|i| {
            let (a, t) = line((i + n - 1) % n);
            let (b, u) = line(i);
            a + t * ((b - a).cross(u) / t.cross(u))
        })
        .collect()
}

/// The foot's outline on its face, z = −360, anticlockwise.
fn foot() -> Vec<Vec2> {
    vec![
        p(-135., 115.),
        p(135., 115.),
        p(135., 365.),
        p(82.5, 465.),
        p(-82.5, 465.),
        p(-135., 365.),
    ]
}

/// The rim's section, `u` in from the line of the corners' axes (mirrored, out from it, when
/// `side` is −1) and `v` up: a wall drafted 3° from 8 out at z = −360, rounded R8 into the floor
/// at z = −330, the round's centre 8 under the floor and 8 off the wall. Its round crosses the
/// line `u = 0`, so a corner turns the part of it outside that line about an axis its centre lies
/// beyond.
fn section(side: f64) -> Profile {
    let (s3, c3) = 3f64.to_radians().sin_cos();
    let t3 = s3 / c3;
    let uc = 8. / c3 + 22. * t3 - 8.;
    let touch = p(uc - 8. * c3, -338. + 8. * s3);
    let foot = -8. - 10. * t3;
    let m = |q: Vec2| p(side * q.x, q.y);
    // From the top of the round's circle on to the wall, 3° short of a half turn: mirrored, from
    // the top the other way.
    let sweep = side * (FRAC_PI_2 - 3f64.to_radians());
    Profile::outline(vec![
        NamedSegment::line(m(p(20., -370.)), m(p(20., -330.)), "inside"),
        NamedSegment::line(m(p(20., -330.)), m(p(uc, -330.)), "floor"),
        NamedSegment::arc(m(p(uc, -338.)), 8., FRAC_PI_2, sweep, "round"),
        NamedSegment::line(m(touch), m(p(foot, -370.)), "wall"),
        NamedSegment::line(m(p(foot, -370.)), m(p(20., -370.)), "under"),
    ])
}

/// The half of the rim right of x = 0 when `side` is 1: swept from (0, 168) along +x and
/// anticlockwise round the corners' axes, each corner a sharp turn, back to x = 0. When `side`
/// is −1 the half left of it, swept along −x, its section mirrored and its turns the other way.
fn half(side: f64) -> springrep::Result<Brep> {
    let axes = inset(&foot(), 53.);
    let start = Vec3::new(0., axes[0].y, 0.);
    let heading = Vec3::new(side, 0., 0.);
    let frame = Frame::new(start, heading, Vec3::Z.cross(heading)).unwrap();
    let path: Vec<Vec2> = if side > 0. {
        vec![
            p(0., axes[0].y),
            axes[1],
            axes[2],
            axes[3],
            p(0., axes[3].y),
        ]
    } else {
        vec![
            p(0., axes[0].y),
            axes[0],
            axes[5],
            axes[4],
            p(0., axes[4].y),
        ]
    };
    let mut legs = Vec::new();
    for i in 0..path.len() - 1 {
        if i > 0 {
            let (a, b, c) = (path[i - 1], path[i], path[i + 1]);
            let angle = (b - a).cross(c - b).atan2((b - a).dot(c - b));
            legs.push(Leg::Turn {
                angle,
                axis: Vec3::Z,
            });
        }
        legs.push(Leg::Line {
            length: (path[i + 1] - path[i]).norm(),
        });
    }
    along(&section(side), &frame, &legs, "rim")
}

/// The reflection in the plane `n·p = c`: `p ↦ p − 2(n·p − c)·n`, `n` made a unit vector.
fn mirror(n: Vec3, c: f64) -> Affine {
    let n = n.unit().unwrap();
    let n3 = [n.x, n.y, n.z];
    Affine {
        m: std::array::from_fn(|i| {
            std::array::from_fn(|j| f64::from(u8::from(i == j)) - 2.0 * n3[i] * n3[j])
        }),
        t: n * (2.0 * c),
    }
}

/// The recess's cutter: the rim and the core inside it, in common with a sharp-cornered cutter
/// 45 in from the foot's sides, drafted 3° wider up from z = −360 and rounded R8 into its floor.
fn recess(rim: &Brep) -> Brep {
    let sharp = Profile::polygon(&inset(&foot(), 45.), &["side"; 6]);
    let at = Frame::new(Vec3::new(0., 0., -370.), Vec3::Z, Vec3::X).unwrap();
    let sharp = extrude(&sharp, &at, 40., "recess").unwrap();
    let neutral = Frame::new(Vec3::new(0., 0., -360.), -Vec3::Z, Vec3::X).unwrap();
    let sides: Vec<_> = faces_named(&sharp, "recess.side").into_iter().collect();
    let sharp = draft(&sharp, &sides, &neutral, -3f64.to_radians()).unwrap();
    let sharp = fillet(&sharp, &[("recess.end", "recess.side")], 8., "round").unwrap();
    let core = Profile::polygon(&inset(&foot(), 60.), &["core"; 6]);
    let core = extrude(&core, &at, 40., "core").unwrap();
    intersection(&sharp, &union(rim, &core).unwrap()).unwrap()
}

fn kinds(b: &Brep) -> Vec<&'static str> {
    b.face_ids().map(|f| b.face(f).surface.kind()).collect()
}

fn sound(b: &Brep) {
    let issues = check::check(b);
    assert!(issues.is_empty(), "{issues:?}");
    let m = mesh::tessellate(b, &MeshOptions::new(0.05, 0.3)).unwrap();
    for s in b.solid_ids() {
        assert!(mesh::report(b, &m, s).watertight());
    }
}

/// `b` mirrored by `a` is sound, keeps `b`'s volume, area and every face's kind of surface, has
/// its centroid at the mirror image of `b`'s, and mirrored again is `b` once more: each vertex
/// where it was, each face on the same surface and facing the same way.
fn mirrors_hold(b: &Brep, a: &Affine) {
    let (area, volume) = (measure::area(b), measure::volume(b));
    let centre = measure::mass_properties(b).centre;
    let size = measure::bbox(b).diagonal();
    let out = affine(b, a).unwrap();
    sound(&out);
    assert_eq!(kinds(&out), kinds(b));
    let (ar, v) = (measure::area(&out), measure::volume(&out));
    assert!((v - volume).abs() <= 1e-9 * volume, "{v} against {volume}");
    assert!((ar - area).abs() <= 1e-9 * area, "{ar} against {area}");
    let c = measure::mass_properties(&out).centre;
    assert!(c.dist(a.point(centre)) <= 1e-9 * size, "{c:?}");
    let back = affine(&out, a).unwrap();
    sound(&back);
    assert_eq!(kinds(&back), kinds(b));
    for x in b.vertex_ids() {
        assert!(b.vertex(x).point.dist(back.vertex(x).point) <= 1e-9 * size);
    }
    let outward = |b: &Brep, f, q: Point3| {
        let face = b.face(f);
        let uv = face.surface.project(q);
        let n = face.surface.normal(uv.x, uv.y);
        let n = if face.reversed { -n } else { n };
        (face.surface.eval(uv.x, uv.y), n)
    };
    for f in b.face_ids() {
        for &l in &b.face(f).loops {
            for &k in &b.lp(l).coedges {
                let e = b.edge(b.coedge(k).edge);
                let Some(curve) = &e.curve else { continue };
                let q = curve.eval(0.5 * (e.range.0 + e.range.1));
                let ((_, n), (r, m)) = (outward(b, f, q), outward(&back, f, q));
                assert!(r.dist(q) <= 1e-9 * size, "face {f:?}");
                assert!(n.dot(m) > 0.9, "face {f:?}");
            }
        }
    }
    let (vb, ab) = (measure::volume(&back), measure::area(&back));
    assert!((vb - volume).abs() <= 1e-9 * volume && (ab - area).abs() <= 1e-9 * area);
}

#[test]
fn a_half_rim_swept_with_its_turns_the_other_way_is_the_other_half_mirrored() {
    // Refused once: "intersection curve did not reach tolerance, on the revolution face 9 of
    // solid 0 of input 0 about (-82.0000, 168.0000, -334.3393) and plane face 0 of solid 0 of
    // input 1 about (-76.2620, 168.0000, -350.0000)", the face a corner's turn about its axis and
    // the plane through that axis the next leg starts on.
    let right = half(1.).unwrap();
    let left = half(-1.).unwrap();
    sound(&right);
    sound(&left);
    let mirrored = affine(&right, &mirror(Vec3::X, 0.)).unwrap();
    for (what, want, got) in [
        ("volume", measure::volume(&right), measure::volume(&left)),
        ("area", measure::area(&right), measure::area(&left)),
        (
            "mirrored",
            measure::volume(&right),
            measure::volume(&mirrored),
        ),
    ] {
        assert!(
            (got - want).abs() <= 1e-9 * want,
            "{what}: {got} against {want}"
        );
    }
    let c = measure::mass_properties(&left).centre;
    let want = measure::mass_properties(&mirrored).centre;
    assert!(
        c.dist(want) <= 1e-9 * measure::bbox(&right).diagonal(),
        "{c:?} against {want:?}"
    );
    // Each corner turns its section's round about an axis the round's centre lies beyond.
    assert!(kinds(&left).contains(&"revolution"));
    let built = union(&right, &left).unwrap();
    let by_mirror = union(&right, &mirrored).unwrap();
    sound(&built);
    let (v, w) = (measure::volume(&built), measure::volume(&by_mirror));
    assert!((v - w).abs() <= 1e-9 * w, "{v} against {w}");
}

#[test]
fn a_recess_like_ctc_02s_mirrors_in_any_plane() {
    let right = half(1.).unwrap();
    let rim = union(&right, &affine(&right, &mirror(Vec3::X, 0.)).unwrap()).unwrap();
    let cutter = recess(&rim);
    sound(&cutter);
    assert!(kinds(&cutter).contains(&"revolution"));
    for a in [
        mirror(Vec3::X, 0.),
        mirror(Vec3::new(1., -1., 0.), 50.),
        mirror(Vec3::new(1., 2., 2.), -120.),
    ] {
        mirrors_hold(&cutter, &a);
    }
}
