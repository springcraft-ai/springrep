//! Plain solids cut by a plane through a pole, an apex or a seam of a face on a periodic surface:
//! there the longitude is free, or the parameter plane is cut, and the pieces' outlines in it
//! must still close and run their faces' way. And the boundary's normal read at a pole.

use std::f64::consts::{PI, TAU};

use springrep::{
    boolean::{difference, intersection},
    check,
    geom::BSpline,
    math::{Frame, Vec2, Vec3},
    measure,
    mesh::{self, MeshOptions},
    primitive::{cone, cylinder, sphere, spindle_torus, torus},
    profile::{NamedSegment, Profile, ProfileLoop, Segment},
    sweep::{extrude, revolve},
    topo::Brep,
};

fn assert_solid(b: &Brep, volume: f64, area: f64, what: &str) {
    let issues = check::check(b);
    assert!(issues.is_empty(), "{what}: {issues:?}");
    let (v, a) = (measure::volume(b), measure::area(b));
    assert!(
        (v - volume).abs() <= 1e-9 * volume,
        "{what}: volume {v} vs {volume}"
    );
    assert!(
        (a - area).abs() <= 1e-9 * area,
        "{what}: area {a} vs {area}"
    );
    let m = mesh::tessellate(b, &MeshOptions::new(0.05, 0.3)).unwrap();
    for s in b.solid_ids() {
        assert!(mesh::report(b, &m, s).watertight(), "{what}");
    }
}

/// The half-space past the plane through `at` with normal `n`, as a slab far larger than `size`.
fn past(at: Vec3, n: Vec3, size: f64) -> Brep {
    let frame = Frame::new(at, n, n.any_perpendicular()).unwrap();
    extrude(
        &Profile::rect(Vec2::ZERO, 8.0 * size, 8.0 * size),
        &frame,
        4.0 * size,
        "past",
    )
    .unwrap()
}

/// The part of `solid` past the plane and the rest, against their hand-worked volumes and areas.
fn assert_cut(solid: &Brep, plane: &Brep, kept: (f64, f64), rest: (f64, f64), what: &str) {
    let k = intersection(solid, plane).unwrap();
    assert_solid(&k, kept.0, kept.1, &format!("{what}, kept"));
    let r = difference(solid, plane).unwrap();
    assert_solid(&r, rest.0, rest.1, &format!("{what}, rest"));
}

#[test]
fn a_ball_cut_by_a_plane_through_its_pole_keeps_its_cap_and_its_rest() {
    // A plane through the pole (0, 0, ±r) of a ball of radius r, leaning by `lean` from the
    // plane that touches the ball there, cuts off a cap of height h = r·(1 − cos lean): the cut
    // circle passes through the pole. The cap holds π·h²·(3r − h)/3 under 2π·r·h of the ball
    // and a disc of radius r·sin lean. Turned by `round` about the ball's axis, the circle
    // leaves the pole along the seam (round π/2 at the top, 3π/2 at the bottom) or across it.
    let r = 10.0;
    let ball = sphere(&Frame::WORLD, r, "ball").unwrap();
    for pole in [1.0, -1.0] {
        for lean in [PI / 4.0, 1.1, 2.0] {
            for round in [0.0, 1.0, PI / 2.0, PI, 1.5 * PI, 4.0] {
                let what = format!("pole {pole} lean {lean} round {round}");
                let flat = Vec3::new(round.cos(), round.sin(), 0.0);
                let n = flat * lean.sin() + Vec3::Z * (pole * lean.cos());
                let h = r * (1.0 - lean.cos());
                let cap = PI * h * h * (3.0 * r - h) / 3.0;
                let disc = PI * (r * lean.sin()).powi(2);
                let whole = 4.0 / 3.0 * PI * r.powi(3);
                let skin = 4.0 * PI * r * r;
                let cut = past(Vec3::new(0.0, 0.0, pole * r), n, r);
                let kept = (cap, 2.0 * PI * r * h + disc);
                let rest = (whole - cap, skin - 2.0 * PI * r * h + disc);
                assert_cut(&ball, &cut, kept, rest, &what);
            }
        }
    }
}

#[test]
fn a_cone_cut_by_a_plane_through_its_apex_keeps_a_cone_over_a_segment_of_its_base() {
    // A cone of base radius a and height H, cut by the plane through its apex and the chord of
    // its base at d from the axis, square to `round`. Past the plane lies the cone over the
    // base's segment beyond the chord, of half angle φ = acos(d/a) and area a²·(φ − sin φ·cos φ):
    // it holds H/3 of that, under the cone's side over the arc 2aφ, which unrolls to a sector of
    // the slant L = √(a² + H²) of area L·a·φ, and the triangle from the apex to the chord, of
    // base 2a·sin φ and height √(d² + H²). Its generators run along the seam at round ±φ.
    let (a, height, d) = (6.0, 8.0, 3.0);
    let body = cone(&Frame::WORLD, a, 0.0, height, "cone").unwrap();
    let phi = (d / a).acos();
    let slant = a.hypot(height);
    let segment = a * a * (phi - phi.sin() * phi.cos());
    let side = slant * a * phi;
    let triangle = a * phi.sin() * d.hypot(height);
    let whole = (PI * a * a * height / 3.0, PI * a * slant + PI * a * a);
    for round in [0.0, phi, -phi, 1.0, PI, 4.0] {
        let flat = Vec3::new(round.cos(), round.sin(), 0.0);
        let apex = Vec3::new(0.0, 0.0, height);
        let along = Vec3::Z.cross(flat);
        let n = along.cross(flat * d - apex).unit().unwrap();
        let n = if n.dot(flat) > 0.0 { n } else { -n };
        let cut = past(apex, n, a + height);
        let kept = (segment * height / 3.0, side + segment + triangle);
        let rest = (whole.0 - kept.0, whole.1 - side - segment + triangle);
        assert_cut(&body, &cut, kept, rest, &format!("round {round}"));
    }
}

#[test]
fn a_cylinder_and_a_torus_cut_through_their_axes_along_their_seams_keep_their_halves() {
    // A plane through the axis halves each. Turned by `round`, it runs along the seam (round 0)
    // or across the parameter plane elsewhere. Half a cylinder of radius r and height h holds
    // π·r²·h/2 under π·r·h, the halves of its ends and the 2r by h rectangle; half a torus of
    // radii R and r holds π²·R·r² under 2π²·R·r and two discs of radius r.
    let (r, h) = (3.0, 7.0);
    let can = cylinder(&Frame::WORLD, r, h, "can").unwrap();
    let (big, small) = (5.0, 2.0);
    let ring = torus(&Frame::WORLD, big, small, "ring").unwrap();
    for round in [0.0, 0.5 * PI, PI, 1.5 * PI, 2.5] {
        let n = Vec3::new(round.cos(), round.sin(), 0.0);
        let half_can = (PI * r * r * h / 2.0, PI * r * h + PI * r * r + 2.0 * r * h);
        let cut = past(Vec3::ZERO, n, r + h);
        assert_cut(
            &can,
            &cut,
            half_can,
            half_can,
            &format!("cylinder, round {round}"),
        );
        let half_ring = (
            PI * PI * big * small * small,
            2.0 * PI * PI * big * small + 2.0 * PI * small * small,
        );
        let cut = past(Vec3::ZERO, n, big + small);
        assert_cut(
            &ring,
            &cut,
            half_ring,
            half_ring,
            &format!("torus, round {round}"),
        );
    }
}

/// Cones, spindle tori and turned splines on frames away from the origin, each with a pole and
/// the cosine of the angle its outward normal makes with the frame's axis there: −sin α at a
/// cone's apex below its base, tan α = r/h, and sin α at one above; h/r at a spindle torus's top
/// dimple, h² = r² − R²; and at the tip of a meridian that ends on the axis, the end tangent's turn
/// from the axis, |t·ρ| / |t|.
fn poles() -> Vec<(String, Brep, Vec3, Vec3, f64)> {
    let mut out = Vec::new();
    for (k, z) in [
        Vec3::Z,
        Vec3::new(0.3, 0.1, 0.9),
        Vec3::new(0.866, 0.0, 0.5),
        Vec3::new(0.2, -0.7, 0.3),
    ]
    .into_iter()
    .enumerate()
    {
        for (j, (bottom, top, height)) in [(0.0, 1.7, 2.3), (2.0, 0.0, 5.0), (3.3, 0.0, 1.1)]
            .into_iter()
            .enumerate()
        {
            let at = Vec3::new(1.0, -2.0, 0.5) * (0.37 * (3 * k + j + 1) as f64);
            let f = Frame::from_axis(at, z.unit().unwrap()).unwrap();
            let b = cone(&f, bottom, top, height, "cone").unwrap();
            let sin = f64::atan2(f64::max(bottom, top), height).sin();
            let (apex, want) = if top > bottom {
                (at, -sin)
            } else {
                (at + f.z * height, sin)
            };
            out.push((format!("cone {k} {j}"), b, apex, f.z, want));
        }
    }
    for (major, minor) in [(2.0f64, 3.0f64), (0.3, 1.7)] {
        for j in 0..4 {
            let at = Vec3::new(1.0, -2.0, 0.5) * (0.73 * j as f64);
            let axis = Vec3::new(0.2 * j as f64, -0.1, 1.0).unit().unwrap();
            let f = Frame::from_axis(at, axis).unwrap();
            let b = spindle_torus(&f, major, minor, "spindle").unwrap();
            let h = (minor * minor - major * major).sqrt();
            let what = format!("spindle {major} {minor} {j}");
            out.push((what, b, at + f.z * h, f.z, h / minor));
        }
    }
    for j in 0..6 {
        let pts = [
            Vec3::new(2.0, 0.0, 0.0),
            Vec3::new(1.8, 1.5, 0.0),
            Vec3::new(1.0, 2.6 + 0.01 * j as f64, 0.0),
            Vec3::new(0.0, 3.2, 0.0),
        ];
        let side = BSpline::interpolate(&pts).unwrap();
        let t = side.eval_ders(side.domain().1, 1)[1];
        let line = |a: Vec2, b: Vec2, name: &str| NamedSegment::new(Segment::Line { a, b }, name);
        let profile = Profile {
            loops: vec![ProfileLoop {
                segments: vec![
                    line(Vec2::ZERO, Vec2::new(2.0, 0.0), "base"),
                    NamedSegment::new(
                        Segment::Spline {
                            curve: side,
                            reversed: false,
                        },
                        "side",
                    ),
                    line(Vec2::new(0.0, 3.2), Vec2::ZERO, "axis"),
                ],
            }],
        };
        let at = Vec3::new(1.0, -2.0, 0.5) * (0.61 * j as f64);
        let axis = Vec3::new(0.1 * j as f64, 0.2, 1.0).unit().unwrap();
        let f = Frame::from_axis(at, axis).unwrap();
        let sketch = Frame::new(at, -f.y, f.x).unwrap();
        let b = revolve(&profile, &sketch, at, axis, TAU, "tip").unwrap();
        let want = t.x.abs() / t.x.hypot(t.y);
        out.push((format!("tip {j}"), b, at + axis * 3.2, axis, want));
    }
    out
}

/// At a cone's apex, a spindle torus's dimple and the tip of a turned spline, the boundary's
/// normal leans out of the solid along the axis by the closed form, however the pole's parameter
/// rounds: it is the limit from inside each face, not from past its pole, where the surface's
/// natural normal turns over.
#[test]
fn normal_at_a_pole_faces_out_of_the_solid() {
    for (what, b, pole, axis, want) in poles() {
        let n = measure::normal_at(&b, pole, 1e-6).unwrap_or_else(|| panic!("{what}: no normal"));
        let along = n.dot(axis);
        assert!(
            (along - want).abs() <= 1e-14,
            "{what}: {along} along the axis, not {want}"
        );
    }
}
