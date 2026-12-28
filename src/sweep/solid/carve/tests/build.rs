//! Solids built from a carve: the topology closed by following curves from its labels, the
//! geometry from the exact sheets.

use super::super::{
    build::{Lean, Refusal, Report, moved, sweep_between},
    sized, slid,
};
use super::{cube, extent, slotted_rod, tumble};
use crate::{
    check,
    ctx::Ctx,
    geom::Surface,
    math::{Frame, Point3, Vec2, Vec3},
    measure,
    primitive::{block, cylinder},
    sweep::{
        Motion,
        solid::{
            moving::ruled,
            trim::{
                Body, Reach,
                tests::{DepthSearch, cubic_knots},
            },
        },
    },
    threads, tol,
    topo::Brep,
};
use std::f64::consts::{PI, TAU};
use std::sync::atomic::{AtomicUsize, Ordering};

#[test]
fn a_leaning_cones_two_branches_reach_the_tip_across_the_seam() {
    let frame = Frame::new(
        Vec3::new(10.0, -2.0, 0.0),
        Vec3::new(1.0, 0.0, 0.2),
        Vec3::X,
    )
    .unwrap();
    let cone = crate::primitive::cone(&frame, 1.0, 0.0, 2.0, "cone").unwrap();
    let motion = Motion::Screw {
        screw: crate::sweep::Helix {
            origin: Vec3::ZERO,
            axis: Vec3::Z,
            rise: 10.0 / TAU,
            sign: 1.0,
        },
        from: 0.0,
        to: 1.0,
    };
    let swept = sized::sweep(&Ctx::NONE, &cone, &motion, "sw").unwrap();
    sound(&swept);
    let field = |p: Vec3| Vec3::Z.cross(p) + Vec3::Z * (10.0 / TAU);
    let added = crate::sweep::solid::tests::frustum_outflow(&frame, (1.0, 0.0, 2.0), &field);
    has_volume(&swept, 2.0 * PI / 3.0 + added);
    holds_the_points(&swept, &cone, &motion, &[0.0, 0.5, 1.0]);
}

#[test]
fn a_cone_slid_along_its_axis_keeps_its_point_on_one_cap() {
    let (r, h, length) = (1.0, 2.0, 3.0);
    let cone = crate::primitive::cone(&Frame::WORLD, 0.0, r, h, "cone").unwrap();
    for motion in [
        Motion::Slide(Vec3::Z * length),
        Motion::Slide(-Vec3::Z * length),
    ] {
        let swept = sized::sweep(&Ctx::NONE, &cone, &motion, "sw").unwrap();
        sound(&swept);
        // The base traces a cylinder, with a copy of the cone at one end.
        has_volume(&swept, PI * r * r * (length + h / 3.0));
        holds_the_points(&swept, &cone, &motion, &[0.0, 1.0]);
    }
}

#[test]
fn a_pointed_shaft_slid_tip_first_keeps_the_conical_cap() {
    let (r, shaft, tip, travel) = (1.0, 3.0, 1.0, 2.0);
    let section = crate::profile::Profile::polygon(
        &[
            Vec2::ZERO,
            Vec2::new(r, 0.0),
            Vec2::new(r, shaft),
            Vec2::new(0.0, shaft + tip),
        ],
        &["base", "side", "tip", "axis"],
    );
    let frame = Frame::new(Point3::ZERO, -Vec3::Y, Vec3::X).unwrap();
    let body =
        crate::sweep::revolve(&section, &frame, Point3::ZERO, Vec3::Z, TAU, "shaft").unwrap();
    let motion = Motion::Slide(Vec3::Z * travel);
    let swept = sized::sweep(&Ctx::NONE, &body, &motion, "sw").unwrap();
    sound(&swept);
    has_volume(&swept, PI * r * r * (shaft + travel + tip / 3.0));
    holds_the_points(&swept, &body, &motion, &[0.0, 1.0]);
}

#[test]
fn a_cone_slid_sideways_has_the_curve_traced_by_its_tip() {
    let cone = crate::primitive::cone(&Frame::WORLD, 0.0, 1.0, 2.0, "cone").unwrap();
    let motion = Motion::Slide(Vec3::X);
    let swept = sized::sweep(&Ctx::NONE, &cone, &motion, "sw").unwrap();
    sound(&swept);
    // The cone plus a unit length of its triangular shadow.
    has_volume(&swept, 2.0 * PI / 3.0 + 2.0);
    assert!(swept.edge_ids().any(|i| {
        let e = swept.edge(i);
        let a = swept.vertex(e.start).point;
        let b = swept.vertex(e.end).point;
        (a.norm() <= tol::LINEAR && b.dist(Vec3::X) <= tol::LINEAR)
            || (b.norm() <= tol::LINEAR && a.dist(Vec3::X) <= tol::LINEAR)
    }));
}

#[test]
fn a_cone_slid_aslant_exposes_both_limiting_rulings() {
    let motion = Motion::Slide(Vec3::X + Vec3::Z);
    for (bottom, top) in [(1.0, 0.0), (0.0, 1.0)] {
        let body = crate::primitive::cone(&Frame::WORLD, bottom, top, 2.0, "cone").unwrap();
        let swept = sized::sweep(&Ctx::NONE, &body, &motion, "sw").unwrap();
        sound(&swept);
        // Project along the slide onto the base. The shadow adds to
        // the unit disk the triangle from a point two radii away to
        // its tangencies, less the sector between the two radii.
        has_volume(&swept, 2.0 * PI / 3.0 + PI + 3.0_f64.sqrt() - PI / 3.0);
        holds_the_points(&swept, &body, &motion, &[0.0, 0.5, 1.0]);
    }
}

#[test]
fn a_turn_carries_a_cones_tip_along_a_circular_ridge() {
    let radius = 3.0;
    let frame = Frame::WORLD.translated(Vec3::X * radius);
    let body = crate::primitive::cone(&frame, 0.0, 1.0, 2.0, "cone").unwrap();
    let motion = Motion::Turn {
        origin: Vec3::ZERO,
        axis: Vec3::Z,
        from: 0.0,
        to: PI / 2.0,
    };
    let swept = sized::sweep(&Ctx::NONE, &body, &motion, "sw").unwrap();
    sound(&swept);
    // Each horizontal disk of radius r adds a quarter annulus of
    // radii R-r and R+r. The integral of r over the height is one.
    has_volume(&swept, 2.0 * PI / 3.0 + PI * radius);
    holds_the_points(&swept, &body, &motion, &[0.0, 0.5, 1.0]);
}

#[test]
fn a_slide_along_a_ruling_has_no_pair_of_distinct_tip_curves() {
    let body = crate::primitive::cone(&Frame::WORLD, 0.0, 1.0, 2.0, "cone").unwrap();
    let motion = Motion::Slide(Vec3::X + Vec3::Z * 2.0);
    let err = sized::sweep(&Ctx::NONE, &body, &motion, "sw").unwrap_err();
    assert!(
        err.to_string()
            .contains("without two distinct grazing branches"),
        "{err}"
    );
}

#[test]
fn a_carved_box_slid_aslant_keeps_its_planes() {
    let body = block(&Frame::WORLD, Vec3::new(1.0, 2.0, 3.0), "box").unwrap();
    let motion = Motion::Slide(Vec3::new(2.0, -1.0, 1.0));
    let swept = sized::sweep(&Ctx::NONE, &body, &motion, "sw").unwrap();
    sound(&swept);
    // Each forward face adds its area times the normal travel.
    has_volume(&swept, 6.0 + 6.0 * 2.0 + 3.0 + 2.0);
    assert!(
        swept
            .face_ids()
            .all(|f| matches!(swept.face(f).surface, Surface::Plane(_)))
    );
}

#[test]
fn a_carved_turn_back_across_zero_keeps_the_outer_cylinder() {
    let frame = Frame::WORLD.translated(Vec3::new(2.0, 1.0, 0.0));
    let body = block(&frame, Vec3::new(1.0, 1.0, 1.0), "box").unwrap();
    let motion = Motion::Turn {
        origin: Vec3::ZERO,
        axis: Vec3::Z,
        from: PI / 4.0,
        to: -PI / 4.0,
    };
    let swept = sized::sweep(&Ctx::NONE, &body, &motion, "sw").unwrap();
    sound(&swept);
    // Each circle cuts a single arc in the square. The turn adds
    // a quarter annulus between the nearest and farthest corners.
    has_volume(&swept, 1.0 + PI * (13.0 - 5.0) / 4.0);
    let r = 3.0_f64.hypot(2.0);
    assert!(swept.face_ids().any(
        |f| matches!(&swept.face(f).surface,Surface::Cylinder(c) if (c.radius-r).abs()<=tol::LINEAR)
    ));
    holds_the_points(&swept, &body, &motion, &[0.0, 0.5, 1.0]);
}

#[test]
fn a_shared_wall_ends_where_neither_strip_reaches() {
    use super::super::walk::Net;
    use crate::sweep::solid::moving::all_sheets;

    let body = cube();
    for from in [0.0, 2.0] {
        let motion = rising_motion(from, 2.0, 0.15);
        let carve = super::Carve::new(&body, &motion).unwrap();
        let sheets = all_sheets(&body, &motion).unwrap().unwrap();
        let net = Net::new(&Ctx::NONE, &carve, &body, sheets, carve.size).unwrap();
        let (s, (home, shift, _)) = net
            .charts
            .iter()
            .enumerate()
            .find_map(|(s, &chart)| chart.map(|c| (s, c)))
            .unwrap();
        let member = &net.sheets[s];
        let base = &net.sheets[home];
        // Halfway along the overhang in time, only the member can
        // supply the point. The shifted height leaves a gap there.
        let end = if shift.x > 0.0 { 1.0 } else { 0.0 };
        let q = Vec2::new(end - shift.x * 0.5, (member.lo.y + member.hi.y) * 0.5);
        let at = net.in_home(s, q);
        assert!(!net.local(home, at));
        let p = net.region_point(home, at).unwrap();
        assert!(p.dist(member.point(q).unwrap()) <= tol::LINEAR);
        let [a, b] = [member.lo, member.hi].map(|q| net.in_home(s, q).y);
        let gap = if a.min(b) > base.lo.y {
            (a.min(b) + base.lo.y) * 0.5
        } else {
            (a.max(b) + base.hi.y) * 0.5
        };
        assert!(net.region_point(home, Vec2::new(at.x, gap)).is_none());
    }
}

fn rising_motion(from: f64, turn: f64, rise: f64) -> Motion {
    Motion::Screw {
        screw: crate::sweep::Helix {
            origin: Vec3::ZERO,
            axis: Vec3::Z,
            rise,
            sign: 1.0,
        },
        from,
        to: from + turn,
    }
}

#[test]
fn a_full_turn_can_share_a_chart_only_when_the_other_lifts_are_clear() {
    use super::super::walk::Net;
    use crate::sweep::solid::moving::all_sheets;
    let body = block(
        &Frame::WORLD.translated(Vec3::new(4., -8., -1.)),
        Vec3::new(8., 16., 2.),
        "bar",
    )
    .unwrap();
    for (pitch, shared) in [(6., true), (-6., true), (2., false), (1., false)] {
        let motion = rising_motion(0., TAU, pitch / TAU);
        let carve = super::Carve::new(&body, &motion).unwrap();
        let sheets = all_sheets(&body, &motion).unwrap().unwrap();
        let net = Net::new(&Ctx::NONE, &carve, &body, sheets, carve.size).unwrap();
        assert_eq!(net.charts.iter().any(Option::is_some), shared);
        for (s, member) in net.sheets.iter().enumerate() {
            let Some((home, _, _)) = net.charts[s] else {
                continue;
            };
            for q in [member.lo, member.hi, (member.lo + member.hi) * 0.5] {
                let at = net.in_home(s, q);
                assert!(
                    net.sheets[home]
                        .point(at)
                        .unwrap()
                        .dist(member.point(q).unwrap())
                        <= tol::LINEAR
                );
            }
        }
    }
}

#[test]
fn a_rise_shifts_the_shared_wall_along_the_axis() {
    let (a, b, c, h) = (2.4_f64, 3.6_f64, 0.6_f64, 1.2_f64);
    let body = block(
        &Frame::WORLD.translated(Vec3::new(a, -c, 0.0)),
        Vec3::new(b - a, 2.0 * c, h),
        "box",
    )
    .unwrap();
    let (turn, rise) = (4.0, 0.15);
    let motion = rising_motion(0.0, turn, rise);
    let swept = sized::sweep(&Ctx::NONE, &body, &motion, "sw").unwrap();
    sound(&swept);
    let phi = (c / b).atan();
    let r2 = b * b + c * c;
    assert!(2.0 * phi < turn && 2.0 * phi * rise < h && turn + 2.0 * (c / a).atan() < TAU);
    // Unroll the cylinder of radius r into angle and height. Each
    // angular interval of width w sweeps area h*(turn+w)+rise*turn*w.
    // For r>b the two intervals leave a gap g=2 acos(b/r); subtract
    // their overlap (turn-g)*(h-rise*g). Integrate g and g² against
    // r dr from b to the outer radius by parts.
    let one = phi * r2 - b * c;
    let two = 2.0 * phi * phi * r2 - 4.0 * b * b * (phi * c / b + phi.cos().ln());
    let base = 2.0 * c * (b - a);
    let volume = h * (base + turn * (r2 - a * a) / 2.0 + one) + rise * (turn * (base + one) - two);
    let relative = tol::LINEAR / h;
    volume_within(&swept, volume, relative * volume);
    // The two outer helical strips overlap through turn-gap radians.
    // At either end a vertical step of height rise*g remains over
    // the gap. A horizontal edge sweeps hypot(x,rise) per radian
    // per unit length at distance x along it from its nearest point
    // to the axis. The inner edges sweep for g radians apiece.
    let gap = 2.0 * phi;
    let cylinders = a * h * turn + r2.sqrt() * (h * (turn + gap) + rise * gap * (turn - gap));
    let caps = 2.0 * base + 2.0 * h * (b - a + c);
    let primitive = |x: f64| (x * x.hypot(rise) + rise * rise * (x / rise).asinh()) / 2.0;
    let outer = 2.0 * turn * (primitive(c) + primitive(b) - primitive(a));
    let inner = crate::numeric::integrate(
        &mut |y| 4.0 * (y / b).atan() * (y.hypot(rise) + rise),
        0.0,
        c,
        tol::LINEAR * c,
    );
    let area = cylinders + caps + outer + inner;
    let got = measure::area(&swept);
    assert!(
        (got - area).abs() <= relative * area,
        "{got} against {area}"
    );
    assert_eq!(
        swept
            .face_ids()
            .filter(|&f| matches!(&swept.face(f).surface,
        Surface::Cylinder(cyl) if (cyl.radius-r2.sqrt()).abs()<=tol::LINEAR))
            .count(),
        1
    );
    holds_the_points(&swept, &body, &motion, &[0.0, 0.5, 1.0]);
}

#[test]
fn a_short_turn_leaves_two_separate_arcs_on_the_outer_cylinder() {
    turned_box(2.0, 3.0, 1.0, 2.0, PI / 8.0);
}

#[test]
fn two_edges_of_a_turned_box_sweep_the_same_cylinder() {
    turned_box(10.0, 13.0, 2.0, 3.0, PI / 3.0);
}

#[test]
fn a_reversed_turn_shares_the_rim_in_the_opposite_order() {
    turned_box(2.4, 3.6, 0.6, 1.2, -PI / 2.0);
}

#[test]
fn a_long_turn_joins_the_outer_walls_on_one_cylinder() {
    let c = 0.6;
    turned_box(3.0 - c, 3.0 + c, c, 2.0 * c, 300f64.to_radians());
}

fn turned_box(a: f64, b: f64, c: f64, h: f64, angle: f64) {
    let from = if angle < 0.0 { -angle / 2.0 } else { 0.0 };
    turned_at(a, b, c, h, angle, from, 0.0);
}

#[test]
fn a_common_cylinder_keeps_its_rims_at_a_shifted_height_and_phase() {
    for from in [0.0, 150f64.to_radians()] {
        turned_at(2.4, 3.6, 0.6, 1.2, 150f64.to_radians(), from, 0.9);
    }
}

fn turned_at(a: f64, b: f64, c: f64, h: f64, angle: f64, from: f64, z: f64) {
    let body = block(
        &Frame::WORLD.translated(Vec3::new(a, -c, z)),
        Vec3::new(b - a, 2.0 * c, h),
        "box",
    )
    .unwrap();
    let motion = Motion::Turn {
        origin: Point3::ZERO,
        axis: Vec3::Z,
        from,
        to: from + angle,
    };
    let swept = sized::sweep(&Ctx::NONE, &body, &motion, "sw").unwrap();
    sound(&swept);
    // At radius r beyond b the gap between corner paths has angle
    // max(0, 2 acos(b/r) - turn). Integrating the filled part against
    // r dr gives the correction to the rectangle and annular sector.
    let phi = (c / b).atan();
    let r2 = b * b + c * c;
    let turn = angle.abs();
    let half = phi.min(turn / 2.0);
    let cut = b * half.tan();
    let section = 2.0 * c * (b - a) + turn * (r2 - a * a) / 2.0 + half * r2 - b * cut;
    has_volume(&swept, h * section);
    // Each end keeps a length c-cut on the far side of the box.
    let perimeter = 2.0 * (b - a + c + c - cut) + a * turn + r2.sqrt() * (turn + 2.0 * half);
    let area = 2.0 * section + h * perimeter;
    assert!((measure::area(&swept) - area).abs() <= tol::TANGENT * area);
    let outer = swept
        .face_ids()
        .filter(|&f| {
            matches!(&swept.face(f).surface,
        Surface::Cylinder(cyl) if (cyl.radius - r2.sqrt()).abs() <= tol::LINEAR)
        })
        .count();
    assert_eq!(outer, if turn < 2.0 * phi { 2 } else { 1 });
}

pub(super) fn run(body: &Brep, motion: &Motion, resolution: f64) -> (crate::Result<Brep>, Report) {
    run_between(body, motion, (resolution, resolution))
}

/// Holds that the kernel's own check finds nothing wrong with the solid.
fn sound(b: &Brep) {
    let wrong = check::check(b);
    assert!(wrong.is_empty(), "{wrong:?}");
}

/// Holds the solid's volume to `want`, to a millionth of it.
fn has_volume(b: &Brep, want: f64) {
    volume_within(b, want, 1e-6 * want);
}

/// Holds the solid's volume to `want`, to no more than `off` either way.
fn volume_within(b: &Brep, want: f64, off: f64) {
    let v = measure::volume(b);
    assert!((v - want).abs() <= off, "{v} against {want}");
}

/// What `rep` says, in two lines.
fn told(rep: &Report) -> String {
    let [carve, parted, curves, fits, assembly] = rep.seconds;
    let found = format!(
        "cells {:?} side {:.5}: {} faces, {} curves, {} corners, least ends {}, corners apart {:.1e}",
        rep.cells,
        rep.side,
        rep.faces.len(),
        rep.curves.len(),
        rep.corners.count,
        rep.corners.least_ends,
        rep.corners.apart
    );
    let read = format!(
        "tried {} open {}; {} reaches; {} unresolved contact boxes; labels inside {} astray {}",
        rep.search.tried,
        rep.search.open,
        rep.search.reaches,
        rep.search.unresolved,
        rep.labels.inside,
        rep.labels.astray
    );
    format!(
        "{found}; {read}; seconds carve {carve:.1} parted {parted:.1} curves {curves:.1} fits {fits:.1} assembly {assembly:.1}\nwitness {:?} in {:.1} s",
        rep.witness, rep.witnessed
    )
}

fn run_between(body: &Brep, motion: &Motion, sizes: (f64, f64)) -> (crate::Result<Brep>, Report) {
    let mut rep = Report::default();
    let got = sweep_between(body, motion, sizes, "sw", &mut rep);
    eprintln!("{}", told(&rep));
    if std::env::var("CARVE_LIST").is_ok() {
        for f in &rep.faces {
            eprintln!("  face {f}");
        }
        for c in &rep.curves {
            eprintln!("  curve {c}");
        }
    }
    if let Err(e) = &got {
        eprintln!("{e}");
    }
    (got, rep)
}

/// The solid carved at a share `1/div` of the root cube's side: valid, its faces and curves close,
/// and its volume in the bracket the carve proves alone.
fn built(body: &Brep, motion: &Motion, div: f64) -> (Brep, Report) {
    let size = super::Carve::new(body, motion).unwrap().size;
    let (got, rep) = run(body, motion, size / div);
    let b = got.unwrap();
    sound(&b);
    assert!(
        rep.corners.least_ends >= 3,
        "a corner with {} curve ends",
        rep.corners.least_ends
    );
    assert!(
        rep.corners.apart <= tol::LINEAR,
        "a corner {:e} off a sheet",
        rep.corners.apart
    );
    assert_eq!((rep.search.open, rep.labels.astray), (0, 0));
    // Euler and Poincaré's count for one closed sheet of genus 0, each ring past a face's first
    // taken off.
    let euler = rep.corners.count as i64 - rep.curves.len() as i64 + rep.faces.len() as i64
        - rep.holes as i64;
    assert_eq!(euler, 2);
    let v = measure::volume(&b);
    eprintln!(
        "volume {v:.10} of {:.6} to {:.6}",
        rep.removed,
        rep.removed + rep.wall
    );
    assert!(rep.removed <= v && v <= rep.removed + rep.wall);
    (b, rep)
}

/// The faces' and curves' names, sorted: what the solid is made of, whatever order it was found in.
fn made_of(rep: &Report) -> (Vec<String>, Vec<String>) {
    let sorted = |v: &[String]| {
        let mut v = v.to_vec();
        v.sort();
        v
    };
    (sorted(&rep.faces), sorted(&rep.curves))
}

/// How deep in the solid `swept` the point of `placed` lies that is held least.
fn shallowest(swept: &Brep, placed: &Brep) -> f64 {
    let solid = Body::of(swept).unwrap();
    (points_on(placed).iter())
        .map(|&p| solid.nearest_within(p, tol::RESOLVED).0)
        .fold(f64::INFINITY, f64::min)
}

/// The solid holds the points of the body placed at each of `taus`.
pub(super) fn holds_the_points(swept: &Brep, body: &Brep, motion: &Motion, taus: &[f64]) {
    for &tau in taus {
        let mut placed = body.clone();
        placed.transform(&motion.rate(tau).0);
        let worst = shallowest(swept, &placed);
        assert!(worst >= -tol::LINEAR, "{worst:e} at {tau}");
    }
}

/// The common part with the body placed at each of `taus` is the whole body; where the boolean
/// refuses it, the body's own points stand in, each held by the solid.
pub(super) fn holds_the_body(swept: &Brep, body: &Brep, motion: &Motion, taus: &[f64]) {
    let held = measure::volume(body);
    for &tau in taus {
        let mut placed = body.clone();
        placed.transform(&motion.rate(tau).0);
        let common = match crate::boolean::intersection(swept, &placed) {
            Ok(common) => measure::volume(&common),
            Err(e) => {
                let worst = shallowest(swept, &placed);
                eprintln!("no common part at {tau} ({e}): its points lie {worst:.1e} deep or more");
                assert!(worst >= -tol::LINEAR, "{worst:e} at {tau}");
                continue;
            }
        };
        eprintln!("common at {tau}: {:.2e}", common / held - 1.0);
        assert!(
            (common - held).abs() <= 1e-6 * held,
            "{common} of {held} at {tau}"
        );
    }
}

/// The volume the trimmed sweep of the same cube and motion has (`sweep_trimmed`, which the sheets
/// tests compare with too).
const TUMBLED_CUBE: f64 = 11.0993193907;

#[test]
fn a_carved_tumbling_cube_is_the_trimmed_sweep_at_either_resolution() {
    let (body, motion) = (cube(), tumble(75.0));
    let (a, coarse) = built(&body, &motion, 32.0);
    let (_, fine) = built(&body, &motion, 64.0);
    assert_eq!(made_of(&coarse), made_of(&fine));
    let v = measure::volume(&a);
    assert!((v - TUMBLED_CUBE).abs() <= 1e-6 * TUMBLED_CUBE, "{v}");
}

#[test]
#[ignore = "about 35 s on one core: the cube carved at 1/128 and 1/256"]
fn a_finely_carved_tumbling_cube_is_the_trimmed_sweep() {
    let (body, motion) = (cube(), tumble(75.0));
    let (a, coarse) = built(&body, &motion, 128.0);
    let (b, fine) = built(&body, &motion, 256.0);
    assert_eq!(made_of(&coarse), made_of(&fine));
    for v in [&a, &b].map(measure::volume) {
        assert!((v - TUMBLED_CUBE).abs() <= 1e-6 * TUMBLED_CUBE, "{v}");
    }
    holds_the_body(&b, &body, &motion, &[0.0, 0.3, 0.5, 1.0]);
}

/// Points on the faces and edges of `b`: its mesh's corners, each moved to the nearest of them. A
/// corner within a face may lie past the face's edge by the mesh's own deflection, where the
/// edge's chords cut across it.
fn points_on(b: &Brep) -> Vec<Point3> {
    let solid = Body::of(b).unwrap();
    let mesh = crate::mesh::seed_mesh(b).unwrap();
    let near = |&p: &Point3| solid.nearest_within(p, tol::RESOLVED).1.map_or(p, |x| x.0);
    mesh.mesh.positions.iter().map(near).collect()
}

/// Every point meshed on `swept`'s faces is touched by the moving body and held by it at no
/// instant, to `tol::LINEAR`: found from the body and the motion alone.
pub(super) fn bounds_the_reach(swept: &Brep, body: &Brep, motion: &Motion) {
    let pts = points_on(swept);
    // Searched until the most the depth could be stands within the tolerance of the most read:
    // near a swallowtail the depth stays that near its top for long, and that takes many reads.

    let next = AtomicUsize::new(0);
    let look = || {
        let carve = super::Carve::new(body, motion).unwrap();
        let reach = Reach::new(body, motion, (0.0, 1.0)).unwrap();
        let mut search = DepthSearch::new(1 << 24);
        let mut read = Vec::new();
        while let Some(&p) = pts.get(next.fetch_add(1, Ordering::Relaxed)) {
            let never = (f64::NEG_INFINITY, f64::INFINITY);
            let settle = Some(tol::LINEAR);
            let found = search.deepest_outside(&reach, p, &[], carve.speed(p), never, settle);
            assert!(found.upper - found.best <= tol::LINEAR);
            read.push(found.best);
        }
        read
    };
    // A full search can keep 2^24 intervals of five doubles (640 MiB).
    // Keep at most two such queues even on machines with many cores.
    let (low, high) = extent(threads::spread(2, look).into_iter().flatten());
    eprintln!(
        "{} points of the solid's faces, their reach from {low:.1e} to {high:.1e}",
        pts.len()
    );
    assert!(
        low >= -tol::LINEAR && high <= tol::LINEAR,
        "{low:e} to {high:e}"
    );
}

#[test]
#[ignore = "about 75 s on one core: the rod carved at 1/32 and 1/64, its reach at the solid's points"]
fn a_carved_tumbling_slotted_rod_holds_the_rod_and_is_bounded_by_its_reach() {
    let (body, motion) = (slotted_rod(), tumble(40.0));
    let (a, coarse) = built(&body, &motion, 32.0);
    let (_, fine) = built(&body, &motion, 64.0);
    assert_eq!(made_of(&coarse), made_of(&fine));
    // Halfway the boolean is refused (see the test below).
    holds_the_body(&a, &body, &motion, &[0.0, 0.3, 0.5, 1.0]);
    bounds_the_reach(&a, &body, &motion);
}

#[test]
#[ignore = "fails: the boolean of the swept rod with the rod placed at 0.45 to 0.51 is refused for \
            the reason the next test shows; about 25 s"]
fn a_carved_tumbling_slotted_rod_holds_the_rod_halfway() {
    let (body, motion) = (slotted_rod(), tumble(40.0));
    let (a, _) = built(&body, &motion, 32.0);
    let mut placed = body.clone();
    placed.transform(&motion.rate(0.5).0);
    crate::boolean::intersection(&a, &placed).unwrap();
}

/// The surface the rod's end circle sweeps, over the box of the face of the solid the boolean is
/// refused on, against the rod's own side where it stands halfway. The circle itself is one branch
/// of their meeting; near parameters (0.5, 0.32) the march leaves it for another, and the curve's
/// fit finds no point between the two. That place lies outside the face, which is regular but at
/// two of its corners, where the circle crosses its own sweep.
#[test]
#[ignore = "fails: an intersection point of the two surfaces does not converge; under a second"]
fn an_end_circles_sweep_meets_the_rods_side_halfway() {
    use crate::geom::{Circle, Curve, Cylinder, Surface};
    use crate::math::{Aabb, Frame, Vec2, Vec3};
    let axis = Frame::from_axis(Point3::new(2.4, 0.0, 2.0), Vec3::X).unwrap();
    let motion = tumble(40.0);
    let circle = Curve::Circle(Circle {
        frame: axis,
        radius: 0.6,
    });
    let map = |q: Vec2| motion.rate(q.x).0.point(circle.eval(q.y));
    let (lo, hi) = (Vec2::new(0.0, 0.307), Vec2::new(0.634, 3.489));
    let swept =
        crate::sweep::solid::moving::fit::surface(&map, lo, hi, 1.4, &|_, _| true, &[], &[])
            .unwrap();
    let side = Surface::Cylinder(Cylinder {
        frame: axis,
        radius: 0.6,
    });
    let mut bb = Aabb::EMPTY;
    bb.add(Point3::new(2.4, -0.6, 1.4));
    bb.add(Point3::new(3.6, 0.6, 2.6));
    // The circle is common to the two: any of its points starts the march.
    let mut seeds = || {
        (1..32)
            .map(|k| map(Vec2::new(0.5, 0.1 * f64::from(k))))
            .collect()
    };
    crate::boolean::ssi::intersect(&swept, &side, &bb, &mut seeds).unwrap();
}

// An L and a stepped block have edges the body is not convex along. The trimmed sweep makes the L's
// solid without a carve; the stepped block's, which it refuses, is held against the body's reach.
#[test]
fn a_carved_tumbling_l_has_the_trimmed_sweeps_volume() {
    let (body, motion) = (super::ell(), tumble(40.0));
    let (a, _) = built(&body, &motion, 32.0);
    let b = crate::sweep::solid::moving::sweep_trimmed(&body, &motion, "sw").unwrap();
    has_volume(&a, measure::volume(&b));
}

#[test]
fn a_carved_tumbling_stepped_block_holds_the_block_and_is_bounded_by_its_reach() {
    let (body, motion) = (super::slab_and_post(), tumble(40.0));
    let (a, _) = built(&body, &motion, 32.0);
    holds_the_body(&a, &body, &motion, &[0.0, 0.3, 0.5, 1.0]);
    bounds_the_reach(&a, &body, &motion);
}

/// The cube with a dome on its top, less than half a ball, whose poles and seam lie in the cube.
fn domed_block() -> Brep {
    let frame = Frame {
        origin: Point3::new(3.0, -0.1, 2.5),
        x: -Vec3::Z,
        y: -Vec3::X,
        z: Vec3::Y,
    };
    let ball = crate::primitive::sphere(&frame, 0.4, "ball").unwrap();
    crate::boolean::union(&cube(), &ball).unwrap()
}

/// The cube with a shallow dimple in the face the tumble leaves behind, its poles and seam outside.
fn dimpled_block() -> Brep {
    let frame = Frame {
        origin: Point3::new(3.0, -1.02, 2.0),
        x: (-Vec3::Y - Vec3::Z).unit_or_zero(),
        y: -Vec3::X,
        z: (Vec3::Y - Vec3::Z).unit_or_zero(),
    };
    let ball = crate::primitive::sphere(&frame, 0.5, "ball").unwrap();
    crate::boolean::difference(&cube(), &ball).unwrap()
}

/// The cube with a cone cut short on its top.
fn coned_block() -> Brep {
    let frame = Frame::WORLD.translated(Vec3::new(3.0, -0.05, 2.5));
    let cone = crate::primitive::cone(&frame, 0.45, 0.25, 0.4, "cone").unwrap();
    crate::boolean::union(&cube(), &cone).unwrap()
}

/// A quarter of the upper half of a ring, cut square at both ends and below.
fn ring_quarter() -> Brep {
    let at = Vec3::new(2.4, -0.6, 1.4);
    let ring = crate::primitive::torus(&Frame::WORLD.translated(at), 0.8, 0.35, "ring").unwrap();
    crate::boolean::intersection(&cube(), &ring).unwrap()
}

/// A cylinder with half a ball on each end, its axis leaning so that the tumble carries it along
/// the axis at every instant: the balls' grazing circles stay off their poles, which lie on it.
fn capsule_body() -> Brep {
    use crate::math::{Frame, Vec2, Vec3};
    use crate::profile::{NamedSegment, Profile, Segment};
    let (r, half) = (0.4, 0.35);
    let quarter = std::f64::consts::FRAC_PI_2;
    let axis = Vec3::new(1.0, 1.0, 0.0).unit_or_zero();
    let frame = Frame {
        origin: Point3::new(3.0, 0.0, 2.0),
        x: Vec3::Z,
        y: axis,
        z: Vec3::Z.cross(axis),
    };
    let line = |a: Vec2, b: Vec2, name: &str| NamedSegment::new(Segment::Line { a, b }, name);
    let sides = vec![
        NamedSegment::arc(Vec2::new(0.0, -half), r, -quarter, quarter, "low"),
        line(Vec2::new(r, -half), Vec2::new(r, half), "side"),
        NamedSegment::arc(Vec2::new(0.0, half), r, 0.0, quarter, "high"),
        line(Vec2::new(0.0, half + r), Vec2::new(0.0, -half - r), "axis"),
    ];
    let whole = std::f64::consts::TAU;
    let origin = frame.origin;
    crate::sweep::revolve(
        &Profile::outline(sides),
        &frame,
        origin,
        axis,
        whole,
        "pill",
    )
    .unwrap()
}

/// The cube with the edge between two of its sides rounded.
fn rounded_block(a: &str, b: &str) -> Brep {
    crate::blend::fillet(&cube(), &[(a, b)], 0.4, "round").unwrap()
}

/// The body carved at two resolutions is one solid, bounded by the body's reach, that holds the
/// body at each of `taus`.
fn proved(body: &Brep, taus: &[f64]) -> Report {
    proved_along(body, &tumble(40.0), taus)
}

fn proved_along(body: &Brep, motion: &Motion, taus: &[f64]) -> Report {
    proved_at([32.0, 64.0], body, motion, taus)
}

/// The solid carved at two shares `1/div` of the root cube's side, one as the other, held against the
/// body at `taus`.
pub(super) fn proved_at(divs: [f64; 2], body: &Brep, motion: &Motion, taus: &[f64]) -> Report {
    let [(a, coarse), (b, fine)] = divs.map(|div| built(body, motion, div));
    assert_eq!(made_of(&coarse), made_of(&fine));
    let (v, w) = (measure::volume(&a), measure::volume(&b));
    assert!((v - w).abs() <= tol::LINEAR * measure::area(&a), "{v} {w}");
    bounds_the_reach(&a, body, motion);
    holds_the_body(&a, body, motion, taus);
    fine
}

/// How many wall curves run along a smooth edge between the grazing sheets of its two faces. One that is
/// cut where a face's grazing set goes over from one chart to the next is one still.
fn joins(rep: &Report) -> usize {
    let mut chains: Vec<(&String, Vec<usize>)> = Vec::new();
    for (name, ends) in rep.curves.iter().zip(&rep.ends) {
        if !(name.contains("smooth") && name.contains("Rate")) {
            continue;
        }
        let (own, rest) =
            (chains.into_iter()).partition(|c| c.0 == name && ends.iter().any(|v| c.1.contains(v)));
        let own: Vec<(&String, Vec<usize>)> = own;
        chains = rest;
        let all = own.into_iter().flat_map(|c| c.1).chain(*ends).collect();
        chains.push((name, all));
    }
    chains.len()
}

#[test]
#[ignore = "about 1 min on one core: the cube with a dome, carved at 1/32 and 1/64"]
fn a_carved_tumbling_domed_block_holds_it_and_is_bounded_by_its_reach() {
    proved(&domed_block(), &[0.0, 0.3, 0.5, 1.0]);
}

#[test]
#[ignore = "about 1 min on one core: the cube with a dimple, carved at 1/32 and 1/64; the dimple's \
            rim is a curve of the wall that closes on itself"]
fn a_carved_tumbling_dimpled_block_holds_it_and_is_bounded_by_its_reach() {
    proved(&dimpled_block(), &[0.0, 0.3, 0.5, 1.0]);
}

#[test]
#[ignore = "about 1 min on one core: the cube with a cone, carved at 1/32 and 1/64"]
fn a_carved_tumbling_coned_block_holds_it_and_is_bounded_by_its_reach() {
    proved(&coned_block(), &[0.0, 0.3, 0.5, 1.0]);
}

#[test]
#[ignore = "about 2 min on one core: a quarter of a ring, carved at 1/32 and 1/64; its grazing \
            sheet crosses itself from a swallowtail"]
fn a_carved_tumbling_ring_quarter_holds_it_and_is_bounded_by_its_reach() {
    proved(&ring_quarter(), &[0.0, 0.3, 0.5, 1.0]);
}

#[test]
#[ignore = "about 10 s on one core: a capsule, carved at 1/32 and 1/64"]
fn a_carved_tumbling_capsule_holds_it_and_is_bounded_by_its_reach() {
    // Two rulings of the cylinder graze, each going on into both balls' circles.
    assert_eq!(joins(&proved(&capsule_body(), &[0.0, 0.3, 0.5, 1.0])), 4);
}

#[test]
#[ignore = "about 80 s on one core: the cube with a rounded edge, two ways, at 1/32 and 1/64"]
fn a_carved_tumbling_rounded_block_holds_it_and_is_bounded_by_its_reach() {
    // Beside two sides that the tumble leaves or runs into, and between two it grazes.
    let on = |a, b| joins(&proved(&rounded_block(a, b), &[0.0, 0.3, 0.5, 1.0]));
    assert_eq!(on("cube.end", "cube.v_min"), 0);
    assert_eq!(on("cube.start", "cube.u_min"), 2);
}

#[test]
#[ignore = "about 50 s on one core: a bar with a spline side, carved at 1/32 and 1/64"]
fn a_carved_tumbling_wavy_bar_holds_it_and_is_bounded_by_its_reach() {
    let rep = proved(&super::wavy_bar(), &[0.0, 0.3, 0.5, 1.0]);
    // Its spline side grazes in two places, and its two curved edges sweep.
    assert_eq!(
        rep.faces
            .iter()
            .filter(|f| f.starts_with("graze f3"))
            .count(),
        2
    );
}

// A grazing sheet solved in its boxes: its points are where the face does not move along its
// normal, on the face and a little past its border, and its derivatives, from the rate's own, are
// those its points show, to the second order.
#[test]
fn a_solved_grazing_sheets_derivatives_are_those_of_its_points() {
    use crate::math::Vec2;
    use crate::sweep::solid::{
        moving::{ClosedForm, all_sheets},
        trim::sheets::SheetMap,
    };
    let (body, motion) = (super::wavy_bar(), tumble(40.0));
    let mut read = 0;
    for sh in all_sheets(&body, &motion).unwrap().unwrap() {
        let SheetMap::Graze {
            surface,
            form: ClosedForm::Solved(_),
            ..
        } = &sh.map
        else {
            continue;
        };
        for i in 0..=12 {
            for j in 0..=12 {
                let q = Vec2::new(-0.02 + 0.09 * f64::from(i), -0.02 + 0.07 * f64::from(j));
                let Some((_, u, v)) = sh.d1(q) else { continue };
                let uv = sh.face_uv(q).unwrap();
                // A knot's own jump in the third derivative is no error, and none lies near.
                assert!((uv.x - 0.5).abs() > 0.1);
                let y = surface.eval(uv.x, uv.y);
                if (0.0..=1.0).contains(&uv.x) {
                    let rate = surface.normal(uv.x, uv.y).dot(motion.body_twist(q.x).at(y));
                    assert!(rate.abs() <= 1e-13, "{rate:e} at {q:?}");
                }
                let h = 1e-6;
                for (d, way) in [(u, Vec2::new(h, 0.0)), (v, Vec2::new(0.0, h))] {
                    let (Some(a), Some(b)) = (sh.d1(q + way), sh.d1(q - way)) else {
                        continue;
                    };
                    let shown = (a.0 - b.0) / (2.0 * h);
                    assert!(
                        shown.dist(d) <= 1e-6 * (1.0 + d.norm()),
                        "{shown:?} {d:?} at {q:?}"
                    );
                    let jet = sh.jet(q).unwrap();
                    let k = usize::from(way.x == 0.0);
                    let (dd, shown) = (jet.diff(k).d1(0), (a.1 - b.1) / (2.0 * h));
                    assert!(
                        shown.dist(dd) <= 1e-5 * (1.0 + dd.norm()),
                        "{shown:?} {dd:?} at {q:?}"
                    );
                    read += 1;
                }
            }
        }
    }
    assert!(read > 300, "{read}");
}

// The condition that a contact stands on its face again with the contact itself divided out: over a
// plane its product with the instants between is the point's height, and its slopes are those its
// values show, on either way it is read and where the two instants are one.
#[test]
fn a_contact_divided_out_leaves_its_faces_height_and_its_slopes() {
    use super::super::walk::Net;
    use crate::{
        geom::Surface,
        math::{Vec2, Vec3},
        sweep::solid::moving::all_sheets,
    };
    let (body, motion) = (cube(), tumble(75.0));
    let carve = super::Carve::new(&body, &motion).unwrap();
    let sheets = all_sheets(&body, &motion).unwrap().unwrap();
    let net = Net::new(&Ctx::NONE, &carve, &body, sheets, carve.size / 32.0).unwrap();
    let mut read = 0;
    for s in 0..net.sheets.len() {
        let faces: Vec<(usize, i32)> = match (net.edge_of(s), net.face_of(s)) {
            (Some(e), _) => net.edges[e].faces.map(|f| (f, 1)).to_vec(),
            (_, Some(f))
                if net.cap_sheet(f, 0.0) != Some(s) && net.cap_sheet(f, 1.0) != Some(s) =>
            {
                vec![(f, 2)]
            }
            _ => continue,
        };
        let q = Vec2::new(0.4, 0.3);
        let Some(p) = net.sheets[s].point(q) else {
            continue;
        };
        for (f, order) in faces {
            let Surface::Plane(plane) = &net.faces[f].surface else {
                panic!("a cube's face");
            };
            let n = plane.frame.z * net.faces[f].out;
            for a in [0.0, 1e-9, -1e-4, 0.01, 0.3] {
                let at = q.x + a;
                let (v, g, end) = net.quotient(s, q, f, at, order).unwrap();
                let y = motion.rate(at).0.inverse().point(p);
                let height = n.dot(y - plane.frame.origin);
                let off = (v * a.powi(order) - height).abs();
                assert!(off <= 1e-14, "{off:e} at {a}");
                let h = 1e-4;
                let value = |d: Vec2, e: f64| net.quotient(s, q + d, f, at + e, order).unwrap().0;
                let slope =
                    |d: Vec2, e: f64| (value(d * h, e * h) - value(d * -h, e * -h)) / (2.0 * h);
                let shown = Vec3::new(
                    slope(Vec2::new(1.0, 0.0), 0.0),
                    slope(Vec2::new(0.0, 1.0), 0.0),
                    slope(Vec2::ZERO, 1.0),
                );
                let off = shown.dist(Vec3::new(g.x, g.y, end));
                assert!(off <= 1e-6 * (1.0 + shown.norm()), "{off:e} at {a}");
                read += 1;
            }
        }
    }
    assert!(read > 100, "{read}");
}

/// A block whose top is flat to one side of the line `y = 0` across it and to the other the patch
/// `ruled` between that line, along `u`, and its far border; that border's ends and the curve
/// between them are the patch's own.
pub(super) fn topped_block(ruled: crate::geom::NurbsSurface) -> Brep {
    use crate::geom::{Curve, NurbsCurve, Plane, Surface};
    use crate::sew::{Piece, Span, sew};
    let p = Point3::new;
    let (nu, _) = ruled.counts();
    let far: Vec<Point3> = (0..nu).map(|i| ruled.control_points()[2 * i + 1]).collect();
    let border = NurbsCurve::new(
        ruled.degrees().0,
        ruled.knots().0.to_vec(),
        far.clone(),
        None,
    );
    let border = Curve::Nurbs(Box::new(border.unwrap()));
    let (e, f) = (far[0], far[nu - 1]);
    let low = [
        p(0.0, -1.0, 0.0),
        p(1.0, -1.0, 0.0),
        p(1.0, 1.0, 0.0),
        p(0.0, 1.0, 0.0),
    ];
    let top = [p(0.0, -1.0, 1.0), p(1.0, -1.0, 1.0)];
    let (a, b) = (p(0.0, 0.0, 1.0), p(1.0, 0.0, 1.0));
    let flat = |spans: Vec<Span>, z: Vec3, name: &str| {
        let frame = Frame::from_axis(spans[0].curve.eval(spans[0].t0), z).unwrap();
        Piece::bounded(Surface::Plane(Plane { frame }), vec![spans], name)
    };
    let lines = |pts: &[Point3]| -> Vec<Span> {
        (0..pts.len() - 1)
            .map(|i| Span::line(pts[i], pts[i + 1]).unwrap())
            .collect()
    };
    let mut back = lines(&[f, low[2], low[3], e]);
    back.push(Span::new(border, 0.0, 1.0));
    let pieces = [
        flat(
            lines(&[low[3], low[2], low[1], low[0], low[3]]),
            -Vec3::Z,
            "low",
        ),
        flat(lines(&[top[0], top[1], b, a, top[0]]), Vec3::Z, "flat"),
        flat(
            lines(&[low[0], low[1], top[1], top[0], low[0]]),
            -Vec3::Y,
            "front",
        ),
        flat(back, Vec3::Y, "back"),
        flat(
            lines(&[low[1], low[2], f, b, top[1], low[1]]),
            Vec3::X,
            "right",
        ),
        flat(
            lines(&[low[3], low[0], top[0], a, e, low[3]]),
            -Vec3::X,
            "left",
        ),
        Piece::whole(ruled, "ruled").unwrap(),
    ];
    sew(&pieces, 1e-9, "topped").unwrap()
}

/// [`topped_block`] whose patch falls away from the line at its one end and rises at its other:
/// along the line the body is convex, smooth at one place a third along, and concave.
fn twisted_block() -> Brep {
    use crate::geom::NurbsSurface;
    let knots = || vec![0.0, 0.0, 1.0, 1.0];
    let net = [(0.0, -0.2), (1.0, 0.4)];
    let net = (net.iter())
        .flat_map(|&(x, z)| [Point3::new(x, 0.0, 1.0), Point3::new(x, 1.0, 1.0 + z)])
        .collect();
    topped_block(NurbsSurface::new((1, 1), (knots(), knots()), (2, 2), net, None).unwrap())
}

/// [`topped_block`] whose patch is flat up to two fifths along the line and falls away after: along
/// the line the body is smooth up to there, and then convex. Its flat part falls away by `short`, as
/// a round's may that is tangent to its wall to within what it was fitted to.
fn feathered_block(short: f64) -> Brep {
    use crate::geom::NurbsSurface;
    let ku = cubic_knots(&[0.4]);
    let kv = vec![0.0, 0.0, 1.0, 1.0];
    // The control values' places along the line are their knots' means.
    let net = [
        (0.0, -short),
        (0.4 / 3.0, -short),
        (1.4 / 3.0, -short),
        (0.8, -short),
        (1.0, -0.3),
    ];
    let net = (net.iter())
        .flat_map(|&(x, z)| [Point3::new(x, 0.0, 1.0), Point3::new(x, 1.0, 1.0 + z)])
        .collect();
    topped_block(NurbsSurface::new((3, 1), (ku, kv), (5, 2), net, None).unwrap())
}

/// An edge convex in part and concave in part, or smooth in part, is split where the one goes over
/// into the other.
#[test]
fn an_edge_is_split_where_its_turn_changes_kind() {
    let near = 1e-2 * tol::TANGENT;
    for (body, x) in [
        (twisted_block(), 1.0 / 3.0),
        (feathered_block(0.0), 0.4),
        (feathered_block(near), 0.4),
    ] {
        assert!(crate::check::check(&body).is_empty());
        let parted = super::super::turn::parted(&body).unwrap().unwrap();
        assert!(crate::check::check(&parted).is_empty());
        assert_eq!(parted.edge_ids().count(), body.edge_ids().count() + 1);
        let at = Point3::new(x, 0.0, 1.0);
        let near = |v| parted.vertex(v).point.dist(at);
        let off = parted.vertex_ids().map(near).fold(f64::INFINITY, f64::min);
        assert!(off <= 1e-12, "{off:e}");
    }
    assert!(super::super::turn::parted(&cube()).unwrap().is_none());
}

/// Where the faces' height and bend are said to keep a point out over a span of the motion, reads
/// of the depth all through the span find it out; and they do say so beside a graze, over spans a
/// slope alone would halve again and again.
#[test]
fn a_span_cleared_by_the_faces_bend_holds_the_point_nowhere() {
    use super::super::walk::{Net, SAME};
    use crate::sweep::solid::{moving::all_sheets, trim::sheets::ExactSheet};
    for body in [cube(), super::wavy_bar(), slotted_rod(), ring_quarter()] {
        let motion = tumble(75.0);
        let carve = super::Carve::new(&body, &motion).unwrap();
        let sheets = all_sheets(&body, &motion).unwrap().unwrap();
        let net = Net::new(&Ctx::NONE, &carve, &body, sheets, carve.size / 32.0).unwrap();
        let mut spans = 0;
        let places = |s: &ExactSheet| -> Vec<(f64, Point3)> {
            let ways = (1..8).flat_map(|i| (1..8).map(move |j| (i as f64 / 8.0, j as f64 / 8.0)));
            let at =
                |(i, j)| s.lo + crate::math::Vec2::new((s.hi - s.lo).x * i, (s.hi - s.lo).y * j);
            let sheet = |q| Some((s.generator(q)?.0, s.point(q)?));
            ways.filter_map(|w| sheet(at(w))).collect()
        };
        let points: Vec<_> = net.sheets.iter().flat_map(places).collect();
        for (k, (tau, p)) in points.into_iter().enumerate() {
            let s = carve.speed(p);
            for h in [3e-5, 1e-3, 1e-2] {
                for off in [-0.9, 0.0, 0.9] {
                    let (x, z) = (tau + (off - 1.0) * h, tau + (off + 1.0) * h);
                    if x < 0.0 || z > 1.0 {
                        continue;
                    }
                    let top = carve.depth(p, x).max(carve.depth(p, z));
                    if !net.clear(p, (x, z), top, s) {
                        continue;
                    }
                    spans += usize::from(top + s * h > SAME);
                    for i in 0..=16 {
                        let d = carve.depth(p, x + (z - x) * i as f64 / 16.0);
                        assert!(d <= SAME + 1e-12, "{d:e} deep, span {h}, point {k}");
                    }
                }
            }
        }
        assert!(spans > 30, "{spans}");
    }
}

/// Where the face across an edge of a held one is said to keep what that covers off a point over a
/// span of the motion, reads all through the span find the point covered nowhere; and it does say
/// so beside the instants the point is on the edge, over spans a slope alone would halve again.
#[test]
fn a_span_cleared_beside_a_held_faces_edge_covers_the_point_nowhere() {
    use super::super::walk::{Net, SAME};
    use crate::sweep::solid::moving::all_sheets;
    let round = cylinder(&Frame::WORLD, 1.0, 2.0, "round").unwrap();
    let slide = Motion::Slide(Vec3::new(3.0, 1.0, 0.0));
    let turn = Motion::Turn {
        origin: Point3::new(4.0, 0.0, 0.0),
        axis: Vec3::Z,
        from: 0.0,
        to: 2.0,
    };
    for (body, motion) in [(round, slide), (cube(), turn)] {
        let carve = super::Carve::new(&body, &motion).unwrap();
        let sheets = all_sheets(&body, &motion).unwrap().unwrap();
        let net = Net::new(&Ctx::NONE, &carve, &body, sheets, carve.size / 32.0).unwrap();
        let mut spans = 0;
        for ed in &net.edges {
            let Some(h) = ed.faces.into_iter().find(|&f| net.faces[f].held) else {
                continue;
            };
            for i in 1..16 {
                let y = ed
                    .curve
                    .eval(ed.range.0 + (ed.range.1 - ed.range.0) * i as f64 / 16.0);
                let (tau, h0) = (0.5, 1e-5);
                let p = motion.rate(tau).0.point(y);
                let s = carve.speed(p);
                for k in 0..12 {
                    let w = h0 * 2f64.powi(k);
                    for (x, z) in [(tau - w, tau + w), (tau + w, tau + 2.0 * w)] {
                        if !net.beside_held(h, p, (x, z), s) {
                            continue;
                        }
                        let top = net.within(h, p, x).max(net.within(h, p, z));
                        spans += usize::from(top + 0.5 * s * (z - x) > SAME);
                        for i in 0..=16 {
                            let d = net.within(h, p, x + (z - x) * i as f64 / 16.0);
                            assert!(d <= SAME + 1e-12, "{d:e} covered, {x} to {z}");
                        }
                    }
                }
            }
        }
        assert!(spans > 30, "{spans}");
    }
}

/// A spline face's bound on its bend is no less than its curvature anywhere, nor far above it.
#[test]
fn a_spline_faces_bend_is_bounded() {
    use super::super::bend::Bend;
    use crate::geom::Surface;
    let body = super::wavy_bar();
    let mut read = 0;
    for f in body.face_ids() {
        let s = &body.face(f).surface;
        let Surface::Extrusion(e) = s else { continue };
        let bend = Bend::of(s, crate::measure::face_uv_bounds(&body, f)).unwrap();
        let (a, b) = crate::measure::face_uv_bounds(&body, f);
        for i in 1..200 {
            let u = a.x + (b.x - a.x) * i as f64 / 200.0;
            let (p, d1, d2) = e.curve.d2(u);
            let own = d1.cross(d2).norm() / d1.norm().powi(3);
            let most = bend.most(p, 1e-6);
            assert!(own <= most * (1.0 + 1e-9), "{own} over {most} at {u}");
            assert!(most <= 3.0 * own.max(1.0), "{most} for {own} at {u}");
            read += 1;
        }
    }
    assert!(read > 0);
}

/// The bound on the third derivative of the height over a surface, along straight ways, is no less than
/// what differences of the height read, and just that where a cylinder or a sphere turns the most.
#[test]
fn a_heights_third_derivative_is_bounded() {
    use super::super::bend::{self, Bend};
    use crate::geom::{Cone, Cylinder, Sphere, Torus};
    let frame = Frame::WORLD;
    let (r, step) = (0.02, 5e-3);
    let round = |u: f64, v: f64| Vec3::new(v.cos() * u.cos(), v.cos() * u.sin(), v.sin());
    // The most of what is read over what it is bounded by, over places and ways all about.
    let most = |s: &Surface, own: &Option<std::sync::Arc<Bend>>, (lo, hi): (Vec2, Vec2)| {
        let height = |p: Point3| {
            let q = s.project(p);
            (p - s.eval(q.x, q.y)).dot(s.normal(q.x, q.y))
        };
        let mut most = 0.0f64;
        for i in 1..12 {
            let (u, v) = (i as f64 / 12.0, (i * 5 % 12) as f64 / 12.0);
            let q = lo + Vec2::new((hi.x - lo.x) * u, (hi.y - lo.y) * v);
            let c = s.eval(q.x, q.y);
            let bend = bend::greatest(s, own, c, r);
            assert!(bend * r <= 0.5);
            let bound = bend::third(s, own, c, r, bend);
            for k in 0..400 {
                let way = round((k % 20) as f64 * 0.314, (k / 20) as f64 * 0.157 - 1.5);
                let at = |x: f64| height(c + way * (x * step));
                let own = at(2.0) - 2.0 * at(1.0) + 2.0 * at(-1.0) - at(-2.0);
                let own = (own / (2.0 * step.powi(3))).abs();
                // What the differences themselves are known to.
                assert!(
                    own <= bound * (1.0 + 1e-3) + 1e-3,
                    "{own} over {bound}, {s:?}"
                );
                most = most.max(own / bound);
            }
        }
        most
    };
    let turn = (Vec2::new(0.0, -1.0), Vec2::new(TAU, 1.0));
    let (radius, half_angle) = (1.0, 0.4);
    let cylinder = Surface::Cylinder(Cylinder { frame, radius });
    let sphere = Surface::Sphere(Sphere { frame, radius });
    let cone = Surface::Cone(Cone {
        frame,
        radius,
        half_angle,
    });
    let torus = Surface::Torus(Torus {
        frame,
        major: 2.0,
        minor: 0.7,
    });
    for s in [&cylinder, &sphere] {
        assert!(most(s, &None, turn) > 0.9, "{s:?}");
    }
    for s in [&cone, &torus] {
        assert!(most(s, &None, turn) > 0.0, "{s:?}");
    }
    let body = super::wavy_bar();
    let mut read = 0;
    for f in body.face_ids() {
        if let s @ Surface::Extrusion(_) = &body.face(f).surface {
            let uv = crate::measure::face_uv_bounds(&body, f);
            assert!(most(s, &Bend::of_face(&body, f), uv) > 0.0);
            read += 1;
        }
    }
    assert!(read > 0);
}

#[test]
#[ignore = "builds two solids at two resolutions and holds the bodies against them, about 1 min"]
fn carved_tumbling_blocks_with_an_edge_of_two_kinds_hold_them_and_are_bounded_by_their_reach() {
    proved(&twisted_block(), &[0.0, 0.3, 0.5, 1.0]);
    proved(&feathered_block(0.0), &[0.0, 0.3, 0.5, 1.0]);
}

/// The body `CARVE_BODY` names and its motion: a tumble, or a slide where `CARVE_SLIDE` is set.
fn chosen() -> (Brep, Motion) {
    let which = std::env::var("CARVE_BODY").unwrap_or("holed".into());
    let (body, deg) = match which.as_str() {
        "cube" => (cube(), 75.0),
        "rod" => (slotted_rod(), 40.0),
        "ell" => (super::ell(), 40.0),
        "twisted" => (twisted_block(), 40.0),
        "feathered" => (feathered_block(0.0), 40.0),
        "dome" => (domed_block(), 40.0),
        "dimple" => (dimpled_block(), 40.0),
        "cone" => (coned_block(), 40.0),
        "ring" => (ring_quarter(), 40.0),
        "capsule" => (capsule_body(), 40.0),
        "round" => (rounded_block("cube.end", "cube.v_min"), 40.0),
        "round2" => (rounded_block("cube.start", "cube.u_min"), 40.0),
        "thread" => (super::cored_thread(), 40.0),
        "wavy" => (super::wavy_bar(), 40.0),
        "slab" => (super::slab_and_post(), 40.0),
        _ => (super::holed_block(), 40.0),
    };
    let motion = match std::env::var("CARVE_SLIDE").is_ok() {
        true => Motion::Slide(crate::math::Vec3::new(8.0, 3.0, 0.0)),
        false => tumble(deg),
    };
    (body, motion)
}

/// Each body of this file at each resolution, what it says: a measurement, nothing asserted.
#[test]
#[ignore = "a measurement; CARVE_BODY and CARVE_DIVS choose what is run"]
fn carved_at() {
    let divs = std::env::var("CARVE_DIVS").unwrap_or("16,32,64".into());
    let (body, motion) = chosen();
    if std::env::var("CARVE_LIST").is_ok() {
        use crate::sweep::solid::{moving, trim::sheets::SheetMap};
        for s in moving::all_sheets(&body, &motion).unwrap().unwrap() {
            if let SheetMap::Graze { form, .. } = &s.map {
                eprintln!("{:?} {form:?}", s.owner);
            }
        }
    }
    let size = super::Carve::new(&body, &motion).unwrap().size;
    // Each a division, or a coarse and a finest one, as `16-128`.
    for d in divs.split(',') {
        let (a, b) = d.split_once('-').unwrap_or((d, d));
        let [a, b] = [a, b].map(|x| size / x.parse::<f64>().unwrap());
        if let (Ok(b), _) = run_between(&body, &motion, (a, b)) {
            eprintln!("volume {:.10}", measure::volume(&b));
        }
    }
}

#[test]
fn a_cube_carved_in_cells_sized_by_itself_is_the_trimmed_sweep() {
    let (body, motion) = (cube(), tumble(75.0));
    let mut rep = Report::default();
    let b = sized::sweep_told(&Ctx::NONE, &body, &motion, "sw", &mut rep, false).unwrap();
    assert!(check::check(&b).is_empty());
    let v = measure::volume(&b);
    assert!((v - TUMBLED_CUBE).abs() <= 1e-6 * TUMBLED_CUBE, "{v}");
}

#[test]
fn a_carve_canceled_at_any_stage_says_so() {
    let (body, motion) = (cube(), tumble(75.0));
    let whole = Ctx::canceling_at(u64::MAX);
    sized::sweep(&whole, &body, &motion, "sw").unwrap();
    for share in [0.0, 0.1, 0.3, 0.5, 0.9] {
        let at = 1 + (share * whole.polls() as f64) as u64;
        let got = sized::sweep(&Ctx::canceling_at(at), &body, &motion, "sw");
        assert!(matches!(got, Err(crate::Error::Canceled)), "at {at}");
    }
}

/// The bodies whose sweeps carved at a stated resolution are proved elsewhere in this file, each
/// carved in cells sized by itself: the same solids, at whatever sizes it came to.
#[test]
#[ignore = "about 1 min: eight bodies, each carved at two sizes or more and at 1/64"]
fn bodies_carved_in_cells_sized_by_themselves_are_those_carved_finely() {
    let motion = tumble(40.0);
    for body in [
        slotted_rod(),
        super::holed_block(),
        super::ell(),
        super::slab_and_post(),
        super::wavy_bar(),
        coned_block(),
        ring_quarter(),
        twisted_block(),
    ] {
        let mut rep = Report::default();
        let a = sized::sweep_told(&Ctx::NONE, &body, &motion, "sw", &mut rep, false).unwrap();
        eprintln!("{}", told(&rep));
        let (b, fine) = built(&body, &motion, 64.0);
        assert_eq!(made_of(&rep), made_of(&fine));
        let (v, w) = (measure::volume(&a), measure::volume(&b));
        assert!((v - w).abs() <= tol::LINEAR * measure::area(&b), "{v} {w}");
    }
}

/// What a slab with a post on it sweeps, tumbling: the edge between them is concave, so the sweep is
/// carved.
#[test]
fn a_sweep_of_a_body_that_is_not_convex_is_carved() {
    let (body, motion) = (super::slab_and_post(), tumble(40.0));
    assert!(super::super::first(&body) && !super::super::first(&cube()));
    let swept = crate::sweep::solid(&body, &motion, "sw").unwrap();
    assert!(check::check(&swept).is_empty());
    let (at, _) = built(&body, &motion, 32.0);
    let (v, w) = (measure::volume(&swept), measure::volume(&at));
    assert!((v - w).abs() <= tol::LINEAR * measure::area(&at), "{v} {w}");
}

/// The body [`carved_at`] is asked for, carved in cells sized by itself: a measurement.
#[test]
#[ignore = "a measurement; CARVE_BODY chooses what is run"]
fn carved_unsized() {
    let (body, motion) = chosen();
    let (mut rep, start) = (Report::default(), std::time::Instant::now());
    let got = sized::sweep_told(&Ctx::NONE, &body, &motion, "sw", &mut rep, false);
    eprintln!("{} in {:.1} s", told(&rep), start.elapsed().as_secs_f64());
    match got {
        Ok(b) => eprintln!("volume {:.10}, {:?}", measure::volume(&b), check::check(&b)),
        Err(e) => eprintln!("{e}"),
    }
}

/// Every bit of what a solid is drawn from that its mesh shows.
fn drawn(b: &Brep) -> Vec<[u64; 3]> {
    points_on(b)
        .iter()
        .map(|p| [p.x.to_bits(), p.y.to_bits(), p.z.to_bits()])
        .collect()
}

/// Parting only the cells whose labels differ or are missing gives the solid all cells parted
/// give, to the bit where the curves are come to in one order, else within the tolerance.
fn parted_by_labels(body: &Brep, motion: &Motion, coarse: f64, finest: f64) {
    let size = super::Carve::new(body, motion).unwrap().size;
    let (a, some) = run_between(body, motion, (size / coarse, size / finest));
    let (b, all) = run(body, motion, size / finest);
    let (a, b) = (a.unwrap(), b.unwrap());
    assert_eq!(made_of(&some), made_of(&all));
    assert!(some.cells.0 < all.cells.0);
    let (v, w) = (measure::volume(&a), measure::volume(&b));
    eprintln!(
        "volumes {:.1e} apart, the same to the bit {}",
        v - w,
        drawn(&a) == drawn(&b)
    );
    assert!((v - w).abs() <= tol::LINEAR * measure::area(&b), "{v} {w}");
}

#[test]
fn a_cube_carved_finely_only_where_labels_differ_is_the_one_carved_finely_everywhere() {
    parted_by_labels(&cube(), &tumble(75.0), 16.0, 64.0);
}

#[test]
#[ignore = "about 3 min on one core: the rod and the holed block at 1/128, some cells and all"]
fn bodies_carved_finely_only_where_labels_differ_are_those_carved_finely_everywhere() {
    for body in [slotted_rod(), super::holed_block()] {
        parted_by_labels(&body, &tumble(40.0), 32.0, 128.0);
    }
}

#[test]
fn a_carve_too_coarse_to_follow_the_holes_opening_is_refused_by_its_own_cells() {
    let (body, motion) = (super::holed_block(), tumble(40.0));
    let size = super::Carve::new(&body, &motion).unwrap().size;
    // Its curves close into a valid solid without the opening, 0.04 too large.
    let (got, rep) = run(&body, &motion, size / 16.0);
    assert!(matches!(got, Err(crate::Error::Unsupported(_))));
    assert!(rep.witness.points.off > 0 && rep.witness.centers.off > 0);
    assert!(rep.witness.points.worst > 0.1);
}

#[test]
#[ignore = "about 65 s on one core: the block with a round hole, carved at 1/64 and 1/128"]
fn a_carved_tumbling_holed_block_is_bounded_by_its_reach() {
    let (body, motion) = (super::holed_block(), tumble(40.0));
    let (a, coarse) = built(&body, &motion, 64.0);
    let (_, fine) = built(&body, &motion, 128.0);
    assert_eq!(made_of(&coarse), made_of(&fine));
    bounds_the_reach(&a, &body, &motion);
}

#[test]
#[ignore = "about 1 min on one core: a thread on its core slid across its axis, carved at 1/32 and \
            1/64"]
fn a_carved_thread_slid_across_holds_it_and_is_bounded_by_its_reach() {
    let motion = Motion::Slide(crate::math::Vec3::new(8.0, 3.0, 0.0));
    proved_along(&super::cored_thread(), &motion, &[0.0, 0.3, 0.5, 1.0]);
}

/// Its own screw slides a thread's flanks along their parameter lines, so they are continued past
/// their ends, with the parameters they had: on the face the surface is the face's, and moved on it is
/// the face as the motion carries it. On a screw of another pitch they do not slide.
#[test]
fn a_threads_flanks_are_continued_along_its_own_screw_alone() {
    let body = super::cored_thread();
    let (own, other) = (super::screw(5.0), super::screw(8.0));
    let mut flanks = 0;
    for f in body.face_ids() {
        let Surface::Nurbs(n) = &body.face(f).surface else {
            continue;
        };
        flanks += 1;
        let uv = measure::face_uv_bounds(&body, f);
        assert!(slid::continued(n, &other, uv).is_none());
        let more = slid::continued(n, &own, uv).unwrap();
        let ahead = more.flow.ahead;
        assert!(more.flow.along_u && more.lo.x <= uv.0.x && more.hi.x >= uv.1.x + ahead);
        for (i, j) in (0..=20).flat_map(|i| (0..=4).map(move |j| (i, j))) {
            let (x, y) = (i as f64 / 20.0, j as f64 / 4.0);
            let q = uv.0 + Vec2::new((uv.1.x - uv.0.x) * x, (uv.1.y - uv.0.y) * y);
            let p = n.eval(q.x, q.y);
            for tau in [0.0, 0.4, 1.0] {
                let there = own.rate(tau).0.point(p);
                let on = more.surface.eval(q.x + ahead * tau, q.y);
                assert!(on.dist(there) <= tol::LINEAR, "{q:?} at {tau}");
            }
        }
    }
    assert_eq!(flanks, 2);
}

/// The thread on its own screw, alone and on its core: every face but its ends slides in itself, the
/// flanks among them, and so do the edges between those. It sweeps the thread it is, longer by the
/// turn: the ridge's section, `w(r) = 0.7 + 0.56·(r − 9.5)` high, times `3π + 1`.
#[test]
#[ignore = "about 2 min on 20 cores: two threads, each carved at two sizes"]
fn a_thread_on_its_own_screw_is_the_thread_longer() {
    let ridge = |a: f64, b: f64| {
        let own = (0.7 - 0.56 * 9.5) * 0.5 * (b * b - a * a) + 0.56 * (b.powi(3) - a.powi(3)) / 3.0;
        (3.0 * PI + 1.0) * own
    };
    let core = PI * 100.0 * (13.5 + 5.0 / TAU);
    for (body, want) in [
        (super::cored_thread(), core + ridge(10.0, 12.0)),
        (super::thread(), ridge(9.5, 12.0)),
    ] {
        let b = sized::sweep(&Ctx::NONE, &body, &super::screw(5.0), "sw").unwrap();
        assert!(check::check(&b).is_empty());
        has_volume(&b, want);
    }
}

/// A drum of radius 1 with a lug on its side that ends in a cylinder about the drum's axis, on a
/// screw about it: both cylinders slide in themselves, and what is left of the drum's in the wall
/// winds round it. At the distance `r` from the axis the lug is a rectangle of the angle and the
/// height, `2α(r)` by `h`, and sweeps its area, and the turn and the rise times the sides across
/// them.
#[test]
fn a_lugged_drum_on_its_own_screw_has_the_volume_its_sections_sweep() {
    let (w, h, far, turn, rise) = (0.4, 0.8, 1.5, 1.0, 0.5);
    let at = |x: f64, y: f64, z: f64| Frame::WORLD.translated(Vec3::new(x, y, z));
    let bar = block(&at(0.0, -w, 0.6), Vec3::new(2.0, 2.0 * w, h), "bar").unwrap();
    let round = cylinder(&at(0.0, 0.0, 0.0), far, 2.0, "round").unwrap();
    let lug = crate::boolean::intersection(&bar, &round).unwrap();
    let drum = cylinder(&at(0.0, 0.0, 0.0), 1.0, 2.0, "drum").unwrap();
    let body = crate::boolean::union(&drum, &lug).unwrap();
    let motion = Motion::Screw {
        screw: crate::sweep::Helix {
            origin: Point3::ZERO,
            axis: Vec3::Z,
            rise: rise / turn,
            sign: 1.0,
        },
        from: 0.0,
        to: turn,
    };
    let b = sized::sweep(&Ctx::NONE, &body, &motion, "sw").unwrap();
    assert!(check::check(&b).is_empty());
    // `∫ r·α(r) dr` for `α = asin(w/r)`.
    let angle = |r: f64| 0.5 * r * r * (w / r).asin() + 0.5 * w * (r * r - w * w).sqrt();
    let want = PI * (2.0 + rise)
        + 2.0 * (h + rise) * (angle(far) - angle(1.0))
        + turn * h * 0.5 * (far * far - 1.0);
    has_volume(&b, want);
}

/// The thread on a screw of another pitch, alone and on its core: its crest, its root and its core
/// slide in themselves, and its ridge sweeps between two helices. At the distance `r` from the axis
/// the ridge is a slanting strip, `w(r)` high and `3π` round, and sweeps its own area, `w` times
/// the turn, and its length times what the one pitch rises past the other.
#[test]
#[ignore = "about 90 s on 20 cores: two threads, each carved at two sizes"]
fn a_thread_on_another_screw_has_the_volume_its_sections_sweep() {
    let round = 3.0 * PI;
    let past = (8.0 - 5.0) / TAU;
    // `w(r) = 0.7 + 0.56·(r − 9.5)`.
    let ridge = |a: f64, b: f64| {
        let square = 0.5 * (b * b - a * a);
        let own = (0.7 - 0.56 * 9.5) * square + 0.56 * (b.powi(3) - a.powi(3)) / 3.0;
        (round + 1.0) * own + round * past * square
    };
    let core = PI * 100.0 * (13.5 + 8.0 / TAU);
    for (body, want) in [
        (super::thread(), ridge(9.5, 12.0)),
        (super::cored_thread(), core + ridge(10.0, 12.0)),
    ] {
        let b = sized::sweep(&Ctx::NONE, &body, &super::screw(8.0), "sw").unwrap();
        assert!(check::check(&b).is_empty());
        has_volume(&b, want);
    }
}

/// A block carried without turning over the top of a circle's arc, by two turns against each other:
/// the motion holds its top in its own plane at the instant between the two halves, and that face as
/// it stands then is part of the wall; its bottom is held then too, but dips to it from below and
/// is none. Its front and back slide in their planes throughout. The block is longer than the arc is
/// wide, so along the arc's chord the wall stands above as high as the arc on its one side, then as
/// its top for the block's length, then as the arc on its other side; and below as its lower end for
/// that length, then as the arc up to the height of its higher end, then as that.
fn over_an_arc(low: f64, high: f64) {
    let (w, d, h) = (4.0, 1.0, 1.0);
    let r = 2.0;
    let body = block(&Frame::WORLD, Vec3::new(w, d, h), "block").unwrap();
    let turn = |origin: Point3, way: f64| Motion::Turn {
        origin,
        axis: Vec3::Y,
        from: way * low,
        to: -way * high,
    };
    let motion = Motion::Then(
        Box::new(turn(Point3::ZERO, 1.0)),
        Box::new(turn(Point3::new(0.0, 0.0, -r), -1.0)),
    );
    let mut rep = Report::default();
    let got = sized::sweep_told(&Ctx::NONE, &body, &motion, "sw", &mut rep, false);
    eprintln!("{}", told(&rep));
    let b = got.unwrap();
    assert!(check::check(&b).is_empty());
    // Between the two places as high as the higher end, under the arc: `r²(θ + sin θ cos θ)`.
    let under = r * r * (high + high.sin() * high.cos());
    let above = under + w * r - w * r * low.cos() - 2.0 * r * high.sin() * r * high.cos();
    let want = d * (above + h * (w + r * (low.sin() + high.sin())));
    has_volume(&b, want);
}

#[test]
fn a_block_over_the_top_of_an_arc_has_the_volume_under_it() {
    over_an_arc(0.8, 0.7);
}

/// The same with the arc's two ends as high as each other: the block's bottom ends in the plane it
/// starts in, and the two places overlap. The motion is cut in two between.
#[test]
fn a_block_over_an_arc_with_its_ends_as_high_as_each_other_has_the_volume_under_it() {
    over_an_arc(0.7, 0.7);
}

/// A wall curve of a face's grazing sheet that ends beside the sheet's fold, less than a thousandth
/// from an edge of the face, where the fold is hidden by far less than the tolerance.
#[test]
#[ignore = "about 15 s on 20 cores: the block swept, and its reach searched at the solid's points"]
fn a_block_whose_grazing_sheet_folds_beside_its_edge_is_bounded_by_its_reach() {
    let (body, motion) = super::hard::case("block / crossed / turned 37°");
    let mut rep = Report::default();
    let b = sized::sweep_told(&Ctx::NONE, &body, &motion, "sw", &mut rep, false).unwrap();
    assert!(check::check(&b).is_empty());
    let v = measure::volume(&b);
    assert!(rep.removed <= v && v <= rep.removed + rep.wall, "{v}");
    bounds_the_reach(&b, &body, &motion);
    holds_the_body(&b, &body, &motion, &[0.0, 0.3, 0.5, 0.8, 1.0]);
}

/// Held against the motion alone: a bevel pinion's tooth, whose two end faces the motion holds in
/// their planes for an instant and whose edges cross its axis of the instant; a hypoid pinion's,
/// whose grazing sheets fold along its edges; and a grinding wheel, whose sweep comes to thin
/// wedges, turned about a line across it and tumbled.
#[test]
#[ignore = "about 3.5 min on 20 cores: four bodies swept, and their reach searched at the solids' points"]
fn rolled_teeth_and_turned_wheels_are_bounded_by_their_reach() {
    for name in [
        "bevel tooth",
        "hypoid tooth",
        "wheel turned",
        "wheel tumbling",
    ] {
        let (body, motion) = super::hard::case(name);
        let mut rep = Report::default();
        let b = sized::sweep_told(&Ctx::NONE, &body, &motion, "sw", &mut rep, false).unwrap();
        assert!(check::check(&b).is_empty(), "{name}");
        let v = measure::volume(&b);
        let (least, most) = (rep.removed, rep.removed + rep.wall);
        assert!(
            least <= v && v <= most,
            "{name}: {v} not in {least} to {most}"
        );
        bounds_the_reach(&b, &body, &motion);
        holds_the_body(&b, &body, &motion, &[0.0, 0.3, 0.5, 1.0]);
    }
}

/// A rod whose axis runs along the way its own middle goes, on a screw: its rate is a product at
/// every instant, a circle's and two rulings', and its middle's way bends out of a plane, so that
/// where these cross is inside the solid between the motion's ends.
#[test]
#[ignore = "about 10 s on 20 cores: the rod swept, and its reach searched at the solid's points"]
fn a_rod_along_its_own_helix_is_bounded_by_its_reach() {
    let (body, motion) = super::hard::case("rod along its helix");
    let mut sides = body.face_ids().map(|f| &body.face(f).surface);
    let side = sides.find(|s| matches!(s, Surface::Cylinder(_))).unwrap();
    assert!(ruled::apart(&motion, side, 10.0));
    assert!(!ruled::apart(&tumble(40.0), side, 10.0));
    let mut rep = Report::default();
    let b = sized::sweep_told(&Ctx::NONE, &body, &motion, "sw", &mut rep, false).unwrap();
    assert!(check::check(&b).is_empty());
    let v = measure::volume(&b);
    assert!(rep.removed <= v && v <= rep.removed + rep.wall, "{v}");
    bounds_the_reach(&b, &body, &motion);
    holds_the_body(&b, &body, &motion, &[0.0, 0.3, 0.5, 0.8, 1.0]);
}

/// Turned about a line square to it, the rod's middle goes in a plane and its grazing rulings cover
/// theirs twice: it is built in two, cut at the circle they are folded on.
///
/// At a height where it is `2w` wide its section is the box `[5 - w, 5 + w] × [-2, 2]`. At the radius
/// `ρ` that holds the angles from `a₀` to `a₁` either side of the x axis, `sin a = y/ρ` where the circle
/// leaves the box; turned by 1.2 they cover `2a₁ + 1.2`, as `2a₀` is less than that. The volume is that
/// times `ρ` over the section's radii, by Gauss's rule between the corners' radii.
#[test]
fn a_rod_round_a_circle_it_touches_is_built_of_its_two_halves() {
    let (body, motion) = super::hard::case("rod round a circle");
    let mut rep = Report::default();
    let b = sized::sweep_told(&Ctx::NONE, &body, &motion, "sw", &mut rep, false).unwrap();
    assert!(check::check(&b).is_empty());
    let v = measure::volume(&b);
    let want = 38.02020250136643;
    assert!((v - want).abs() <= 1e-8 * want, "{v} against {want}");
    // The bracket told is that of the carve of the whole rod the solid was held against last, not of
    // the half built last.
    assert_eq!(
        rep.cells,
        (rep.witness.centers.all, rep.witness.settled.all)
    );
    let (least, most) = (rep.removed, rep.removed + rep.wall);
    assert!(least <= want && want <= most, "{want} of {least} to {most}");
    bounds_the_reach(&b, &body, &motion);
    holds_the_points(&b, &body, &motion, &[0.0, 0.3, 0.5, 0.8, 1.0]);
}

/// The ball's sweep crosses itself along two curves that end at swallowtails: the face round each is
/// parted, so that a curve's two sides lie on two faces.
#[test]
fn a_face_round_a_swallowtail_is_parted_there() {
    let (body, motion) = super::hard::case("ball turning tightly");
    let mut rep = Report::default();
    let creases = moved(&Ctx::NONE, &body, &motion, &mut |stock| {
        let cut = stock.cut((0.2, 0.2), &mut rep)?.unwrap();
        let plan = stock.plan(&cut, &[], &mut rep).map_err(Refusal::error)?;
        plan.creases()
    });
    assert_eq!(creases.unwrap(), [2, 0]);
}

/// What a solid joined of two is held to, a carve of the whole body and motion, on a rod built in
/// one: it takes the rod's sweep, and refuses that of one half of the rod and one with a ball left
/// out inside.
#[test]
fn a_solid_that_lacks_a_part_does_not_hold_against_the_whole() {
    let (body, motion) = super::hard::case("rod from its circle");
    let sweep = |b: &Brep| sized::sweep(&Ctx::NONE, b, &motion, "sw").unwrap();
    let whole = sweep(&body);
    let (half, _) = crate::boolean::split(&body, Point3::new(5.0, 2.0, 0.0), Vec3::Y).unwrap();
    let at = Frame::new(Point3::new(5.0, 2.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let ball = crate::primitive::sphere(&at, 0.7, "ball").unwrap();
    let hollow = crate::boolean::difference(&whole, &ball).unwrap();
    let held = |solid: &Brep| {
        let mut rep = Report::default();
        moved(&Ctx::NONE, &body, &motion, &mut |stock| {
            stock.hold(solid, 0.5, &mut rep)
        })
    };
    held(&whole).unwrap();
    assert!(held(&sweep(&half)).is_err());
    assert!(held(&hollow).is_err());
}

/// The rod whose end stands where it touches the circle: its grazing circle is the edge of its end at
/// every instant, a border of the face and no curve in it.
///
/// Its section at a height where it is `2w` wide is the box `[5 − w, 5 + w] × [0, 4]` turned about
/// the origin, which at each distance from it lies in one stretch of angles: turned by `a` that
/// grows by `a`, so the box covers `8w + a·(4² + (5 + w)² − (5 − w)²)/2`, and those add up over the
/// heights to `4π + a·(16 + 5π)`.
#[test]
fn a_rod_from_where_it_touches_a_circle_grazes_along_its_end() {
    let (body, motion) = super::hard::case("rod from its circle");
    let b = sized::sweep(&Ctx::NONE, &body, &motion, "sw").unwrap();
    assert!(check::check(&b).is_empty());
    let want = 4.0 * PI + 1.2 * (16.0 + 5.0 * PI);
    volume_within(&b, want, 1e-4);
}

/// A wedge that rolls off one of its edges, which sets out from a cusp of the cycloid it draws: the
/// curves its ends draw have no way there, and come to it from their other ends.
///
/// The wedge is an upright prism one high that moves in its own plane, so its volume is the area its
/// section covers. That is read here on the lines `x = const` through the middles of strips, as the
/// union of what the section at instants evenly apart covers of each, which falls short of the area
/// as the instants' distance does: twice what half as many instants more add is what is left, to the
/// second order.
#[test]
fn a_wedge_rolling_off_its_edge_covers_what_its_section_does() {
    let (body, motion) = super::hard::case("wedge rolling off its edge");
    let b = sized::sweep(&Ctx::NONE, &body, &motion, "sw").unwrap();
    assert!(check::check(&b).is_empty());
    let section = [(0.0, 0.0), (-2.0, -0.6), (-0.6, -2.0)].map(|(x, y)| Point3::new(x, y, 0.0));
    let area = |instants: usize| {
        let at: Vec<[Point3; 3]> = (0..=instants)
            .map(|k| motion.rate(k as f64 / instants as f64).0)
            .map(|pose| section.map(|p| pose.point(p)))
            .collect();
        let (lo, hi) = extent(at.iter().flatten().map(|p| p.x));
        let strips = 1000;
        let wide = (hi - lo) / strips as f64;
        let covered = |x: f64| {
            let mut spans: Vec<(f64, f64)> = Vec::new();
            for t in &at {
                let sides = [(t[0], t[1]), (t[1], t[2]), (t[2], t[0])].into_iter();
                let met = sides.filter(|(p, q)| (p.x <= x) != (q.x <= x));
                let (a, b) = extent(met.map(|(p, q)| p.lerp(q, (x - p.x) / (q.x - p.x)).y));
                if a < b {
                    spans.push((a, b));
                }
            }
            super::covered(spans)
        };
        (0..strips)
            .map(|i| covered(lo + (i as f64 + 0.5) * wide) * wide)
            .sum::<f64>()
    };
    let (half, whole) = (area(400), area(800));
    let want = 2.0 * whole - half;
    volume_within(&b, want, 1e-4);
}

/// A drum tumbling evenly to either side of upright: its first place and its last are two drums of
/// one radius whose axes meet, tangent at two points where the curves they cross in cross too, and
/// two whole circles of it graze, each for an instant.
fn drum_through_upright() -> (Brep, Motion, Brep) {
    let base = Frame::WORLD.translated(Vec3::new(0.0, 0.0, -3.0));
    let body = cylinder(&base, 10.0, 13.5, "core").unwrap();
    let motion = tumble(40.0);
    let swept = sized::sweep(&Ctx::NONE, &body, &motion, "sw").unwrap();
    assert_eq!(crate::check::check(&swept), []);
    assert_eq!(swept.face_ids().count(), 18);
    super::crossed::has_none(&swept);
    super::domain::has_none(&swept);
    let long = |e| crate::measure::edge_length(&swept, e);
    let least = swept.edge_ids().map(long).fold(f64::INFINITY, f64::min);
    assert!(least >= 1e-4, "{least:e}");
    let sag = 1e-4 * measure::bbox(&swept).diagonal();
    let mesh = crate::mesh::tessellate(&swept, &crate::mesh::MeshOptions::new(sag, 0.1)).unwrap();
    assert!(!mesh.triangles.is_empty());
    (body, motion, swept)
}

#[test]
fn a_drum_tumbling_through_upright_goes_through_where_its_ends_places_touch() {
    let v = measure::volume(&drum_through_upright().2);
    assert!((v - 7090.620770834).abs() < 1e-8 * v, "{v}");
}

#[test]
#[ignore = "about 1 min: a drum tumbled through upright, its reach at the solid's points"]
fn a_drum_tumbling_through_upright_is_held_and_bounded_by_its_reach() {
    let (body, motion, swept) = drum_through_upright();
    bounds_the_reach(&swept, &body, &motion);
    holds_the_body(&swept, &body, &motion, &[0.0, 0.3, 0.5, 0.8, 1.0]);
}

// The rim of the dimple, and the mouth of the hole, are curves joined to no other: with them left out
// every ring still closes. The plane round either then has a face, that runs on over what is hollow.
#[test]
fn a_carve_that_missed_a_curve_joined_to_no_other_is_refused() {
    let motion = tumble(40.0);
    for (body, lost) in [
        (dimpled_block(), "edge e10 at Tau(0.0)"),
        (super::holed_block(), "cap0 f6 x edge e4"),
    ] {
        let size = super::Carve::new(&body, &motion).unwrap().size / 32.0;
        let (whole, rep) = run(&body, &motion, size);
        assert!(whole.is_ok() && rep.curves.iter().any(|c| c == lost));
        let mut rep = Report {
            lose: Some(lost.into()),
            ..Report::default()
        };
        let got = sweep_between(&body, &motion, (size, size), "sw", &mut rep);
        assert!(matches!(got, Err(crate::Error::Unsupported(_))));
        assert!(
            rep.search.open > 0 && !rep.faces.is_empty(),
            "{}",
            told(&rep)
        );
    }
}

// A wall point of these cells lies between a curve and the chord of its step, off its region by its
// chords alone. No curve is missed beside it, and none is said to be.
#[test]
fn a_wall_point_between_a_curve_and_its_chord_is_in_the_curves_region() {
    let (body, motion) = (slotted_rod(), tumble(40.0));
    let side = super::Carve::new(&body, &motion).unwrap().size / 64.0;
    let mut rep = Report::default();
    let corners = moved(&Ctx::NONE, &body, &motion, &mut |stock| {
        let cut = stock.cut((side, side), &mut rep)?.unwrap();
        let plan = stock.plan(&cut, &[], &mut rep).map_err(Refusal::error)?;
        Ok(plan.corners().len())
    });
    assert_eq!((corners.unwrap(), rep.search.open), (35, 0));
}

// A band a third of a turn wide that runs round by two turns as it goes along leans to its own width; one
// within a turn stays as it is, and one wider than a turn across has no lean.
#[test]
fn a_band_that_runs_round_leans_to_its_own_width() {
    let band = |wide: f64, round: f64| {
        let ring = [
            (0.0, 0.0),
            (0.4, 0.0),
            (1.0, 0.0),
            (1.0, wide),
            (0.3, wide),
            (0.0, wide),
        ];
        ring.map(|(x, y)| Vec2::new(x, y + round * x))
    };
    let wound = band(TAU / 3.0, 2.0 * TAU);
    let lean = Lean::of(&wound, TAU).unwrap();
    let ys = || wound.iter().map(|&q| lean.to(q).y);
    assert!(ys().all(|y| y > -1e-12 && y < TAU / 3.0 + 1e-12));
    assert_eq!(Lean::of(&band(TAU / 3.0, 0.5), TAU), Some(Lean::default()));
    assert_eq!(Lean::of(&band(1.1 * TAU, 2.0 * TAU), TAU), None);
    // One that fills its box takes no lean: leaning it fills less of it.
    assert_eq!(
        lean.or(Lean::default(), &band(TAU / 3.0, 0.0)),
        Lean::default()
    );
    assert_eq!(lean.or(Lean::default(), &wound), lean);
}

/// Each stretch of a motion places the body as the motion does, where every kind of one is in it.
#[test]
fn a_stretch_of_a_motion_places_the_body_as_the_whole_does() {
    let along = super::hard::case("ring along a bend").1;
    assert!(matches!(along, Motion::Along { .. }));
    let turn = Motion::Turn {
        origin: Vec3::new(1.0, 2.0, 3.0),
        axis: Vec3::new(1.0, 1.0, 0.0),
        from: 0.2,
        to: 1.9,
    };
    let screw = Motion::Screw {
        screw: crate::sweep::Helix {
            origin: Vec3::new(0.0, 4.0, 1.0),
            axis: Vec3::new(0.0, 1.0, 2.0),
            rise: 0.3,
            sign: -1.0,
        },
        from: 0.1,
        to: 2.0,
    };
    let then = |a: Motion, b: Motion| Motion::Then(Box::new(a), Box::new(b));
    let slide = Motion::Slide(Vec3::new(1.0, -2.0, 0.5));
    let whole = then(then(slide, turn), then(along, screw));
    let (a, b) = (0.3, 0.8);
    let (placed, part) = whole.part(a, b);
    for t in [0.0, 0.25, 0.6, 1.0] {
        let want = whole.rate(a + (b - a) * t).0;
        let got = placed.then(&part.rate(t).0);
        for p in [Vec3::ZERO, Vec3::X, Vec3::Y, Vec3::Z] {
            assert!(got.point(p).dist(want.point(p)) <= tol::LINEAR, "{t}");
        }
    }
}

mod event_tests {
    use super::*;
    use crate::math::Vec3 as V;
    use crate::sweep::solid::funnel::iv::{Iv as I, Iv3 as W};
    use std::array::from_fn;
    #[derive(Clone, Copy)]
    struct Turn {
        o: V,
        k: V,
        start: f64,
        travel: f64,
    }
    impl Turn {
        fn new(o: V, k: V, a: f64, b: f64) -> Self {
            Self {
                o,
                k: k.unit().unwrap(),
                start: a,
                travel: b - a,
            }
        }
    }
    // Express the second twist at the first rotation's center.
    // In body coordinates its angular and linear parts rotate together;
    // every fixed vertex rate is thus one harmonic plus a constant.
    #[derive(Clone, Copy)]
    struct Harmonic {
        c: I,
        x: I,
        y: I,
    }
    impl Harmonic {
        fn at(self, t: I, a: Turn) -> (I, I) {
            let arg = t.scale(-a.travel).sub(I::point(a.start));
            let (s, c) = (arg.sin(), arg.cos());
            (
                self.c.add(self.x.mul(c)).add(self.y.mul(s)),
                self.y.mul(c).sub(self.x.mul(s)).scale(-a.travel),
            )
        }
    }
    fn rates([a, b]: [Turn; 2], p: W) -> [Harmonic; 3] {
        let axis = |r: Turn| {
            let k = W::point(r.k);
            k.scale(k.dot(k).sqrt().unwrap().recip().unwrap())
        };
        let k = axis(a);
        let o = W::point(a.o);
        let w = axis(b).scale(I::point(-b.travel));
        let v = w.cross(o.sub(W::point(b.o)));
        let components = |z: W| {
            let fixed = k.scale(k.dot(z));
            [fixed, z.sub(fixed), k.cross(z)]
        };
        let u = components(w);
        let l = components(v);
        let arm = p.sub(o);
        let mut terms: [W; 3] = from_fn(|i| l[i].add(u[i].cross(arm)));
        terms[0] = terms[0].add(k.cross(arm).scale(I::point(-a.travel)));
        from_fn(|i| Harmonic {
            c: terms[0].0[i],
            x: terms[1].0[i],
            y: terms[2].0[i],
        })
    }
    fn isolate(run: &Ctx, r: Harmonic, a: Turn, speed: f64) -> crate::Result<Vec<I>> {
        let mut proven = vec![];
        let unresolved = || crate::Error::Unsupported("unresolved vertex rates".into());
        let mut todo = vec![I::new(0., 1.)];
        while let Some(mut t) = todo.pop() {
            run.poll()?;
            let (value, deriv) = r.at(t, a);
            if !value.holds_zero() {
                continue;
            }
            let at = |x| r.at(I::point(x), a).0;
            let spread = |t: I| I::point(t.hi).sub(I::point(t.lo)).scale(speed).hi;
            if !deriv.holds_zero() {
                let sign = at(t.lo).mul(at(t.hi));
                if sign.lo > 0. {
                    continue;
                }
                let mut exists = sign.hi < 0.;
                loop {
                    run.poll()?;
                    let mid = I::point(t.mid());
                    let dt = r.at(t, a).1.meet(deriv).ok_or_else(unresolved)?;
                    let next = mid.sub(at(mid.lo).div(dt).unwrap());
                    exists |= next.lo > t.lo && next.hi < t.hi;
                    let Some(hit) = t.meet(next) else {
                        if exists {
                            return Err(unresolved());
                        }
                        break;
                    };
                    if exists && spread(hit) <= tol::LINEAR {
                        proven.push(hit);
                        break;
                    }
                    if hit == t {
                        // A cap vertex is already seeded. All possible times
                        // in this monotone interval map inside its FIT ball.
                        if (hit.lo == 0. || hit.hi == 1.)
                            && spread(hit) <= crate::sweep::solid::grazing::FIT
                        {
                            break;
                        }

                        // The bisection cut may coincide with a simple root.
                        // Require a strict Newton inclusion across the cut,
                        // entirely inside the motion interval.
                        // The unclipped image encloses any root on either side.
                        let wide = next.spread(next.rad().max(f64::EPSILON));
                        let slope = r.at(wide, a).1;
                        if !slope.holds_zero()
                            && spread(wide) <= tol::LINEAR
                            && wide.lo > 0.
                            && wide.hi < 1.
                        {
                            let m = I::point(wide.mid());
                            let step = m.sub(at(m.lo).div(slope).unwrap());
                            if step.lo > wide.lo && step.hi < wide.hi {
                                proven.push(step);
                                break;
                            }
                        }
                        return Err(unresolved());
                    }
                    t = hit;
                }
            } else if spread(t) <= tol::LINEAR
                || t.mid() <= t.lo
                || t.mid() >= t.hi
                || r.c.holds_zero() && r.x.holds_zero() && r.y.holds_zero()
                || a.travel == 0.
            {
                return Err(unresolved());
            } else {
                todo.extend([I::new(t.lo, t.mid()), I::new(t.mid(), t.hi)]);
            }
        }
        proven.sort_by(|a, b| a.lo.total_cmp(&b.lo));
        let mut unique: Vec<I> = vec![];
        for t in proven {
            if let Some(last) = unique.last_mut()
                && t.lo <= last.hi
                && !r.at(I::new(last.lo, t.hi.max(last.hi)), a).1.holds_zero()
            {
                *last = last.meet(t).unwrap();
            } else {
                unique.push(t);
            }
        }
        Ok(unique)
    }

    fn remote(run: &Ctx, body: &Brep, [a, b]: [Turn; 2]) -> crate::Result<Vec<[(f64, V); 2]>> {
        let unresolved = || crate::Error::Unsupported("unresolved remote contacts".into());
        let include_incident = true;
        let unit = |axis: V| {
            let w = W::point(axis);
            w.scale(w.dot(w).sqrt().unwrap().recip().unwrap())
        };
        let (ka, kb) = (unit(a.k), unit(b.k));
        let rotate = |k: W, z: I, v: W| {
            let c = z.cos();
            v.scale(c)
                .add(k.cross(v).scale(z.sin()))
                .add(k.scale(k.dot(v).mul(I::point(1.).sub(c))))
        };
        let origin = W::point(a.o);
        let offset = origin.sub(W::point(b.o));
        let wa = ka.scale(I::point(a.travel));
        let wb = kb.scale(I::point(b.travel));
        let angle = |t: I| I::point(a.start).add(t.scale(a.travel));
        let mut roots = vec![];
        let mut open = 0;
        for id in body.vertex_ids() {
            let y = body.vertex(id).point;
            let arm = W::point(y).sub(origin);
            let rate = I::point(a.travel.abs()).add(I::point(b.travel.abs()));
            let radius = I::point(arm.mag()).add(I::point(offset.mag()));
            let speed = radius.mul(rate);
            // A second derivative differentiates each rotation twice in
            // total. The fixed -offset term only sees the last rotation.
            let acc = radius
                .mul(rate.sqr())
                .add(I::point(offset.mag()).scale(a.travel).scale(a.travel));
            let value = |t: I, s: I| {
                let v = rotate(ka, angle(t), arm);
                let z = t.sub(s).scale(b.travel);
                let p = rotate(kb, z, v.add(offset));
                let back = |x| rotate(ka, angle(s).neg(), x);
                let q = back(p.sub(offset));
                let dt = back(wb.cross(p).add(rotate(kb, z, wa.cross(v))));
                let ds = back(wb.cross(p)).add(wa.cross(q)).scale(I::point(-1.));
                let ts = wa
                    .cross(dt)
                    .add(back(wb.cross(wb.cross(p).add(rotate(kb, z, wa.cross(v))))))
                    .scale(I::point(-1.));
                let ss = back(wb.cross(wb.cross(p)))
                    .add(wa.cross(back(wb.cross(p))).scale(I::point(2.)))
                    .add(wa.cross(wa.cross(q)));
                (origin.add(q), dt, ds, ts, ss)
            };
            // At a cap, solve one height equation in vertex time. The
            // other half spaces clip the root to the finite convex face.
            let planes: Vec<_> = body
                .face_ids()
                .map(|f| {
                    let face = body.face(f);
                    let Surface::Plane(p) = &face.surface else {
                        unreachable!()
                    };
                    let n = if face.reversed { -p.frame.z } else { p.frame.z };
                    (W::point(n), W::point(p.frame.origin))
                })
                .collect();
            for s in [I::point(0.), I::point(1.)] {
                let mut todo = vec![(I::new(0., 1.), (0..planes.len()).collect::<Vec<_>>(), false)];
                while let Some((t, ids, exists)) = todo.pop() {
                    run.poll()?;
                    let m = I::point(t.mid());
                    let h = t.sub(m);
                    let (q, dt, ..) = value(m, s);
                    let diff = acc.mul(I::point(h.mag()));
                    let rem = diff.mul(I::point(h.mag())).scale(0.5);
                    let mut split = vec![];
                    let mut outside = false;
                    for &(n, p) in &planes {
                        let z = n
                            .dot(q.sub(p))
                            .add(n.dot(dt).mul(h))
                            .spread(rem.scale(n.mag()).hi);
                        if z.lo > 0. {
                            outside = true;
                            break;
                        }
                    }
                    if outside {
                        continue;
                    }
                    for i in ids {
                        let (n, p) = planes[i];
                        let f = n.dot(q.sub(p));
                        let g = n.dot(dt);
                        if !f.add(g.mul(h)).spread(rem.scale(n.mag()).hi).holds_zero() {
                            continue;
                        }
                        let slope = g.spread(diff.scale(n.mag()).hi);
                        if !slope.holds_zero() {
                            let next = m.sub(f.div(slope).unwrap());
                            let Some(root) = t.meet(next) else { continue };
                            // Any root this close to its own endpoint lies
                            // within the spatial fitting budget of that seed.
                            if I::point(root.sub(s).mag()).mul(speed).hi
                                <= crate::sweep::solid::grazing::FIT
                            {
                                continue;
                            }
                            let unique = exists || next.lo > t.lo && next.hi < t.hi;
                            if unique && root.meet(s).is_none() {
                                let point = value(root, s).0;
                                let x = V::from_array(point.0.map(I::mid));
                                let fit = crate::sweep::solid::grazing::FIT;
                                if point.sub(W::point(x)).mag() <= fit
                                    && I::point(root.hi).sub(I::point(root.lo)).mul(speed).hi <= fit
                                {
                                    if planes
                                        .iter()
                                        .enumerate()
                                        .all(|(j, &(a, b))| i == j || a.dot(point.sub(b)).hi < 0.)
                                    {
                                        roots.push([(root.mid(), y), (s.lo, x)]);
                                        continue;
                                    }
                                    if planes.iter().any(|&(a, b)| a.dot(point.sub(b)).lo > 0.) {
                                        continue;
                                    }
                                }
                            }
                            if root.rad() < t.rad() * 0.5 {
                                todo.push((root, vec![i], unique));
                                continue;
                            }
                        }
                        split.push(i);
                    }
                    if split.is_empty() {
                        continue;
                    }
                    if m.lo <= t.lo
                        || m.lo >= t.hi
                        || I::point(t.hi).sub(I::point(t.lo)).mul(speed).hi <= tol::LINEAR
                    {
                        open += split.len();
                        continue;
                    }
                    todo.push((I::new(t.lo, m.lo), split.clone(), false));
                    todo.push((I::new(m.lo, t.hi), split, false));
                }
            }

            // At an interior pose s, tangency to a moving plane requires
            // both height and its s derivative to vanish. Work in the
            // source frame; all mixed third derivatives of q are bounded
            // by differentiating the rotation product three times.
            let jerk = radius.mul(rate.sqr()).mul(rate).add(
                I::point(offset.mag())
                    .mul(I::point(a.travel.abs()).sqr())
                    .scale(a.travel.abs()),
            );
            let incident_faces: Vec<_> = body
                .face_ids()
                .map(|f| {
                    body.face(f).loops.iter().any(|&lp| {
                        body.lp(lp).coedges.iter().any(|&c| {
                            let e = body.edge(body.coedge(c).edge);
                            e.start == id || e.end == id
                        })
                    })
                })
                .collect();
            let anchored: Vec<_> = planes
                .iter()
                .enumerate()
                .map(|(i, &(axis, p))| {
                    if incident_faces[i] {
                        if axis.dot(W::point(y).sub(p)).mag() > crate::sweep::solid::grazing::FIT {
                            return Err(unresolved());
                        }
                        Ok((axis, W::point(y)))
                    } else {
                        Ok((axis, p))
                    }
                })
                .collect::<crate::Result<_>>()?;
            let mut todo = vec![(
                [I::new(0., 1.); 2],
                (0..planes.len()).collect::<Vec<_>>(),
                false,
            )];
            while let Some(([t, s], ids, exists)) = todo.pop() {
                run.poll()?;
                let (m, n) = (I::point(t.mid()), I::point(s.mid()));
                let (q, dt, ds, ts, ss) = value(m, n);
                let (h, g) = (t.sub(m), s.sub(n));
                let w = I::point(h.mag()).add(I::point(g.mag()));
                let half = w.scale(0.5);
                let err = w.mul(acc);
                let der = w.mul(jerk);
                let range = q.add(dt.scale(h)).add(ds.scale(g));
                let range = W(range.0.map(|x| x.spread(err.mul(half).hi)));
                if anchored
                    .iter()
                    .any(|&(axis, p)| axis.dot(range.sub(p)).lo > 0.)
                {
                    continue;
                }
                let mut split = vec![];
                for i in ids {
                    let (axis, origin) = anchored[i];
                    let size = axis.mag();
                    // On an incident plane take the vertex itself as its
                    // origin. Bound the offset from the stored plane by FIT.
                    let incident = incident_faces[i];
                    let f = axis.dot(q.sub(origin));
                    let a = axis.dot(dt);
                    let b = axis.dot(ds);
                    let c = axis.dot(ts);
                    let d = axis.dot(ss);
                    if !f
                        .add(a.mul(h))
                        .add(b.mul(g))
                        .spread(err.mul(half).scale(size).hi)
                        .holds_zero()
                        || !b
                            .add(c.mul(h))
                            .add(d.mul(g))
                            .spread(der.mul(half).scale(size).hi)
                            .holds_zero()
                    {
                        continue;
                    }
                    if incident {
                        // f(t,t)=0. At a second root with f_s=0, Rolle's
                        // theorem twice gives a zero of f_ss between them.
                        let span = I::point(h.mag()).add(I::point(g.mag().max(t.sub(n).mag())));
                        if !d.spread(jerk.mul(span).scale(size).hi).holds_zero() {
                            continue;
                        }
                    }
                    let [a, b] = [a, b].map(|v| v.spread(err.scale(size).hi));
                    let [c, d] = [c, d].map(|v| v.spread(der.scale(size).hi));
                    let det = a.mul(d).sub(b.mul(c));
                    if !det.holds_zero() && (!incident || t.meet(s).is_none()) {
                        let l = axis.dot(ds);
                        let nt = m.sub(f.mul(d).sub(l.mul(b)).div(det).unwrap());
                        let ns = n.sub(l.mul(a).sub(f.mul(c)).div(det).unwrap());
                        let (Some(u), Some(v)) = (t.meet(nt), s.meet(ns)) else {
                            if exists {
                                return Err(unresolved());
                            }
                            continue;
                        };
                        let proven =
                            exists || nt.lo > t.lo && nt.hi < t.hi && ns.lo > s.lo && ns.hi < s.hi;
                        let fit = crate::sweep::solid::grazing::FIT;
                        if !proven && nt.rad().max(ns.rad()) < t.rad().max(s.rad()) * 0.5 {
                            let wide = [nt, ns].map(|x| x.spread(x.rad().max(f64::EPSILON)));
                            if wide.iter().all(|x| x.lo > 0. && x.hi < 1.)
                                && wide[0].meet(wide[1]).is_none()
                                && wide[0].rad().max(wide[1].rad()) < t.rad().max(s.rad()) * 0.5
                            {
                                // Every root of the original box lies in the
                                // Newton image. Reprove inclusion on its hull.
                                todo.push((wide, vec![i], false));
                                continue;
                            }
                        }
                        if proven && I::point(u.hi).sub(I::point(u.lo)).mul(speed).hi <= fit {
                            let point = value(u, v).0;
                            let x = V::from_array(point.0.map(I::mid));
                            if anchored
                                .iter()
                                .any(|&(axis, p)| axis.dot(point.sub(p)).lo > 0.)
                            {
                                continue;
                            }
                            if point.sub(W::point(x)).mag() <= fit
                                && anchored
                                    .iter()
                                    .enumerate()
                                    .all(|(j, &(axis, p))| i == j || axis.dot(point.sub(p)).hi < 0.)
                            {
                                roots.push([(u.mid(), y), (v.mid(), x)]);
                                continue;
                            }
                        }
                        if u.rad().max(v.rad()) < 0.5 * t.rad().max(s.rad()) {
                            todo.push(([u, v], vec![i], proven));
                            continue;
                        }
                    }
                    split.push(i);
                }
                if split.is_empty() {
                    continue;
                }
                let mut left = [t, s];
                let mut right = left;
                let k = usize::from(g.mag() > h.mag());
                let mid = left[k].mid();
                if w.mul(speed).hi <= tol::LINEAR || mid <= left[k].lo || mid >= left[k].hi {
                    open += split.len();

                    continue;
                }
                left[k].hi = mid;
                right[k].lo = mid;
                todo.push((left, split.clone(), false));
                todo.push((right, split, false));
            }

            let mut edge_ends = vec![];
            let mut edges = vec![];
            for e in body.edge_ids() {
                let edge = body.edge(e);
                let incident = edge.start == id || edge.end == id;
                if incident && !include_incident {
                    continue;
                }
                assert!(matches!(edge.curve, Some(crate::geom::Curve::Line(_))));
                let x = W::point(body.vertex(edge.start).point);
                let d = W::point(body.vertex(edge.end).point).sub(x);
                let k = (0..3)
                    .max_by(|&i, &j| d.0[i].mig().total_cmp(&d.0[j].mig()))
                    .unwrap();
                if d.0[k].mig() == 0. {
                    return Err(unresolved());
                }
                edge_ends.push(body.vertex(edge.end).point);
                edges.push((x, d, k, incident));
            }
            let whole = I::new(0., 1.);
            let mut todo = vec![([whole; 2], (0..edges.len()).collect::<Vec<_>>(), false)];
            while let Some(([t, s], ids, exists)) = todo.pop() {
                run.poll()?;
                let [m, n] = [t, s].map(|r| I::point(r.mid()));
                let (q, dt, ds, ..) = value(m, n);
                let (h, g) = (t.sub(m), s.sub(n));
                let width = I::point(h.mag()).add(I::point(g.mag()));
                let slope = width.mul(acc);
                let error = slope.mul(width).scale(0.5).hi;
                let range = q.add(dt.scale(h)).add(ds.scale(g));
                let range = W(range.0.map(|v| v.spread(error)));
                let mut split = vec![];
                for id in ids {
                    let (x, d, k, incident) = edges[id];
                    if incident {
                        // q(s,s)=y. A nontrivial contact requires the average
                        // of q_t(u,s) from u=s to u=t to be parallel to d.
                        // Bound that derivative over the entire joining strip.
                        let reach = I::point(h.mag().max(s.sub(m).mag())).add(I::point(g.mag()));
                        let avg = W(dt.0.map(|v| v.spread(acc.mul(reach).hi)));
                        if avg.cross(d).0.iter().any(|v| !v.holds_zero()) {
                            continue;
                        }
                    }
                    let rel = range.sub(x);
                    let Some(u) = rel.0[k].div(d.0[k]).unwrap().meet(whole) else {
                        continue;
                    };
                    let (i, j) = ((k + 1) % 3, (k + 2) % 3);
                    if [i, j]
                        .iter()
                        .any(|&i| rel.0[i].meet(u.mul(d.0[i])).is_none())
                    {
                        continue;
                    }
                    let [f, l] = [i, j].map(|i| q.sub(x).cross(d).0[i]);
                    let jac = |v: W| W(v.0.map(|x| x.spread(slope.hi))).cross(d).0;
                    let (r, w) = (jac(dt), jac(ds));
                    let det = r[i].mul(w[j]).sub(r[j].mul(w[i]));
                    if !det.holds_zero() && (!incident || t.meet(s).is_none()) {
                        let nt = m.sub(f.mul(w[j]).sub(l.mul(w[i])).div(det).unwrap());
                        let ns = n.sub(l.mul(r[i]).sub(f.mul(r[j])).div(det).unwrap());
                        let (Some(t1), Some(s1)) = (nt.meet(t), ns.meet(s)) else {
                            if exists {
                                return Err(unresolved());
                            }
                            continue;
                        };
                        let proven =
                            exists || nt.lo > t.lo && nt.hi < t.hi && ns.lo > s.lo && ns.hi < s.hi;
                        if proven
                            && I::point(t1.hi).sub(I::point(t1.lo)).mul(speed).hi
                                <= crate::sweep::solid::grazing::FIT
                        {
                            let y1 = value(t1, s1).0;
                            let along = y1.sub(x).0[k].div(d.0[k]).unwrap();
                            if along.meet(whole).is_none() {
                                continue;
                            }
                            if along.lo < 0. || along.hi > 1. {
                                // A certified infinite-line crossing could be
                                // just outside the closed segment. Seed the
                                // actual vertex only if the whole enclosure
                                // is within FIT of it in source coordinates.
                                let endpoint = if along.lo < 0. {
                                    V::from_array(x.0.map(I::mid))
                                } else {
                                    edge_ends[id]
                                };
                                let dist = y1.sub(W::point(endpoint)).mag();

                                if dist <= crate::sweep::solid::grazing::FIT {
                                    roots.push([(t1.mid(), y), (s1.mid(), endpoint)]);
                                    continue;
                                }
                            }
                            if along.lo >= 0.
                                && along.hi <= 1.
                                && y1.sub(W::point(V::from_array(y1.0.map(I::mid)))).mag()
                                    <= crate::sweep::solid::grazing::FIT
                            {
                                let p = x.add(d.scale(I::point(along.mid())));
                                roots.push([
                                    (t1.mid(), y),
                                    (s1.mid(), V::from_array(p.0.map(I::mid))),
                                ]);
                                continue;
                            }
                        }
                        if t1.rad().max(s1.rad()) < t.rad().max(s.rad()) * 0.5 {
                            todo.push(([t1, s1], vec![id], proven));
                            continue;
                        }
                    }
                    split.push(id);
                }
                if split.is_empty() {
                    continue;
                }
                let mut left = [t, s];
                let mut right = left;
                let axis = usize::from(g.mag() > h.mag());
                let mid = left[axis].mid();
                if width.mul(speed).hi <= tol::LINEAR
                    || mid <= left[axis].lo
                    || mid >= left[axis].hi
                {
                    open += split.len();
                    continue;
                }
                left[axis].hi = mid;
                right[axis].lo = mid;
                todo.push((left, split.clone(), false));
                todo.push((right, split, false));
            }
        }

        if open > 0 {
            return Err(unresolved());
        }
        Ok(roots)
    }

    type ContactEvents = (Vec<(f64, V)>, Vec<[(f64, V); 2]>);

    // A closed orbit of a convex prism between invariant planes. Write
    // its projection as R(bt)(d + R(at)y), with |d|=D and |y|=r.
    // The polar rate times squared radius, divided by b, is affine
    // in the cosine between d and R(at)y. At the two extremes it is
    // (D ± r)(D ± (1+a/b)r). If both factors stay positive, every
    // material point crosses each ray exactly once, continuously in y.
    // Each radial section is then an interval, by connectedness. Its
    // two boundary loops contain the global radial supports seeded by
    // Net::radial_starts. The end planes have continuous contacts and
    // cannot supply isolated roots to the two-time search.
    fn radial_bands(body: &Brep, [a, b]: [Turn; 2]) -> bool {
        use crate::mesh::zero_products;
        use std::f64::consts::TAU;
        if b.travel.abs() != TAU
            || a.travel == 0.
            || a.travel % TAU != 0.
            || (a.k != b.k && a.k != -b.k)
        {
            return false;
        }
        let k = a.k;
        if !body.face_ids().all(|f| {
            let Surface::Plane(p) = &body.face(f).surface else {
                return false;
            };
            let n = p.frame.z;
            zero_products(&[(n.x, k.x), (n.y, k.y), (n.z, k.z)])
                || (zero_products(&[(n.x, k.y), (-n.y, k.x)])
                    && zero_products(&[(n.y, k.z), (-n.z, k.y)])
                    && zero_products(&[(n.z, k.x), (-n.x, k.z)]))
        }) {
            return false;
        }
        // Both distances include the same factor |k|. Convexity of
        // the projected norm puts its maximum at a vertex.
        let projected = |p| W::point(p).sub(W::point(a.o)).cross(W::point(k));
        let d = projected(b.o);
        let Some(distance) = d.dot(d).sqrt() else {
            return false;
        };
        let outer = if a.k == b.k { b.travel } else { -b.travel };
        let rate = I::point(outer)
            .add(I::point(a.travel))
            .mag()
            .max(outer.abs());
        body.vertex_ids().all(|id| {
            let radius = projected(body.vertex(id).point).mag();
            I::point(radius).scale(rate).hi < distance.scale(outer.abs()).lo
        })
    }

    fn poly_events(run: &Ctx, body: &Brep, motion: &Motion) -> crate::Result<ContactEvents> {
        let turn = |m: &Motion| match m {
            Motion::Turn {
                origin,
                axis,
                from,
                to,
            } => Turn::new(*origin, *axis, *from, *to),
            _ => unreachable!(),
        };
        let Motion::Then(first, last) = &motion else {
            unreachable!()
        };
        let (a, b) = (turn(first), turn(last));
        let mut events = vec![];
        for id in body.vertex_ids() {
            let y = body.vertex(id).point;
            let p = W::point(y);
            events.extend([(0., y), (1., y)]);
            let radius = I::point(p.sub(W::point(a.o)).mag());
            let speed = radius
                .scale(a.travel.abs())
                .add(
                    radius
                        .add(I::point(W::point(a.o).sub(W::point(b.o)).mag()))
                        .scale(b.travel.abs()),
                )
                .hi;
            let components = rates([a, b], p);
            for f in body.face_ids() {
                let face = body.face(f);
                let Surface::Plane(plane) = &face.surface else {
                    unreachable!()
                };
                let normal = plane.frame.z;
                if normal.dot(y - plane.frame.origin).abs() > tol::LINEAR {
                    continue;
                }
                let dot = |values: [I; 3]| W::point(normal).dot(W(values));
                let rate = Harmonic {
                    c: dot(components.map(|x| x.c)),
                    x: dot(components.map(|x| x.x)),
                    y: dot(components.map(|x| x.y)),
                };
                // Exact coordinate-axis test: both angular velocities
                // are parallel to the face normal, at every instant.
                if (0..3).any(|i| {
                    [a.k, b.k, normal].iter().all(|v| {
                        let c = [v.x, v.y, v.z];
                        c[i] != 0. && c[(i + 1) % 3] == 0. && c[(i + 2) % 3] == 0.
                    })
                }) {
                    continue;
                }
                let roots = isolate(run, rate, a, speed)?;
                events.extend(roots.into_iter().map(|t| (t.mid(), y)));
            }
        }
        let pairs = if a.k == b.k
            && a.travel == -b.travel
            && a.travel != 0.
            && (a.o - b.o).cross(a.k).norm() > tol::LINEAR
        {
            arc_remote(run, body, Turn { o: a.o - b.o, ..a })?
        } else if radial_bands(body, [a, b]) {
            Vec::new()
        } else {
            remote(run, body, [a, b])?
        };
        Ok((events, pairs))
    }
    // When the two rotations cancel, every source point moves by the
    // same translation. In the fixed orientation of the body its varying
    // part is u(t)=Rot(k,-a(t))(o1-o2), projected off k. A second contact
    // x on the body must satisfy x-y=u(t)-u(s).
    fn arc_remote(run: &Ctx, body: &Brep, a: Turn) -> crate::Result<Vec<[(f64, V); 2]>> {
        use crate::sweep::solid::grazing::FIT;
        use std::f64::consts::TAU;
        let k = a.k;
        let r = a.o - k * k.dot(a.o);
        let radius = r.norm();
        if radius <= tol::LINEAR || a.travel == 0. {
            return Err(crate::Error::Unsupported(
                "degenerate translation orbit".into(),
            ));
        }
        let x = r * (1. / radius);
        let y = k.cross(x);
        let u = |t: f64| {
            let (s, c) = (-a.start - a.travel * t).sin_cos();
            (x * c + y * s) * radius
        };
        let times = |p: V| -> crate::Result<Vec<f64>> {
            let phase = p.dot(y).atan2(p.dot(x));
            let mut out = vec![];
            let first = ((-a.start - a.travel.max(0.) - phase) / TAU).floor() as i64;
            let last = ((-a.start - a.travel.min(0.) - phase) / TAU).ceil() as i64;
            for i in first..=last {
                run.poll()?;
                let t = ((-a.start - phase - TAU * i as f64) / a.travel).clamp(0., 1.);
                if u(t).dist(p) <= FIT && !out.contains(&t) {
                    out.push(t)
                }
            }
            Ok(out)
        };
        let planes: Vec<_> = body
            .face_ids()
            .map(|f| {
                let face = body.face(f);
                let Surface::Plane(p) = &face.surface else {
                    unreachable!()
                };
                (
                    if face.reversed { -p.frame.z } else { p.frame.z },
                    p.frame.origin,
                )
            })
            .collect();
        let mut roots = vec![];
        for id in body.vertex_ids() {
            let p = body.vertex(id).point;
            let mut push = |t: f64, s: f64, q: V| {
                if t == s || planes.iter().any(|&(n, o)| n.dot(q - o) > FIT) {
                    return;
                }
                if roots.iter().any(|pair: &[(f64, V); 2]| {
                    pair[0].1 == p
                        && (pair[0].0 - t).abs() * radius * a.travel.abs() <= FIT
                        && (pair[1].0 - s).abs() * radius * a.travel.abs() <= FIT
                }) {
                    return;
                }
                roots.push([(t, p), (s, q)]);
            };
            // A cap or a plane at a stationary instant. The latter occurs
            // when u(s) is parallel to its projected normal.
            for &(n, o) in &planes {
                let h = n - k * k.dot(n);
                let Some(axis) = h.unit() else { continue };
                let mut stops = vec![0., 1.];
                for sign in [-1., 1.] {
                    stops.extend(times(axis * (sign * radius))?)
                }
                for s in stops {
                    let along = (n.dot(o - p) + h.dot(u(s))) / h.norm();
                    if along.abs() > radius + FIT {
                        continue;
                    }
                    let off = ((radius - along.abs()).max(0.) * (radius + along.abs())).sqrt();
                    for sign in [-1., 1.] {
                        for t in times(axis * along + k.cross(axis) * (sign * off))? {
                            let q = p + (u(t) - u(s));
                            if q.dist(p) > FIT && n.dot(q - o).abs() <= FIT {
                                push(t, s, q)
                            }
                        }
                    }
                }
            }
            // In the transverse section each nonparallel edge is a point.
            // An edge lying in the section intersects a continuous family
            // of orbits, with limits at its vertices or a stationary face.
            for e in body.edge_ids() {
                let edge = body.edge(e);
                let l = body.vertex(edge.start).point;
                let h = body.vertex(edge.end).point;
                let slope = k.dot(h - l);
                let mut cut = vec![l, h];
                if slope != 0. {
                    let at = k.dot(p - l) / slope;
                    if (0.0..=1.).contains(&at) {
                        cut.push(l + (h - l) * at)
                    }
                }
                for q in cut {
                    let d = q - p;
                    if k.dot(d).abs() > FIT || d.norm() <= FIT || d.norm() > 2. * radius + FIT {
                        continue;
                    }
                    let half = d.norm() * 0.5;
                    let off = ((radius - half).max(0.) * (radius + half)).sqrt();
                    for sign in [-1., 1.] {
                        let mid = k.cross(d) * (sign * off / d.norm());
                        for t in times(mid + d * 0.5)? {
                            for s in times(mid - d * 0.5)? {
                                if (p + (u(t) - u(s))).dist(q) <= FIT {
                                    push(t, s, q)
                                }
                            }
                        }
                    }
                }
            }
        }

        Ok(roots)
    }

    pub(crate) fn replay(run: &Ctx, body: &Brep, motion: &Motion) -> crate::Result<Brep> {
        named(run, body, motion, "sw")
    }

    fn named(run: &Ctx, body: &Brep, motion: &Motion, feature: &str) -> crate::Result<Brep> {
        // The path point, tangent and projected up all turn by the
        // same angle. The initial frame cancels in the relative pose.
        let turn;
        let motion = if let Motion::Along {
            path: crate::geom::Curve::Circle(c),
            range: (a, b),
            up,
        } = motion
            && c.frame.z.cross(*up) == V::ZERO
            && up.norm() > 0.
        {
            turn = Motion::Turn {
                origin: c.frame.origin,
                axis: c.frame.z,
                from: 0.,
                to: b - a,
            };
            &turn
        } else {
            motion
        };
        let turns = matches!(motion,Motion::Then(a,b) if matches!(&**a,Motion::Turn{..}) && matches!(&**b,Motion::Turn{..}));
        let poly = turns
            && body
                .face_ids()
                .all(|id| matches!(body.face(id).surface, Surface::Plane(_)))
            && body.edge_ids().all(|id| {
                matches!(
                    body.edge(id).curve.as_ref(),
                    Some(crate::geom::Curve::Line(_))
                )
            });
        let (events, pairs) = if poly
            && body.face_ids().all(|id| {
                let f = body.face(id);
                let Surface::Plane(p) = &f.surface else {
                    return false;
                };
                let n = if f.reversed { -p.frame.z } else { p.frame.z };
                body.vertex_ids()
                    .all(|v| n.dot(body.vertex(v).point - p.frame.origin) <= tol::LINEAR)
            }) {
            poly_events(run, body, motion)?
        } else {
            (vec![], vec![])
        };
        let side = crate::sweep::solid::carve::tracks::spans(body)[0] / (2. * 3f64.sqrt());
        moved(run, body, motion, &mut |stock| {
            stock
                .build_from_events(feature, &events, &pairs, side, &mut Report::default())
                .map_err(Refusal::error)
        })
    }

    #[test]
    fn cancellation_interrupts_remote_contact_subdivision() {
        let inner = Turn::new(V::X * 5., V::Z, 0., -3. * std::f64::consts::TAU);
        let outer = Turn::new(V::ZERO, V::Z, 0., std::f64::consts::TAU);
        let run = Ctx::canceling_at(2);
        assert!(matches!(
            remote(&run, &cube(), [inner, outer]),
            Err(crate::Error::Canceled)
        ));
        assert_eq!(run.polls(), 2);
    }

    #[test]
    #[ignore = "experimental event construction"]
    fn a_slide_across_the_hole_diameter_has_two_interior_necks() {
        use super::super::{crossed, domain, only_seams_twice, thin::thin};
        let (body, motion) = super::super::hard::case("ring slid by two slides");
        let slide = motion.slides().unwrap();
        let b = replay(&Ctx::new(), &body, &slide).unwrap();
        assert_eq!(check::check(&b), []);
        only_seams_twice(&b);
        domain::has_none(&b);
        crossed::has_none(&b);
        check_ring_slide(&b, &body, &motion, 3.);
        let t = thin(&b);
        assert!(t.edges.is_empty() && t.vertices.is_empty(), "{t:?}");
        assert_eq!(t.faces.len(), 2);
        assert_ne!(t.faces[0].face, t.faces[1].face);
        for n in t.faces {
            assert!(!n.corner && n.at.dist(V::new(1.5, 0., 0.)) <= tol::LINEAR);
        }
    }

    #[test]
    #[ignore = "experimental event construction"]
    fn a_sliding_ring_can_keep_or_fill_its_hole() {
        let (body, _) = super::super::hard::case("ring slid by two slides");
        for length in [2., 5.] {
            let motion = Motion::Slide(V::X * length);
            let result = replay(&Ctx::new(), &body, &motion).unwrap();
            assert_eq!(check::check(&result), []);
            check_ring_slide(&result, &body, &motion, length);
        }
    }

    fn check_ring_slide(b: &Brep, body: &Brep, motion: &Motion, length: f64) {
        use crate::numeric::integrate;
        let (major, r) = (2., 0.5);
        let mut kinds = [0; 3];
        for id in b.face_ids() {
            match &b.face(id).surface {
                Surface::Plane(_) => kinds[0] += 1,
                Surface::Cylinder(_) => kinds[1] += 1,
                Surface::Torus(_) => kinds[2] += 1,
                _ => panic!("unexpected surface"),
            }
        }
        assert_eq!(kinds, [2, 2, if length < 2. * major { 4 } else { 2 }]);
        // At height r sin u the outer disk sweeps a stadium. The hole
        // is the intersection of the two end disks: any point in both
        // stays in the disk at every intermediate position by convexity.
        let half_arc = |q: f64| (length / (2. * q)).min(1.).acos();
        let lens = |q: f64| {
            if length >= 2. * q {
                return 0.;
            }
            2. * q * q * half_arc(q) - length * (q * q - length * length / 4.).sqrt()
        };
        let mut section = |u: f64| {
            let h = r * u.cos();
            let p = major + h;
            (PI * p * p + 2. * length * p - lens(major - h)) * h
        };
        // Each curved strip has meridian length r du. The two flat
        // faces fill the stadium outside the lens at the end heights.
        let mut strip = |u: f64| {
            let h = r * u.cos();
            let q = major - h;
            r * (TAU * (major + h) + 2. * length + 4. * q * half_arc(q))
        };
        let volume = 2. * integrate(&mut section, 0., PI / 2., tol::LINEAR);
        let area = 2.
            * (integrate(&mut strip, 0., PI / 2., tol::LINEAR)
                + PI * major * major
                + 2. * length * major
                - lens(major));
        assert!((measure::volume(b) / volume - 1.).abs() < 1e-7);
        assert!((measure::area(b) / area - 1.).abs() < 1e-7);
        check_intersections(b, body, motion, TAU * major * PI * r * r);
    }

    #[test]
    #[ignore = "experimental event construction"]
    fn a_radial_drum_sweeps_one_spherical_zone_in_either_direction() {
        for (inner, length, r, from) in [(5., 0.5, 1., 0.3), (2., 1., 0.5, 0.)] {
            let outer = inner + length;
            for (base, normal) in [(inner, V::Y), (outer, -V::Y)] {
                let frame = Frame::new(base * V::Y, normal, V::X).unwrap();
                let body = cylinder(&frame, r, length, "drum").unwrap();
                for travel in [TAU, -TAU] {
                    for sign in [1., -1.] {
                        let motion = Motion::Turn {
                            origin: 0.5 * V::Z,
                            axis: V::Z * sign,
                            from: from * sign,
                            to: (from + travel) * sign,
                        };
                        check_zone(&body, &motion, inner, length, r);
                    }
                }
            }
        }

        fn check_zone(body: &Brep, motion: &Motion, inner: f64, length: f64, r: f64) {
            let b = replay(&Ctx::new(), body, motion)
                .unwrap_or_else(|e| panic!("inner radius {inner}, motion {motion:?}: {e}"));
            assert_eq!(check::check(&b), []);
            let outer = inner + length;
            let radius = outer.hypot(r);
            let mut counts = [0; 3];
            for f in b.face_ids() {
                match &b.face(f).surface {
                    Surface::Plane(_) => counts[0] += 1,
                    Surface::Cylinder(c) if (c.radius - inner).abs() <= tol::LINEAR => {
                        counts[1] += 1
                    }
                    Surface::Sphere(s) if (s.radius - radius).abs() <= tol::LINEAR => {
                        counts[2] += 1
                    }
                    other => panic!("unexpected surface {other:?}"),
                }
            }
            assert_eq!(counts, [2, 1, 1]);
            // For |z| <= r the section spans radii inner to sqrt(radius²-z²).
            // Its walls are two annuli, an inner cylinder and a spherical zone.
            let gap = outer * outer - inner * inner;
            let volume = TAU * r * (gap + 2. * r * r / 3.);
            let area = TAU * (gap + 2. * r * (inner + radius));
            assert!((measure::volume(&b) / volume - 1.).abs() < 1e-7);
            assert!((measure::area(&b) / area - 1.).abs() < 1e-7);
            check_intersections(&b, body, motion, PI * r * r * length);
        }
    }

    #[test]
    #[ignore = "experimental event construction"]
    fn a_cycle_seam_closes_on_the_same_sheet_or_its_partner() {
        let cube = block(&Frame::WORLD.translated(V::X), V::new(1., 1., 1.), "cube").unwrap();
        let turn = Motion::Turn {
            origin: V::ZERO,
            axis: V::Z,
            from: 0.,
            to: TAU,
        };
        let (plus, _) = crate::sweep::solid::tests::plus_prism();
        let mesh = crate::sweep::solid::tests::in_mesh(1.);
        for (body, motion, volume) in [(cube, turn, 1.), (plus, mesh, 3. * (2. * 18. * 2. - 4.))] {
            let result = replay(&Ctx::new(), &body, &motion).unwrap();
            assert_eq!(check::check(&result), []);
            if matches!(motion, Motion::Turn { .. }) {
                // The swept radii run from 1 to sqrt(5) at every height.
                assert!((measure::volume(&result) / (4. * PI) - 1.).abs() < 1e-7);
                let area = 8. * PI + TAU * (1. + 5_f64.sqrt());
                assert!((measure::area(&result) / area - 1.).abs() < 1e-7);
            }
            check_intersections(&result, &body, &motion, volume);
        }
    }

    #[test]
    #[ignore = "experimental event construction"]
    fn event_sweep_of_a_tumbling_cube() {
        let (body, motion) = (cube(), tumble(75.));
        let result = replay(&Ctx::new(), &body, &motion).unwrap();
        assert_eq!(crate::check::check(&result), []);
        check_intersections(&result, &body, &motion, 1.2_f64.powi(3));
    }

    #[test]
    fn closed_orbits_need_strictly_monotone_longitude_to_use_radial_supports() {
        use std::f64::consts::TAU;
        let hub = V::X * 5.;
        let body = block(
            &Frame::WORLD.translated(hub - V::X - V::Y),
            V::new(2., 2., 2.),
            "tool",
        )
        .unwrap();
        let inner = Turn::new(hub, V::Z, 0., -3. * TAU);
        let outer = Turn::new(V::ZERO, V::Z, 0., TAU);
        assert!(radial_bands(&body, [inner, outer]));
        assert!(radial_bands(
            &body,
            [inner, Turn::new(V::ZERO, -V::Z, 0., -TAU)]
        ));
        for change in [
            Turn {
                travel: -5. * TAU,
                ..inner
            },
            Turn {
                travel: 3. * TAU,
                ..inner
            },
            Turn {
                travel: -2.5 * TAU,
                ..inner
            },
            Turn { k: V::Y, ..inner },
        ] {
            assert!(!radial_bands(&body, [change, outer]));
        }
        let motion = Motion::Then(
            Box::new(Motion::Turn {
                origin: hub,
                axis: V::Z,
                from: 0.,
                to: inner.travel,
            }),
            Box::new(Motion::Turn {
                origin: V::ZERO,
                axis: V::Z,
                from: 0.,
                to: outer.travel,
            }),
        );
        let b = replay(&Ctx::new(), &body, &motion).unwrap();
        assert_eq!(check::check(&b), []);
        let planes = b
            .face_ids()
            .filter(|&f| matches!(b.face(f).surface, Surface::Plane(_)))
            .count();
        assert_eq!(planes, 2);
    }

    fn check_intersections(result: &Brep, body: &Brep, motion: &Motion, volume: f64) {
        for t in [0., 0.3, 0.5, 1.] {
            let mut placed = body.clone();
            placed.transform(&motion.rate(t).0);
            let common = crate::boolean::intersection(result, &placed)
                .unwrap_or_else(|e| panic!("intersection at {t}: {e}"));
            assert_eq!(crate::check::check(&common), [], "intersection at {t}");
            assert!((measure::volume(&common) / volume - 1.).abs() < 1e-7, "{t}");
        }
    }

    #[test]
    #[ignore = "experimental event construction"]
    fn a_spherical_corner_meets_the_held_plane_on_both_turns() {
        use std::f64::consts::PI;
        let (h, r) = (0.4_f64, 0.2_f64);
        let (s, c) = 37_f64.to_radians().sin_cos();
        for degrees in [90, 300] {
            for variant in ["turned 37°", "as drawn", "first half", "second half"] {
                let aligned = variant != "turned 37°";
                let (inner, outer) = if aligned {
                    (3. - h, (3. + h).hypot(h))
                } else {
                    (
                        (3. * c - h).hypot(3. * s - h),
                        (3. * c + h).hypot(3. * s + h),
                    )
                };
                let name = format!("rounded block / turn {degrees} / {variant}");
                let (body, motion) = super::super::hard::case(&name);
                let b =
                    replay(&Ctx::new(), &body, &motion).unwrap_or_else(|e| panic!("{name}: {e}"));
                assert_eq!(crate::check::check(&b), []);
                let mut radii = vec![];
                let mut walls = vec![];
                let mut kinds = [0; 4];
                for f in b.face_ids() {
                    match &b.face(f).surface {
                        Surface::Plane(_) => kinds[0] += 1,
                        Surface::Sphere(_) => kinds[1] += 1,
                        Surface::Cylinder(c) => {
                            kinds[2] += 1;
                            if c.radius > r + tol::LINEAR {
                                walls.push(c.radius);
                            }
                        }
                        Surface::Torus(t) => {
                            kinds[3] += 1;
                            assert!((t.minor - r).abs() <= tol::LINEAR);
                            radii.push(t.major);
                        }
                        _ => panic!("unexpected fitted surface on a rounded turn"),
                    }
                }
                assert_eq!(
                    kinds,
                    if aligned {
                        [6, 8, 14, 4]
                    } else {
                        [6, 12, 16, 4]
                    }
                );
                walls.sort_by(f64::total_cmp);
                assert_eq!(walls.len(), 2);
                for (radius, want) in walls.into_iter().zip([inner - r, outer + r]) {
                    assert!((radius - want).abs() <= tol::LINEAR);
                }
                radii.sort_by(f64::total_cmp);
                assert_eq!(radii.len(), 4);
                for (radius, want) in radii.into_iter().zip([inner, inner, outer, outer]) {
                    assert!((radius - want).abs() <= tol::LINEAR);
                }

                // The rotated square gains an annular sector. On the
                // aligned square replace the recessed outer side by an arc:
                // add sector minus triangle to its area and arc minus side
                // to its perimeter. Integrate the parallel sections through
                // the straight middle and the two rounded ends.
                let angle =
                    (degrees as f64).to_radians() / if variant.ends_with("half") { 2. } else { 1. };
                let mut a = 4. * h * h + angle * (outer * outer - inner * inner) / 2.;
                let mut p = 8. * h + angle * (outer + inner);
                if aligned {
                    let alpha = h.atan2(3. + h);
                    a += alpha * outer * outer - h * (3. + h);
                    p += 2. * (alpha * outer - h);
                }
                let volume = 2. * h * (a + p * r + PI * r * r)
                    + 2. * r * a
                    + PI * p * r * r / 2.
                    + 4. * PI * r * r * r / 3.;
                let area = 2. * h * (p + 2. * PI * r) + 2. * a + PI * p * r + 4. * PI * r * r;
                assert!((measure::volume(&b) / volume - 1.).abs() < 1e-7);
                assert!((measure::area(&b) / area - 1.).abs() < 1e-7);
                // Core, six slabs, twelve quarter cylinders and eight octants.
                let held = 8. * h * h * h
                    + 24. * h * h * r
                    + 6. * PI * h * r * r
                    + 4. * PI * r * r * r / 3.;
                check_intersections(&b, &body, &motion, held);
            }
        }
    }
    #[test]
    fn a_grazing_circle_closes_at_both_fixed_points_of_a_turn() {
        let body =
            crate::primitive::sphere(&Frame::WORLD.translated(V::X * 0.5), 1., "ball").unwrap();
        for (from, travel) in [(0., 1.), (0.3, -1.)] {
            let motion = Motion::Turn {
                origin: V::ZERO,
                axis: V::Z,
                from,
                to: from + travel,
            };
            let result = replay(&Ctx::new(), &body, &motion).unwrap();
            assert_eq!(crate::check::check(&result), []);
            let mut kinds = [0, 0];
            for f in result.face_ids() {
                match &result.face(f).surface {
                    Surface::Sphere(_) => kinds[0] += 1,
                    Surface::Torus(_) => kinds[1] += 1,
                    _ => panic!("unexpected surface"),
                }
            }
            assert_eq!(kinds, [2, 1]);
            let expected = crate::sweep::solid::tests::turned_ball(1., 0.5, travel.abs());
            assert!((measure::volume(&result) / expected - 1.).abs() < 1e-9);
        }
    }

    #[test]
    fn a_partial_turn_of_a_ball_keeps_the_torus_and_two_caps() {
        use std::f64::consts::PI;
        let frame = crate::math::Frame::WORLD.translated(V::new(4., 0., 0.5));
        let body = crate::primitive::sphere(&frame, 1., "ball").unwrap();
        let motion = Motion::Turn {
            origin: V::ZERO,
            axis: V::Z,
            from: 0.,
            to: 1.2,
        };
        let result = named(&Ctx::new(), &body, &motion, "turn").unwrap();
        assert_eq!(crate::check::check(&result), []);
        let mut kinds = [0, 0];
        let source = &body.face(body.face_ids().next().unwrap()).names;
        let side: std::collections::BTreeSet<_> = [crate::topo::FaceName::new(
            "turn",
            crate::topo::FaceName::SIDE,
        )]
        .into();
        for f in result.face_ids() {
            match &result.face(f).surface {
                Surface::Sphere(_) => {
                    assert_eq!(&result.face(f).names, source);
                    kinds[0] += 1;
                }
                Surface::Torus(_) => {
                    assert_eq!(result.face(f).names, side);
                    kinds[1] += 1;
                }
                _ => panic!("unexpected surface"),
            }
        }
        assert_eq!(kinds, [2, 1]);
        // The two hemispheres make one ball. The swept disk has
        // centre travel 4 × 1.2, area π and perimeter 2π.
        let length = 4. * 1.2;
        assert!((measure::volume(&result) / ((4. / 3. + length) * PI) - 1.).abs() < 1e-7);
        assert!((measure::area(&result) / ((4. + 2. * length) * PI) - 1.).abs() < 1e-7);
        check_intersections(&result, &body, &motion, 4. * PI / 3.);
    }

    #[test]
    fn a_transverse_drum_has_one_owner_for_its_grazing_end_rim() {
        let frame = Frame::new(5. * V::X, V::Y, V::X).unwrap();
        let body = cylinder(&frame, 1., 0.5, "drum").unwrap();
        for to in [0.7_f64, -0.7] {
            let motion = Motion::Turn {
                origin: V::ZERO,
                axis: V::Z,
                from: 0.,
                to,
            };
            let swept = replay(&Ctx::NONE, &body, &motion).unwrap();
            assert_eq!(check::check(&swept), []);
            // Each horizontal slice gains a sector between its
            // nearest and farthest radii. Integrate half the
            // difference of their squares over the diameter.
            let want = PI * 0.5 + to.abs() * (5. * PI + 0.25);
            assert!((measure::volume(&swept) / want - 1.).abs() < 1e-9);
        }
    }

    #[test]
    #[ignore = "experimental event construction"]
    fn riding_a_circle_in_either_direction_starts_at_the_given_body() {
        use crate::math::Frame;
        use std::f64::consts::PI;
        let frame = Frame::new(3. * V::X, V::Z, V::Y).unwrap();
        let body = crate::primitive::cylinder(&frame, 1., 1., "drum").unwrap();
        for (a, b, up) in [(0., 0.8, V::Z), (1.2, 0.4, -V::Z)] {
            let motion = Motion::Along {
                path: crate::geom::Curve::Circle(crate::geom::Circle {
                    frame: Frame::WORLD,
                    radius: 3.,
                }),
                range: (a, b),
                up,
            };
            let result = replay(&Ctx::new(), &body, &motion).unwrap();
            assert_eq!(crate::check::check(&result), []);
            // The section has two semicircles and arcs of radii 2 and 4.
            let sector = 6. * (b - a).abs();
            let section = PI + sector;
            let perimeter = 2. * PI + sector;
            assert!((measure::volume(&result) / section - 1.).abs() < 1e-7);
            assert!((measure::area(&result) / (2. * section + perimeter) - 1.).abs() < 1e-7);
            check_intersections(&result, &body, &motion, PI);
        }
    }

    #[test]
    #[ignore = "experimental event construction"]
    fn a_rational_drum_can_graze_at_either_end_of_a_clamped_seam() {
        use crate::geom::{Circle, Curve, NurbsCurve};
        use crate::profile::{NamedSegment, Profile, Segment};
        use crate::sweep::solid::funnel;
        use std::f64::consts::PI;
        let (pts, w, knots) = funnel::tests::circle9();
        let ctrl = pts.into_iter().map(|(x, y)| V::new(x, y, 0.)).collect();
        let curve = NurbsCurve::new(2, knots, ctrl, Some(w.to_vec())).unwrap();
        let rim = Profile::outline(vec![NamedSegment::new(
            Segment::Nurbs {
                curve,
                reversed: false,
            },
            "rim",
        )]);
        let angle = 0.8;
        let motion = Motion::Along {
            path: Curve::Circle(Circle {
                frame: Frame::WORLD,
                radius: 3.,
            }),
            range: (0., angle),
            up: V::Z,
        };
        for x in [V::X, -V::X] {
            let at = Frame::new(3. * V::X, V::Z, x).unwrap();
            let extruded = crate::sweep::extrude(&rim, &at, 2., "drum").unwrap();
            let mut spline = extruded.clone();
            let wide = (Vec2::new(0., -1.), Vec2::new(1., 3.));
            for f in extruded.face_ids() {
                if let Some(n) = funnel::spline_form(&extruded.face(f).surface, wide) {
                    spline.face_mut(f).surface = Surface::Nurbs(Box::new(n));
                }
            }
            assert!(
                spline
                    .face_ids()
                    .any(|f| matches!(spline.face(f).surface, Surface::Nurbs(_)))
            );
            for body in [&extruded, &spline] {
                assert_eq!(crate::check::check(body), []);
                let b = replay(&Ctx::new(), body, &motion).unwrap();
                assert_eq!(crate::check::check(&b), []);
                // The annular sector between radii 2 and 4 has a unit
                // semicircle at each end. Extrude this section by two.
                let section = PI + 6. * angle;
                let perimeter = 2. * PI + 6. * angle;
                assert!((measure::volume(&b) / (2. * section) - 1.).abs() < 1e-7);
                assert!((measure::area(&b) / (2. * section + 2. * perimeter) - 1.).abs() < 1e-7);
                check_intersections(&b, body, &motion, 2. * PI);
            }
        }
    }

    #[test]
    #[ignore = "experimental event construction"]
    fn an_offset_block_turns_on_two_exact_cylinders() {
        let frame = crate::math::Frame::WORLD.translated(V::X);
        let body = crate::primitive::block(&frame, V::new(1., 1., 1.), "block").unwrap();
        let held = measure::volume(&body);
        for angle in [0.9, 4.] {
            let motion = Motion::Turn {
                origin: V::ZERO,
                axis: V::Z,
                from: 0.,
                to: angle,
            };
            let b = replay(&Ctx::new(), &body, &motion).unwrap();
            assert_eq!(crate::check::check(&b), []);
            let mut radii = vec![];
            for f in b.face_ids() {
                match &b.face(f).surface {
                    Surface::Cylinder(c) => radii.push(c.radius),
                    Surface::Plane(_) => (),
                    _ => panic!("expected only planes and cylinders"),
                }
            }
            radii.sort_by(f64::total_cmp);
            assert_eq!(b.face_ids().count(), 8);
            assert_eq!(radii.len(), 2);
            for (r, want) in radii.into_iter().zip([1., 5f64.sqrt()]) {
                assert!((r - want).abs() <= tol::LINEAR);
            }
            // The section gains angle at every radius from 1 to √5.
            // Four straight unit segments and two arcs bound its rim.
            let volume = 1. + 2. * angle;
            let area = 6. + (5. + 5f64.sqrt()) * angle;
            assert!((measure::volume(&b) / volume - 1.).abs() < 1e-9);
            assert!((measure::area(&b) / area - 1.).abs() < 1e-7);
            check_intersections(&b, &body, &motion, held);
        }
    }

    #[test]
    #[ignore = "experimental event construction"]
    fn a_long_slide_of_two_coaxial_bands_keeps_the_outer_crease() {
        use crate::rays::{Rays, Side};
        use std::f64::consts::{FRAC_PI_2, PI};
        let band = |y, r| {
            let frame = crate::math::Frame::new(V::new(11.5, y, -9.), V::Y, V::X).unwrap();
            crate::primitive::torus(&frame, 6., r, "ring").unwrap()
        };
        let body = crate::boolean::union(&band(0., 2.), &band(1.5, 1.5)).unwrap();
        let (major, travel) = (6., 40.);
        let motion = Motion::Slide(V::Z * travel);
        let result = replay(&Ctx::new(), &body, &motion).unwrap();
        assert_eq!(crate::check::check(&result), []);
        assert_eq!(result.face_ids().count(), 10);
        // The section at height y is a stadium of length travel between
        // centres. The wider band changes at 4-y² = 2.25-(y-1.5)².
        // With y = centre + r sin t its outer radius is major + r cos t.
        // Integrate the stadium area against dy, its perimeter against r dt.
        let end = PI * major * major + 2. * travel * major;
        let perimeter = 2. * (PI * major + travel);
        let (mut volume, mut area) = (0., 2. * end);
        for (r, lo, hi) in [
            (2., -FRAC_PI_2, (2f64 / 3.).asin()),
            (1.5, (-1f64 / 9.).asin(), FRAC_PI_2),
        ] {
            for (t, sign) in [(lo, -1.), (hi, 1.)] {
                let (s, c) = t.sin_cos();
                volume += sign
                    * r
                    * (end * s
                        + perimeter * r * (t + s * c) / 2.
                        + PI * r * r * (s - s * s * s / 3.));
                area += sign * r * (perimeter * t + 2. * PI * r * s);
            }
        }
        assert!((crate::measure::volume(&result) / volume - 1.).abs() < 1e-7);
        assert!((crate::measure::area(&result) / area - 1.).abs() < 1e-7);

        // The slide exceeds every hole diameter. At a given height the
        // section reaches from the centre segment to the larger outer
        // radius. Test both sides, including the filled holes.
        let rays = Rays::new(&result).unwrap();
        for i in 0..=32 {
            for j in 0..=16 {
                for k in 0..=64 {
                    let p = V::new(
                        2. + 19. * i as f64 / 32.,
                        -3. + 7. * j as f64 / 16.,
                        -18. + 58. * k as f64 / 64.,
                    );
                    let z = p.z - p.z.clamp(-9., travel - 9.);
                    let r = ((p.x - 11.5).hypot(z) - major).max(0.);
                    let gap = (r.hypot(p.y) - 2.).min(r.hypot(p.y - 1.5) - 1.5);
                    assert!(gap.abs() > tol::LINEAR);
                    assert!(
                        matches!(
                            (gap < 0., rays.side(p)),
                            (true, Side::Inside) | (false, Side::Outside)
                        ),
                        "{p:?} at gap {gap}"
                    );
                }
            }
        }
        check_intersections(&result, &body, &motion, measure::volume(&body));
    }
}
