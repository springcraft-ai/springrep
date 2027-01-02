//! Solids built from a carve: the topology closed by following curves from its labels, the
//! geometry from the exact sheets.

use super::super::{
    build::{Lean, Report, moved},
    events, slid,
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
fn a_spherical_caps_pole_clears_both_the_trim_and_the_grazing_circle() {
    use crate::sweep::solid::trim::sheets::SheetMap;
    let centre = Vec3::X * 6.;
    let ball = crate::primitive::sphere(&Frame::WORLD.translated(centre), 1., "ball").unwrap();
    let (s, c) = (PI / 12.).sin_cos();
    let axis = Vec3::new(0., s, c);
    let rod = cylinder(&Frame::new(centre, axis, Vec3::X).unwrap(), 0.5, 2., "rod").unwrap();
    let body = crate::boolean::union(&ball, &rod).unwrap();
    // The rod cuts off a 30° cap. At the end facing away from the
    // rod its centre is 15° beyond the hemisphere. Half of the 15°
    // overlap is available as clearance from each boundary.
    for to in [-1., 1.] {
        let motion = Motion::Turn {
            origin: Vec3::ZERO,
            axis: Vec3::Z,
            from: 0.,
            to,
        };
        moved(&Ctx::NONE, &body, &motion, &mut |stock| {
            let net = stock.net(0.1)?;
            let mut caps = 0;
            for sheet in net.sheets.iter() {
                if let SheetMap::Cap {
                    surface: Surface::Sphere(b),
                    tau,
                    ..
                } = &sheet.map
                {
                    let w = Vec3::Y * if *tau == 0. { -to } else { to };
                    let p = b.frame.z;
                    assert!(p.dot(w).asin() >= PI / 24. - tol::ANGULAR);
                    assert!(p.dot(axis).acos() <= PI / 6. - PI / 24. + tol::ANGULAR);
                    caps += 1;
                }
            }
            assert_eq!(caps, 2);
            Ok(())
        })
        .unwrap();
    }
}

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
    let swept = crate::ctx::sweep::solid(&Ctx::NONE, &cone, &motion, "sw").unwrap();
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
        let swept = crate::ctx::sweep::solid(&Ctx::NONE, &cone, &motion, "sw").unwrap();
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
    let swept = crate::ctx::sweep::solid(&Ctx::NONE, &body, &motion, "sw").unwrap();
    sound(&swept);
    has_volume(&swept, PI * r * r * (shaft + travel + tip / 3.0));
    holds_the_points(&swept, &body, &motion, &[0.0, 1.0]);
}

#[test]
fn a_cone_slid_sideways_has_the_curve_traced_by_its_tip() {
    let cone = crate::primitive::cone(&Frame::WORLD, 0.0, 1.0, 2.0, "cone").unwrap();
    let motion = Motion::Slide(Vec3::X);
    let swept = crate::ctx::sweep::solid(&Ctx::NONE, &cone, &motion, "sw").unwrap();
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
        let swept = crate::ctx::sweep::solid(&Ctx::NONE, &body, &motion, "sw").unwrap();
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
    let swept = crate::ctx::sweep::solid(&Ctx::NONE, &body, &motion, "sw").unwrap();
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
    let err = crate::ctx::sweep::solid(&Ctx::NONE, &body, &motion, "sw").unwrap_err();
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
    let swept = crate::ctx::sweep::solid(&Ctx::NONE, &body, &motion, "sw").unwrap();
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
    let swept = crate::ctx::sweep::solid(&Ctx::NONE, &body, &motion, "sw").unwrap();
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
fn parallel_barrels_share_only_their_common_screw_orbit() {
    use super::super::walk::Net;
    use crate::sweep::solid::moving::all_sheets;

    for offset in [0., tol::LINEAR, -tol::LINEAR] {
        let frame = Frame::WORLD.translated(Vec3::new(2., -1. + offset, 0.));
        let body = block(&frame, Vec3::new(2., 2., 2.), "stock").unwrap();
        let edges: Vec<_> = body.edge_ids().collect();
        let body = crate::blend::fillet_edges(&body, &edges, 0.25, "round").unwrap();
        // The two outer barrel axes are at (3.75, offset ± 0.75).
        // Equal radii alone do not put their time intervals in contact.
        let phase = 2. * (0.75_f64 / 3.75).atan();
        if offset == 0. {
            // The height shift between the two outer generators is
            // rise per radian times their phase, independent of travel.
            for motion in [
                Motion::Turn {
                    origin: Vec3::ZERO,
                    axis: Vec3::Z,
                    from: 0.,
                    to: 2.,
                },
                rising_motion(0., -2., tol::LINEAR / phase),
                rising_motion(0., 2., -tol::LINEAR / phase),
            ] {
                let carve = super::Carve::new(&body, &motion).unwrap();
                let sheets = all_sheets(&body, &motion).unwrap().unwrap();
                let net = Net::new(&Ctx::NONE, &carve, &body, sheets, carve.size).unwrap();
                assert!(net.charts.iter().all(Option::is_none));
            }
        }
        for turn in [2., -2., phase / 2.] {
            let motion = rising_motion(0., turn, 0.25);
            let carve = super::Carve::new(&body, &motion).unwrap();
            let sheets = all_sheets(&body, &motion).unwrap().unwrap();
            let net = Net::new(&Ctx::NONE, &carve, &body, sheets, carve.size).unwrap();
            let mut count = 0;
            for (s, chart) in net.charts.iter().enumerate() {
                let Some((home, shift, _)) = *chart else {
                    continue;
                };
                count += 1;
                assert!(((shift.x * turn).abs() - phase).abs() < tol::ANGULAR);
                let q = (net.sheets[s].lo + net.sheets[s].hi) * 0.5;
                let p = net.sheets[s].point(q).unwrap();
                let other = net.sheets[home].point(net.in_home(s, q)).unwrap();
                assert!(other.dist(p) < tol::LINEAR);
            }
            assert_eq!(count, usize::from(offset == 0. && turn.abs() > phase));
        }
    }
}

#[test]
fn equal_orbit_radii_do_not_hide_a_difference_in_height() {
    let base = Frame::new(Vec3::X * 2., Vec3::X, Vec3::Y).unwrap();
    for step in [0., tol::LINEAR, -tol::LINEAR] {
        let corners =
            [(-1., 0.), (1., 0.), (1., 1. + step), (-1., 1.)].map(|(y, z)| Vec2::new(y, z));
        let section = crate::profile::Profile::polygon(&corners, &["base", "right", "top", "left"]);
        let body = crate::sweep::extrude(&section, &base, 1., "bar").unwrap();
        for to in [TAU, -TAU] {
            let turn = Motion::Turn {
                origin: Vec3::ZERO,
                axis: Vec3::Z,
                from: 0.,
                to,
            };
            moved(&Ctx::NONE, &body, &turn, &mut |stock| {
                let net = stock.net(0.1)?;
                assert_eq!(net.charts.iter().any(Option::is_some), step == 0.);
                Ok(())
            })
            .unwrap();
        }
    }
}

#[test]
fn a_small_radial_step_keeps_two_screw_strips_separate() {
    let motion = rising_motion(0., TAU, 4. / TAU);
    for offset in [0., -tol::LINEAR, tol::LINEAR] {
        let frame = Frame::WORLD.translated(Vec3::new(2., -0.5 + offset, 0.));
        let body = block(&frame, Vec3::new(1., 1., 1.), "bar").unwrap();
        moved(&Ctx::NONE, &body, &motion, &mut |stock| {
            let net = stock.net(0.1)?;
            assert_eq!(net.charts.iter().any(Option::is_some), offset == 0.);
            Ok(())
        })
        .unwrap();
    }
}

#[test]
fn two_axial_intervals_can_overlap_on_both_neighbouring_turns() {
    let body = block(
        &Frame::WORLD.translated(Vec3::new(2., -1., 0.)),
        Vec3::new(1., 2., 1.),
        "bar",
    )
    .unwrap();
    // At the two outer corners the short and long angular separations
    // add to a turn. Both shifts fit inside the height for pitch 1.05;
    // at pitch 2 only the short one fits. At pitch 1 a strip touches
    // its own next lift and the two-strip construction cannot apply.
    let short = 2. * (1_f64 / 3.).atan();
    for pitch in [1.05, -1.05, 2., 1.] {
        for travel in [2. * TAU, -2. * TAU] {
            let motion = rising_motion(0., travel, pitch / TAU);
            moved(&Ctx::NONE, &body, &motion, &mut |stock| {
                let mut net = stock.net(0.1)?;
                assert_eq!(net.extra.len(), if pitch.abs() == 1.05 { 2 } else { 0 });
                for (s, chart) in net.charts.iter().enumerate() {
                    let Some((h, shift, _)) = *chart else {
                        continue;
                    };
                    let Some(&other) = net.extra.get(&h) else {
                        continue;
                    };
                    assert!(((shift.x * travel).abs() - short).abs() < tol::ANGULAR);
                    assert!(
                        (((shift.x + other.x) * travel).abs() - (TAU - short)).abs() < tol::ANGULAR
                    );
                    let sh = &net.sheets[s];
                    for q in [sh.lo, sh.hi] {
                        let p = sh.point(q).unwrap();
                        for d in [Vec2::ZERO, other] {
                            let at = net.in_home(s, q) + d;
                            assert!(net.sheets[h].point(at).unwrap().dist(p) < tol::LINEAR);
                        }
                    }
                }
                if let Some((h, _, _)) = net
                    .charts
                    .iter()
                    .flatten()
                    .copied()
                    .find(|(h, _, _)| net.extra.contains_key(h))
                {
                    let sh = &net.sheets[h];
                    let mid = (sh.lo + sh.hi) * 0.5;
                    let p = sh.point(mid).unwrap();
                    let mut sides = [super::super::build::Half {
                        curve: 0,
                        sheet: h,
                        side: Some(0),
                        forward: true,
                        pts: vec![sh.lo, mid, sh.hi],
                    }];
                    net.periodic_strips(&mut sides)?;
                    let s = sides[0].sheet;
                    let uv = sides[0].pts[1];
                    for u in [uv.x - TAU, uv.x, uv.x + TAU] {
                        assert!(
                            net.region_point(s, Vec2::new(u, uv.y)).unwrap().dist(p) < tol::LINEAR
                        );
                        // Same longitude but above both finite strips.
                        let above = 1. + (pitch * travel / TAU).max(0.) + pitch.abs();
                        assert!(net.region_point(s, Vec2::new(u, above)).is_none());
                    }
                }
                Ok(())
            })
            .unwrap();
        }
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
    let swept = crate::ctx::sweep::solid(&Ctx::NONE, &body, &motion, "sw").unwrap();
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
    let swept = crate::ctx::sweep::solid(&Ctx::NONE, &body, &motion, "sw").unwrap();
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
    let [curves, fits, assembly] = rep.seconds;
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
    format!(
        "{found}; {} unresolved contact boxes; seconds curves {curves:.1} fits {fits:.1} assembly {assembly:.1}\nwitness {:?} in {:.1} s",
        rep.unresolved, rep.witness, rep.witnessed
    )
}

fn built(body: &Brep, motion: &Motion) -> (Brep, Report) {
    let mut rep = Report::default();
    let b = events::sweep(&Ctx::NONE, body, motion, "sw", &mut rep).unwrap();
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
#[ignore = "extended sweep and independent reach checks"]
fn a_carved_tumbling_slotted_rod_holds_the_rod_and_is_bounded_by_its_reach() {
    let (body, motion) = (slotted_rod(), tumble(40.0));
    let (a, _) = built(&body, &motion);
    holds_the_body(&a, &body, &motion, &[0.0, 0.3, 0.5, 1.0]);
    bounds_the_reach(&a, &body, &motion);
}

#[test]
#[ignore = "extended sweep with a direct intersection check"]
fn a_carved_tumbling_slotted_rod_holds_the_rod_halfway() {
    let (body, motion) = (slotted_rod(), tumble(40.0));
    let (a, _) = built(&body, &motion);
    let mut placed = body.clone();
    placed.transform(&motion.rate(0.5).0);
    let common = crate::boolean::intersection(&a, &placed).unwrap();
    assert_eq!(check::check(&common), []);
    assert!((measure::volume(&common) / measure::volume(&body) - 1.).abs() < 1e-7);
}

/// The swept end circle meets the rod's side halfway along the motion.
/// Near parameters (0.5, 0.32) the march used to leave the circular
/// branch for another one, preventing the intersection curve from fitting.
#[test]
#[ignore = "extended intersection of a fitted sweep and a cylinder"]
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
    let hit = crate::boolean::ssi::intersect(&swept, &side, &bb, &mut seeds).unwrap();
    let crate::boolean::ssi::Ssi::Curves { curves, .. } = hit else {
        panic!("the swept end and the cylinder are distinct surfaces");
    };
    // At half travel both rotations are the identity. Check the
    // interior of the circular branch between the supplied seeds.
    let p = circle.eval(PI / 2.);
    assert!(curves.iter().any(|c| {
        let t = c.curve.project(p, c.range.0, c.range.1);
        c.curve.eval(t).dist(p) <= tol::LINEAR
    }));
}

#[test]
fn a_tumbling_l_holds_the_body_at_four_poses() {
    let (body, motion) = (super::ell(), tumble(40.0));
    let (a, _) = built(&body, &motion);
    holds_the_points(&a, &body, &motion, &[0., 0.3, 0.5, 1.]);
}

#[test]
#[ignore = "extended sweep and independent reach checks"]
fn a_carved_tumbling_stepped_block_holds_the_block_and_is_bounded_by_its_reach() {
    let (body, motion) = (super::slab_and_post(), tumble(40.0));
    let (a, _) = built(&body, &motion);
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

pub(super) fn proved_along(body: &Brep, motion: &Motion, taus: &[f64]) -> Report {
    let (a, report) = built(body, motion);
    bounds_the_reach(&a, body, motion);
    holds_the_body(&a, body, motion, taus);
    report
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
#[ignore = "extended sweep and independent reach checks"]
fn a_carved_tumbling_domed_block_holds_it_and_is_bounded_by_its_reach() {
    proved(&domed_block(), &[0.0, 0.3, 0.5, 1.0]);
}

#[test]
#[ignore = "extended sweep and independent reach checks"]
fn a_carved_tumbling_dimpled_block_holds_it_and_is_bounded_by_its_reach() {
    proved(&dimpled_block(), &[0.0, 0.3, 0.5, 1.0]);
}

#[test]
#[ignore = "extended sweep and independent reach checks"]
fn a_carved_tumbling_coned_block_holds_it_and_is_bounded_by_its_reach() {
    proved(&coned_block(), &[0.0, 0.3, 0.5, 1.0]);
}

#[test]
#[ignore = "extended sweep and independent reach checks"]
fn a_carved_tumbling_ring_quarter_holds_it_and_is_bounded_by_its_reach() {
    proved(&ring_quarter(), &[0.0, 0.3, 0.5, 1.0]);
}

#[test]
#[ignore = "extended sweep and independent reach checks"]
fn a_carved_tumbling_capsule_holds_it_and_is_bounded_by_its_reach() {
    // Two rulings of the cylinder graze, each going on into both balls' circles.
    assert_eq!(joins(&proved(&capsule_body(), &[0.0, 0.3, 0.5, 1.0])), 4);
}

#[test]
#[ignore = "extended sweep and independent reach checks"]
fn a_carved_tumbling_rounded_block_holds_it_and_is_bounded_by_its_reach() {
    // Beside two sides that the tumble leaves or runs into, and between two it grazes.
    let on = |a, b| joins(&proved(&rounded_block(a, b), &[0.0, 0.3, 0.5, 1.0]));
    assert_eq!(on("cube.end", "cube.v_min"), 0);
    assert_eq!(on("cube.start", "cube.u_min"), 2);
}

#[test]
#[ignore = "extended sweep and independent reach checks"]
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

#[test]
fn a_periodic_extrusions_bend_covers_both_sides_of_the_join() {
    use super::super::bend::Bend;
    use crate::{
        geom::{BSpline, Curve, Extrusion, Surface},
        math::{Vec2, Vec3},
    };
    let pts = [Vec3::X, Vec3::Y, -Vec3::X, -Vec3::Y];
    let b = BSpline::periodic_uniform(3, &pts).unwrap();
    let mut knots = b.knots().to_vec();
    knots[0] = knots[0].next_up();
    let changed = BSpline::periodic_cubic(knots, b.control_points().to_vec()).unwrap();
    let surface = |c| {
        Surface::Extrusion(Box::new(Extrusion {
            curve: Curve::BSpline(c),
            dir: Vec3::Z,
        }))
    };
    let window = (Vec2::new(-0.5, -1.), Vec2::new(0.5, 1.));
    assert!(Bend::of(&surface(changed), window).is_none());
    let s = surface(b);
    let bend = Bend::of(&s, window).unwrap();
    let Surface::Extrusion(e) = s else {
        unreachable!()
    };
    for u in [-0.25, 0., 0.25] {
        let (p, d, dd) = e.curve.d2(u);
        let bound = bend.most(p, crate::tol::LINEAR);
        assert!(bound.is_finite() && d.cross(dd).norm() / d.norm().powi(3) <= bound);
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
#[ignore = "extended sweep and independent reach checks"]
fn carved_tumbling_blocks_with_an_edge_of_two_kinds_hold_them_and_are_bounded_by_their_reach() {
    proved(&twisted_block(), &[0.0, 0.3, 0.5, 1.0]);
    proved(&feathered_block(0.0), &[0.0, 0.3, 0.5, 1.0]);
}

#[test]
fn a_carve_canceled_at_any_stage_says_so() {
    let (body, motion) = (cube(), tumble(75.0));
    let whole = Ctx::canceling_at(u64::MAX);
    crate::ctx::sweep::solid(&whole, &body, &motion, "sw").unwrap();
    for share in [0.0, 0.1, 0.3, 0.5, 0.9] {
        let at = 1 + (share * whole.polls() as f64) as u64;
        let got = crate::ctx::sweep::solid(&Ctx::canceling_at(at), &body, &motion, "sw");
        assert!(matches!(got, Err(crate::Error::Canceled)), "at {at}");
    }
}

#[test]
fn a_tumbling_slab_and_post_holds_the_body_at_four_poses() {
    let (body, motion) = (super::slab_and_post(), tumble(40.0));
    let swept = crate::sweep::solid(&body, &motion, "sw").unwrap();
    sound(&swept);
    holds_the_points(&swept, &body, &motion, &[0., 0.3, 0.5, 1.]);
}

#[test]
#[ignore = "extended sweep and independent reach checks"]
fn a_carved_tumbling_holed_block_is_bounded_by_its_reach() {
    let (body, motion) = (super::holed_block(), tumble(40.0));
    let (a, _) = built(&body, &motion);
    bounds_the_reach(&a, &body, &motion);
}

#[test]
#[ignore = "extended sweep and independent reach checks"]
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
#[ignore = "extended sweep and independent reach checks"]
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
        let b = crate::ctx::sweep::solid(&Ctx::NONE, &body, &super::screw(5.0), "sw").unwrap();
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
    let b = crate::ctx::sweep::solid(&Ctx::NONE, &body, &motion, "sw").unwrap();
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
#[ignore = "extended sweep and independent reach checks"]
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
        let b = crate::ctx::sweep::solid(&Ctx::NONE, &body, &super::screw(8.0), "sw").unwrap();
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
    let got = events::sweep(&Ctx::NONE, &body, &motion, "sw", &mut rep);
    eprintln!("{}", told(&rep));
    let b = got.unwrap();
    assert!(check::check(&b).is_empty());
    // Between the two places as high as the higher end, under the arc: `r²(θ + sin θ cos θ)`.
    let under = r * r * (high + high.sin() * high.cos());
    let above = under + w * r - w * r * low.cos() - 2.0 * r * high.sin() * r * high.cos();
    let want = d * (above + h * (w + r * (low.sin() + high.sin())));
    has_volume(&b, want);
    if low == high {
        // The bottom spans both end positions. Above it are two
        // vertical ends, two circular arcs and the flat top.
        let perimeter = 2. * (w + r * high.sin() + h + r * high);
        let area = 2. * want / d + perimeter * d;
        assert!((measure::area(&b) / area - 1.).abs() < 1e-9);
    }
}

#[test]
fn a_block_over_the_top_of_an_arc_has_the_volume_under_it() {
    over_an_arc(0.8, 0.7);
}

/// The same with the arc's two ends as high as each other: the block's bottom ends in the plane it
/// starts in, and the two places overlap on one planar face.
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
    let b = events::sweep(&Ctx::NONE, &body, &motion, "sw", &mut rep).unwrap();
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
        let b = events::sweep(&Ctx::NONE, &body, &motion, "sw", &mut rep).unwrap();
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
    let b = events::sweep(&Ctx::NONE, &body, &motion, "sw", &mut rep).unwrap();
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
#[ignore = "extended sweep and independent reach checks"]
fn a_rod_round_a_circle_it_touches_is_built_of_its_two_halves() {
    let (body, motion) = super::hard::case("rod round a circle");
    let mut rep = Report::default();
    let b = events::sweep(&Ctx::NONE, &body, &motion, "sw", &mut rep).unwrap();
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

/// What a solid joined of two is held to, a carve of the whole body and motion, on a rod built in
/// one: it takes the rod's sweep, and refuses that of one half of the rod and one with a ball left
/// out inside.
#[test]
fn a_solid_that_lacks_a_part_does_not_hold_against_the_whole() {
    let (body, motion) = super::hard::case("rod from its circle");
    let sweep = |b: &Brep| crate::ctx::sweep::solid(&Ctx::NONE, b, &motion, "sw").unwrap();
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
    let b = crate::ctx::sweep::solid(&Ctx::NONE, &body, &motion, "sw").unwrap();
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
    let b = crate::ctx::sweep::solid(&Ctx::NONE, &body, &motion, "sw").unwrap();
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
    let swept = crate::ctx::sweep::solid(&Ctx::NONE, &body, &motion, "sw").unwrap();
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
#[ignore = "extended sweep, trim and mesh checks"]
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
    pub(crate) fn replay(run: &Ctx, body: &Brep, motion: &Motion) -> crate::Result<Brep> {
        named(run, body, motion, "sw")
    }

    fn named(run: &Ctx, body: &Brep, motion: &Motion, feature: &str) -> crate::Result<Brep> {
        super::super::super::events::sweep(run, body, motion, feature, &mut Report::default())
    }

    #[test]
    #[ignore = "extended spherical trim and intersection checks"]
    fn turning_a_notched_ball_shortens_the_cut_at_each_latitude() {
        use crate::numeric::integrate;
        let (r, a, travel) = (0.6_f64, 0.18_f64, 0.6);
        let ball = crate::primitive::sphere(&Frame::WORLD, r, "ball").unwrap();
        let tool = block(
            &Frame::WORLD.translated(V::new(a, a, a)),
            V::new(1., 1., 0.95),
            "cut",
        )
        .unwrap();
        let body = crate::boolean::difference(&ball, &tool).unwrap();
        // In a slice at y the missing wedge narrows by the travel.
        // Its two straight sides meet on the bisector at `corner`.
        let half = (PI / 2. - travel) / 2.;
        let corner = a / half.sin();
        let top = (r * r - corner * corner).sqrt();
        let width = |y: f64| (r * r - y * y - a * a).sqrt() - corner * half.cos();
        let angle = |y: f64| half - (a / (r * r - y * y).sqrt()).asin();
        let mut section = |y: f64| angle(y) * (r * r - y * y) - a * width(y);
        let volume = 4. * PI * r.powi(3) / 3. - integrate(&mut section, a, top, tol::LINEAR);
        // Replace the missing spherical strip by the flat sides
        // and the floor at the first cut latitude.
        let mut change = |y| width(y) - r * angle(y);
        let area = 4. * PI * r * r + section(a) + 2. * integrate(&mut change, a, top, tol::LINEAR);
        // Interchanging y and z preserves the cut and reverses the
        // turn. The z axis meets the chart's collapsed pole edges.
        for (axis, to) in [(V::Y, -travel), (V::Y, travel), (V::Z, travel)] {
            let motion = Motion::Turn {
                origin: V::ZERO,
                axis,
                from: 0.,
                to,
            };
            let result = replay(&Ctx::NONE, &body, &motion).unwrap();
            sound(&result);
            assert!((measure::volume(&result) / volume - 1.).abs() < 1e-7);
            assert!((measure::area(&result) / area - 1.).abs() < 1e-7);
            check_intersections(&result, &body, &motion, measure::volume(&body));
        }
        // The entire cut lies strictly inside one quadrant. At least
        // one endpoint of a quarter turn supplies each missing point.
        let motion = Motion::Turn {
            origin: V::ZERO,
            axis: V::Z,
            from: 0.,
            to: PI / 2.,
        };
        let whole = replay(&Ctx::NONE, &body, &motion).unwrap();
        sound(&whole);
        assert!((measure::volume(&whole) / (4. * PI * r.powi(3) / 3.) - 1.).abs() < 1e-7);
        assert!((measure::area(&whole) / (4. * PI * r * r) - 1.).abs() < 1e-7);
        check_intersections(&whole, &body, &motion, measure::volume(&body));
    }

    #[test]
    #[ignore = "extended spherical trim and intersection checks"]
    fn a_notch_meeting_the_outer_meridian_keeps_its_circular_orbits() {
        use crate::numeric::integrate;
        let (r, a) = (0.6_f64, 0.18_f64);
        let offset = V::new(2., 0.7, -0.4);
        let frame = Frame::WORLD;
        let ball = crate::primitive::sphere(&frame, r, "ball").unwrap();
        let tool = block(
            &frame.translated(V::new(a, a, a)),
            V::new(1., 1., 0.95),
            "cut",
        )
        .unwrap();
        let mut body = crate::boolean::difference(&ball, &tool).unwrap();
        body.transform(&crate::math::Transform::translation(offset));
        // At height z above the centre, the farthest point of the
        // disk lies in the notch from a to top. The surviving maximum
        // is on y=a since the x offset exceeds the y offset.
        let d = offset.x.hypot(offset.y);
        let top = (r * r - (a * d / offset.y).powi(2)).sqrt();
        let outer = |z: f64| d + (r * r - z * z).sqrt();
        let x = |z: f64| (r * r - z * z - a * a).sqrt();
        let rim = |z: f64| (offset.x + x(z)).hypot(offset.y + a);
        let mut lost = |z: f64| PI * (outer(z).powi(2) - rim(z).powi(2));
        let volume = TAU * d * PI * r * r - integrate(&mut lost, a, top, tol::LINEAR);
        // Replace the outer strip by the swept rim and the flat
        // annulus at the floor of the notch.
        let mut change = |z: f64| {
            let slope = -(offset.x + x(z)) * z / (x(z) * rim(z));
            TAU * (rim(z) * slope.hypot(1.) - outer(z) * r / (outer(z) - d))
        };
        let area = TAU * d * TAU * r + lost(a) + integrate(&mut change, a, top, tol::LINEAR);
        // The same thin floor annulus starts at a different point
        // relative to the outer circle's chords in the reverse turn.
        for to in [TAU, -TAU] {
            let motion = Motion::Turn {
                origin: V::ZERO,
                axis: V::Z,
                from: 0.,
                to,
            };
            let result = replay(&Ctx::NONE, &body, &motion).unwrap();
            sound(&result);
            assert!((measure::volume(&result) / volume - 1.).abs() < 1e-7);
            assert!((measure::area(&result) / area - 1.).abs() < 1e-7);
            assert!(
                result
                    .edge_ids()
                    .all(|e| matches!(result.edge(e).curve, Some(crate::geom::Curve::Circle(_))))
            );
            check_intersections(&result, &body, &motion, measure::volume(&body));
        }

        // Every orbit meets the ball in an angle at most 2 asin(r/d).
        // Once the travel exceeds that width, gaps within the notch
        // close. Until the ends meet, increasing travel adds a sector
        // of the full sweep while leaving both end caps unchanged.
        assert!(2. * (r / d).asin() < PI / 2.);
        let partial = |to| {
            let motion = Motion::Turn {
                origin: V::ZERO,
                axis: V::Z,
                from: 0.,
                to,
            };
            let part = replay(&Ctx::NONE, &body, &motion).unwrap();
            sound(&part);
            check_intersections(&part, &body, &motion, measure::volume(&body));
            (measure::volume(&part), measure::area(&part))
        };
        let (v1, a1) = partial(PI / 2.);
        let (v2, a2) = partial(PI);
        assert!(((v2 - v1) * 4. / volume - 1.).abs() < 1e-7);
        assert!(((a2 - a1) * 4. / area - 1.).abs() < 1e-7);
    }

    #[test]
    #[ignore = "extended turns of a blind-drilled cylinder"]
    fn a_turn_leaves_only_the_common_lens_of_the_blind_holes() {
        let (r, h, b, depth) = (0.6, 1.5, 0.1, 0.4);
        let offset = V::new(0.08, 0.07, 0.);
        let rod = cylinder(&Frame::WORLD, r, h, "rod").unwrap();
        let tool = cylinder(
            &Frame::WORLD.translated(offset + V::Z * (h - depth)),
            b,
            h,
            "drill",
        )
        .unwrap();
        let body = crate::boolean::difference(&rod, &tool).unwrap();
        // The drill misses the axis. Every point in both end disks
        // of a quarter turn lies in the positive quadrant relative
        // to their centre directions. Its distance to the moving
        // centre is greatest at an end. Opposite disks are disjoint.
        let alpha = (offset.norm() / (2_f64.sqrt() * b)).acos();
        for to in [PI / 2., -TAU] {
            let motion = Motion::Turn {
                origin: V::ZERO,
                axis: V::Z,
                from: 0.,
                to,
            };
            let swept = replay(&Ctx::NONE, &body, &motion).unwrap();
            assert_eq!(check::check(&swept), []);
            let angle = if to.abs() == TAU { 0. } else { 2. * alpha };
            let lens = b * b * (angle - angle.sin());
            let volume = PI * r * r * h - depth * lens;
            let area = TAU * r * (r + h) + 2. * b * angle * depth;
            assert!((measure::volume(&swept) / volume - 1.).abs() < 1e-7);
            assert!((measure::area(&swept) / area - 1.).abs() < 1e-7);
        }
    }

    #[test]
    fn a_plane_through_the_turn_axis_needs_both_half_balls() {
        let rod = cylinder(&Frame::WORLD, 1., 2., "rod").unwrap();
        let point = V::X * 0.75;
        for (to, offset, inside) in [
            (PI, 0., true),
            (-TAU, 0., true),
            (PI - tol::ANGULAR, 0., false),
            (TAU, -tol::LINEAR, false),
        ] {
            let motion = Motion::Turn {
                origin: V::Z * offset,
                axis: V::X,
                from: 0.,
                to,
            };
            moved(&Ctx::NONE, &rod, &motion, &mut |stock| {
                let net = stock.net(0.5)?;
                // The side is a quarter unit from this point. A
                // point on the rim has no such interior margin.
                let depth = net.axis_depth(point, 0.5);
                assert_eq!(depth.is_some(), inside);
                if let Some(d) = depth {
                    assert!((0.25 - tol::LINEAR..=0.25).contains(&d));
                }
                assert!(net.axis_depth(V::X, 0.5).is_none());
                Ok(())
            })
            .unwrap();
        }
    }

    #[test]
    fn a_radial_cylinders_inner_end_meets_both_flat_walls() {
        let (a, b, r) = (3_f64, 5_f64, 1_f64);
        let frame = Frame::new(V::X * a, V::X, V::Y).unwrap();
        let body = cylinder(&frame, r, b - a, "pin").unwrap();
        let outer = b.hypot(r);
        for angle in [PI / 2., -PI / 2.] {
            let motion = Motion::Turn {
                origin: V::ZERO,
                axis: V::Z,
                from: 0.,
                to: angle,
            };
            let swept = replay(&Ctx::NONE, &body, &motion).unwrap();
            sound(&swept);
            // At height z the rectangle [a,b] × [-h,h], h²=r²-z²,
            // adds (b-2a)h + (b²+h²)atan(h/b) to the annular sector
            // from a to hypot(b,h). Integrate the atan term by parts.
            let want = angle.abs() * r * (b * b - a * a + 2. * r * r / 3.)
                + PI * r * r * (2. * b / 3. - a)
                + 2. * PI * outer * outer * r * r / (3. * (outer + b));
            volume_within(&swept, want, tol::LINEAR * want);
        }
    }

    #[test]
    fn a_radial_diameter_bounds_the_turn_of_an_extruded_arc() {
        use crate::profile::{NamedSegment, Profile};
        let (d, r, h) = (7., 0.75, 1.25);
        let profile = Profile::outline(vec![
            NamedSegment::arc(Vec2::new(d, 0.), r, PI, PI, "round"),
            NamedSegment::line(Vec2::new(d + r, 0.), Vec2::new(d - r, 0.), "flat"),
        ]);
        let body = crate::sweep::extrude(&profile, &Frame::WORLD, h, "half").unwrap();
        for angle in [2.5, -2.5] {
            let motion = Motion::Turn {
                origin: V::ZERO,
                axis: V::Z,
                from: -1.,
                to: -1. + angle,
            };
            let swept = replay(&Ctx::NONE, &body, &motion).unwrap();
            sound(&swept);
            let section = PI * r * r / 2. + 2. * d * r * angle.abs();
            let perimeter = PI * r + 2. * r + 2. * d * angle.abs();
            volume_within(&swept, h * section, tol::LINEAR * section);
            check_intersections(&swept, &body, &motion, PI * r * r * h / 2.);
            for radius in [d - r, d + r] {
                let rims = swept.edge_ids().filter(|&id| {
                    matches!(&swept.edge(id).curve, Some(crate::geom::Curve::Circle(c))
                        if (c.radius - radius).abs() < tol::LINEAR)
                });
                assert_eq!(rims.count(), 2);
            }
            assert!(
                (measure::area(&swept) - 2. * section - h * perimeter).abs()
                    < tol::LINEAR * perimeter
            );
        }
    }

    #[test]
    fn a_half_cylinder_turned_about_a_parallel_axis_keeps_one_half_disk() {
        let center = V::X * 5.;
        let drum = cylinder(&Frame::WORLD.translated(center), 1., 1., "drum").unwrap();
        let cut = block(
            &Frame::WORLD.translated(center - V::new(2., 2., 1.)),
            V::new(4., 2., 3.),
            "cut",
        )
        .unwrap();
        let body = crate::boolean::intersection(&drum, &cut).unwrap();
        for angle in [PI / 2., -PI / 2.] {
            let motion = Motion::Turn {
                origin: V::ZERO,
                axis: V::Z,
                from: 0.,
                to: angle,
            };
            let swept = replay(&Ctx::NONE, &body, &motion).unwrap();
            sound(&swept);
            let want = PI / 2. + 2. * center.norm() * angle.abs();
            volume_within(&swept, want, tol::LINEAR * want);
        }
    }

    #[test]
    fn a_turn_joins_the_grazing_faces_at_a_pointed_shafts_rim() {
        let center = V::X * 6.;
        let frame = Frame::new(center, -V::Y, V::X).unwrap();
        let section = crate::profile::Profile::polygon(
            &[
                Vec2::ZERO,
                Vec2::new(1., 1.),
                Vec2::new(1., 3.),
                Vec2::new(0., 3.),
            ],
            &["tip", "shaft", "end", "axis"],
        );
        let body = crate::sweep::revolve(&section, &frame, center, V::Z, TAU, "shaft").unwrap();
        for angle in [PI / 2., -PI / 2.] {
            let motion = Motion::Turn {
                origin: V::ZERO,
                axis: V::Z,
                from: 0.,
                to: angle,
            };
            let swept = replay(&Ctx::NONE, &body, &motion).unwrap();
            sound(&swept);
            // Each disk of radius r adds a band of width 2r along
            // the arc of its centre. The tip's radius grows from 0 to 1.
            let arc = center.norm() * angle.abs();
            let want = PI / 3. + arc + 2. * (PI + 2. * arc);
            volume_within(&swept, want, tol::LINEAR * want);
            // Two end caps and the inner and outer grazing walls.
            let cones = swept
                .face_ids()
                .filter(|&f| matches!(swept.face(f).surface, Surface::Cone(_)));
            assert_eq!(cones.count(), 4);
        }
    }

    #[test]
    #[ignore = "extended occupancy check on short conical trims"]
    fn a_notched_cone_has_one_orbit_at_the_split_rim() {
        use crate::numeric::integrate;
        let cone =
            crate::primitive::cone(&Frame::WORLD.translated(V::X * 4.5), 0.6, 0.3, 1.5, "cone")
                .unwrap();
        let corner = Frame::new(V::new(4.8, 0.5, -1.), V::Z, V::X - V::Y).unwrap();
        let tool = block(&corner, V::new(2., 2., 5.), "cut").unwrap();
        let body = crate::boolean::difference(&cone, &tool).unwrap();
        let motion = Motion::Turn {
            origin: V::ZERO,
            axis: V::Z,
            from: 0.,
            to: 2.,
        };
        let swept = replay(&Ctx::NONE, &body, &motion).unwrap();
        sound(&swept);
        // On each orbit the turn exceeds the angular width of the
        // disk. A cut shortens the swept arc only where the leading
        // rim lies inside both half planes x+y >= .8 and y-x <= .2
        // in coordinates relative to the disk centre.
        let mut missing = |r: f64| {
            let span = (2. * r * r - 0.64).sqrt();
            let lo = ((0.8 - span) / 2.).max(((2. * r * r - 0.04).sqrt() - 0.2) / 2.);
            let hi = (0.8 + span) / 2.;
            // R is the orbit radius at rim abscissa x, R dR = 4.5 dx.
            let mut strip = |x: f64| {
                let orbit = (4.5 * 4.5 + 9. * x + r * r).sqrt();
                let tip = (r * r - x * x).sqrt().atan2(4.5 + x);
                let cut = PI / 4. - (5.3 / (2_f64.sqrt() * orbit)).acos();
                4.5 * (tip - cut)
            };
            integrate(&mut strip, lo, hi, tol::LINEAR)
        };
        // Split at the cutter corner, and use |dz/dr| = 5.
        let deficit = 5.
            * (integrate(&mut missing, 0.32_f64.sqrt(), 0.34_f64.sqrt(), tol::LINEAR)
                + integrate(&mut missing, 0.34_f64.sqrt(), 0.6, tol::LINEAR));
        let full = PI * 1.5 * (0.36 + 0.18 + 0.09) / 3. + 1.5 * 0.9 * 4.5 * 2.;
        volume_within(&swept, full - deficit, tol::LINEAR);
        // The uncut sweep has the same outer radius and height. The
        // witness must still see the missing cut near the final pose.
        let filled = replay(&Ctx::NONE, &cone, &motion).unwrap();
        let short = super::super::super::tracks::spans(&body)
            .map(|(_, span)| span)
            .fold(f64::INFINITY, f64::min);
        let err = moved(&Ctx::NONE, &body, &motion, &mut |stock| {
            stock.hold(&filled, short / (2. * 3f64.sqrt()), &mut Report::default())
        })
        .unwrap_err();
        assert!(
            err.to_string().contains("disagrees with the carve"),
            "{err}"
        );
    }

    #[test]
    fn a_turn_fills_the_corner_orbits_but_leaves_the_axial_drill() {
        let bar = block(
            &Frame::WORLD.translated(V::new(-0.5, -0.5, 0.)),
            V::new(1., 1., 2.),
            "bar",
        )
        .unwrap();
        let drill = cylinder(&Frame::WORLD.translated(V::Z * 1.8), 0.15, 1., "drill").unwrap();
        let body = crate::boolean::difference(&bar, &drill).unwrap();
        for to in [1.5_f64, 1.6, 2., 3., 5., 6.2] {
            let motion = Motion::Turn {
                origin: V::ZERO,
                axis: V::Z,
                from: 0.,
                to,
            };
            let swept = replay(&Ctx::NONE, &body, &motion).unwrap();
            sound(&swept);
            // The four corner sectors contribute w. On either side of
            // each remaining gap integrate (sec(t)/2)^2 / 2 from w/2
            // to pi/4. The axial drill is invariant at every height.
            let w = to.min(PI / 2.);
            let volume = 2. * (w + 1. - (w / 2.).tan()) - PI * 0.15_f64.powi(2) * 0.2;
            volume_within(&swept, volume, tol::LINEAR);
        }
    }

    #[test]
    fn a_held_rim_continues_across_overlapping_corner_orbits() {
        let at = |x, y, z| Frame::WORLD.translated(V::new(x, y, z));
        let bar = block(&at(-0.5, -0.5, 0.), V::new(1., 1., 2.), "bar").unwrap();
        let check = |cut: Brep, to, missing| {
            let body = crate::boolean::difference(&bar, &cut).unwrap();
            let motion = Motion::Turn {
                origin: V::ZERO,
                axis: V::Z,
                from: 0.,
                to,
            };
            let swept = replay(&Ctx::NONE, &body, &motion).unwrap();
            sound(&swept);
            // A quarter turn covers the disk of squared radius 1/2
            // wherever the four corner rays survive.
            volume_within(&swept, PI - missing, tol::LINEAR);
        };

        // The two end holes are disjoint. Both lie inside the
        // inscribed disk, so the other end fills each one.
        check(
            cylinder(&at(0.25, 0.2, 1.8), 0.1, 1., "hole").unwrap(),
            1.6,
            0.,
        );
        // When the hole contains the axis, the part left empty is
        // the intersection of the moving disks. Over the opposite
        // sector its radius is r-d. Elsewhere integrate the squared
        // radial reach of the farther end disk from h to pi:
        // (d cos(t) + sqrt(r² - d² sin²(t)))².
        let (d, r, h) = (0.1_f64.hypot(0.05), 0.15_f64, 1_f64);
        let x = d * h.sin();
        let empty = h * (r - d).powi(2) + r * r * (PI - h - (x / r).asin())
            - x * (d * h.cos() + (r * r - x * x).sqrt());
        check(
            cylinder(&at(0.1, 0.05, 1.8), r, 1., "hole").unwrap(),
            2. * h,
            0.2 * empty,
        );
        // For the slot, intersect the strips of half-width a over
        // the turn. In each half circle the limiting radius is a
        // over the swept angle and a sec(t) in the remaining gap.
        let w = 2_f64;
        check(
            block(&at(-0.1, -1., 1.8), V::new(0.2, 2., 1.), "slot").unwrap(),
            w,
            0.2 * 0.1_f64.powi(2) * (w + 2. / (w / 2.).tan()),
        );
        // The notch leaves a gap g between the adjacent surviving
        // corner arcs. On either half the nearer end side reaches
        // sec(pi/4 - t)/2, beyond either new notch vertex.
        let g = PI - 3.;
        check(
            block(&at(0.3, 0.3, -1.), V::new(1., 1., 4.), "notch").unwrap(),
            3.,
            2. * (g / 4. - (1. - (PI / 4. - g / 2.).tan()) / 4.),
        );
        // Even above the step the two surviving corner rays cover
        // every longitude once travel exceeds three quarters of a turn.
        check(
            block(&at(0.2, -1., 1.5), V::new(1., 2., 1.), "step").unwrap(),
            5.,
            0.,
        );
        // Each pocket wall grazes the inscribed cylinder. The
        // intersection of all pocket positions is its disk.
        check(
            block(&at(-0.15, -0.15, 1.8), V::new(0.3, 0.3, 1.), "pocket").unwrap(),
            5.,
            PI * 0.15_f64.powi(2) * 0.2,
        );
    }

    #[test]
    fn projected_corner_heights_keep_both_rims_of_an_inclined_turn() {
        let at = |x, y, z| Frame::WORLD.translated(V::new(x, y, z));
        let bar = block(&at(-0.5, -0.5, 0.), V::new(1., 1., 2.), "bar").unwrap();
        let hole = cylinder(&at(0.25, 0.2, 1.8), 0.1, 1., "hole").unwrap();
        let mut body = crate::boolean::difference(&bar, &hole).unwrap();
        let t = crate::math::Transform::rotation(V::ZERO, V::new(1., 2., 2.) / 3., -1.13);
        body.transform(&t);
        let from = 0.31;
        let motion = Motion::Turn {
            origin: V::ZERO,
            axis: t.vector(V::Z),
            from,
            to: from - 2.,
        };
        let swept = replay(&Ctx::NONE, &body, &motion).unwrap();
        sound(&swept);
        // The end holes are disjoint and inside the inscribed disk.
        // Both rims of the outer cylinder have squared radius 1/2.
        volume_within(&swept, PI, tol::LINEAR);
    }

    #[test]
    fn tilted_turns_keep_the_finite_rims_of_the_cut() {
        use crate::math::Transform;
        let at = |x, y, z| Frame::WORLD.translated(V::new(x, y, z));
        let bar = block(&at(-0.5, -0.5, 0.), V::new(1., 1., 2.), "bar").unwrap();
        let check = |cut: Brep, t: Transform, to, missing| {
            let mut body = crate::boolean::difference(&bar, &cut).unwrap();
            body.transform(&t);
            let motion = Motion::Turn {
                origin: t.point(V::ZERO),
                axis: t.vector(V::Z),
                from: 0.,
                to,
            };
            let swept = replay(&Ctx::NONE, &body, &motion).unwrap();
            sound(&swept);
            volume_within(&swept, PI - missing, tol::LINEAR);
        };
        let tilt = Transform::rotation(V::ZERO, V::X, PI / 6.);
        // Over five radians the surviving corner rays cover every
        // longitude at each height. Only the inscribed pocket remains.
        check(
            block(&at(0.3, 0.3, -1.), V::new(1., 1., 4.), "notch").unwrap(),
            tilt,
            5.,
            0.,
        );
        check(
            block(&at(0.2, -1., 1.5), V::new(1., 2., 1.), "step").unwrap(),
            tilt,
            5.,
            0.,
        );
        check(
            block(&at(-0.15, -0.15, 1.8), V::new(0.3, 0.3, 1.), "pocket").unwrap(),
            tilt,
            5.,
            PI * 0.15_f64.powi(2) * 0.2,
        );
        let offset = Transform::rotation(
            V::new(1., 2., 0.),
            V::new(0.3, -0.5, 0.8).unit().unwrap(),
            0.9,
        );
        // Integrate the squared limiting slot radius as above.
        let w = 1.6_f64;
        check(
            block(&at(-0.1, -1., 1.8), V::new(0.2, 2., 1.), "slot").unwrap(),
            offset,
            w,
            0.2 * 0.1_f64.powi(2) * (w + 2. / (w / 2.).tan()),
        );
    }

    #[test]
    fn moving_the_axis_with_the_part_preserves_the_turn_volume() {
        use crate::math::Transform;
        let at = |x, y, z| Frame::WORLD.translated(V::new(x, y, z));
        let bar = block(&at(-0.5, -0.5, 0.), V::new(1., 1., 2.), "bar").unwrap();
        let cut = |x, width, depth: f64| {
            let tool = block(&at(x, -depth / 2., 1.8), V::new(width, depth, 1.), "cut").unwrap();
            crate::boolean::difference(&bar, &tool).unwrap()
        };
        let slot = cut(-0.1, 0.2, 2.);
        let pocket = cut(-0.15, 0.3, 0.3);
        let offset = Transform::translation(V::new(8.3, -66.1, 46.7));
        let tilt = Transform::rotation(
            V::new(50., -30., 20.),
            V::new(-0.7, 0.2, 0.4).unit().unwrap(),
            2.1,
        );
        // All four corner rays together cover the outer cylinder.
        // Above the cut floor, intersect the moving slot or square
        // as in the upright turn. The slot becomes a disk at pi.
        for (part, t, to, missing) in [
            (&bar, offset, 1.6, 0.),
            (&slot, offset, 5., 0.2 * PI * 0.1_f64.powi(2)),
            (
                &slot,
                tilt,
                3.,
                0.2 * 0.1_f64.powi(2) * (3. + 2. / 1.5_f64.tan()),
            ),
            (&pocket, tilt, 1.6, 0.2 * PI * 0.15_f64.powi(2)),
        ] {
            let mut body = part.clone();
            body.transform(&t);
            let motion = Motion::Turn {
                origin: t.point(V::ZERO),
                axis: t.vector(V::Z),
                from: 0.,
                to,
            };
            let swept = replay(&Ctx::NONE, &body, &motion).unwrap();
            sound(&swept);
            volume_within(&swept, PI - missing, tol::LINEAR);
        }
    }

    #[test]
    fn a_turn_across_the_stem_uses_both_sections_of_a_tee() {
        for (a, width, y, depth, z, foot, l, span, base, stem, to) in [
            (
                1.35_f64, 1.37, -0.6, 1.04, -0.26_f64, 0.32, -0.29, 0.31, 0.06, 0.73, 0.79_f64,
            ),
            (
                2.66, 0.96, -0.9, 1.32, -0.27, 0.2, -0.5, 0.4, -0.07, 0.47, 2.52,
            ),
            // The farthest corner now belongs to the foot in both
            // sections. Opposite walks must share the cap segment.
            (3., 1., -0.5, 1., -0.6, 0.4, -0.25, 0.5, -0.2, 0.6, 1.2),
            // A shallow crossing falls just before a trace sample.
            // The short outer arc must end without doubling back.
            (
                2.124973,
                0.631123,
                -0.320437,
                0.648575,
                -1.335437,
                0.389863,
                -0.223151,
                0.25943,
                -1.335437 + 0.389863,
                1.057879,
                1.456777,
            ),
        ] {
            let slab = |y, z, d, h, name| {
                block(
                    &Frame::WORLD.translated(V::new(a, y, z)),
                    V::new(width, d, h),
                    name,
                )
                .unwrap()
            };
            let body = crate::boolean::union(
                &slab(y, z, depth, foot, "foot"),
                &slab(l, base, span, stem, "stem"),
            )
            .unwrap();
            // At fixed y the section is one rectangle. Every radius
            // gains the turn angle. When the rectangle straddles z=0
            // its outer side also sweeps over a circular segment.
            let area = |h: f64| {
                let b = a + width;
                let high = z + h;
                let far = (-z).max(high);
                let near = (-high).max(0.);
                let m = (-z).min(high).max(0.);
                let angle = (m / b).atan();
                assert!(2. * angle < to && to + high.atan2(a) - z.atan2(a) < TAU);
                width * h
                    + to * (b * b + far * far - a * a - near * near) / 2.
                    + (b * b + m * m) * angle
                    - b * m
            };
            let volume = (depth - span) * area(foot) + span * area(foot + stem);
            for (from, to) in [(0., to), (to, 0.)] {
                let motion = Motion::Turn {
                    origin: V::ZERO,
                    axis: V::Y,
                    from,
                    to,
                };
                let swept = replay(&Ctx::NONE, &body, &motion).unwrap();
                sound(&swept);
                volume_within(&swept, volume, tol::LINEAR);
            }
        }
    }

    #[test]
    fn separate_ledges_bound_a_turn_of_an_upright_tee() {
        let (a, width, w) = (2.401366_f64, 0.669774, 1.551513);
        let b = a + width;
        let slab = |y, z, depth, height, name| {
            block(
                &Frame::WORLD.translated(V::new(a, y, z)),
                V::new(width, depth, height),
                name,
            )
            .unwrap()
        };
        let foot = slab(-0.239305, -0.429310, 1.087196, 0.554280, "foot");
        let stem = slab(0.086854, 0.124970, 0.326159, 1.293321, "stem");
        let body = crate::boolean::union(&foot, &stem).unwrap();
        // Each radius gains w radians. The foot also fills the
        // circular segment beyond x=b between y=±0.239305: the
        // widest gap, twice atan(0.239305/b), is smaller than w.
        let area = |y: f64, depth: f64| {
            let inner = a * a + y.max(0.).powi(2);
            let outer = b * b + (y + depth).powi(2);
            width * depth + w * (outer - inner) / 2.
        };
        let d = 0.239305;
        let gap = (b * b + d * d) * (d / b).atan() - b * d;
        let volume = (area(-d, 1.087196) + gap) * 0.554280 + area(0.086854, 0.326159) * 1.293321;
        let check = |body: &Brep, origin, axis| {
            let motion = Motion::Turn {
                origin,
                axis,
                from: 0.,
                to: w,
            };
            let swept = replay(&Ctx::NONE, body, &motion).unwrap();
            sound(&swept);
            volume_within(&swept, volume, tol::LINEAR);
            // Each axial ruling has constant radius in either frame.
            assert!(swept.face_ids().all(|f| matches!(
                swept.face(f).surface,
                Surface::Plane(_) | Surface::Cylinder(_)
            )));
        };
        check(&body, V::ZERO, V::Z);
        let t = crate::math::Transform::rotation(
            V::new(1., 2., 0.),
            V::new(0.3, -0.5, 0.8).unit().unwrap(),
            0.9,
        );
        let mut tilted = body;
        tilted.transform(&t);
        check(&tilted, t.point(V::ZERO), t.vector(V::Z));
    }

    #[test]
    fn a_reflected_ledge_continues_past_the_end_of_a_shared_trim() {
        let at = |y, z| Frame::WORLD.translated(V::new(3., y, z));
        let foot = block(&at(-0.6, 0.), V::new(1., 1.1, 0.5), "foot").unwrap();
        let stem = block(&at(0.1, 0.5), V::new(1., 0.2, 1.), "stem").unwrap();
        let body = crate::boolean::union(&foot, &stem).unwrap();
        // At x=4 the point y=0.3 is reached again from y=-0.3
        // on the opposite ledge. As above, the foot fills the
        // segment with half chord 0.5. The stem has no such gap.
        let gap = (16. + 0.25) * 0.125_f64.atan() - 4. * 0.5;
        let foot_area = 1.1 + (16. + 0.36 - 9.) + gap;
        let stem_area = 0.2 + (16. + 0.09 - 9. - 0.01);
        for (from, to) in [(0., 2.), (2., 0.)] {
            let motion = Motion::Turn {
                origin: V::ZERO,
                axis: V::Z,
                from,
                to,
            };
            let swept = replay(&Ctx::NONE, &body, &motion).unwrap();
            sound(&swept);
            volume_within(&swept, 0.5 * foot_area + stem_area, tol::LINEAR);
        }
    }

    #[test]
    fn a_turn_joins_the_stem_and_foot_at_their_common_radius() {
        let foot = block(
            &Frame::WORLD.translated(V::new(2., 0., -0.5)),
            V::new(1., 1., 0.6),
            "foot",
        )
        .unwrap();
        let stem = block(
            &Frame::WORLD.translated(V::new(2.3, 0., 0.1)),
            V::new(0.3, 1., 1.4),
            "stem",
        )
        .unwrap();
        let body = crate::boolean::union(&foot, &stem).unwrap();
        let motion = Motion::Turn {
            origin: V::ZERO,
            axis: V::Y,
            from: 0.,
            to: 1.,
        };
        let swept = replay(&Ctx::NONE, &body, &motion).unwrap();
        sound(&swept);
        // In the xz section (2.6,1.5) and (3,0.1) share a radius.
        // The gap between the stem and foot is widest there, less
        // than one radian. Its area is the sector less two triangles.
        // From radius 3 up to this same radius the foot itself has
        // two arcs. The gap between them is the circular segment
        // beyond x = 3. Every radius gains one radian as well.
        let gap = 1.5_f64.atan2(2.6) - 0.1_f64.atan2(3.);
        let filled = (9.01 * gap - 2.6 * 1.4 - 0.1 * 0.4) / 2.;
        let segment = 9.01 * 0.1_f64.atan2(3.) - 0.3;
        let volume = 0.6 + 0.3 * 1.4 + filled + segment + (9.25 - 4.) / 2.;
        volume_within(&swept, volume, tol::LINEAR);
    }

    #[test]
    fn a_screw_can_share_a_wall_taller_than_its_pitch() {
        let bar = block(
            &Frame::WORLD.translated(V::new(-0.5, -0.5, 0.)),
            V::new(1., 1., 2.),
            "bar",
        )
        .unwrap();
        let rise = 0.2;
        for travel in [2., 5.] {
            let motion = rising_motion(0., travel, rise);
            let swept = replay(&Ctx::NONE, &bar, &motion).unwrap();
            sound(&swept);
            // As in the drilled turn, a section spanning w radians has
            // area w + 1 - tan(w/2) until w reaches pi/2. Integrate
            // over both ends (dz = rise dw); the middle is a disk.
            let end = PI * PI / 8. + PI / 2. - 2_f64.ln();
            let middle = 2. + rise * (travel - PI);
            volume_within(&swept, middle * PI / 2. + 2. * rise * end, tol::LINEAR);
        }
    }

    #[test]
    fn the_outer_screw_wall_counts_each_overlap_once() {
        let body = block(
            &Frame::WORLD.translated(V::new(2., -1., 0.)),
            V::new(1., 2., 1.),
            "bar",
        )
        .unwrap();
        let travel = 1.25 * TAU;
        let rise = 1.05 / TAU;
        let motion = rising_motion(0., travel, rise);
        let swept = replay(&Ctx::NONE, &body, &motion).unwrap();
        sound(&swept);
        // The two outer vertical edges each sweep a unit-high
        // parallelogram. The intersections on neighbouring turns
        // are disjoint because the pitch exceeds the height.
        let r = 3_f64.hypot(1.);
        let a = 2. * (1_f64 / 3.).atan();
        let overlap = |u: f64| (travel - u) * (1. - rise * u);
        let want = r * (2. * travel - overlap(a) - overlap(TAU - a));
        let area:f64=swept.face_ids().filter(|&f|
            matches!(&swept.face(f).surface,Surface::Cylinder(c) if (c.radius-r).abs()<tol::LINEAR)
        ).map(|f|measure::face_area(&swept,f)).sum();
        assert!(
            (area / want - 1.).abs() < tol::LINEAR / r,
            "{area} vs {want}"
        );
    }

    #[test]
    fn two_outer_edges_of_an_inclined_screw_share_a_cylinder() {
        let f = Frame::new(V::ZERO, V::new(1., 2., 2.), V::new(2., -2., 1.)).unwrap();
        let (b, c, w, height) = (2.5_f64, 3.5_f64, 0.5_f64, 1.);
        let base = f.translated(f.x * b - f.y * w + f.z * 2.);
        let body = block(&base, V::new(c - b, 2. * w, height), "bar").unwrap();
        let (h, travel) = (4. / TAU, 2. * TAU);
        let motion = Motion::Screw {
            screw: crate::sweep::Helix {
                origin: V::ZERO,
                axis: f.z,
                rise: h,
                sign: 1.,
            },
            from: 0.,
            to: travel,
        };
        let swept = replay(&Ctx::NONE, &body, &motion).unwrap();
        sound(&swept);
        let cylinders = swept
            .face_ids()
            .filter(|&f| matches!(swept.face(f).surface, Surface::Cylinder(_)));
        assert_eq!(cylinders.count(), 2);
        // At radius r the source spans angles ±[l,u]. In (angle,z−h*angle)
        // the sweep adds travel times the projected height (height+2hu),
        // and fills a gap 2l over the common height height−2hl beyond c.
        // Integrate against r dr; u switches from acos(b/r) to asin(w/r)
        // at hypot(b,w), and l = acos(c/r) beyond c. Turns are disjoint.
        let r = c.hypot(w);
        let a = (w / c).atan();
        let y = r * r * a;
        let projected = height * (r * r - b * b) / 2. + h * (y + w * (c - 2. * b));
        let gap = height * (y - c * w) - 2. * h * (y * a - 2. * c * (w * a - c * (r / c).ln()));
        let want = 2. * w * height * (c - b) + travel * projected + gap;
        volume_within(&swept, want, tol::LINEAR / height * want);
    }

    #[test]
    #[ignore = "extended sweep with direct intersection checks"]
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
    fn a_long_transverse_slide_keeps_the_outer_meridians() {
        let (major, r, length) = (10., 3., 24.);
        let body = crate::primitive::torus(&Frame::WORLD, major, r, "ring").unwrap();
        let motion = Motion::Slide(V::X * length);
        let swept = replay(&Ctx::NONE, &body, &motion).unwrap();
        sound(&swept);
        // Every horizontal section is a stadium of radius
        // major + sqrt(r²-z²), even at the two flat ends.
        let want = PI * (2. * r * major * major + PI * major * r * r + 4. * r * r * r / 3.)
            + 2. * length * (2. * r * major + PI * r * r / 2.);
        volume_within(&swept, want, tol::LINEAR * want);
        assert!(swept.face_ids().all(|f| matches!(
            swept.face(f).surface,
            Surface::Plane(_) | Surface::Torus(_) | Surface::Cylinder(_)
        )));
    }

    #[test]
    #[ignore = "extended sweep with direct intersection checks"]
    fn a_sliding_ring_can_keep_or_fill_its_hole() {
        let (body, _) = super::super::hard::case("ring slid by two slides");
        for length in [2., 5.] {
            let motion = Motion::Slide(V::X * length);
            let result = replay(&Ctx::new(), &body, &motion).unwrap();
            assert_eq!(check::check(&result), []);
            check_ring_slide(&result, &body, &motion, length);
        }
    }

    #[test]
    fn a_slide_of_one_core_diameter_closes_the_last_chord() {
        let (body, _) = super::super::hard::case("ring slid by two slides");
        for way in [V::X, -V::Y] {
            let motion = Motion::Slide(way * 4.);
            let result = replay(&Ctx::new(), &body, &motion).unwrap();
            assert_eq!(check::check(&result), []);
            check_ring_slide(&result, &body, &motion, 4.);
        }
    }

    #[test]
    #[ignore = "extended sweep with direct intersection checks"]
    fn a_level_slide_keeps_the_inner_arcs_in_an_inclined_frame() {
        use crate::math::Transform;
        let ring = crate::primitive::torus(&Frame::WORLD, 1., 0.35, "ring").unwrap();
        let tool = block(
            &Frame::WORLD.translated(V::new(1.12, 0.12, 0.08)),
            V::new(1., 1., 0.95),
            "notch",
        )
        .unwrap();
        let cut = crate::boolean::difference(&ring, &tool).unwrap();
        // The cut misses the other three quadrants, so this turn
        // restores every circular section of the original tube.
        let turn = Motion::Turn {
            origin: V::ZERO,
            axis: V::Z,
            from: 0.,
            to: -PI / 2.,
        };
        let whole = replay(&Ctx::NONE, &cut, &turn).unwrap();
        sound(&whole);
        assert!((measure::volume(&whole) / (TAU * PI * 0.35 * 0.35) - 1.).abs() < 1e-7);
        assert!((measure::area(&whole) / (TAU * TAU * 0.35) - 1.).abs() < 1e-7);
        check_intersections(&whole, &cut, &turn, measure::volume(&cut));
        for t in [
            Transform::rotation(V::ZERO, V::new(1., 2., 2.) / 3., -1.13),
            Transform::translation(V::X * 4.5),
            // With both shift and tilt the intermediate ring used
            // to leave an open region on a planar face at t = 0.3.
            Transform::translation(V::new(-2.5, -0.2, 0.25)).then(&Transform::rotation(
                V::ZERO,
                V::new(1., 2., 2.) / 3.,
                0.37,
            )),
        ] {
            let mut body = ring.clone();
            body.transform(&t);
            let d = t.vector(V::new(0.6, 0.3, 0.));
            let motion = Motion::Slide(d);
            let swept = replay(&Ctx::NONE, &body, &motion).unwrap();
            sound(&swept);
            check_ring_slide(&swept, &body, &motion, d.norm());
            // In the notch, x exceeds the major radius. Moving back
            // along the slide decreases both coordinates until the
            // point exits the notch, still in the annulus. Only the
            // final notch survives, on the forward cap.
            let mut input = cut.clone();
            input.transform(&t);
            let part = replay(&Ctx::NONE, &input, &motion).unwrap();
            sound(&part);
            let volume = measure::volume(&swept) - measure::volume(&body) + measure::volume(&input);
            let area = measure::area(&swept) - measure::area(&body) + measure::area(&input);
            assert!((measure::volume(&part) / volume - 1.).abs() < 1e-7);
            assert!((measure::area(&part) / area - 1.).abs() < 1e-7);
            check_intersections(&part, &input, &motion, measure::volume(&input));
        }
    }

    #[test]
    #[ignore = "extended turns with direct intersection checks"]
    fn a_ring_turned_about_a_diameter_keeps_both_spherical_sectors() {
        use crate::numeric::integrate;
        let (major, r, travel) = (1., 0.35, 0.6_f64);
        let body = crate::primitive::torus(&Frame::WORLD, major, r, "ring").unwrap();
        // At fixed distance rho from the centre and ordinate y on
        // the axis the two opposite arcs each have half-angle
        // asin(c/sqrt(rho²-y²)). They join for |y| >= limit.
        let (sin, cos) = (travel / 2.).sin_cos();
        let section = |v: f64| {
            let (b, c) = (major + r * v.cos(), r * v.sin());
            let d = c * sin / cos;
            let limit = (b * b - d * d).sqrt();
            (b, c, b.hypot(c), limit, limit.atan2(d))
        };
        // Integrate arc length in y by parts, then use
        // rho |d rho/dv| = major c for the spherical shells.
        let mut shell = |v| {
            let (_, c, rho, limit, angle) = section(v);
            8. * major * c * (c * angle + rho * (rho * sin).atan2(limit * cos))
        };
        let mut caps = |v| {
            let (b, _, _, _, angle) = section(v);
            8. * r * b * angle
        };
        let volume = integrate(&mut shell, 0., PI, tol::LINEAR);
        let area = integrate(&mut caps, 0., PI, tol::LINEAR)
            + 4. * travel * ((major - r).powi(2) + (major + r).powi(2));
        for to in [travel, -travel] {
            let motion = Motion::Turn {
                origin: V::ZERO,
                axis: V::Y,
                from: 0.,
                to,
            };
            let result = replay(&Ctx::NONE, &body, &motion).unwrap();
            sound(&result);
            assert!(result.face_ids().all(|id| matches!(
                result.face(id).surface,
                Surface::Torus(_) | Surface::Sphere(_)
            )));
            assert!((measure::volume(&result) / volume - 1.).abs() < 1e-7);
            assert!((measure::area(&result) / area - 1.).abs() < 1e-7);
            check_intersections(&result, &body, &motion, TAU * major * PI * r * r);
        }
    }

    fn check_ring_slide(b: &Brep, body: &Brep, motion: &Motion, length: f64) {
        use crate::numeric::integrate;
        let Surface::Torus(t) = &body.face(body.face_ids().next().unwrap()).surface else {
            panic!("expected a ring");
        };
        let (major, r) = (t.major, t.minor);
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
    fn tilted_rim_lifts_require_overlap_and_coplanarity() {
        use crate::sweep::solid::{
            carve::{Carve, walk::Net},
            moving::all_sheets,
        };
        let axis = V::new(3., 0., 4.);
        for offset in [0., tol::LINEAR] {
            let frame = Frame::new(axis + offset * V::Y, axis, V::Y).unwrap();
            let body = crate::primitive::cone(&frame, 1., 2., 3., "frustum").unwrap();
            // At the outer rim d=4.8, r=2, |b|=1.6. The
            // separation at the equator is below 0.8 radians,
            // but its maximum is above 0.8.
            for travel in [TAU, -TAU, PI, -PI, 0.8, TAU - 0.8] {
                let motion = Motion::Turn {
                    origin: V::ZERO,
                    axis: V::Z,
                    from: 0.,
                    to: travel,
                };
                let carve = Carve::new(&body, &motion).unwrap();
                let sheets = all_sheets(&body, &motion).unwrap().unwrap();
                let net = Net::new(&Ctx::NONE, &carve, &body, sheets, carve.size).unwrap();
                let zones: Vec<_> = (0..net.sheets.len())
                    .filter(|&s| net.zone_axis(s).is_some())
                    .collect();
                let expected = if offset != 0. {
                    0
                } else if travel.abs() == TAU {
                    2
                } else {
                    usize::from(travel.abs() == PI)
                };
                assert_eq!(zones.len(), expected, "{offset} {travel}");
                for s in zones {
                    let Some(zone) = net.partial_zone(s) else {
                        continue;
                    };
                    for angle in [PI / 4., 3. * PI / 4., 5. * PI / 4., 7. * PI / 4.] {
                        let q = crate::math::Vec2::new(0.01, angle);
                        let p = net.sheets[s].point(q).unwrap();
                        let lifted = zone.lift(q);
                        assert!(net.sheets[s].point(lifted).unwrap().dist(p) <= tol::LINEAR);
                        assert!(net.region_point(s, lifted).unwrap().dist(p) <= tol::LINEAR);
                    }
                }
            }
        }
    }

    #[test]
    fn partial_rim_lifts_recover_the_finite_turn() {
        use crate::sweep::solid::{
            carve::{Carve, walk::Net},
            moving::all_sheets,
        };
        for (base, normal) in [(V::ZERO, V::X), (3. * V::X, -V::X)] {
            let body = cylinder(&Frame::new(base, normal, V::Y).unwrap(), 1., 3., "rod").unwrap();
            for travel in [0.25, 2., -2., TAU - 0.25] {
                let motion = Motion::Turn {
                    origin: V::ZERO,
                    axis: V::Z,
                    from: 0.25,
                    to: 0.25 + travel,
                };
                let carve = Carve::new(&body, &motion).unwrap();
                let sheets = all_sheets(&body, &motion).unwrap().unwrap();
                let net = Net::new(&Ctx::NONE, &carve, &body, sheets, carve.size).unwrap();
                let zones: Vec<_> = (0..net.sheets.len())
                    .filter_map(|s| Some((s, net.partial_zone(s)?)))
                    .collect();
                assert_eq!(
                    zones.len(),
                    usize::from(travel.abs() == 2. || travel == 0.25)
                );
                for (s, zone) in zones {
                    for angle in [0., PI / 4., PI, 5. * PI / 4.] {
                        let start = crate::math::Vec2::new(0.01, angle);
                        let lifted = zone.lift(start);
                        let p = net.sheets[s].point(start).unwrap();
                        assert!(net.region_point(s, lifted).unwrap().dist(p) <= tol::LINEAR);
                        assert_eq!(lifted.x < 0., !zone.forward(start));
                    }
                }
            }
        }
    }

    fn transverse_cylinder(r: f64, h: f64, travel: f64) -> (f64, f64) {
        use crate::numeric::integrate;
        // At y = r sin(t) the half-width of the rectangular section
        // is w. Beyond radius h the two corners leave an angular gap
        // of 2 atan(w/h) at the outer radius. The end planes meet at
        // distance d from their centres, leaving w-d on each plane
        // wherever the turn does not close the gap.
        let d = h * (0.5 * travel).tan();
        let split = (d / r).acos();
        let both = |mut f: &mut dyn FnMut(f64) -> f64| {
            2. * (integrate(&mut f, 0., split, tol::LINEAR)
                + integrate(&mut f, split, PI / 2., tol::LINEAR))
        };
        let volume = both(&mut |t| {
            let w = r * t.cos();
            let x = w.min(d);
            // Integrate the smaller of the gap and travel over
            // the annulus, with radius squared h² + x².
            let gap = (h * h + x * x) * (x / h).atan() - h * x + 0.5 * travel * (w * w - x * x);
            w * (2. * h * w + 0.5 * travel * (h * h + w * w) + gap)
        });
        let area = PI * r * (r + 2. * h)
            + travel * h * h
            + both(&mut |t| {
                let w = r * t.cos();
                let arc = travel + travel.min(2. * (w / h).atan());
                w * (h.hypot(r) * arc + 2. * (w - d).max(0.))
            });
        (volume, area)
    }

    #[test]
    #[ignore = "extended transverse turn with direct intersection checks"]
    fn a_short_rim_returns_to_the_barrel_across_a_fold() {
        use crate::numeric::integrate;
        let (b, r, h, l) = (2_f64, 0.6, 1.1, 0.4_f64);
        let mut rod = cylinder(
            &Frame::WORLD.translated(V::new(b, 0.7, -l)),
            r,
            h + l,
            "rod",
        )
        .unwrap();
        let frame = crate::math::Transform::rotation(V::ZERO, V::new(1., 2., 2.) / 3., 0.37);
        rod.transform(&frame);
        // Put the ruling on the angular seam as well as away from it.
        let pivot = V::new(-1., 3., 0.5);
        let seam = Frame::new(pivot + V::new(b, 0.7, -l), V::Z, V::Y).unwrap();
        let shifted = cylinder(&seam, r, h + l, "rod").unwrap();
        for (body, origin, axis, from, turn) in [
            (&rod, V::ZERO, frame.vector(V::Y), 0., 0.6),
            (&rod, V::ZERO, frame.vector(V::Y), 0., -0.6),
            (&shifted, pivot, V::Y, 0.17, 2. * l.atan2(b) + 0.04),
        ] {
            let travel = turn.abs();
            // Slice at y = 0.7 + r sin(t). At the far wall q = b + r cos(t)
            // each radius u from q to hypot(q,l) visits both arms. Their
            // angular intervals merge since travel > 2 atan(l/b).
            // Integrate the gap 2 acos(q/u) with area element u du.
            let gap = |q: f64| (q * q + l * l) * l.atan2(q) - q * l;
            let both = |mut f: &mut dyn FnMut(f64) -> f64| {
                2. * integrate(&mut f, 0., PI / 2., tol::LINEAR)
            };
            let volume = PI * r * r * (h + l)
                + both(&mut |t| {
                    let w = r * t.cos();
                    w * (travel * (4. * b * w + h * h) / 2. + gap(b + w))
                });
            // The short rim contributes only the gap at its radius.
            // At either axial extremum the same section has zero width.
            let area = TAU * r * (r + h)
                + travel * h * h
                + 2. * gap(b)
                + both(&mut |t| {
                    let c = t.cos();
                    let q = b + r * c;
                    r * (travel * (b - r * c + q.hypot(h * c)) + 2. * l.atan2(q) * q.hypot(l * c))
                });
            let motion = Motion::Turn {
                origin,
                axis,
                from,
                to: from + turn,
            };
            let result = replay(&Ctx::NONE, body, &motion).unwrap();
            sound(&result);
            assert!((measure::volume(&result) / volume - 1.).abs() < 1e-7);
            assert!((measure::area(&result) / area - 1.).abs() < 1e-7);
            check_intersections(&result, body, &motion, measure::volume(body));
        }
    }

    #[test]
    fn opposite_rims_leave_a_gap_short_of_half_a_turn() {
        use crate::numeric::integrate;
        let (h, r, gap) = (2.0_f64, 1.0_f64, 0.1_f64);
        let radius = h.hypot(r);
        let slope = (gap / 2.).tan();
        // At height r cos(t) the section has half-width w. Each of
        // the two gaps at radius u has angle gap - 2 asin(w/u).
        // Integrate u times this angle from w/sin(gap/2) to the
        // outside corner, then subtract both polar ends of the zone.
        let end = (h * slope / r).asin();
        let missing = integrate(
            &mut |t| {
                let w = r * t.sin();
                w * ((h * h + w * w) * (gap - 2. * (w / h).atan()) - 2. * w * (h - w / slope))
            },
            0.,
            end,
            tol::ANGULAR,
        );
        let volume = TAU * r * (h * h + 2. * r * r / 3.) - 2. * missing;
        // Four exposed cylinder strips replace the missing sphere
        // at each end. Each flat disk also loses two sectors.
        let change = integrate(
            &mut |t| {
                let w = r * t.sin();
                4. * r * (h - w / slope) - 2. * radius * w * (gap - 2. * (w / h).atan())
            },
            0.,
            end,
            tol::ANGULAR,
        );
        let area = TAU * (h * h + 2. * r * radius) - 2. * gap * h * h + 2. * change;
        let pivot = V::new(-1., 3., 0.5);
        let frame = Frame::WORLD.translated(pivot - h * V::Z);
        let rod = cylinder(&frame, r, 2. * h, "rod").unwrap();
        for to in [PI - gap, gap - PI] {
            let motion = Motion::Turn {
                origin: pivot + 0.5 * V::X,
                axis: V::X,
                from: 0.,
                to,
            };
            let result = replay(&Ctx::NONE, &rod, &motion).unwrap();
            sound(&result);
            assert!((measure::volume(&result) / volume - 1.).abs() < tol::ANGULAR);
            assert!((measure::area(&result) / area - 1.).abs() < tol::ANGULAR);
            assert!(result.face_ids().all(|f| matches!(
                result.face(f).surface,
                Surface::Sphere(_) | Surface::Cylinder(_) | Surface::Plane(_)
            )));
        }
    }

    #[test]
    fn a_short_turn_of_a_cylinder_leaves_two_end_segments() {
        let (r, h, travel) = (0.6, 1.5, 0.6);
        let body = cylinder(&Frame::WORLD, r, h, "rod").unwrap();
        let (volume, area) = transverse_cylinder(r, h, travel);
        for to in [travel, -travel] {
            let motion = Motion::Turn {
                origin: V::ZERO,
                axis: V::Y,
                from: 0.,
                to,
            };
            let result = replay(&Ctx::NONE, &body, &motion).unwrap();
            sound(&result);
            assert!((measure::volume(&result) / volume - 1.).abs() < 1e-7);
            assert!((measure::area(&result) / area - 1.).abs() < 1e-7);
        }
    }

    #[test]
    #[ignore = "extended inclined turns with direct intersection checks"]
    fn a_partial_turn_of_an_offset_ring_keeps_both_parallel_planes() {
        let (major, minor, travel) = (1., 0.35, PI / 2.);
        let center = V::new(2., 0.7, -0.4);
        let d = center.cross(V::Z).norm();
        let mut ring =
            crate::primitive::torus(&Frame::WORLD.translated(center), major, minor, "ring")
                .unwrap();
        let t = crate::math::Transform::rotation(V::ZERO, V::new(1., 2., 2.) / 3., 0.37);
        ring.transform(&t);
        // On each orbit the core points start at most 2 asin(R/d)
        // apart, so their arcs cover the same set as the moving disk.
        // Its area A and perimeter P give the area A + Pw + πw² at
        // offset w. Integrate with w² = minor² - z², then differentiate
        // in minor for the surface area. The two ends stay separate.
        assert!(d > major + minor && travel > 2. * (major / d).asin());
        assert!(TAU - travel > 2. * ((major + minor) / d).asin());
        let a = 2. * major * d * travel + PI * major * major;
        let p = 2. * d * travel + TAU * major;
        let volume = 2. * minor * a + PI * minor * minor * (p / 2. + 4. * minor / 3.);
        let area = 2. * a + PI * minor * (p + 4. * minor);
        for to in [travel, -travel] {
            let motion = Motion::Turn {
                origin: V::ZERO,
                axis: t.vector(V::Z),
                from: 0.,
                to,
            };
            let result = replay(&Ctx::NONE, &ring, &motion).unwrap();
            sound(&result);
            assert!((measure::volume(&result) / volume - 1.).abs() < 1e-7);
            assert!((measure::area(&result) / area - 1.).abs() < 1e-7);
            let mut counts = [0, 0];
            for f in result.face_ids() {
                match result.face(f).surface {
                    Surface::Plane(_) => counts[0] += 1,
                    Surface::Torus(_) => counts[1] += 1,
                    _ => panic!("unexpected wall"),
                }
            }
            assert_eq!(counts, [2, 4]);
            check_intersections(&result, &ring, &motion, measure::volume(&ring));
        }

        // The notch lies on one side of the radial plane:
        // y >= 0.12 > (0.2/2.5) x throughout the cut. Its reflection
        // survives on the same orbit. A full turn therefore has the
        // uncut stadium section, centred at distance d from the axis.
        let ring = crate::primitive::torus(&Frame::WORLD, major, minor, "ring").unwrap();
        let tool = block(
            &Frame::WORLD.translated(V::new(1.12, 0.12, 0.08)),
            V::new(1., 1., 0.95),
            "notch",
        )
        .unwrap();
        let mut cut = crate::boolean::difference(&ring, &tool).unwrap();
        let offset = V::new(-2.5, -0.2, 0.25);
        cut.transform(&crate::math::Transform::translation(offset).then(&t));
        let motion = Motion::Turn {
            origin: V::ZERO,
            axis: t.vector(V::Z),
            from: 0.,
            to: TAU,
        };
        let result = replay(&Ctx::NONE, &cut, &motion).unwrap();
        sound(&result);
        let path = TAU * offset.cross(V::Z).norm();
        let volume = path * (4. * major * minor + PI * minor * minor);
        let area = path * (4. * major + TAU * minor);
        assert!((measure::volume(&result) / volume - 1.).abs() < tol::ANGULAR);
        assert!((measure::area(&result) / area - 1.).abs() < tol::ANGULAR);
        assert_eq!(result.face_ids().count(), 4);
        check_intersections(&result, &cut, &motion, measure::volume(&cut));
    }

    #[test]
    #[ignore = "extended quarter turn with direct intersection checks"]
    fn the_outer_square_returns_while_the_drill_leaves_a_lens() {
        let stock = block(
            &Frame::WORLD.translated(V::new(-0.5, -0.5, 0.)),
            V::new(1., 1., 2.),
            "stock",
        )
        .unwrap();
        let (r, depth) = (0.1, 0.4);
        let offset = V::new(0.1, 0.08, 0.);
        let drill = cylinder(
            &Frame::WORLD.translated(offset + V::Z * (2. - depth)),
            r,
            1.,
            "drill",
        )
        .unwrap();
        let mut body = crate::boolean::difference(&stock, &drill).unwrap();
        let t = crate::math::Transform::rotation(V::ZERO, V::new(1., 2., 2.) / 3., 0.37);
        body.transform(&t);
        let motion = Motion::Turn {
            origin: V::ZERO,
            axis: t.vector(V::Z),
            from: 0.,
            to: PI / 2.,
        };
        let swept = replay(&Ctx::NONE, &body, &motion).unwrap();
        sound(&swept);
        // Every corner sweeps one quadrant. Inside the inscribed
        // disk, only points covered by the drill at both ends are
        // missing: the drill cuts one arc shorter than pi on each
        // orbit. Its floor replaces the missing part of the lid.
        let angle = 2. * (offset.norm() / (2_f64.sqrt() * r)).acos();
        let volume = PI - depth * r * r * (angle - angle.sin());
        let area = PI * (1. + 2. * 2_f64.sqrt()) + 2. * r * angle * depth;
        assert!((measure::volume(&swept) / volume - 1.).abs() < 1e-7);
        assert!((measure::area(&swept) / area - 1.).abs() < 1e-7);
        check_intersections(&swept, &body, &motion, measure::volume(&body));
    }

    #[test]
    #[ignore = "extended full and partial turns with direct intersection checks"]
    fn a_shortened_corner_shares_the_full_height_of_an_opposite_orbit() {
        let stock = block(
            &Frame::WORLD.translated(V::new(-0.5, -0.5, 0.)),
            V::new(1., 1., 2.),
            "stock",
        )
        .unwrap();
        let notch = block(
            &Frame::WORLD.translated(V::new(0.3, 0.28, 1.6)),
            V::new(1., 1., 0.95),
            "notch",
        )
        .unwrap();
        let mut body = crate::boolean::difference(&stock, &notch).unwrap();
        let t = crate::math::Transform::rotation(V::ZERO, V::new(1., 2., 2.) / 3., 0.37);
        body.transform(&t);
        let motion = Motion::Turn {
            origin: V::ZERO,
            axis: t.vector(V::Z),
            from: 0.,
            to: TAU,
        };
        let swept = replay(&Ctx::NONE, &body, &motion).unwrap();
        sound(&swept);
        // The diagonal from the axis to the opposite corner
        // remains at every height. Its orbit fills the entire disk.
        let radius = 0.5_f64.hypot(0.5);
        let area = TAU * radius * (radius + 2.);
        assert!((measure::volume(&swept) / PI - 1.).abs() < tol::ANGULAR);
        assert!((measure::area(&swept) / area - 1.).abs() < tol::ANGULAR);
        assert_eq!(swept.face_ids().count(), 3);
        assert!(swept.face_ids().all(|f| matches!(
            swept.face(f).surface,
            Surface::Plane(_) | Surface::Cylinder(_)
        )));
        check_intersections(&swept, &body, &motion, measure::volume(&body));

        // With a quarter turn three outer corners cover three
        // quadrants. In the fourth the two end planes leave a
        // chord at distance 0.5. The farther surviving tip at
        // (0.3, 0.5) replaces its middle 0.6 by a circular arc.
        // A middle cut splits the corner into two intervals on one
        // ruling. Both ledges add area. For a top cut the one ledge
        // replaces the missing piece of the lid.
        let mut middle = notch;
        middle.transform(&crate::math::Transform::translation(-V::Z));
        let mut split = crate::boolean::difference(&stock, &middle).unwrap();
        // Moving the shorter tip out to the same radius changes
        // which edges trace the arc, but leaves its extent unchanged.
        let equal = block(
            &Frame::WORLD.translated(V::new(0.3, 0.3, 1.6)),
            V::new(1., 1., 0.95),
            "equal",
        )
        .unwrap();
        let mut shared = crate::boolean::difference(&stock, &equal).unwrap();
        shared.transform(&t);
        let inclined = crate::math::Transform::rotation(V::ZERO, V::new(1., 2., 2.) / 3., -1.13);
        split.transform(&inclined);
        let check = |input: &Brep, turn: Motion, tip: f64, height: f64, ledges: f64| {
            let q = tip.hypot(0.5);
            let angle = 2. * tip.atan2(0.5);
            let missing = PI * radius * radius / 4. - 0.25 - (q * q * angle - tip) / 2.;
            let volume = PI - height * missing;
            let skin =
                area + height * (1. - 2. * tip + q * angle - PI * radius / 2.) + ledges * missing;
            let part = replay(&Ctx::NONE, input, &turn).unwrap();
            sound(&part);
            assert_eq!(
                part.face_ids()
                    .filter(|&f| matches!(part.face(f).surface, Surface::Cylinder(_)))
                    .count(),
                2
            );
            assert!((measure::volume(&part) / volume - 1.).abs() < tol::ANGULAR);
            assert!((measure::area(&part) / skin - 1.).abs() < tol::ANGULAR);
            check_intersections(&part, input, &turn, measure::volume(input));
        };
        let quarter = |axis, to| Motion::Turn {
            origin: V::ZERO,
            axis,
            from: 0.,
            to,
        };
        check(&body, quarter(t.vector(V::Z), PI / 2.), 0.3, 0.4, 0.);
        check(&body, quarter(t.vector(V::Z), -PI / 2.), 0.3, 0.4, 0.);
        check(&shared, quarter(t.vector(V::Z), PI / 2.), 0.3, 0.4, 0.);
        check(
            &split,
            quarter(inclined.vector(V::Z), PI / 2.),
            0.3,
            0.95,
            2.,
        );

        // With nearly equal tips a trace can run past the farther
        // corner before its orbit cuts the end plane.
        let tip = 0.24001;
        let tool = block(
            &Frame::WORLD.translated(V::new(0.24, tip, 1.38)),
            V::new(1., 1., 0.95),
            "near",
        )
        .unwrap();
        let mut near = crate::boolean::difference(&stock, &tool).unwrap();
        let origin = V::new(-1., 2., 0.7);
        near.transform(&t.then(&crate::math::Transform::translation(origin)));
        let turn = Motion::Turn {
            origin,
            axis: t.vector(V::Z),
            from: 0.17,
            to: 0.17 - PI / 2.,
        };
        check(&near, turn, tip, 0.62, 0.);
    }

    #[test]
    #[ignore = "extended transverse turn with direct intersection checks"]
    fn a_transverse_turn_fills_a_blind_hole_near_the_axis_of_the_rod() {
        let (r, h, travel) = (0.6, 1.5, 0.6);
        let rod = cylinder(&Frame::WORLD, r, h, "rod").unwrap();
        let tool = cylinder(
            &Frame::WORLD.translated(V::new(0.08, 0.07, 1.1)),
            0.1,
            1.,
            "drill",
        )
        .unwrap();
        let mut body = crate::boolean::difference(&rod, &tool).unwrap();
        // Every removed point has |x| <= .18, |y| <= .17 and z >= 1.1.
        // On its orbit the two points with x = ±.2 and positive z
        // lie lower, inside the rod and clear of the drill. They bracket
        // it by less than the travel, so one reaches its place even
        // when the removed point is at the first or last pose.
        assert!(0.2_f64.hypot(0.17) < r && 2. * (0.2_f64 / 1.1).asin() < travel);
        let t = crate::math::Transform::rotation(V::ZERO, V::new(1., 2., 2.) / 3., 0.37);
        body.transform(&t);
        let motion = Motion::Turn {
            origin: V::ZERO,
            axis: t.vector(V::Y),
            from: 0.,
            to: travel,
        };
        let swept = replay(&Ctx::NONE, &body, &motion).unwrap();
        sound(&swept);
        let (volume, area) = transverse_cylinder(r, h, travel);
        assert!((measure::volume(&swept) / volume - 1.).abs() < 1e-7);
        assert!((measure::area(&swept) / area - 1.).abs() < 1e-7);
        check_intersections(&swept, &body, &motion, measure::volume(&body));
    }

    #[test]
    #[ignore = "extended sweep with direct intersection checks"]
    fn a_notched_cylinder_keeps_only_the_exposed_part_of_a_vertex_orbit() {
        use crate::numeric::integrate;
        let (r, h, travel) = (0.6, 1.5, 0.6);
        let (x, y, z) = (0.25_f64, 0.26, 1.1);
        let rod = cylinder(&Frame::WORLD, r, h, "rod").unwrap();
        let tool = crate::primitive::block(
            &Frame::WORLD.translated(V::new(x, y, z)),
            V::new(1., 1., 1.),
            "notch",
        )
        .unwrap();
        let body = crate::boolean::difference(&rod, &tool).unwrap();
        let (volume, area) = transverse_cylinder(r, h, travel);
        let d = h * (travel / 2.).tan();
        let width = |u: f64| (r * r - u * u).sqrt();
        let split = width(d);
        let both = |mut f: &mut dyn FnMut(f64) -> f64| {
            integrate(&mut f, y, split, tol::LINEAR)
                + integrate(&mut f, split, width(x), tol::LINEAR)
        };
        // At ordinate u the last positive angle at radius p changes
        // from asin(w/p) to asin(x/p) at lo. Above mid the positive
        // arm is gone; the opposite arm reaches across the gap only
        // as far as the chord. Integrate the lost angles against p dp.
        let mid = x.hypot(h);
        let mut loss = |u| {
            let w = width(u);
            let (lo, hi) = (w.hypot(z), w.hypot(h));
            let f = |a: f64, p: f64| (p * p * (a / p).asin() + a * (p * p - a * a).sqrt()) / 2.;
            let g = |p: f64| {
                let a = (p * p - h * h).sqrt();
                (p * p * (a / h).atan() - h * a) / 2.
            };
            let chord = hi.min(h.hypot(d));
            f(w, hi) - f(w, lo) - f(x, mid) + f(x, lo) + 2. * g(chord) - g(mid) - g(hi)
                + travel * (hi * hi - chord * chord) / 2.
        };
        let volume = volume - both(&mut loss);
        // The notch floor contributes the lost section at y. The
        // new arcs at lo and mid lie on a sphere and a cylinder.
        let area = area
            + loss(y)
            + both(&mut |u| {
                let w = width(u);
                let lo = w.hypot(z);
                let added = r.hypot(z) * ((w / lo).asin() - (x / lo).asin()) + h
                    - (lo * lo - x * x).sqrt()
                    + 2. * mid * (x / h).atan()
                    + w
                    - x;
                let removed = (h - z) * r / w
                    + r.hypot(h) * travel.min(2. * (w / h).atan())
                    + 2. * (w - d).max(0.);
                added - removed
            });
        for to in [travel, -travel] {
            let motion = Motion::Turn {
                origin: V::ZERO,
                axis: V::Y,
                from: 0.,
                to,
            };
            let result = replay(&Ctx::NONE, &body, &motion).unwrap();
            sound(&result);
            assert!((measure::volume(&result) / volume - 1.).abs() < 1e-7);
            assert!((measure::area(&result) / area - 1.).abs() < 1e-7);
            check_intersections(&result, &body, &motion, measure::volume(&body));
        }
    }

    #[test]
    #[ignore = "extended sweep with direct intersection checks"]
    fn a_radial_drum_sweeps_one_spherical_zone_in_either_direction() {
        // When the axis meets the rod its two flat faces are disks.
        // A shorter arm on the other side adds no outer wall.
        let pivot = V::new(-1., 3., 0.5);
        for (angle, to, start) in [(0., TAU, 0.), (-1.13, -TAU, 0.), (0.37, TAU, -1.)] {
            let t = crate::math::Transform::rotation(V::ZERO, V::new(1., 2., 2.) / 3., angle);
            let frame = Frame::WORLD.translated(pivot + V::Z * start);
            let mut rod = cylinder(&frame, 1., 2. - start, "rod").unwrap();
            rod.transform(&t);
            let motion = Motion::Turn {
                origin: t.point(pivot + 0.5 * V::X),
                axis: t.vector(V::X),
                from: 0.,
                to,
            };
            check_zone(&rod, &motion, start, 2. - start, 1.);
        }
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

        fn check_zone(body: &Brep, motion: &Motion, start: f64, length: f64, r: f64) {
            let inner = start.max(0.);
            let b = replay(&Ctx::new(), body, motion)
                .unwrap_or_else(|e| panic!("inner radius {inner}, motion {motion:?}: {e}"));
            assert_eq!(check::check(&b), []);
            let outer = start + length;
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
            assert_eq!(counts, [2, usize::from(inner > 0.), 1]);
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
    #[ignore = "extended sweep with direct intersection checks"]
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
    #[ignore = "long slide with a fine carve"]
    fn a_drum_slides_more_than_a_curves_usual_budget() {
        // The rim's span is the diameter, so a full step is at
        // most 1/sqrt(3). Each straight side needs over 65536.
        let travel = 40000.;
        let body = crate::primitive::cylinder(&Frame::WORLD, 1., 2., "drum").unwrap();
        let motion = Motion::Slide(Vec3::X * travel);
        let result = replay(&Ctx::new(), &body, &motion).unwrap();
        assert_eq!(crate::check::check(&result), []);
        // The section is two semicircles and a strip two units wide.
        let section = PI + 2. * travel;
        let perimeter = 2. * (PI + travel);
        assert!((measure::volume(&result) / (2. * section) - 1.).abs() < 1e-7);
        assert!((measure::area(&result) / (2. * (section + perimeter)) - 1.).abs() < 1e-7);
        check_intersections(&result, &body, &motion, 2. * PI);
    }

    #[test]
    #[ignore = "extended sweep with direct intersection checks"]
    fn event_sweep_of_a_tumbling_cube() {
        let (body, motion) = (cube(), tumble(75.));
        let result = replay(&Ctx::new(), &body, &motion).unwrap();
        assert_eq!(crate::check::check(&result), []);
        check_intersections(&result, &body, &motion, 1.2_f64.powi(3));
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
    #[ignore = "extended sweep and trim checks"]
    fn moving_grazing_lines_fit_at_a_shallow_crossing() {
        let (body, motion) = super::super::hard::case("rounded block / crossed / turned 37°");
        let swept = replay(&Ctx::NONE, &body, &motion).unwrap();
        sound(&swept);
        let volume = measure::volume(&body);
        let mut refused = Vec::new();
        for t in [0., 0.3, 0.5] {
            let mut placed = body.clone();
            placed.transform(&motion.rate(t).0);
            let common = match crate::boolean::intersection(&swept, &placed) {
                Ok(common) => common,
                Err(e) => {
                    refused.push((t, e));
                    continue;
                }
            };
            sound(&common);
            assert!((measure::volume(&common) / volume - 1.).abs() < 1e-7, "{t}");
        }
        assert!(refused.is_empty(), "{refused:?}");
    }

    #[test]
    #[ignore = "extended sweep and trim checks"]
    fn a_cap_crossing_a_smooth_trim_fits_up_to_the_join() {
        let (body, motion) = super::super::hard::case("rounded block / crossed / first half");
        let swept = replay(&Ctx::NONE, &body, &motion).unwrap();
        sound(&swept);
        let mut middle = body.clone();
        middle.transform(&motion.rate(0.5).0);
        let common = crate::boolean::intersection(&swept, &middle).unwrap();
        sound(&common);
        assert!((measure::volume(&common) / measure::volume(&body) - 1.).abs() < 1e-7);
    }

    #[test]
    fn a_ruling_along_a_plane_trim_needs_no_interior_cut() {
        for (name, interior) in [
            ("rounded block / turn 90 / as drawn", false),
            ("rod round a circle", true),
        ] {
            let (body, motion) = super::super::hard::case(name);
            super::super::super::build::moved(&Ctx::NONE, &body, &motion, &mut |stock| {
                assert!(stock.folded().is_some(), "{name}");
                assert_eq!(stock.interior_fold().is_some(), interior, "{name}");
                Ok(())
            })
            .unwrap();
        }
    }

    #[test]
    #[ignore = "extended sweep with direct intersection checks"]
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
            // Each end meridian has two arcs, extending from the
            // equator to the axis at cos(angle) = -1/2.
            let arcs: Vec<_> = result
                .edge_ids()
                .filter_map(|e| {
                    let edge = result.edge(e);
                    let crate::geom::Curve::Circle(c) = edge.curve.as_ref()? else {
                        return None;
                    };
                    Some((c.radius, edge.range.1 - edge.range.0))
                })
                .collect();
            assert_eq!(arcs.len(), 4);
            for (r, angle) in arcs {
                assert!((r - 1.).abs() <= crate::tol::LINEAR);
                assert!((angle - (-0.5_f64).acos()).abs() <= crate::tol::ANGULAR);
            }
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
        assert_eq!(
            result
                .edge_ids()
                .filter(|&e| {
                    let edge = result.edge(e);
                    matches!(&edge.curve, Some(crate::geom::Curve::Circle(_)))
                        && (edge.range.1 - edge.range.0 - 2. * PI).abs() <= crate::tol::ANGULAR
                })
                .count(),
            2
        );
        // The two hemispheres make one ball. The swept disk has
        // centre travel 4 × 1.2, area π and perimeter 2π.
        let length = 4. * 1.2;
        assert!((measure::volume(&result) / ((4. / 3. + length) * PI) - 1.).abs() < 1e-7);
        assert!((measure::area(&result) / ((4. + 2. * length) * PI) - 1.).abs() < 1e-7);
        check_intersections(&result, &body, &motion, 4. * PI / 3.);
    }

    #[test]
    fn a_nearly_edge_on_circular_profile_keeps_its_half_in_exchange() {
        let frame = Frame::new(V::new(-2., 0., -3.), V::X, V::Y).unwrap();
        let body = cylinder(&frame, 1., 4., "drum").unwrap();
        let blank = block(
            &Frame::WORLD.translated(V::new(-4., -3., 0.)),
            V::new(8., 6., 1.),
            "plate",
        )
        .unwrap();
        for slope in [-1e-5, 1e-5] {
            let swept = replay(
                &Ctx::NONE,
                &body,
                &Motion::Slide(7. * (V::Z + slope * V::X)),
            )
            .unwrap();
            let cut = crate::boolean::difference(&blank, &swept).unwrap();
            // At any height the slot is the drum's axial span by
            // its diameter plus the two halves of a projected disk.
            let want = 48. - 8. - PI * slope.abs();
            for with in [true, false] {
                let text = crate::step::write_with(
                    &cut,
                    "slot",
                    &crate::step::WriteOptions::default().pcurves(with),
                )
                .unwrap();
                assert_eq!(text.matches("SURFACE_OF_LINEAR_EXTRUSION(").count(), 2);
                assert_eq!(text.matches("RATIONAL_B_SPLINE_CURVE(").count(), 2);
                let read = crate::step::read(text.as_bytes(), "slot").unwrap();
                assert!(read.rejected.is_empty(), "{:?}", read.rejected);
                sound(&read.brep);
                volume_within(&read.brep, want, tol::LINEAR * want);
            }
        }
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
    #[ignore = "extended sweep with direct intersection checks"]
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
    #[ignore = "extended sweep with direct intersection checks"]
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
    #[ignore = "extended sweep with direct intersection checks"]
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
    #[ignore = "extended sweep with direct intersection checks"]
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
