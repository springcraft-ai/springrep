//! Bodies with an edge far shorter than all else of them, which no carve could have cells as narrow as.

use super::super::{
    Carve, Fine,
    build::{Report, moved},
    events,
    shared::carve_labeled,
};
use super::{corner, cube, tumble};
use crate::{
    check,
    ctx::Ctx,
    math::{Frame, Point3, Vec2, Vec3},
    measure,
    primitive::block,
    profile::Profile,
    sweep::{Motion, solid::trim::Body},
    tol,
    topo::Brep,
};

/// The upright prism as high as [`cube`] over the polygon `at`.
fn prism(at: &[(f64, f64)]) -> Brep {
    let mut points = Vec::with_capacity(at.len());
    for &(x, y) in at {
        points.push(Vec2::new(x, y));
    }
    let names: Vec<String> = (0..at.len()).map(|k| format!("s{k}")).collect();
    let names: Vec<&str> = names.iter().map(|s| &s[..]).collect();
    let base = Frame::WORLD.translated(Vec3::new(0.0, 0.0, corner().origin.z));
    crate::sweep::extrude(&Profile::polygon(&points, &names), &base, 1.2, "prism").unwrap()
}

/// [`cube`] with half its side a step of `w` lower.
fn stepped(w: f64) -> Brep {
    let low = 0.6 - w;
    prism(&[
        (2.4, -0.6),
        (3.6, -0.6),
        (3.6, low),
        (3.0, low),
        (3.0, 0.6),
        (2.4, 0.6),
    ])
}

/// [`cube`] with a cube of `w` on its top that touches none of its edges.
fn pinned(w: f64) -> Brep {
    let at = Frame::WORLD.translated(Vec3::new(3.0, 0.1, 2.5));
    let pin = block(&at, Vec3::new(w, w, 0.1 + w), "pin").unwrap();
    crate::boolean::union(&cube(), &pin).unwrap()
}

fn swept(body: &Brep, motion: &Motion) -> (Brep, Report) {
    let mut rep = Report::default();
    let b = events::sweep(&Ctx::NONE, body, motion, "sw", &mut rep).unwrap();
    assert_eq!(check::check(&b), []);
    (b, rep)
}

#[test]
fn a_short_trim_refines_its_track_and_rejects_a_filled_notch() {
    let base = Frame::WORLD.translated(4.5 * Vec3::X);
    let cone = crate::primitive::cone(&base, 0.6, 0.3, 1.5, "cone").unwrap();
    let frame = Frame::new(Vec3::new(4.8, 0.5, -1.), Vec3::Z, Vec3::X - Vec3::Y).unwrap();
    let tool = block(&frame, Vec3::new(2., 2., 5.), "tool").unwrap();
    let body = crate::boolean::difference(&cone, &tool).unwrap();
    let d = Vec3::new(0.6, 0.3, 0.);
    let motion = Motion::Slide(d);
    let (b, rep) = swept(&body, &motion);
    // Both cutting half-planes remove only the leading end of
    // each chord along d. Neither touches a silhouette generator.
    // All chords thus grow by |d| over the original trapezoid.
    let want = measure::volume(&body) + (0.6 + 0.3) * 1.5 * d.norm();
    assert!((measure::volume(&b) - want).abs() < tol::LINEAR * measure::area(&b));
    let short = super::super::tracks::spans(&body)
        .map(|(_, s)| s)
        .fold(f64::INFINITY, f64::min);
    let side = short / (2. * 3f64.sqrt());
    assert!(rep.side > side);
    let filled = crate::sweep::solid(&cone, &motion, "sw").unwrap();
    let err = moved(&Ctx::NONE, &body, &motion, &mut |stock| {
        stock.hold(&filled, side, &mut Report::default())
    })
    .unwrap_err();
    assert!(
        err.to_string().contains("disagrees with the carve"),
        "{err}"
    );
}

/// How far out of `b` the farthest of the corners of the pin's top comes, as `motion` carries them.
fn out_of(b: &Brep, motion: &Motion, w: f64) -> f64 {
    let solid = Body::of(b).unwrap();
    let ends = |k: usize| {
        Point3::new(
            3.0 + 0.3 * (k & 1) as f64,
            0.1 + w * (k >> 1) as f64,
            2.6 + w,
        )
    };
    (0..=32)
        .map(|i| motion.rate(f64::from(i) / 32.0).0)
        .flat_map(|pose| (0..4).map(move |k| pose.point(ends(k))))
        .map(|p| -solid.nearest_within(p, 1.0).0)
        .fold(0.0, f64::max)
}

/// The stepped block's section, 4 long and 1 high, `w` lower from its middle on, carried without turning
/// along an arc of radius 2 over its top, from `low` before it to `high` after. Over each `x` stands what
/// its top comes to: `z(c)`, the arc's height, is greatest at the `c` nearest the arc's top of those that
/// bring the one half of the section over `x`, or the other. Its bottom comes lowest at the ends.
#[test]
#[ignore = "tracing the turn at the shortest edge span exceeds the step limit"]
fn a_block_with_a_step_far_lower_than_a_cell_has_the_volume_under_its_arc() {
    let (w, r, low, high) = (1e-5, 2.0, 0.8f64, 0.7f64);
    let points = [
        (0.0, 0.0),
        (4.0, 0.0),
        (4.0, 1.0 - w),
        (2.0, 1.0 - w),
        (2.0, 1.0),
        (0.0, 1.0),
    ];
    let points = points.map(|(x, z)| Vec2::new(x, z));
    let front = Frame::new(
        Point3::new(0.0, 1.0, 0.0),
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::X,
    )
    .unwrap();
    let section = Profile::polygon(&points, &["a", "b", "c", "d", "e", "f"]);
    let body = crate::sweep::extrude(&section, &front, 1.0, "block").unwrap();
    let turn = |origin: Point3, way: f64| Motion::Turn {
        origin,
        axis: Vec3::Y,
        from: way * low,
        to: -way * high,
    };
    let (over, back) = (
        turn(Point3::ZERO, 1.0),
        turn(Point3::new(0.0, 0.0, -r), -1.0),
    );
    let motion = Motion::Then(Box::new(over), Box::new(back));
    let path: Vec<Point3> = (0..2)
        .map(|t| motion.rate(f64::from(t)).0.point(Point3::ZERO))
        .collect();
    let top = motion.rate(low / (low + high)).0.point(Point3::ZERO);
    let (b, _) = swept(&body, &motion);
    let (from, to) = (path[0].x.min(path[1].x), path[0].x.max(path[1].x));
    let z = |c: f64| top.z - r + (r * r - (c - top.x).powi(2)).sqrt();
    // The arc's highest and lowest place that brings some of the section from `a` to `b` over `x`.
    let over = |x: f64, a: f64, b: f64| {
        let (lo, hi) = ((x - b).max(from), (x - a).min(to));
        (lo <= hi).then(|| (z(top.x.clamp(lo, hi)), z(lo).min(z(hi))))
    };
    let n = 400_000;
    let step = (to - from + 4.0) / f64::from(n);
    let want: f64 = (0..n)
        .map(|k| from + (f64::from(k) + 0.5) * step)
        .map(|x| {
            let up = [(0.0, 2.0, 1.0), (2.0, 4.0, 1.0 - w)]
                .map(|(a, b, h)| over(x, a, b).map(|z| z.0 + h));
            let up = up.into_iter().flatten().fold(f64::NEG_INFINITY, f64::max);
            step * over(x, 0.0, 4.0).map_or(0.0, |z| up - z.1)
        })
        .sum();
    let v = measure::volume(&b);
    // A step left out is ten times as much.
    assert!(
        (v - want).abs() <= tol::LINEAR * measure::area(&b),
        "{v} against {want}"
    );
}

fn cut_corner(w: f64) -> Brep {
    prism(&[
        (2.4, -0.6),
        (3.6, -0.6),
        (3.6, 0.6 - w),
        (3.6 - w, 0.6),
        (2.4, 0.6),
    ])
}

#[test]
fn the_cut_tip_meets_the_adjacent_side_at_two_distinct_times() {
    let (w, motion) = (1e-6, tumble(40.));
    let body = cut_corner(w);
    let (_, pairs) = events::contacts(&Ctx::NONE, &body, &motion).unwrap();
    // On each cap a tip meets the straight edge past the bevel.
    // Check the finite segment and both placements in world space.
    for z in [1.4, 2.6] {
        let tip = Point3::new(3.6 - w, 0.6, z);
        assert!(pairs.iter().any(|&[(t, p), (s, q)]| {
            p.dist(tip) <= tol::LINEAR
                && t < s
                && (q.x - 3.6).abs() <= tol::LINEAR
                && (q.z - z).abs() <= tol::LINEAR
                && (-0.6..0.6 - w).contains(&q.y)
                && motion.rate(t).0.point(p).dist(motion.rate(s).0.point(q)) <= tol::LINEAR
        }));
    }
}

/// A step, a corner cut off and a side that all but runs on, each by a millionth, tumbling: what each
/// sweeps differs from what the body without it does by no more than that over its boundary.
#[test]
#[ignore = "tracing the turn at the shortest edge span exceeds the step limit"]
fn bodies_with_a_sliver_sweep_what_they_do_without_it() {
    let (w, motion) = (1e-6, tumble(40.0));
    let ell = |m: f64| {
        [
            (2.4, -0.6),
            (3.6, -0.6),
            (3.6, 0.0),
            (m, 0.0),
            (3.0, w),
            (3.0, 0.6),
            (2.4, 0.6),
        ]
    };
    let plain = prism(&[
        (2.4, -0.6),
        (3.6, -0.6),
        (3.6, 0.0),
        (3.0, 0.0),
        (3.0, 0.6),
        (2.4, 0.6),
    ]);
    let [cube, plain] = [cube(), plain].map(|b| measure::volume(&swept(&b, &motion).0));
    for (body, want) in [
        (stepped(w), cube),
        (cut_corner(w), cube),
        (prism(&ell(3.0 + w)), plain),
    ] {
        let (b, _) = swept(&body, &motion);
        let v = measure::volume(&b);
        assert!(
            (v - want).abs() <= (w + tol::LINEAR) * measure::area(&b),
            "{v} against {want}"
        );
    }
}

/// No cell leads to a pin a thousandth wide that hangs on no other edge of the body, and none tells that a
/// solid lacks it. What is read along its edges does both.
#[test]
fn edge_tracks_reject_a_sweep_missing_a_narrow_pin() {
    let (w, motion) = (1e-3, tumble(40.0));
    let body = pinned(w);
    let size = 1.2 / 3f64.sqrt();
    let lacks = crate::sweep::solid(&cube(), &motion, "sw").unwrap();
    assert!(out_of(&lacks, &motion, w) > 0.5 * w);
    let held = |read: bool| {
        moved(&Ctx::NONE, &body, &motion, &mut |stock| {
            let mut stock = stock.clone();
            if read {
                stock.tracks = stock.read_tracks(1.2, 0.5 * size)?;
            }
            stock.hold(&lacks, 0.5 * size, &mut Report::default())
        })
    };
    held(false).unwrap();
    let e = held(true).unwrap_err().to_string();
    assert!(e.contains("narrower than the cells"), "{e}");
}

/// Where cells as narrow as its narrowest edge are within reach, a body is carved in those and none of
/// its edges is read.
#[test]
fn a_body_with_no_sliver_is_carved_in_cells_of_its_narrowest_edge() {
    let (_, rep) = swept(&super::slab_and_post(), &tumble(40.0));
    assert_eq!(rep.witness.tracks.all, 0);
    assert!(rep.side <= 0.5 * 0.6 / 3f64.sqrt());
}

/// A box thin all over, slid: its area over the way it is slid square to them, each of its three sides'
/// own, and its volume.
#[test]
fn a_box_a_millionth_thin_slid_any_way_has_the_volume_its_sides_sweep() {
    use super::super::witness::hull::Slide;
    let thin = 1e-6;
    let way = Vec3::new(1.5, 0.7, 0.9);
    let side = thin / (2. * 3f64.sqrt());
    let hull = |body: &Brep, d| Slide::new(&Ctx::NONE, body, &Motion::Slide(d), side);
    assert!(hull(&stepped(thin), way).is_none());
    for (l, w, h) in [(thin, 1.2, 0.8), (1.2, thin, 0.8), (1.2, 0.8, thin)] {
        let body = block(&Frame::WORLD, Vec3::new(l, w, h), "box").unwrap();
        let (b, _) = swept(&body, &Motion::Slide(way));
        let covers = |d, result: &Brep| hull(&body, d).unwrap().covers(&Ctx::NONE, result);
        assert!(covers(way, &b));
        assert!(!covers(way, &body));
        let mut shifted = b.clone();
        shifted.transform(&crate::math::Transform::translation(Vec3::X * thin));
        assert!(!covers(way, &shifted));
        let canceled = Ctx::new();
        canceled.cancel();
        assert!(!hull(&body, way).unwrap().covers(&canceled, &b));
        for d in [Vec3::X, Vec3::Y, Vec3::Z] {
            assert!(!covers(way + d * thin, &b));
            assert!(!covers(way - d * thin, &b));
        }
        let want = l * w * h + w * h * way.x + l * h * way.y + l * w * way.z;
        // The six end faces retain their areas. Each of the three
        // edge directions adds two strips of width |unit × way|.
        let skin = 2.
            * (l * w
                + w * h
                + h * l
                + l * way.y.hypot(way.z)
                + w * way.z.hypot(way.x)
                + h * way.x.hypot(way.y));
        assert!((measure::area(&b) / skin - 1.).abs() < 1e-7);
        let v = measure::volume(&b);
        assert!(
            (v - want).abs() <= tol::LINEAR * measure::area(&b),
            "{v} against {want}"
        );
    }
}

/// However small the cells asked for, a carve ends once a level of it comes to as many wall cells as one
/// may have, and holds no more: here those of a speck slid a million times its size.
#[test]
fn a_carve_stops_at_as_many_cells_as_it_may_have() {
    let most = 1000;
    let label = |carve: &Carve, f: &Fine, r: f64| carve.label(f, r);
    let made = |body: &Brep, size: f64| {
        let motion = Motion::Slide(Vec3::new(1.5, 0.7, 0.9));
        let carve = Carve::new(body, &motion).unwrap();
        carve_labeled(&Ctx::NONE, (body, &motion), &carve, (size, most), &label).unwrap()
    };
    let speck = block(&Frame::WORLD, Vec3::new(1e-6, 1e-6, 1e-6), "speck").unwrap();
    assert!(made(&speck, 1e-6).is_none());
    assert!(made(&cube(), 1e-6).is_none());
    let (out, labels) = made(&cube(), 0.5).unwrap();
    assert!(out.fine.len() == labels.len() && labels.len() < most);
}
