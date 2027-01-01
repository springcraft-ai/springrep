mod translate;

use std::f64::consts::PI;

use super::*;
use crate::{
    check,
    math::{Frame, Point3, Vec3},
    measure,
    primitive::{block, cylinder, sphere},
};

fn rel(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs()
}

/// Fails unless `a` and `b` are one solid built twice: as many faces under each name, each face
/// of one matched by a face of the other on the same kind of surface with the same area, and the
/// same volume, all within `tol` of their size.
pub(super) fn assert_same_solid(a: &Brep, b: &Brep, tol: f64) {
    assert_eq!(a.name_counts(), b.name_counts());
    let faces = |s: &Brep| {
        let mut out: Vec<(&'static str, f64)> = s
            .face_ids()
            .map(|f| (s.face(f).surface.kind(), measure::face_area(s, f)))
            .collect();
        out.sort_by(|x, y| x.0.cmp(y.0).then(x.1.total_cmp(&y.1)));
        out
    };
    let (fa, fb) = (faces(a), faces(b));
    assert_eq!(fa.len(), fb.len());
    let size = measure::area(a);
    for (x, y) in fa.iter().zip(&fb) {
        assert!(x.0 == y.0 && (x.1 - y.1).abs() <= tol * size, "{x:?} {y:?}");
    }
    assert!(rel(measure::area(a), measure::area(b)) <= tol);
    assert!(rel(measure::volume(a), measure::volume(b)) <= tol);
}

// A ball slid along a line sweeps a capsule: a cylinder of its radius along the slide, with half a
// ball at each end.
#[test]
fn a_ball_slid_along_a_line_is_a_capsule() {
    let (r, d) = (1.5, Vec3::new(3.0, -2.0, 4.0));
    let ball = sphere(
        &Frame::WORLD.translated(Vec3::new(1.0, 2.0, 3.0)),
        r,
        "ball",
    )
    .unwrap();
    let b = solid(&ball, &Motion::Slide(d), "sw").unwrap();
    assert!(check::check(&b).is_empty());
    let l = d.norm();
    let (area, volume) = measure::area_and_volume(&b);
    assert!(
        rel(volume, 4.0 / 3.0 * PI * r.powi(3) + PI * r * r * l) < 1e-9,
        "{volume}"
    );
    assert!(
        rel(area, 4.0 * PI * r * r + 2.0 * PI * r * l) < 1e-9,
        "{area}"
    );
}

#[test]
fn a_notched_ball_slides_with_its_silhouette_through_the_original_poles() {
    let radius = 0.6;
    let ball = sphere(&Frame::WORLD, radius, "ball").unwrap();
    let at = Frame::WORLD.translated(Vec3::new(0.18, 0.18, 0.18));
    let cut = block(&at, Vec3::new(1., 1., 0.95), "cut").unwrap();
    let mut body = crate::boolean::difference(&ball, &cut).unwrap();
    let d = Vec3::new(0.6, 0.3, 0.);
    // The cut removes only leading ends of chords parallel to d.
    // Each surviving chord grows by |d| over the full circular shadow.
    let want = measure::volume(&body) + PI * radius * radius * d.norm();
    let turn = crate::math::Transform::rotation(Vec3::ZERO, Vec3::new(1., 2., 2.) / 3., -1.13);
    body.transform(&crate::math::Transform::translation(Vec3::X * 4.5).then(&turn));
    let swept = solid(&body, &Motion::Slide(turn.vector(d)), "sw").unwrap();
    assert_eq!(check::check(&swept), []);
    assert!(rel(measure::volume(&swept), want) < 1e-8);
}

// A convex body slid by `d` sweeps its own volume and the prism of its shadow along `d`: for the
// unit cube the shadow along a unit `u` has area |u.x| + |u.y| + |u.z|, so the volume is
// 1 + |d.x| + |d.y| + |d.z|.
#[test]
fn a_cube_slid_aslant_adds_the_prism_of_its_shadow() {
    let d = Vec3::new(2.0, 1.0, -3.0);
    let cube = block(&Frame::WORLD, Vec3::new(1.0, 1.0, 1.0), "cube").unwrap();
    let b = solid(&cube, &Motion::Slide(d), "sw").unwrap();
    assert!(check::check(&b).is_empty());
    assert!(
        b.edge_ids()
            .all(|e| matches!(b.edge(e).curve, Some(crate::geom::Curve::Line(_))))
    );
    assert!(
        rel(measure::volume(&b), 7.0) < 1e-12,
        "{}",
        measure::volume(&b)
    );
}

// A torus slid along its own axis sweeps itself and the prism of its shadow, the annulus between
// radii R − r and R + r: 2π²Rr² + 4πRr·L. It grazes the slide along its top and bottom circles.
#[test]
fn a_torus_slid_along_its_axis_adds_the_prism_of_its_annulus() {
    let (big, small, l) = (3.0, 1.0, 5.0);
    let frame = Frame::new(Vec3::new(1.0, 0.0, 2.0), Vec3::new(1.0, 1.0, 1.0), Vec3::X).unwrap();
    let ring = crate::primitive::torus(&frame, big, small, "ring").unwrap();
    let b = solid(&ring, &Motion::Slide(frame.z * l), "sw").unwrap();
    assert!(check::check(&b).is_empty());
    let want = 2.0 * PI * PI * big * small * small + 4.0 * PI * big * small * l;
    assert!(
        rel(measure::volume(&b), want) < 1e-9,
        "{} {want}",
        measure::volume(&b)
    );
}

// A ring of radii R and r lying flat, slid square to its axis by L, farther than its hole is wide
// (L ≥ 2R). At height z its section is the annulus out to R + w, w = √(r² − z²), slid past its hole:
// the stadium of radius R + w and length L, of area π(R + w)² + 2L(R + w). Over z that is
// 2πrR² + π²Rr² + 4πr³/3 + 2L(2rR + πr²/2). Its top and bottom circles stay in their planes and
// sweep the two flat stadiums πR² + 2RL, the outer half of the tube is left at either end,
// 2πr(πR + 2r) in all, and its outermost circle's two sides sweep 2πrL between them.
#[test]
fn a_ring_slid_flat_past_its_hole_fills_it() {
    let (big, small, l) = (6.0, 2.0, 15.0);
    let ring = crate::primitive::torus(&Frame::WORLD, big, small, "ring").unwrap();
    let b = solid(&ring, &Motion::Slide(Vec3::new(l, 0.0, 0.0)), "sw").unwrap();
    let issues = check::check(&b);
    assert!(issues.is_empty(), "{issues:?}");
    let volume = 2.0 * PI * small * big * big
        + PI * PI * big * small * small
        + 4.0 / 3.0 * PI * small.powi(3)
        + 2.0 * l * (2.0 * small * big + PI * small * small / 2.0);
    let area = 2.0 * (PI * big * big + 2.0 * big * l)
        + 2.0 * PI * small * (PI * big + 2.0 * small)
        + 2.0 * PI * small * l;
    let (got_v, got_a) = (measure::volume(&b), measure::area(&b));
    assert!(rel(got_v, volume) < 1e-9, "{got_v} {volume}");
    assert!(rel(got_a, area) < 1e-9, "{got_a} {area}");
}

// A leaning drum pushed straight down through a level plane: the parts of its sweep below and
// above the plane, each cut off by the plane across its swept rims, make up the whole.
#[test]
fn a_slid_drum_cut_by_a_level_plane_keeps_its_volume() {
    let lean = Frame::new(Vec3::new(0.0, 0.0, 3.0), Vec3::new(0.5, 0.0, 0.8), Vec3::X).unwrap();
    let drum = cylinder(&lean, 1.5, 2.0, "drum").unwrap();
    let b = solid(&drum, &Motion::Slide(Vec3::new(0.0, 0.0, -8.0)), "sw").unwrap();
    let below = block(
        &Frame::WORLD.translated(Vec3::new(-8.0, -8.0, -8.0)),
        Vec3::new(16.0, 16.0, 8.0),
        "below",
    )
    .unwrap();
    let above = block(
        &Frame::WORLD.translated(Vec3::new(-8.0, -8.0, 0.0)),
        Vec3::new(16.0, 16.0, 8.0),
        "above",
    )
    .unwrap();
    let low = crate::boolean::intersection(&b, &below).unwrap();
    let high = crate::boolean::intersection(&b, &above).unwrap();
    let whole = measure::volume(&b);
    assert!(rel(measure::volume(&low) + measure::volume(&high), whole) < 1e-9);
}

// A cylinder of radius r and height h, its axis along z, casts a shadow along a unit u of area
// π r² |u.z| + 2 r h |u × z|: the ellipse of each end and the rectangle of its side between.
#[test]
fn a_cylinder_slid_aslant_adds_the_prism_of_its_shadow() {
    let (r, h, d) = (1.0, 2.0, Vec3::new(3.0, 0.0, 4.0));
    let drum = cylinder(&Frame::WORLD, r, h, "drum").unwrap();
    let b = solid(&drum, &Motion::Slide(d), "sw").unwrap();
    assert!(check::check(&b).is_empty());
    // The rims stay circular. The grazing rulings and the paths of
    // their endpoints are straight.
    use crate::geom::Curve;
    for e in b.edge_ids() {
        assert!(matches!(
            b.edge(e).curve,
            Some(Curve::Line(_) | Curve::Circle(_))
        ));
    }
    let u = d.unit().unwrap();
    let shadow = PI * r * r * u.z.abs() + 2.0 * r * h * u.cross(Vec3::Z).norm();
    let want = PI * r * r * h + d.norm() * shadow;
    assert!(
        rel(measure::volume(&b), want) < 1e-9,
        "{} {want}",
        measure::volume(&b)
    );
}

// A drum of radius 2 along x from 6 to 14 at z = −5 pushed up by 16 through the plate (0, −5, 0)–
// (20, 5, 4) cuts the slot 6 ≤ x ≤ 14, |y| ≤ 2 through it: 800 − 128. Its end discs and the rims
// they slide past sweep within the planes x = 6 and x = 14, so every face of the slot is a plane.
#[test]
fn a_drum_pushed_across_its_axis_slides_its_ends_within_their_planes() {
    let end = Frame::new(Vec3::new(6.0, 0.0, -5.0), Vec3::X, Vec3::Y).unwrap();
    let drum = cylinder(&end, 2.0, 8.0, "drum").unwrap();
    let b = solid(&drum, &Motion::Slide(Vec3::new(0.0, 0.0, 16.0)), "sw").unwrap();
    assert!(check::check(&b).is_empty());
    let plate = block(
        &Frame::WORLD.translated(Vec3::new(0.0, -5.0, 0.0)),
        Vec3::new(20.0, 10.0, 4.0),
        "plate",
    )
    .unwrap();
    let cut = crate::boolean::difference(&plate, &b).unwrap();
    let planes = cut
        .face_ids()
        .all(|f| matches!(cut.face(f).surface, crate::geom::Surface::Plane(_)));
    assert!(planes);
    let got = measure::volume(&cut);
    assert!(rel(got, 672.0) < 1e-12, "{got}");
}

/// The turn about the z axis through `angle`, from where the body is drawn.
fn about_z(angle: f64) -> Motion {
    Motion::Turn {
        origin: Vec3::ZERO,
        axis: Vec3::Z,
        from: 0.0,
        to: angle,
    }
}

#[test]
fn a_turn_along_the_entire_boundary_preserves_the_solid() {
    use crate::{math::Transform, primitive::cone};
    let pivot = Vec3::new(3., -2., 1.);
    let frame = Frame::WORLD.translated(pivot);
    for angle in [0., 0.37] {
        let t = Transform::rotation(Vec3::ZERO, Vec3::new(1., 2., 2.) / 3., angle);
        let turn = Motion::Turn {
            origin: t.point(pivot - Vec3::Z),
            axis: -t.vector(Vec3::Z),
            from: 0.2,
            to: -0.4,
        };
        for mut body in [
            cylinder(&frame, 1., 4., "drum").unwrap(),
            cone(&frame, 1., 0.5, 4., "taper").unwrap(),
            cone(&frame, 1., 0., 4., "point").unwrap(),
            // The poles of this chart travel in circles about the
            // turn axis, although the whole surface stays put.
            sphere(&Frame::new(pivot, Vec3::Y, Vec3::X).unwrap(), 0.6, "ball").unwrap(),
        ] {
            body.transform(&t);
            let swept = solid(&body, &turn, "sw").unwrap();
            assert_eq!(check::check(&swept), []);
            assert_same_solid(&body, &swept, 1e-12);
        }
    }
}

// Where each circle about the axis meets the body in one arc, a turn through θ adds to the body θ
// times the moment about the axis of its shadow on a half-plane through the axis, ∫ρ dA (Pappus).
// A ball of radius r whose centre is R from the axis casts a disc: πr²R.
#[test]
fn a_ball_turned_about_a_line_adds_a_piece_of_torus() {
    let (r, big, angle) = (1.0, 4.0, 1.2);
    let ball = sphere(
        &Frame::WORLD.translated(Vec3::new(big, 0.0, 0.5)),
        r,
        "ball",
    )
    .unwrap();
    let b = solid(&ball, &about_z(angle), "sw").unwrap();
    assert!(check::check(&b).is_empty());
    let want = 4.0 / 3.0 * PI * r.powi(3) + angle * PI * r * r * big;
    assert!(
        rel(measure::volume(&b), want) < 1e-9,
        "{} {want}",
        measure::volume(&b)
    );
}

// The volume of the ball of radius `r` about (`big`, 0, 0) turned by `angle` about the z axis,
// `big` less than `r`. At height z the ball is the disc of radius s = √(r² − z²) about (big, 0),
// and the circle of radius ρ about the axis meets it whole for ρ ≤ s − big, else in an arc
// 2 acos((ρ² + big² − s²)/(2ρ·big)) wide, which the turn widens by θ up to the whole circle: up to
// ρ_c, where the arc is 2π − θ, the circle is whole. So the solid is ∫∫ ρ min(arc + θ, 2π) dρ dz.
pub(super) fn turned_ball(r: f64, big: f64, angle: f64) -> f64 {
    let slice = |z: f64| {
        let s = (r * r - z * z).sqrt();
        let arc = |rho: f64| {
            let c = (rho * rho + big * big - s * s) / (2.0 * rho * big);
            2.0 * c.clamp(-1.0, 1.0).acos()
        };
        let c = -(angle / 2.0).cos() * big;
        let whole = (s - big)
            .max(0.0)
            .max(c + (c * c - big * big + s * s).max(0.0).sqrt());
        let mut widened = |rho: f64| rho * (arc(rho) + angle);
        // a circle nearer the axis than big − s misses a disc that does not reach it
        let from = whole.max(big - s);
        let partial = crate::numeric::integrate(&mut widened, from, s + big, 1e-13);
        PI * whole * whole + partial
    };
    let mut column = |a: f64| slice(r * a.sin()) * r * a.cos();
    crate::numeric::integrate(&mut column, -PI / 2.0, PI / 2.0, 1e-12)
}

// The axis passes through the ball, so the circles about it that the ball holds whole stay whole,
// and the rest each meet it in one arc the turn widens by θ, the circles just beyond those to the
// whole: a little less than πr²Rθ is added. Beyond the axis the ball at the start and the ball at
// the end pass through each other between the points the axis pierces both, along an arc no edge
// of either reaches: the two hemispheres sewn to the swept torus as they stand cross there and
// count that lens twice.
#[test]
fn a_ball_turned_about_a_line_through_it_adds_a_piece_of_torus() {
    let (r, big, angle) = (1.0, 0.5, 1.0);
    let ball = sphere(
        &Frame::WORLD.translated(Vec3::new(big, 0.0, 0.0)),
        r,
        "ball",
    )
    .unwrap();
    let b = solid(&ball, &about_z(angle), "sw").unwrap();
    assert!(check::check(&b).is_empty());
    let want = turned_ball(r, big, angle);
    let twice = 4.0 / 3.0 * PI * r.powi(3) + angle * PI * r * r * big;
    assert!(want < twice - 5e-3, "{want} {twice}");
    let got = measure::volume(&b);
    assert!(rel(got, want) < 1e-9, "{got} {want}");
}

// The ball of radius 2 about (1, 0, 0) turned 120° about the z axis. Near the axis the balls at
// the two ends overlap between the points the axis pierces both, with no edge of either crossing
// the other.
#[test]
fn a_ball_turned_far_about_a_line_through_it_closes_round_the_axis() {
    let angle = 2.0 * PI / 3.0;
    let ball = sphere(&Frame::WORLD.translated(Vec3::X), 2.0, "ball").unwrap();
    let b = solid(&ball, &about_z(angle), "sw").unwrap();
    assert!(check::check(&b).is_empty());
    let want = turned_ball(2.0, 1.0, angle);
    let got = measure::volume(&b);
    assert!(rel(got, want) < 1e-9, "{got} {want}");
}

// The unit cube from (1, 0, 0) turned about the z axis: its shadow spans radii 1 to √5 at every
// height, a moment of (5 − 1)/2.
#[test]
fn a_cube_turned_about_a_line_beside_it() {
    // Past half a turn the faces the turn carries round lie beyond the axis from where they start.
    for angle in [0.9, 4.0] {
        let cube = block(
            &Frame::WORLD.translated(Vec3::X),
            Vec3::new(1.0, 1.0, 1.0),
            "cube",
        )
        .unwrap();
        let b = solid(&cube, &about_z(angle), "sw").unwrap();
        assert!(check::check(&b).is_empty());
        assert!(
            rel(measure::volume(&b), 1.0 + 2.0 * angle) < 1e-9,
            "{angle} {}",
            measure::volume(&b)
        );
    }
}

#[test]
fn overlapping_corner_orbits_fill_the_same_section_after_rotation() {
    use crate::math::Transform;
    let pivot = Vec3::new(-2., 3., 1.);
    for angle in [0., 0.37, -1.13] {
        let t = Transform::rotation(Vec3::ZERO, Vec3::new(1., 2., 2.) / 3., angle);
        // The square's four corner radii cover the disk after a
        // quarter turn. The offset rectangle covers radii 3 to √17
        // after a whole turn, with the minimum inside a side.
        for (origin, size, travel, area) in [
            (
                Vec3::new(-0.5, -0.5, 0.),
                Vec3::new(1., 1., 2.),
                PI / 2.,
                PI / 2.,
            ),
            (
                Vec3::new(3., -1., 0.),
                Vec3::new(1., 2., 1.),
                -2. * PI,
                8. * PI,
            ),
        ] {
            let mut body = block(&Frame::WORLD.translated(pivot + origin), size, "base").unwrap();
            body.transform(&t);
            let motion = Motion::Turn {
                origin: t.point(pivot),
                axis: t.vector(Vec3::Z),
                from: 0.,
                to: travel,
            };
            let b = solid(&body, &motion, "sw").unwrap();
            assert_eq!(check::check(&b), []);
            assert!(rel(measure::volume(&b), area * size.z) < 1e-10);
            // The inner seam follows the planar characteristic;
            // the outer seam follows a material edge.
            assert!(b.edge_ids().all(|e| matches!(
                b.edge(e).curve,
                Some(crate::geom::Curve::Line(_) | crate::geom::Curve::Circle(_))
            )));
            assert_eq!(
                b.name_counts()
                    .keys()
                    .filter(|s| s.starts_with("base."))
                    .count(),
                2
            );
        }
    }
}

// The unit cube turned a whole turn fills the ring between radii 1 and √5: 4π.
#[test]
fn a_cube_turned_a_whole_turn_is_a_ring() {
    let cube = block(
        &Frame::WORLD.translated(Vec3::X),
        Vec3::new(1.0, 1.0, 1.0),
        "cube",
    )
    .unwrap();
    let b = solid(&cube, &about_z(2.0 * PI), "sw").unwrap();
    assert!(check::check(&b).is_empty());
    assert!(
        rel(measure::volume(&b), 4.0 * PI) < 1e-9,
        "{}",
        measure::volume(&b)
    );
}

// Starting at the other end and reversing the turn sweeps the same set.
#[test]
#[ignore = "extended solid sweep regression"]
fn a_whole_turn_has_the_same_boundary_in_either_direction() {
    let cube = block(
        &Frame::WORLD.translated(Vec3::X),
        Vec3::new(1.0, 1.0, 1.0),
        "cube",
    )
    .unwrap();
    let ball = sphere(&Frame::WORLD.translated(Vec3::new(3.0, 0.0, 1.0)), 1.0, "b").unwrap();
    let drum = cylinder(
        &Frame::new(Vec3::new(0.0, 5.0, 0.0), Vec3::Y, Vec3::X).unwrap(),
        1.0,
        0.5,
        "drum",
    )
    .unwrap();
    let turn = |from: f64, to: f64| Motion::Turn {
        origin: Point3::new(0.0, 0.0, 0.5),
        axis: Vec3::Z,
        from,
        to,
    };
    for (body, motion) in [
        (&cube, turn(0.0, 2.0 * PI)),
        (&cube, turn(0.7, 0.7 - 2.0 * PI)),
        (&ball, turn(-1.0, 2.0 * PI - 1.0)),
        (&drum, turn(0.3, 0.3 + 2.0 * PI)),
    ] {
        let forward = solid(body, &motion, "sw").unwrap();
        let Motion::Turn { from, to, .. } = motion else {
            unreachable!()
        };
        let reverse = solid(body, &turn(to, from), "sw").unwrap();
        assert!(check::check(&forward).is_empty());
        assert!(check::check(&reverse).is_empty());
        assert_same_solid(&forward, &reverse, 1e-10);
    }
}

// A drum of radius 1 and length ½ along y, its axis 5 from the z axis, turned about it: at height z
// its shadow runs from 5 − s to √((5 + s)² + ¼), s = √(1 − z²), a moment of ∫(20s + ¼)/2 dz =
// 5π + ¼. Its side grazes the turn along curves that are neither lines nor circles.
#[test]
fn a_drum_turned_about_a_line_square_to_its_axis() {
    let angle = 0.7;
    let frame = Frame::new(Vec3::new(5.0, 0.0, 0.0), Vec3::Y, Vec3::X).unwrap();
    let drum = cylinder(&frame, 1.0, 0.5, "drum").unwrap();
    let b = solid(&drum, &about_z(angle), "sw").unwrap();
    assert!(check::check(&b).is_empty());
    let want = PI * 0.5 + angle * (5.0 * PI + 0.25);
    assert!(
        rel(measure::volume(&b), want) < 1e-9,
        "{} {want}",
        measure::volume(&b)
    );
}

// A disc of radius 2 and thickness ½ along y, whose rim passes through the z axis, turned a
// quarter turn about it: the turn holds that point of the rim still. At height z its shadow runs
// from 2 − s to √((2 + s)² + ¼), s = √(4 − z²), a moment of ∫(8s + ¼)/2 dz = 8π + ½.
#[test]
fn a_disc_turned_about_a_line_through_its_rim() {
    let angle = PI / 2.0;
    let frame = Frame::new(Vec3::new(2.0, 0.0, 0.0), Vec3::Y, Vec3::X).unwrap();
    let disc = cylinder(&frame, 2.0, 0.5, "disc").unwrap();
    let b = solid(&disc, &about_z(angle), "sw").unwrap();
    assert!(check::check(&b).is_empty());
    let want = 2.0 * PI + angle * (8.0 * PI + 0.5);
    assert!(
        rel(measure::volume(&b), want) < 1e-9,
        "{} {want}",
        measure::volume(&b)
    );
}

// A rod of radius r along x from 0 to L, turned through θ about the z axis, which passes through
// the centre of its near end. Its far rim's axis meets the turn's, so the rim sweeps a sphere about
// that point. At height z it is the box of the next test with a = 0, b = L and c = w = √(r² − z²),
// whose swept area 2wL + θ(L² + w²)/2 + atan(w/L)(L² + w²) − Lw is integrated over z.
#[test]
fn a_rod_turned_about_a_line_through_its_end_sweeps_its_rim_on_a_sphere() {
    let (r, l, angle) = (0.5, 5.0, 2.0 * PI / 3.0);
    let rod = cylinder(
        &Frame::new(Vec3::ZERO, Vec3::X, Vec3::Y).unwrap(),
        r,
        l,
        "rod",
    )
    .unwrap();
    let swept = solid(&rod, &about_z(angle), "sw").unwrap();
    assert!(check::check(&swept).is_empty());
    let area = |w: f64| {
        let r2 = l * l + w * w;
        2.0 * w * l + angle * r2 / 2.0 + (w / l).atan() * r2 - l * w
    };
    let mut slice = |a: f64| area(r * a.cos()) * r * a.cos();
    let want = crate::numeric::integrate(&mut slice, -PI / 2.0, PI / 2.0, 1e-13);
    let got = measure::volume(&swept);
    assert!(rel(got, want) < 1e-9, "{got} {want}");
}

// The box a ≤ x ≤ b, |y| ≤ c, 0 ≤ z ≤ h turned through θ about the z axis. Its faces square to x
// each graze the turn along y = 0 and cross themselves turned. At radius ρ
// it spans one arc out to √(b² + c²), which the turn widens by θ, except past b, where it spans two
// arcs ±(acos(b/ρ), asin(c/ρ)) that the turn joins into one, widening it by θ + 2 acos(b/ρ). With
// ∫ρ acos(b/ρ) dρ from b to √(b² + c²) = (φ(b² + c²) − bc)/2, φ = atan(c/b), the area swept is
// 2c(b − a) + θ(b² + c² − a²)/2 + φ(b² + c²) − bc.
#[test]
fn a_turned_box_joins_the_two_outer_arcs() {
    // At a = 0 the axis cuts the end face between two straight
    // trims. Both caps end on this same segment of the axis.
    for (a, b, c, h, angle) in [(10.0, 13.0, 2.0, 3.0, PI / 3.0), (0.0, 2.0, 0.5, 1.0, 0.6)] {
        let corner = Frame::WORLD.translated(Vec3::new(a, -c, 0.0));
        let cube = block(&corner, Vec3::new(b - a, 2.0 * c, h), "box").unwrap();
        let swept = solid(&cube, &about_z(angle), "sw").unwrap();
        assert!(check::check(&swept).is_empty());
        let phi = (c / b).atan();
        let r2 = b * b + c * c;
        let want = h * (2.0 * c * (b - a) + angle * (r2 - a * a) / 2.0 + phi * r2 - b * c);
        let got = measure::volume(&swept);
        assert!(rel(got, want) < 1e-9, "{got} {want}");
    }
}

#[test]
fn an_axis_through_a_box_end_is_shared_by_both_caps_in_inclined_frames() {
    let corner = Frame::WORLD.translated(Vec3::new(-0.5, -0.5, 0.));
    let body = block(&corner, Vec3::new(1., 1., 2.), "box").unwrap();
    // The same section as the preceding test, with b = 2, c = 1/2.
    let want = 1. + 4.25 * (0.3 + 0.25_f64.atan());
    for angle in [0.37, -1.13] {
        let t = crate::math::Transform::rotation(Vec3::ZERO, Vec3::new(1., 2., 2.) / 3., angle);
        let mut placed = body.clone();
        placed.transform(&t);
        for to in [-0.6, 0.6] {
            let turn = Motion::Turn {
                origin: Vec3::ZERO,
                axis: t.vector(Vec3::Y),
                from: 0.,
                to,
            };
            let swept = solid(&placed, &turn, "sw").unwrap();
            assert_eq!(check::check(&swept), []);
            assert!(rel(measure::volume(&swept), want) < 1e-9);
        }
    }
}

#[test]
fn a_turned_notch_meets_the_end_cap_at_another_instant() {
    use crate::tol;
    let (w, h, x, z) = (0.5_f64, 2_f64, 0.3_f64, 1.6_f64);
    let corner = Frame::WORLD.translated(Vec3::new(-w, -w, 0.));
    let body = block(&corner, Vec3::new(2. * w, 2. * w, h), "box").unwrap();
    let cut = Frame::WORLD.translated(Vec3::new(x, 0.28, z));
    let notch = block(&cut, Vec3::new(1., 1., 1.), "cut").unwrap();
    let body = crate::boolean::difference(&body, &notch).unwrap();
    // In each notched section the turn closes every interior angular
    // gap (at most 2 atan(w/h)). At radius r the last positive angle
    // falls from asin(w/r) to asin(x/r) once the side ends at (w,z).
    // Beyond (x,h) only the opposite arm remains, ending at -acos(h/r).
    let (lo, mid, hi) = (w.hypot(z), x.hypot(h), w.hypot(h));
    let loss = crate::numeric::integrate(
        &mut |r| r * ((w / r).asin() - (x / r).asin()),
        lo,
        mid,
        tol::LINEAR,
    ) + crate::numeric::integrate(
        &mut |r| r * ((w / r).asin() + (h / r).acos()),
        mid,
        hi,
        tol::LINEAR,
    );
    let turn = 0.6 + 2. * (w / h).atan();
    let section = w * h + hi * hi * turn / 2.;
    let want = section - (w - 0.28) * loss;
    // The missing end area reappears at the floor of the notch.
    // In the notched slices, replace the end of the side and part
    // of the outer arc by two arcs at lo and mid and two straights.
    let perimeter = 2. * (w + h) + hi * turn;
    let removed = h - z + 2. * hi * (w / h).atan();
    let added = lo * ((w / lo).asin() - (x / lo).asin()) + h - (lo * lo - x * x).sqrt()
        + 2. * mid * (x / h).atan()
        + w
        - x;
    let area = 2. * section + 2. * w * perimeter + (w - 0.28) * (added - removed);
    for to in [0.6, -0.6] {
        let motion = Motion::Turn {
            origin: Vec3::ZERO,
            axis: Vec3::Y,
            from: 0.,
            to,
        };
        let swept = solid(&body, &motion, "sw").unwrap();
        assert_eq!(check::check(&swept), []);
        assert!(rel(measure::volume(&swept), want) < 1e-9);
        assert!(rel(measure::area(&swept), area) < 1e-9);
    }
}

/// The right-hand screw about the z axis that rises `lead` a turn.
fn screw_z(lead: f64) -> crate::sweep::Helix {
    crate::sweep::Helix {
        origin: Vec3::ZERO,
        axis: Vec3::Z,
        rise: lead / (2.0 * PI),
        sign: 1.0,
    }
}

// Each screw orbit meets the box in one interval: at fixed radius
// the quadrant makes both planar coordinates monotone, and height
// is monotone too. The outward flux per radian is 1 through an end,
// 2·4.5 across y and 2·|y+½| across x. At y=0 or −1 the grazing
// line coincides with a trim. Check clear trims on both sides too.
#[test]
fn a_screw_keeps_the_wall_when_a_plane_grazes_on_its_trim() {
    use crate::math::Transform;
    for angle in [0., 0.37, -1.13] {
        let t = Transform::rotation(Vec3::ZERO, Vec3::new(1., 2., 2.) / 3., angle);
        for (y, travel) in [(0., 0.6), (0., -0.6), (-1., 0.6), (0.5, 0.6), (-1.5, 0.6)] {
            let mut body = block(
                &Frame::WORLD.translated(Vec3::new(4., y, 0.)),
                Vec3::new(1., 1., 2.),
                "bar",
            )
            .unwrap();
            body.transform(&t);
            let mut screw = screw_z(2. * PI);
            screw.axis = t.vector(Vec3::Z);
            let motion = Motion::Screw {
                screw,
                from: 0.,
                to: travel,
            };
            let b = solid(&body, &motion, "sw").unwrap();
            assert_eq!(check::check(&b), []);
            let want = 2. + travel.abs() * (10. + 2. * (y + 0.5).abs());
            assert!(rel(measure::volume(&b), want) < 1e-8);
        }
    }
}

#[test]
fn a_screw_joins_the_corner_orbits_around_the_axis() {
    check_corner_orbits(0., 2.);
}

#[test]
#[ignore = "extended sweep in an inclined frame"]
fn inclined_corner_orbits_share_the_cylinder_in_both_directions() {
    for travel in [2., -2.] {
        check_corner_orbits(-1.13, travel);
    }
}

fn check_corner_orbits(angle: f64, travel: f64) {
    use std::f64::consts::LN_2;
    let mut body = block(
        &Frame::WORLD.translated(Vec3::new(-0.5, -0.5, 0.)),
        Vec3::new(1., 1., 2.),
        "bar",
    )
    .unwrap();
    let t = crate::math::Transform::rotation(Vec3::ZERO, Vec3::new(1., 2., 2.) / 3., angle);
    let mut screw = screw_z(2. * PI);
    if angle != 0. {
        body.transform(&t);
        screw.axis = t.vector(Vec3::Z);
    }
    let motion = Motion::Screw {
        screw,
        from: 0.,
        to: travel,
    };
    let b = solid(&body, &motion, "sw").unwrap();
    assert_eq!(check::check(&b), []);
    // From either end to mid-height the section is a square
    // turned through z radians. Its area 1 + z - tan(z/2)
    // reaches π/2 at a quarter turn and stays there to z=2.
    let want = 3. * PI - PI * PI / 4. - 2. * LN_2;
    assert!(rel(measure::volume(&b), want) < 1e-7);
    // In each quadrant of either half the two straight parts run
    // from x = tan(z/2)/2 to 1/2 along the square's sides. One is
    // fixed; the other sweeps a helicoid with area element
    // hypot(1,x) dx dz. The corner arc spans min(z,π/2) radians.
    let flat = PI / 4. - LN_2 / 2.;
    let twisted = crate::numeric::integrate(
        &mut |x| 2. * (2. * x).atan() * x.hypot(1.),
        0.,
        0.5,
        crate::tol::LINEAR,
    );
    let arcs = (PI - PI * PI / 8.) / 2_f64.sqrt();
    let area = 2. + 8. * (flat + twisted + arcs);
    assert!(rel(measure::area(&b), area) < 1e-7);
}

// A ball screwed along a helix no tighter than itself sweeps the tube about its centre's helix,
// π r² times the helix's length θ√(R² + c²), and a ball at each end.
#[test]
#[ignore = "extended solid sweep regression"]
fn a_ball_screwed_along_a_helix_is_a_tube() {
    let (r, big, lead, angle) = (1.0, 5.0, 6.0, 4.0);
    let ball = sphere(
        &Frame::WORLD.translated(Vec3::new(big, 0.0, 0.0)),
        r,
        "ball",
    )
    .unwrap();
    let screw = screw_z(lead);
    let motion = Motion::Screw {
        screw,
        from: 0.0,
        to: angle,
    };
    let b = solid(&ball, &motion, "sw").unwrap();
    assert!(check::check(&b).is_empty());
    let length = angle * (big * big + screw.rise * screw.rise).sqrt();
    let want = 4.0 / 3.0 * PI * r.powi(3) + PI * r * r * length;
    assert!(
        rel(measure::volume(&b), want) < 1e-9,
        "{} {want}",
        measure::volume(&b)
    );
}

// The bar 4 ≤ x ≤ 12, |y| ≤ 8, |z| ≤ 1 screwed one turn of lead 6 about the z axis, within the
// cylinder of radius 5. A point at radius ρ is in the bar at turn t while its angle from the bar's
// is within a = acos(4/ρ), so at each angle the turn covers heights 2 + 2ca long, c the rise a
// radian, or two such runs 2 + c(a ± φ) long within a of where the bar starts. Over the turn that is
// 4π + 4πca + 4a a unit of ρ dρ: 18π from radius 4 to 5, and with ∫ρ acos(4/ρ) dρ = 8(25φ₁/16 −
// 3/4), φ₁ = acos(4/5), (4πc + 4)·8(25φ₁/16 − 3/4) = 200φ₁ − 96 more.
#[test]
fn a_bar_screwed_a_turn_cuts_a_square_thread() {
    let bar = block(
        &Frame::WORLD.translated(Vec3::new(4.0, -8.0, -1.0)),
        Vec3::new(8.0, 16.0, 2.0),
        "bar",
    )
    .unwrap();
    let motion = Motion::Screw {
        screw: screw_z(6.0),
        from: 0.0,
        to: 2.0 * PI,
    };
    let b = solid(&bar, &motion, "sw").unwrap();
    assert!(check::check(&b).is_empty());
    let rod = cylinder(
        &Frame::WORLD.translated(Vec3::new(0.0, 0.0, -2.0)),
        5.0,
        10.0,
        "rod",
    )
    .unwrap();
    let thread = crate::boolean::intersection(&b, &rod).unwrap();
    let want = 18.0 * PI + 200.0 * 0.8f64.acos() - 96.0;
    let got = measure::volume(&thread);
    assert!(rel(got, want) < 1e-9, "{got} {want}");
}

// Two slides at once are the slide by their sum: the unit cube slid by (2, 1, 0) adds the prism
// of its shadow along the slide, 2 + 1. Built as a motion whose velocity may change.
#[test]
fn a_cube_slid_two_ways_at_once_adds_the_prism_of_its_shadow() {
    let cube = block(&Frame::WORLD, Vec3::new(1.0, 1.0, 1.0), "cube").unwrap();
    let motion = Motion::Then(
        Box::new(Motion::Slide(Vec3::new(2.0, 0.0, 0.0))),
        Box::new(Motion::Slide(Vec3::new(0.0, 1.0, 0.0))),
    );
    let b = solid(&cube, &motion, "sw").unwrap();
    assert!(check::check(&b).is_empty());
    assert!(
        rel(measure::volume(&b), 4.0) < 1e-9,
        "{}",
        measure::volume(&b)
    );
}

/// The volume a cube of side 2 about the origin fills as it is slid without turning along the arc
/// `(−r sin a, r (1 − cos a), 0)` for `a` from `a0` to `a1` (within a quarter turn of 0): a section
/// at `x` meets the squares whose `sin a` lies within `(−x ∓ 1) / r`, and its height runs from the
/// lowest of their bottoms to the highest of their tops, as the height of the arc grows with `|a|`.
fn arc_sweep_volume(r: f64, a0: f64, a1: f64) -> f64 {
    let height = |a: f64| r * (1.0 - a.cos());
    let (x0, x1) = (-r * a1.sin() - 1.0, -r * a0.sin() + 1.0);
    let n = 200_000;
    let dx = (x1 - x0) / n as f64;
    let section = |x: f64| {
        let lo = ((-x - 1.0) / r).max(a0.sin()).asin();
        let hi = ((1.0 - x) / r).min(a1.sin()).asin();
        let near = if lo <= 0.0 && hi >= 0.0 {
            0.0
        } else {
            lo.abs().min(hi.abs())
        };
        let far = lo.abs().max(hi.abs());
        (height(far) + 1.0) - (height(near) - 1.0)
    };
    // Midpoints, the section's kinks at the ends of the arc's own run of x aside, which a rule
    // this fine settles far inside the test's tolerance.
    (0..n)
        .map(|i| section(x0 + (i as f64 + 0.5) * dx))
        .sum::<f64>()
        * dx
        * 2.0
}

/// Turned by `a` about the z axis and then by `−a` about the line through `(0, r, 0)` along it, a
/// body is slid without turning along the arc of [`arc_sweep_volume`].
fn along_arc(r: f64, a0: f64, a1: f64) -> Motion {
    Motion::Then(
        Box::new(Motion::Turn {
            origin: Vec3::ZERO,
            axis: Vec3::Z,
            from: a0,
            to: a1,
        }),
        Box::new(Motion::Turn {
            origin: Vec3::new(0.0, r, 0.0),
            axis: Vec3::Z,
            from: -a0,
            to: -a1,
        }),
    )
}

// Slid along an arc from where it heads along −x, a cube's faces square to y move within their own
// planes where the motion starts. For the half arc the section's height is the square's 2 plus the
// arc's rise, and the volume is 2 (4 + 2r (sin a + 1 − cos a)).
#[test]
fn a_cube_slid_along_an_arc_from_where_two_faces_stand_still() {
    let cube = block(
        &Frame::WORLD.translated(Vec3::new(-1.0, -1.0, -1.0)),
        Vec3::new(2.0, 2.0, 2.0),
        "cube",
    )
    .unwrap();
    let (r, a) = (10.0, PI / 3.0);
    let b = solid(&cube, &along_arc(r, 0.0, a), "sw").unwrap();
    assert!(check::check(&b).is_empty());
    let closed = 2.0 * (4.0 + 2.0 * r * (a.sin() + 1.0 - a.cos()));
    assert!(rel(arc_sweep_volume(r, 0.0, a), closed) < 1e-9);
    assert!(
        rel(measure::volume(&b), closed) < 1e-9,
        "{}",
        measure::volume(&b)
    );
    // Across that instant the faces square to y turn from moving in to moving out.
    let b = solid(&cube, &along_arc(r, -a, a), "sw").unwrap();
    assert!(check::check(&b).is_empty());
    let want = arc_sweep_volume(r, -a, a);
    assert!(
        rel(measure::volume(&b), want) < 1e-7,
        "{} {want}",
        measure::volume(&b)
    );
}

// A frame riding a circle about the z axis turns about the axis as it goes, so a cube it carries
// sweeps what the cube turned through the same angle does. The unit cube from (1, ½, 0) casts a
// square on a half-plane through the axis from radius √(5/4) to radius 5/2: a moment of 5/2.
#[test]
fn a_cube_carried_round_a_circle_is_a_cube_turned() {
    let angle = 0.9;
    let cube = block(
        &Frame::WORLD.translated(Vec3::new(1.0, 0.5, 0.0)),
        Vec3::new(1.0, 1.0, 1.0),
        "cube",
    )
    .unwrap();
    let circle = crate::geom::Curve::Circle(crate::geom::Circle {
        frame: Frame::WORLD,
        radius: 3.0,
    });
    let motion = Motion::Along {
        path: circle,
        range: (0.0, angle),
        up: Vec3::Z,
    };
    let b = solid(&cube, &motion, "sw").unwrap();
    assert!(check::check(&b).is_empty());
    let got = measure::volume(&b);
    assert!(rel(got, 1.0 + 2.5 * angle) < 1e-7, "{got}");
}

// An upright drum of radius 1 whose axis is 3 from the z axis, carried round a circle about it:
// the drum turned, its disc's shadow on a half-plane through the axis spanning radii 2 to 4, a
// moment of 6. It grazes the turn along whole rulings, found at each height by its rate's closed
// form round the drum.
#[test]
fn a_drum_carried_round_a_circle_is_a_drum_turned() {
    let angle = 0.8;
    // Its seam away from the rulings it grazes along, which face the axis and face away.
    let frame = Frame::new(Vec3::new(3.0, 0.0, 0.0), Vec3::Z, Vec3::Y).unwrap();
    let drum = cylinder(&frame, 1.0, 1.0, "drum").unwrap();
    let circle = crate::geom::Curve::Circle(crate::geom::Circle {
        frame: Frame::WORLD,
        radius: 3.0,
    });
    let motion = Motion::Along {
        path: circle,
        range: (0.0, angle),
        up: Vec3::Z,
    };
    let b = solid(&drum, &motion, "sw").unwrap();
    assert!(check::check(&b).is_empty());
    let got = measure::volume(&b);
    assert!(rel(got, PI + 6.0 * angle) < 1e-7, "{got}");
}

// With the path's axis as up, carrying the drum around the circle is a turn.
// Its footprint has two semicircular ends and parallel arcs of radii 2 and 4.
#[test]
fn a_spline_sided_drum_carried_along_a_circle_sweeps_a_curved_slot() {
    use crate::geom::NurbsCurve;
    use crate::profile::{NamedSegment, Profile, Segment};
    let angle = 0.8;
    let h = std::f64::consts::FRAC_1_SQRT_2;
    let pts = [
        (1.0, 0.0),
        (1.0, 1.0),
        (0.0, 1.0),
        (-1.0, 1.0),
        (-1.0, 0.0),
        (-1.0, -1.0),
        (0.0, -1.0),
        (1.0, -1.0),
        (1.0, 0.0),
    ];
    let w = vec![1.0, h, 1.0, h, 1.0, h, 1.0, h, 1.0];
    let knots = vec![
        0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
    ];
    let ctrl = pts.iter().map(|&(x, y)| Point3::new(x, y, 0.0)).collect();
    let curve = NurbsCurve::new(2, knots, ctrl, Some(w)).unwrap();
    let rim = Profile::outline(vec![NamedSegment::new(
        Segment::Nurbs {
            curve,
            reversed: false,
        },
        "rim",
    )]);
    let at = Frame::new(Vec3::new(3.0, 0.0, 0.0), Vec3::Z, Vec3::Y).unwrap();
    let extruded = crate::sweep::extrude(&rim, &at, 2.0, "d").unwrap();
    let mut spline = extruded.clone();
    for f in extruded.face_ids() {
        let s = &extruded.face(f).surface;
        let wide = (
            crate::math::Vec2::new(0.0, -1.0),
            crate::math::Vec2::new(1.0, 3.0),
        );
        if let Some(n) = funnel::spline_form(s, wide) {
            spline.face_mut(f).surface = crate::geom::Surface::Nurbs(Box::new(n));
        }
    }
    let motion = Motion::Along {
        path: crate::geom::Curve::Circle(crate::geom::Circle {
            frame: Frame::WORLD,
            radius: 3.0,
        }),
        range: (0.0, angle),
        up: Vec3::Z,
    };
    let length = 3.0 * angle;
    let section = PI + 2.0 * length;
    let perimeter = 2.0 * PI + 2.0 * length;
    let verify = |b: &Brep| {
        assert!(check::check(b).is_empty());
        assert!(rel(measure::volume(b), 2.0 * section) < 1e-7);
        assert!(rel(measure::area(b), 2.0 * (section + perimeter)) < 1e-7);
        for t in [0.0, 0.3, 0.5, 1.0] {
            let mut placed = spline.clone();
            placed.transform(&motion.rate(t).0);
            let common = crate::boolean::intersection(b, &placed).unwrap();
            assert!(check::check(&common).is_empty());
            assert!(rel(measure::volume(&common), 2.0 * PI) < 1e-7);
        }
    };
    verify(&solid(&spline, &motion, "sw").unwrap());
}

// Slid and turned in its own plane at once, a torus grazes along two whole meridians at every
// instant, whichever way its center goes then: its rate `|W| cos u cos v` from that way vanishes there
// for every v. That is refused, not built wrong.
#[test]
fn a_torus_grazing_along_a_whole_meridian_is_refused() {
    let ring = crate::primitive::torus(&Frame::WORLD, 2.0, 0.5, "ring").unwrap();
    let motion = Motion::Then(
        Box::new(Motion::Slide(Vec3::new(1.0, 0.0, 0.0))),
        Box::new(Motion::Turn {
            origin: Point3::new(0.0, 9.0, 0.0),
            axis: Vec3::Z,
            from: 0.0,
            to: 0.5,
        }),
    );
    assert!(matches!(
        solid(&ring, &motion, "sw"),
        Err(crate::Error::Unsupported(_))
    ));
}

// Two slides at once are one, along their sum: the ring slid flat by (3, 4) past its hole, whose
// volume is the closed form of the test of one slide.
#[test]
fn two_slides_at_once_are_the_slide_of_their_sum() {
    let (big, small, l) = (2.0, 0.5, 5.0);
    let ring = crate::primitive::torus(&Frame::WORLD, big, small, "ring").unwrap();
    let motion = Motion::Then(
        Box::new(Motion::Slide(Vec3::new(3.0, 0.0, 0.0))),
        Box::new(Motion::Slide(Vec3::new(0.0, 4.0, 0.0))),
    );
    let b = solid(&ring, &motion, "sw").unwrap();
    assert!(check::check(&b).is_empty());
    let want = 2.0 * PI * small * big * big
        + PI * PI * big * small * small
        + 4.0 / 3.0 * PI * small.powi(3)
        + 2.0 * l * (2.0 * small * big + PI * small * small / 2.0);
    let got = measure::volume(&b);
    assert!(rel(got, want) < 1e-9, "{got} {want}");
}

// A ring turned about two skew lines at once grazes along a whole meridian at one instant.
// The hard cases check the resulting solid in both directions.
#[test]
fn a_ring_grazes_along_a_whole_meridian_at_one_instant() {
    let frame = Frame::new(Point3::new(3.0, 0.0, 2.0), Vec3::Z, Vec3::X).unwrap();
    let ring = crate::primitive::torus(&frame, 1.0, 0.22, "ring").unwrap();
    let (h, a, b) = (
        std::f64::consts::FRAC_1_SQRT_2,
        45f64.to_radians(),
        20f64.to_radians(),
    );
    let (from, to) = (-100f64.to_radians(), 100f64.to_radians());
    let motion = Motion::Then(
        Box::new(Motion::Turn {
            origin: Point3::new(2.0, 0.0, 0.0),
            axis: Vec3::Z,
            from: 0.7 * from,
            to: 0.7 * to,
        }),
        Box::new(Motion::Turn {
            origin: Point3::new(0.0, h * a.cos(), h * a.sin()),
            axis: Vec3::new(b.cos(), b.sin() * a.cos(), b.sin() * a.sin()),
            from,
            to,
        }),
    );
    let crate::geom::Surface::Torus(t) = &ring.face(ring.face_ids().next().unwrap()).surface else {
        unreachable!()
    };
    let found = funnel::meridians(
        &crate::ctx::Ctx::NONE,
        t,
        (0.0, 2.0 * PI),
        &motion,
        (0.0, 1.0),
    )
    .unwrap();
    assert_eq!(found.len(), 1);
}

// A torus turned a quarter as fast about a vertical line as the frame it is seen from turns about
// a level one. The grazing curve where the span starts runs round the tube across a sheet whose map
// nearly drops rank, where projecting its points lands up to 2e-2 mm off the sheet; its pcurve is
// the spline through its points in the sheet's own parameters, and the solid is valid.
#[test]
#[ignore = "extended solid sweep regression"]
fn a_tumbling_torus_keeps_its_pcurves_on_its_sheets() {
    let ring = crate::primitive::torus(
        &Frame::WORLD.translated(Vec3::new(3.0, 0.0, 2.0)),
        1.0,
        0.5,
        "ring",
    )
    .unwrap();
    let (from, to) = (-75f64.to_radians(), 75f64.to_radians());
    let h = 0.5f64.sqrt() * 45f64.to_radians().cos();
    let motion = Motion::Then(
        Box::new(Motion::Turn {
            origin: Vec3::new(2.0, 0.0, 0.0),
            axis: Vec3::Z,
            from: 0.25 * from,
            to: 0.25 * to,
        }),
        Box::new(Motion::Turn {
            origin: Vec3::new(0.0, h, h),
            axis: Vec3::X,
            from: -from,
            to: -to,
        }),
    );
    let b = solid(&ring, &motion, "sw").unwrap();
    let issues = check::check(&b);
    assert!(issues.is_empty(), "{issues:?}");
}

/// The tumble of the torus above: turned a quarter as fast about the upright line through (2, 0, 0)
/// as it is turned back about the line through (0, ½, ½) along x, for `t` from −75° to 75°.
fn tumble() -> Motion {
    let (from, to) = (-75f64.to_radians(), 75f64.to_radians());
    Motion::Then(
        Box::new(Motion::Turn {
            origin: Vec3::new(2.0, 0.0, 0.0),
            axis: Vec3::Z,
            from: 0.25 * from,
            to: 0.25 * to,
        }),
        Box::new(Motion::Turn {
            origin: Vec3::new(0.0, 0.5, 0.5),
            axis: Vec3::X,
            from: -from,
            to: -to,
        }),
    )
}

fn ring_tumble(from: f64, to: f64) -> Motion {
    let turn = |origin, axis, angle| {
        Box::new(Motion::Turn {
            origin,
            axis,
            from: from * angle,
            to: to * angle,
        })
    };
    Motion::Then(turn(Vec3::ZERO, Vec3::Z, 1.), turn(Vec3::Z, Vec3::X, 0.7))
}

#[test]
#[ignore = "extended solid sweep regression"]
fn a_ray_reaches_the_fold_of_a_tumbling_ring_beyond_its_mesh() {
    use crate::rays::{Rays, Side};
    let center = Vec3::new(3., 0., 1.5);
    let ring = crate::primitive::torus(&Frame::WORLD.translated(center), 1., 0.22, "ring").unwrap();
    let motion = ring_tumble(0., 1.);
    let swept = solid(&ring, &motion, "sw").unwrap();
    let rays = Rays::new(&swept).unwrap();
    // From each point the first ray enters through a patch beyond
    // the interval covered by the triangles of its face.
    for p in [
        Vec3::new(2.9119644421440314, 1.369500053588776, 1.8988866973184628),
        Vec3::new(2.535162391122895, 1.143641643726312, 1.670300496218462),
    ] {
        // Distance to the core circle changes by at most the speed
        // of the inverse image. Undoing the tilt costs 0.7 |p−Z|;
        // the upright turn costs at most |p−Z| + 1. Every instant
        // is within half a sample interval of one of these poses.
        let speed = 1.7 * p.dist(Vec3::Z) + 1.;
        let n = 1024;
        let gap = (0..=n)
            .map(|k| {
                let q = motion.rate(k as f64 / n as f64).0.inverse().point(p) - center;
                (q.x.hypot(q.y) - 1.).hypot(q.z) - 0.22
            })
            .fold(f64::INFINITY, f64::min);
        assert!(gap.abs() > speed / (2. * n as f64));
        assert_eq!(
            rays.side(p),
            if gap < 0. {
                Side::Inside
            } else {
                Side::Outside
            }
        );
    }
}

// At mid-turn a shallow cut of a folded sheet can double back
// during fitting. The entire placed ring belongs to the sweep.
#[test]
#[ignore = "extended solid sweep regression"]
fn a_tumbling_ring_intersects_its_sweep_in_the_whole_ring() {
    let frame = Frame::WORLD.translated(Vec3::new(3., 0., 1.5));
    let ring = crate::primitive::torus(&frame, 1., 0.22, "ring").unwrap();
    // Rotating the seam changes the patch layout of the same ring.
    let mut turned = ring.clone();
    turned.transform(&crate::math::Transform::rotation(
        frame.origin,
        Vec3::Z,
        37f64.to_radians(),
    ));
    for (ring, motion, times) in [
        (&ring, ring_tumble(0., 0.5), &[0.5][..]),
        (&ring, ring_tumble(0.5, 1.), &[0.3, 0.5][..]),
        (&turned, ring_tumble(0., 1.), &[0.5][..]),
    ] {
        let swept = solid(ring, &motion, "sw").unwrap();
        for &time in times {
            let mut placed = ring.clone();
            placed.transform(&motion.rate(time).0);
            let common = crate::boolean::intersection(&swept, &placed).unwrap();
            assert!(check::check(&common).is_empty());
            assert!(rel(measure::volume(&common), 2. * PI * PI * 0.22_f64.powi(2)) < 1e-7);
            assert!(rel(measure::area(&common), 4. * PI * PI * 0.22) < 1e-7);
        }
    }
}

/// That `b` is bounded where the body moved by `motion` never holds a point, `inside(q)` being how
/// deep the body placed as it starts holds `q` (positive inside). The test reads that over the
/// motion by itself, densely and then by golden section about the deepest few samples. Every face
/// of the solid lies on its boundary, facing out: a point a hundred-thousandth off a face's middle
/// outward is never held, and one as far inward is held. Its volume is the share of random points
/// in its box that are held, to within four standard errors.
fn bounded_where_never_held(b: &Brep, motion: &Motion, inside: &dyn Fn(Point3) -> f64) {
    let issues = check::check(b);
    assert!(issues.is_empty(), "{issues:?}");
    let n = 4096;
    let backs: Vec<_> = (0..=n)
        .map(|k| motion.rate(k as f64 / n as f64).0.inverse())
        .collect();
    let at = |p: Point3, tau: f64| inside(motion.rate(tau).0.inverse().point(p));
    let deepest = |p: Point3| {
        let mut samples: Vec<(f64, usize)> = backs
            .iter()
            .enumerate()
            .map(|(k, back)| (inside(back.point(p)), k))
            .collect();
        samples.sort_by(|x, y| y.0.total_cmp(&x.0));
        let mut best = samples[0].0;
        for &(_, k) in samples.iter().take(3) {
            let g = 0.5 * (5f64.sqrt() - 1.0);
            let (mut a, mut c) = (
                (k.max(1) - 1) as f64 / n as f64,
                (k + 1).min(n) as f64 / n as f64,
            );
            for _ in 0..60 {
                let (x1, x2) = (c - g * (c - a), a + g * (c - a));
                if at(p, x1) > at(p, x2) {
                    c = x2;
                } else {
                    a = x1;
                }
            }
            best = best.max(at(p, 0.5 * (a + c)));
        }
        best
    };

    let off = 1e-5;
    for f in b.face_ids() {
        let face = b.face(f);
        let out = if face.reversed { -1.0 } else { 1.0 };
        for uv in crate::boolean::face_domain(b, f).interior_points() {
            let p = face.surface.eval(uv.x, uv.y);
            let normal = face.surface.normal(uv.x, uv.y) * out;
            assert!(
                deepest(p + normal * off) < 0.0,
                "outside face {f:?} at {p:?}"
            );
            assert!(
                deepest(p - normal * off) > 0.0,
                "inside face {f:?} at {p:?}"
            );
        }
    }

    let bbox = measure::bbox(b);
    let span = bbox.max - bbox.min;
    let mut seed = 0x9e37_79b9_7f4a_7c15u64;
    let mut unit = || {
        seed = seed
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (seed >> 11) as f64 / (1u64 << 53) as f64
    };
    let tries = 20_000;
    let mut held = 0;
    for _ in 0..tries {
        let p = bbox.min + Vec3::new(span.x * unit(), span.y * unit(), span.z * unit());
        let mostly = backs
            .iter()
            .map(|back| inside(back.point(p)))
            .fold(f64::NEG_INFINITY, f64::max);
        if mostly > 0.0 {
            held += 1;
        }
    }
    let share = held as f64 / tries as f64;
    let room = span.x * span.y * span.z;
    let error = room * (share * (1.0 - share) / tries as f64).sqrt();
    let volume = measure::volume(b);
    assert!(
        (volume - room * share).abs() <= 4.0 * error,
        "{volume} against {} ± {error}",
        room * share
    );
}

// A cube tumbled as the torus above is: its sheets run back over where they have been, two sides
// of one fold of a sheet crossing at an angle of a few ten-thousandths of a radian. A point is in
// the swept solid where, at some instant, it lies behind each of the six planes of the cube placed
// then.
#[test]
fn a_tumbling_cube_is_bounded_where_the_cube_never_holds_a_point() {
    let (lo, side) = (Vec3::new(2.4, -0.6, 1.4), 1.2);
    let cube = block(
        &Frame::WORLD.translated(lo),
        Vec3::new(side, side, side),
        "cube",
    )
    .unwrap();
    let motion = tumble();
    let b = solid(&cube, &motion, "sw").unwrap();
    // How deep the cube holds `q`: the least of how far `q` lies behind its planes.
    bounded_where_never_held(&b, &motion, &|q: Point3| {
        let d = q - lo;
        [d.x, d.y, d.z, side - d.x, side - d.y, side - d.z]
            .into_iter()
            .fold(f64::INFINITY, f64::min)
    });
}

/// That a thin ring about z moved by `motion` is bounded where it never holds a point: one that
/// lies within the tube's radius of the ring's middle circle at some instant.
fn ring_moved_is_bounded_where_it_never_holds_a_point(motion: &Motion) {
    let (center, big, small) = (Point3::new(3.0, 0.0, 1.5), 1.0, 0.22);
    let frame = Frame::new(center, Vec3::Z, Vec3::X).unwrap();
    let ring = crate::primitive::torus(&frame, big, small, "ring").unwrap();
    let b = solid(&ring, motion, "sw").unwrap();
    bounded_where_never_held(&b, motion, &|p: Point3| {
        let q = p - center;
        small - (q.x.hypot(q.y) - big).hypot(q.z)
    });
}

// Slid aslant across its axis, a ring's outline has cusps, so its swept faces fold and are trimmed
// to what the ring never reaches into. They are fitted, and where the ring only touches one the
// depth reads up to the fit's tolerance: read against a hair of rounding, a curve where the ring
// seemed to reach into one was found all along its grazing curve, with no face across it.
#[test]
fn a_ring_slid_aslant_across_its_axis_is_bounded_where_it_never_holds_a_point() {
    ring_moved_is_bounded_where_it_never_holds_a_point(&Motion::Slide(Vec3::new(1.5, 1.0, 0.5)));
}

// Turned a third of a turn about a line tilted from its axis, a ring's faces fold where they meet
// its caps at a shallow angle, and are trimmed as the slid ring's are.
#[test]
#[ignore = "extended solid sweep regression"]
fn a_ring_turned_about_a_tilted_line_is_bounded_where_it_never_holds_a_point() {
    ring_moved_is_bounded_where_it_never_holds_a_point(&Motion::Turn {
        origin: Point3::new(1.0, 0.0, 0.0),
        axis: Vec3::new(0.3, 0.2, 1.0),
        from: 0.0,
        to: 120f64.to_radians(),
    });
}

// A ball tumbled, turned about z and at once about a line along x: its center's velocity changes
// over the motion, and the ball grazes along the great circle across it. A point is in the sweep
// where, at some instant, it lies within the ball's radius of its center.
#[test]
fn a_tumbled_ball_is_bounded_where_it_never_holds_a_point() {
    let (center, r) = (Point3::new(3.0, 0.0, 1.5), 0.6);
    let frame = Frame::new(center, Vec3::Z, Vec3::X).unwrap();
    let ball = crate::primitive::sphere(&frame, r, "ball").unwrap();
    let motion = Motion::Then(
        Box::new(Motion::Turn {
            origin: Point3::ZERO,
            axis: Vec3::Z,
            from: 0.0,
            to: 1.0,
        }),
        Box::new(Motion::Turn {
            origin: Point3::new(0.0, 0.0, 1.0),
            axis: Vec3::X,
            from: 0.0,
            to: 0.7,
        }),
    );
    let b = solid(&ball, &motion, "sw").unwrap();
    bounded_where_never_held(&b, &motion, &|p: Point3| r - p.dist(center));
}

/// A ball of radius 0.6 about (3, 0, 1.5) turned about two skew lines at once: about z through
/// (2, 0, 0) by `first` (radians) and about a line through (0, ½, ½) leaning 20° off x by
/// `second`. Its center's velocity changes over the motion.
fn ball_crossed(first: (f64, f64), second: (f64, f64)) -> (Brep, Motion, Point3, f64) {
    let (center, r) = (Point3::new(3.0, 0.0, 1.5), 0.6);
    let frame = Frame::new(center, Vec3::Z, Vec3::X).unwrap();
    let ball = crate::primitive::sphere(&frame, r, "ball").unwrap();
    let (l, a, h) = (
        45f64.to_radians(),
        20f64.to_radians(),
        std::f64::consts::FRAC_1_SQRT_2,
    );
    let motion = Motion::Then(
        Box::new(Motion::Turn {
            origin: Point3::new(2.0, 0.0, 0.0),
            axis: Vec3::Z,
            from: first.0,
            to: first.1,
        }),
        Box::new(Motion::Turn {
            origin: Point3::new(0.0, h * l.cos(), h * l.sin()),
            axis: Vec3::new(a.cos(), a.sin() * l.cos(), a.sin() * l.sin()),
            from: second.0,
            to: second.1,
        }),
    );
    (ball, motion, center, r)
}

// The ball above over the first half of its motion, its center's path bending less tightly than
// its radius throughout, so the tube it sweeps does not fold. A point is in the sweep where, at
// some instant, it lies within the ball's radius of its center.
#[test]
fn a_ball_turned_about_two_skew_lines_is_bounded_where_it_never_holds_a_point() {
    let d = 100f64.to_radians();
    let (ball, motion, center, r) = ball_crossed((-0.7 * d, 0.0), (-d, 0.0));
    let b = solid(&ball, &motion, "sw").unwrap();
    bounded_where_never_held(&b, &motion, &|p: Point3| r - p.dist(center));
}

// The ball above over its whole motion: past about two thirds of it the center's path bends more
// tightly than the radius, and the tube folds on the inside of the bend, its cusp edge born inside
// the motion and leaving through the end, where the end ball's crossing with the earlier tube
// meets the grazing circle tangentially. A point is in the sweep where, at some instant, it lies
// within the ball's radius of its center.
#[test]
#[ignore = "extended solid sweep regression"]
fn a_ball_whose_tube_folds_inside_its_bend_is_bounded_where_it_never_holds_a_point() {
    let d = 100f64.to_radians();
    let (ball, motion, center, r) = ball_crossed((-0.7 * d, 0.7 * d), (-d, d));
    let b = solid(&ball, &motion, "sw").unwrap();
    bounded_where_never_held(&b, &motion, &|p: Point3| r - p.dist(center));
}

// The same ball with its second turn at half the speed over the whole motion: past about two
// thirds of it the center's path bends more tightly than the radius, and the tube the ball sweeps
// folds on the inside of the bend, where it crosses itself. Its fold plan is refused, and it is carved:
// a point is in it where, at some instant, it lies within the radius of the center.
#[test]
#[ignore = "about 25 s: a ball round a bend tighter than itself, carved"]
fn a_ball_whose_center_turns_tighter_than_its_radius_is_bounded_where_it_never_holds_a_point() {
    let d = 100f64.to_radians();
    let (ball, motion, center, r) = ball_crossed((-0.7 * d, 0.7 * d), (-0.5 * d, 0.5 * d));
    let b = solid(&ball, &motion, "sw").unwrap();
    assert_eq!(check::check(&b), []);
    bounded_where_never_held(&b, &motion, &|p: Point3| r - p.dist(center));
}

/// A ball of radius 0.6 about (`d`, 0, 1.5), spun a little about the line along x through its
/// center and at once turned a radian about z: the spin holds its center, which runs round a
/// circle of radius `d`, its curvature times the radius 0.6 / `d`.
fn ball_round(d: f64) -> (Brep, Motion, Point3, f64) {
    let (center, r) = (Point3::new(d, 0.0, 1.5), 0.6);
    let frame = Frame::new(center, Vec3::Z, Vec3::X).unwrap();
    let ball = crate::primitive::sphere(&frame, r, "ball").unwrap();
    let motion = Motion::Then(
        Box::new(Motion::Turn {
            origin: center,
            axis: Vec3::X,
            from: 0.0,
            to: 0.6,
        }),
        Box::new(Motion::Turn {
            origin: Point3::ZERO,
            axis: Vec3::Z,
            from: 0.0,
            to: 1.0,
        }),
    );
    (ball, motion, center, r)
}

// Turned round a circle wider than its radius, the ball sweeps a tube that never folds: built,
// and a point is in it where, at some instant, it lies within the radius of the center.
#[test]
fn a_ball_turned_round_a_circle_wider_than_itself_is_bounded_where_it_never_holds_a_point() {
    let (ball, motion, center, r) = ball_round(0.7);
    let b = solid(&ball, &motion, "sw").unwrap();
    bounded_where_never_held(&b, &motion, &|p: Point3| r - p.dist(center));
}

// Turned round a circle narrower than its radius, the axis passes through the ball, and the tube
// folds on the inside of the bend: refused, with the reason.
#[test]
fn a_ball_turned_round_a_circle_narrower_than_itself_is_refused_with_its_fold() {
    let (ball, motion, _, _) = ball_round(0.5);
    let e = solid(&ball, &motion, "sw").unwrap_err().to_string();
    assert!(e.contains("turns tighter than its radius"), "{e}");
    assert!(e.contains("a sweep by carving"), "{e}");
}

// The tumbled cylinder below drawn with its seam along x, where the motion starts tangent to its
// side all along the seam: the seam is turned off it, and the sweep is the union of what the
// faces moving outward sweep. A point is in it where, at some instant, it lies within the
// cylinder.
#[test]
fn a_cylinder_tumbled_from_along_its_seam_is_bounded_where_it_never_holds_a_point() {
    let (base, r, h) = (Point3::new(3.0, 0.0, 0.7), 0.5, 1.6);
    let frame = Frame::new(base, Vec3::Z, Vec3::X).unwrap();
    let body = cylinder(&frame, r, h, "cylinder").unwrap();
    let motion = Motion::Then(
        Box::new(Motion::Turn {
            origin: Point3::ZERO,
            axis: Vec3::Z,
            from: 0.0,
            to: 1.0,
        }),
        Box::new(Motion::Turn {
            origin: Point3::new(0.0, 0.0, 1.0),
            axis: Vec3::X,
            from: 0.0,
            to: 0.7,
        }),
    );
    let b = solid(&body, &motion, "sw").unwrap();
    bounded_where_never_held(&b, &motion, &|p: Point3| {
        let q = p - base;
        (r - q.x.hypot(q.y)).min(q.z).min(h - q.z)
    });
}

/// The tumble of the catalogue: turned about z through the origin a radian, and at once about the
/// line along x through (0, 0, 1) by 0.7 of one.
fn tumble_beside() -> Motion {
    Motion::Then(
        Box::new(Motion::Turn {
            origin: Point3::ZERO,
            axis: Vec3::Z,
            from: 0.0,
            to: 1.0,
        }),
        Box::new(Motion::Turn {
            origin: Point3::new(0.0, 0.0, 1.0),
            axis: Vec3::X,
            from: 0.0,
            to: 0.7,
        }),
    )
}

/// `body` turned 37° about the vertical line through (3, 0, 1.5), which moves its seam off the
/// line along x the tumble starts grazing along.
fn turned_37(mut body: Brep) -> Brep {
    body.transform(&crate::math::Transform::rotation(
        Point3::new(3.0, 0.0, 1.5),
        Vec3::Z,
        37f64.to_radians(),
    ));
    body
}

// A cylinder tumbled: each end's grazing line sweeps a face that lies inside the swept solid,
// where the end has just held each point and holds it again, and that face is never one of the
// solid's. The sweep is trimmed: the rim's sweep and the end where the motion starts cross along a
// curve from one pinch of the rim's sweep, where the rim moves along itself, to the other, which
// meets no edge of either between. A point is in the sweep where, at some instant, it lies within
// the cylinder.
#[test]
fn a_tumbled_cylinder_is_bounded_where_it_never_holds_a_point() {
    let (base, r, h) = (Point3::new(3.0, 0.0, 0.7), 0.5, 1.6);
    let frame = Frame::new(base, Vec3::Z, Vec3::X).unwrap();
    let body = turned_37(cylinder(&frame, r, h, "cylinder").unwrap());
    let motion = tumble_beside();
    let b = solid(&body, &motion, "sw").unwrap();
    bounded_where_never_held(&b, &motion, &|p: Point3| {
        let q = p - base;
        (r - q.x.hypot(q.y)).min(q.z).min(h - q.z)
    });
}

// The cone below tumbled as the cylinder above is: its rim's sweep and its ends cross along
// curves from pinch to pinch alike. A point is in the sweep where, at some instant, it lies within
// the cone: under its side, which falls 0.4 over its height of 1.5, and between its ends.
#[test]
#[ignore = "extended solid sweep regression"]
fn a_tumbled_cone_is_bounded_where_it_never_holds_a_point() {
    let (base, r0, r1, h) = (Point3::new(3.0, 0.0, 0.75), 0.6, 0.2, 1.5);
    let frame = Frame::new(base, Vec3::Z, Vec3::X).unwrap();
    let body = turned_37(crate::primitive::cone(&frame, r0, r1, h, "cone").unwrap());
    let motion = tumble_beside();
    let b = solid(&body, &motion, "sw").unwrap();
    let slope = (r0 - r1) / h;
    bounded_where_never_held(&b, &motion, &|p: Point3| {
        let q = p - base;
        let side = (r0 - slope * q.z - q.x.hypot(q.y)) / slope.hypot(1.0);
        side.min(q.z).min(h - q.z)
    });
}

#[test]
fn a_cone_turned_about_a_diameter_keeps_both_sides_of_its_rim() {
    use crate::numeric::integrate;
    let (r0, r1, h) = (0.6, 0.3, 1.5);
    let angle = 0.6;
    let body = crate::primitive::cone(&Frame::WORLD, r0, r1, h, "cone").unwrap();
    let motion = Motion::Turn {
        origin: Vec3::ZERO,
        axis: Vec3::Y,
        from: 0.,
        to: angle,
    };
    let b = solid(&body, &motion, "sw").unwrap();
    let slope = (r0 - r1) / h;
    bounded_where_never_held(&b, &motion, &|p| {
        let side = (r0 - slope * p.z - p.x.hypot(p.y)) / slope.hypot(1.);
        side.min(p.z).min(h - p.z)
    });
    // At fixed y every ray from the axis meets an interval starting
    // at zero. Solve x² + y² = (r0 - slope*z)² along the ray.
    let mut section = |y: f64| {
        let base = r0 * r0 - y * y;
        let radius2 = |a: f64| {
            let (s, c) = a.sin_cos();
            let side = base / (r0 * slope * s + (base * c * c + (slope * y * s).powi(2)).sqrt());
            side.min(h / s).powi(2)
        };
        // On either half of the side, radius squared is convex in z.
        // Its maximum over the turn is at an endpoint or where the
        // halves meet the top disk (each other if y exceeds r1).
        let rim = h.atan2((r1 * r1 - y * y).max(0.).sqrt());
        let mut swept = |a: f64| {
            let lo = (a - angle).max(0.);
            let mut d = radius2(lo).max(radius2(a));
            if lo <= rim && rim <= a {
                d = d.max(radius2(rim));
            }
            d
        };
        // The two rim directions are less than `angle` apart,
        // so the first covers the midline. Integrate half by symmetry;
        // the other half cancels the factor 1/2 in polar area.
        [0., angle, rim, (PI + angle) / 2.]
            .windows(2)
            .map(|w| integrate(&mut swept, w[0], w[1], 1e-12))
            .sum::<f64>()
    };
    let want =
        2. * (integrate(&mut section, 0., r1, 1e-10) + integrate(&mut section, r1, r0, 1e-10));
    let got = measure::volume(&b);
    assert!(rel(got, want) < 1e-7, "{got} {want}");
}

#[test]
#[ignore = "extended solid sweep regression"]
fn a_turned_cones_outer_rim_keeps_its_spherical_zone_in_inclined_frames() {
    let body = crate::primitive::cone(&Frame::WORLD, 0.6, 0.3, 1.5, "cone").unwrap();
    let turned = |body: &Brep, axis, to| {
        let motion = Motion::Turn {
            origin: Vec3::ZERO,
            axis,
            from: 0.,
            to,
        };
        let b = solid(body, &motion, "sw").unwrap();
        assert_eq!(check::check(&b), []);
        // The rim has radius 0.3 and its centre is 1.5 from the pivot.
        assert!(b.face_ids().any(|f| matches!(&b.face(f).surface,
            crate::geom::Surface::Sphere(s) if s.frame.origin.norm() <= crate::tol::LINEAR
                && (s.radius - 1.5_f64.hypot(0.3)).abs() <= crate::tol::LINEAR)));
        measure::area_and_volume(&b)
    };
    let (area, volume) = turned(&body, Vec3::Y, 0.6);
    for angle in [0.37, -1.13] {
        let t = crate::math::Transform::rotation(Vec3::ZERO, Vec3::new(1., 2., 2.) / 3., angle);
        let mut placed = body.clone();
        placed.transform(&t);
        for to in [-0.6, 0.6] {
            let (a, v) = turned(&placed, t.vector(Vec3::Y), to);
            assert!(rel(a, area) < 1e-8 && rel(v, volume) < 1e-8);
        }
    }
}

// The cone above as drawn, its seam along the line the tumble starts grazing along, which is
// turned off it: the crossing of its lower rim's sweep with its lower end is walked from where a
// piece passes through a face, and is found from the pinch too. It is cut along once.
#[test]
#[ignore = "extended solid sweep regression"]
fn a_tumbled_cone_drawn_along_its_seam_is_bounded_where_it_never_holds_a_point() {
    let (base, r0, r1, h) = (Point3::new(3.0, 0.0, 0.75), 0.6, 0.2, 1.5);
    let frame = Frame::new(base, Vec3::Z, Vec3::X).unwrap();
    let body = crate::primitive::cone(&frame, r0, r1, h, "cone").unwrap();
    let motion = tumble_beside();
    let b = solid(&body, &motion, "sw").unwrap();
    let slope = (r0 - r1) / h;
    bounded_where_never_held(&b, &motion, &|p: Point3| {
        let q = p - base;
        let side = (r0 - slope * q.z - q.x.hypot(q.y)) / slope.hypot(1.0);
        side.min(q.z).min(h - q.z)
    });
}

/// A thin ring turned about two skew lines at once, as the ring grazing along a whole meridian
/// (above) is, over that motion's last stretch from `from` (in degrees) on, after the graze. A
/// point is in the swept solid where, at some instant, it lies within the tube's radius of the
/// ring's middle circle.
fn ring_after_its_graze_is_bounded_where_it_never_holds_a_point(from: f64) {
    let (center, big, small) = (Point3::new(3.0, 0.0, 2.0), 1.0, 0.22);
    let frame = Frame::new(center, Vec3::Z, Vec3::X).unwrap();
    let ring = crate::primitive::torus(&frame, big, small, "ring").unwrap();
    let (h, a, b) = (
        std::f64::consts::FRAC_1_SQRT_2,
        45f64.to_radians(),
        20f64.to_radians(),
    );
    let (from, to) = (from.to_radians(), 100f64.to_radians());
    let motion = Motion::Then(
        Box::new(Motion::Turn {
            origin: Point3::new(2.0, 0.0, 0.0),
            axis: Vec3::Z,
            from: 0.7 * from,
            to: 0.7 * to,
        }),
        Box::new(Motion::Turn {
            origin: Point3::new(0.0, h * a.cos(), h * a.sin()),
            axis: Vec3::new(b.cos(), b.sin() * a.cos(), b.sin() * a.sin()),
            from,
            to,
        }),
    );
    let b = solid(&ring, &motion, "sw").unwrap();
    bounded_where_never_held(&b, &motion, &|q: Point3| {
        let d = q - center;
        small - ((d.x * d.x + d.y * d.y).sqrt() - big).hypot(d.z)
    });
}

// From 64° each of the ring's two sheets folds, and the crossings of a sheet with the ring where
// the motion starts run across the whole span to where it ends: there the ring as it ends passes
// through the ring as it starts, and the two cross from there to the next such crossing.
#[test]
#[ignore = "extended solid sweep regression"]
fn a_ring_whose_folds_cross_the_whole_span_is_bounded_where_it_never_holds_a_point() {
    ring_after_its_graze_is_bounded_where_it_never_holds_a_point(64.0);
}

// From 56° a sheet's crossing with the ring where the motion starts begins on the part of the ring
// the sweep does not keep, meets the grazing curve, and runs on over the part it keeps across the
// whole span.
#[test]
#[ignore = "extended solid sweep regression"]
fn a_ring_whose_fold_crosses_the_grazing_curve_and_then_the_span_is_bounded_where_it_never_holds_a_point()
 {
    ring_after_its_graze_is_bounded_where_it_never_holds_a_point(56.0);
}

// From 54° a fold's crossing with the ring where the motion starts, and a dividing line, cross the
// ring's seam round its tube, which wanders through the plane of the ring's curves rather than
// running along its edge: each is cut there, as is the grazing curve along the seam.
#[test]
#[ignore = "extended solid sweep regression"]
fn a_ring_whose_folds_cross_its_seam_round_the_tube_is_bounded_where_it_never_holds_a_point() {
    ring_after_its_graze_is_bounded_where_it_never_holds_a_point(54.0);
}

// From 52° a fold's crossing with the ring where the motion starts bends sharply a little way in
// from that end, and a cusp edge and its crossing there come back over the end line within a
// thousandth of the span, lying along the grazing curve: the one is followed through the bend,
// the others cut nothing.
#[test]
#[ignore = "extended solid sweep regression"]
fn a_ring_whose_fold_bends_near_where_the_motion_starts_is_bounded_where_it_never_holds_a_point() {
    ring_after_its_graze_is_bounded_where_it_never_holds_a_point(52.0);
}

// At height z the rod cuts a rectangle with half-width √(r²−z²).
// The farthest corner reaches radius √(h²+r²−z²), where h is
// the longer arm. A full turn fills that disk. For equal arms
// the section repeats after half a turn.
#[test]
fn turning_a_rod_across_its_axis_fills_a_spherical_zone() {
    use crate::math::Transform;
    for angle in [0., 0.37, -1.13] {
        let t = Transform::rotation(Vec3::ZERO, Vec3::new(1., 2., 2.) / 3., angle);
        for (left, travel) in [(2., PI), (2., 2. * PI), (1., -2. * PI)] {
            let (r, h) = (1., 2.);
            let mut rod = cylinder(
                &Frame::WORLD.translated(-left * Vec3::Z),
                r,
                h + left,
                "rod",
            )
            .unwrap();
            rod.transform(&t);
            let turn = Motion::Turn {
                origin: Vec3::ZERO,
                axis: t.vector(Vec3::X),
                from: 0.,
                to: travel,
            };
            let b = solid(&rod, &turn, "sw").unwrap();
            assert_eq!(check::check(&b), []);
            let want = 2. * PI * r * (h * h + 2. * r * r / 3.);
            let area = 2. * PI * h * h + 4. * PI * r * h.hypot(r);
            assert!(rel(measure::volume(&b), want) < 1e-9);
            assert!(rel(measure::area(&b), area) < 1e-9);
        }
    }
}

// A rod of radius r along x from −m to l crosses the z axis, which pierces its side where its
// grazing curves pass. At height z its two arms either side of the axis are rods turned about a
// line through an end, as above, with w = √(r² − z²), each sweeping 2wL + θ(L² + w²)/2 +
// atan(w/L)(L² + w²) − Lw for its length L. Their
// sweeps overlap in two sectors θ wide that start square to the rod, where each arm reaches w/sin
// of its angle from the rod: they cross halfway, at (π − θ)/2 from the rod, and the nearer one
// bounds the overlap, w²∫csc² = w² cot((π − θ)/2) in each sector.
#[test]
fn a_rod_across_the_axis_turned_partway() {
    let (r, m, l, angle) = (0.5, 3.0, 5.0, 2.0 * PI / 3.0);
    let end = Frame::new(Vec3::new(-m, 0.0, 0.0), Vec3::X, Vec3::Y).unwrap();
    let rod = cylinder(&end, r, m + l, "rod").unwrap();
    let b = solid(&rod, &about_z(angle), "sw").unwrap();
    assert!(check::check(&b).is_empty());
    let arm = |l: f64, w: f64| {
        let r2 = l * l + w * w;
        2.0 * w * l + angle * r2 / 2.0 + (w / l).atan() * r2 - l * w
    };
    let overlap = |w: f64| 2.0 * w * w / ((PI - angle) / 2.0).tan();
    let mut slice = |a: f64| {
        let w = r * a.cos();
        (arm(l, w) + arm(m, w) - overlap(w)) * w
    };
    let want = crate::numeric::integrate(&mut slice, -PI / 2.0, PI / 2.0, 1e-13);
    let got = measure::volume(&b);
    assert!(rel(got, want) < 1e-9, "{got} {want}");
    // Each arm leaves two circular sectors at the poles. Between
    // them the two barrel strips start at the angular bisector of
    // the overlap. On the outer sphere the two rim arcs overlap,
    // giving one arc wider than the turn by the corner separation.
    let skin = |length: f64| {
        let mut strip = |a: f64| {
            let w = r * a.cos();
            let cut = w / ((PI - angle) / 2.).tan();
            2. * r * (length - cut) + length.hypot(r) * w * (angle + 2. * (w / length).atan())
        };
        angle * length * length + crate::numeric::integrate(&mut strip, -PI / 2., PI / 2., 1e-13)
    };
    let want = skin(m) + skin(l);
    let got = measure::area(&b);
    assert!(rel(got, want) < 1e-9, "{got} {want}");
}

// A V-wheel leaning 20°, its rim the triangle (7.5, ±2.5 tan 30°), (10, 0) about its axis, turned a
// whole turn about the z axis, which passes outside it. Its inner cylinder grazes the turn along a
// curve that crosses the cylinder's seam where the turn runs along the seam, so the seam's swept
// face leaves the cylinder there at no angle and comes back into it along a second curve through
// that point. A turn keeps each
// point's distance from the axis, so the rod of radius 5 about it loses to the whole wheel's sweep
// what it loses to the sweep of the wheel's part within 5.5 of the axis, which grazes nowhere near.
#[test]
#[ignore = "extended solid sweep regression"]
fn a_leaning_v_wheel_turned_a_whole_turn_cuts_a_rod_as_its_near_part_does() {
    let flank = 2.5 * 30f64.to_radians().tan();
    let points =
        [(7.5, -flank), (10.0, 0.0), (7.5, flank)].map(|(x, y)| crate::math::Vec2::new(x, y));
    let rim = crate::profile::Profile::polygon(&points, &["rim"]);
    let (s, c) = 20f64.to_radians().sin_cos();
    let (center, axis, across) = (Vec3::new(14.0, 0.0, 10.0), Vec3::new(0.0, s, c), -Vec3::X);
    let sketch = Frame::new(center, across.cross(axis), across).unwrap();
    let wheel = crate::sweep::revolve(&rim, &sketch, center, axis, 2.0 * PI, "wheel").unwrap();
    let rod = cylinder(&Frame::WORLD, 5.0, 20.0, "rod").unwrap();
    let low = Frame::WORLD.translated(Vec3::new(0.0, 0.0, -10.0));
    let reach = cylinder(&low, 5.5, 40.0, "reach").unwrap();
    let near = crate::boolean::intersection(&wheel, &reach).unwrap();
    let swept = solid(&wheel, &about_z(2.0 * PI), "sw").unwrap();
    assert!(check::check(&swept).is_empty());
    let got = measure::volume(&crate::boolean::difference(&rod, &swept).unwrap());
    let part = solid(&near, &about_z(2.0 * PI), "sw").unwrap();
    let want = measure::volume(&crate::boolean::difference(&rod, &part).unwrap());
    assert!(rel(got, want) < 1e-9, "{got} {want}");
}

// A drum of radius 1 and height 1 about the upright line through (10, 0), screwed about the z axis
// rising c = ½/(2π) a radian from −Θ to Θ, Θ = 140°. Along each helix of the screw at radius ρ the
// drum spans angles within α(ρ) of its own, ∫ρα dρ = π/2 (half its area), at heights a band 1 +
// 2cα wide; the screw widens each run by 2Θ, so it adds 2Θ(20 + cπ). Every run covers the angles
// 0 to 60°, so the ring sector 8 ≤ ρ ≤ 12, |z| ≤ 1 over those angles, 80π/3, loses (π/3)(20 + cπ).
// The sector's face at angle 0 cuts the face the half of the drum's rim that stands out of the
// band sweeps along its own parameter line, ending on the row where the screw runs along the rim's
// end.
#[test]
fn a_drum_screwed_across_a_ring_sector_cuts_a_groove() {
    let drum = cylinder(
        &Frame::WORLD.translated(Vec3::new(10.0, 0.0, -0.5)),
        1.0,
        1.0,
        "drum",
    )
    .unwrap();
    let theta = 140f64.to_radians();
    let motion = Motion::Screw {
        screw: screw_z(0.5),
        from: -theta,
        to: theta,
    };
    let b = solid(&drum, &motion, "sw").unwrap();
    assert!(check::check(&b).is_empty());
    let c = 0.5 / (2.0 * PI);
    let got = measure::volume(&b);
    let want = PI + 2.0 * theta * (20.0 + c * PI);
    assert!(rel(got, want) < 1e-9, "{got} {want}");
    let rect = crate::profile::Profile::rect(crate::math::Vec2::new(10.0, 0.0), 4.0, 2.0);
    let axial = Frame::new(Vec3::ZERO, -Vec3::Y, Vec3::X).unwrap();
    let sector =
        crate::sweep::revolve(&rect, &axial, Vec3::ZERO, Vec3::Z, PI / 3.0, "block").unwrap();
    let cut = crate::boolean::difference(&sector, &b).unwrap();
    let got = measure::volume(&cut);
    let want = PI / 3.0 * (60.0 - c * PI);
    assert!(rel(got, want) < 1e-9, "{got} {want}");
    // The groove's corners on the sector's two ends, where the drum's edges at radii 9 and 11
    // cross them, its bottom and top at z = ∓0.5 risen by c per radian. Each lies on an exact
    // line of the drum's side and the end's plane, so it is placed far closer than the tolerance;
    // placed from the curve fitted to the drum's swept end and the plane, it can be off by nearly
    // the tolerance, and which of the two is taken then turns on rounding.
    for phi in [0.0, PI / 3.0] {
        for r in [9.0, 11.0] {
            for z in [-0.5, 0.5] {
                let corner = Vec3::new(r * phi.cos(), r * phi.sin(), z + c * phi);
                let near = cut
                    .vertex_ids()
                    .map(|v| cut.vertex(v).point.dist(corner))
                    .fold(f64::INFINITY, f64::min);
                assert!(
                    near < 1e-9,
                    "{corner:?} is {near:e} from the nearest vertex"
                );
            }
        }
    }
}

// A line through the turn's axis sweeps a cone with its apex on the axis, a nappe each side. The
// sheet of a piece either side of the apex holds that piece's points turned through s, R(s)·L(t),
// at its parameters, and they lie at distance 0 from its surface by the cone's closed form.
#[test]
fn a_line_through_the_axis_sweeps_each_piece_on_its_own_nappe() {
    let dir = Vec3::new(2.0, 0.0, 3.0).unit().unwrap();
    let line = crate::geom::Curve::Line(crate::geom::Line {
        origin: Vec3::new(-2.0, 0.0, -1.0),
        dir,
    });
    // It meets the axis at t = √13, at (0, 0, 2).
    let len = 2.0 * 13f64.sqrt();
    let turn = sheet::Steady::of(&about_z(1.0)).unwrap();
    for piece in [(0.1 * len, 0.4 * len), (0.6 * len, 0.9 * len)] {
        let sh = turn.sheet(&line, (0.0, len), piece).unwrap();
        for s in [0.0, 0.4, 1.0] {
            for f in [0.0, 0.5, 1.0] {
                let t = piece.0 + (piece.1 - piece.0) * f;
                let want =
                    crate::math::Transform::rotation(Vec3::ZERO, Vec3::Z, s).point(line.eval(t));
                assert!(sh.affine);
                let uv = sh.origin + sh.along * s + sh.across * t;
                let got = sh.surface.eval(uv.x, uv.y);
                assert!(
                    got.dist(want) < 1e-12,
                    "{piece:?} {s} {t}: {got:?} {want:?}"
                );
                let off = crate::boolean::csi::signed_distance(&sh.surface, want);
                assert!(off.abs() < 1e-12, "{piece:?} {s} {t}: {off}");
            }
        }
    }
}

/// The volume a block sweeps turned through `angle` about the z axis, integrated over height and
/// radius: at each, the arcs of the circle inside the block, each widened by the turn. Each
/// integral is cut where the arcs change (a corner, a side the circle touches), and its points
/// crowd toward the cuts, where the arcs grow as square roots.
fn turned_block_volume(frame: &Frame, size: Vec3, angle: f64) -> f64 {
    let sides: Vec<(Vec3, f64)> = [(frame.x, size.x), (frame.y, size.y), (frame.z, size.z)]
        .into_iter()
        .flat_map(|(axis, s)| {
            let d = axis.dot(frame.origin);
            [(axis, d), (axis, d + s)]
        })
        .collect();
    let inside = |p: Vec3| {
        let l = frame.to_local(p);
        (0.0..=size.x).contains(&l.x)
            && (0.0..=size.y).contains(&l.y)
            && (0.0..=size.z).contains(&l.z)
    };
    // ∫f between the cuts by five-point Gauss panels in u, where x = mid + half·(3u − u³)/2.
    let integral = |cuts: &mut Vec<f64>, panels: usize, f: &dyn Fn(f64) -> f64| {
        const GAUSS: [(f64, f64); 5] = [
            (0.0, 0.568_888_888_888_888_9),
            (-0.538_469_310_105_683_1, 0.478_628_670_499_366_5),
            (0.538_469_310_105_683_1, 0.478_628_670_499_366_5),
            (-0.906_179_845_938_664, 0.236_926_885_056_189_1),
            (0.906_179_845_938_664, 0.236_926_885_056_189_1),
        ];
        cuts.sort_by(f64::total_cmp);
        let h = 1.0 / panels as f64;
        let mut sum = 0.0;
        for w in cuts.windows(2) {
            let (mid, half) = ((w[0] + w[1]) / 2.0, (w[1] - w[0]) / 2.0);
            for k in 0..panels {
                for (node, weight) in GAUSS {
                    let u = -1.0 + (2.0 * k as f64 + 1.0 + node) * h;
                    let x = mid + half * (3.0 * u - u * u * u) / 2.0;
                    sum += f(x) * half * 1.5 * (1.0 - u * u) * weight * h;
                }
            }
        }
        sum
    };
    let covered = |r: f64, z: f64| {
        // The circle crosses a side's plane where a cos φ + b sin φ = c.
        let mut cuts = vec![-PI, PI];
        for &(axis, d) in &sides {
            let c = d - axis.z * z;
            let (a, b) = (axis.x * r, axis.y * r);
            let m = a.hypot(b);
            if c.abs() < m {
                let (mid, half) = (b.atan2(a), (c / m).acos());
                for phi in [mid - half, mid + half] {
                    cuts.push((phi + PI).rem_euclid(2.0 * PI) - PI);
                }
            }
        }
        cuts.sort_by(f64::total_cmp);
        let (mut covered, mut reach) = (0.0, f64::MIN);
        for w in cuts.windows(2) {
            let mid = (w[0] + w[1]) / 2.0;
            if inside(Vec3::new(r * mid.cos(), r * mid.sin(), z)) {
                covered += w[1] + angle - w[0].max(reach);
                reach = w[1] + angle;
            }
        }
        covered.min(2.0 * PI)
    };
    let area = |z: f64| {
        let mut radii = vec![0.0];
        for (i, &(p, dp)) in sides.iter().enumerate() {
            let (cp, lp) = (dp - p.z * z, p.x.hypot(p.y));
            if lp > 1e-12 {
                radii.push(cp.abs() / lp);
            }
            for &(q, dq) in &sides[..i] {
                let (cq, det) = (dq - q.z * z, p.x * q.y - p.y * q.x);
                if det.abs() > 1e-12 {
                    radii.push(((cp * q.y - cq * p.y) / det).hypot((p.x * cq - q.x * cp) / det));
                }
            }
        }
        integral(&mut radii, 6, &|r| r * covered(r, z))
    };
    let mut heights: Vec<f64> = (0..8)
        .map(|i| {
            let on = |bit: usize, s: f64| if i >> bit & 1 == 1 { s } else { 0.0 };
            let corner =
                frame.x * on(0, size.x) + frame.y * on(1, size.y) + frame.z * on(2, size.z);
            frame.origin.z + corner.z
        })
        .collect();
    integral(&mut heights, 40, &area)
}

// A block that leans, no side of it square to a line through the axis, turned about the z axis.
#[test]
#[ignore = "extended solid sweep regression"]
fn a_leaning_block_turned_about_a_line_beside_it() {
    let size = Vec3::new(2.0, 1.0, 3.0);
    for lean in [Vec3::new(0.2, 0.4, 1.0), Vec3::new(0.4, 0.2, 1.0)] {
        let frame = Frame::new(Vec3::new(10.0, -2.0, 0.0), lean, Vec3::X).unwrap();
        let leaning = block(&frame, size, "block").unwrap();
        for angle in [0.5, 2.2] {
            let b = solid(&leaning, &about_z(angle), "sw").unwrap();
            assert!(check::check(&b).is_empty(), "{lean:?} {angle}");
            let (got, want) = (
                measure::volume(&b),
                turned_block_volume(&frame, size, angle),
            );
            assert!(rel(got, want) < 1e-7, "{lean:?} {angle} {got} {want}");
        }
    }
}

// The same block slid adds the prism of its shadow, the sum over its three pairs of sides.
#[test]
fn a_leaning_block_slid_adds_the_prism_of_its_shadow() {
    let (size, d) = (Vec3::new(2.0, 1.0, 3.0), Vec3::new(3.0, 4.0, 1.0));
    let lean = Vec3::new(0.2, 0.4, 1.0);
    let frame = Frame::new(Vec3::new(10.0, -2.0, 0.0), lean, Vec3::X).unwrap();
    let b = solid(
        &block(&frame, size, "block").unwrap(),
        &Motion::Slide(d),
        "sw",
    )
    .unwrap();
    assert!(check::check(&b).is_empty());
    let (x, y, z) = (frame.x * size.x, frame.y * size.y, frame.z * size.z);
    let shadow = d.dot(x.cross(y)).abs() + d.dot(y.cross(z)).abs() + d.dot(z.cross(x)).abs();
    let got = measure::volume(&b);
    assert!(rel(got, size.x * size.y * size.z + shadow) < 1e-12, "{got}");
}

// A turned bar's edges can give exact surfaces of revolution. Where the
// sheets are splines, keep the orbit data used to intersect them.
#[test]
fn a_sweep_built_on_orbits_is_the_one_built_on_traces() {
    use crate::boolean::ssi::TRACE_ONLY;
    let (s, c) = 20f64.to_radians().sin_cos();
    let (v, n) = (Vec3::new(0.0, c, -s), Vec3::new(0.0, s, c));
    let leaning = Frame::new(Vec3::X * 10.0 - v * 2.0 - n * 4.0, n, Vec3::X).unwrap();
    let turned = (
        block(&leaning, Vec3::new(3.0, 4.0, 8.0), "bar").unwrap(),
        Motion::Turn {
            origin: Vec3::ZERO,
            axis: Vec3::Z,
            from: -1.0,
            to: 1.0,
        },
    );
    let across = Frame::WORLD.translated(Vec3::new(4.0, -1.5, -1.0));
    let screwed = (
        block(&across, Vec3::new(8.0, 3.0, 2.0), "bar").unwrap(),
        Motion::Screw {
            screw: screw_z(6.0),
            from: -1.0,
            to: 3.0,
        },
    );
    for (bar, motion) in [turned, screwed] {
        let built = solid(&bar, &motion, "sw").unwrap();
        assert!(check::check(&built).is_empty());
        let swept = |f| match &built.face(f).surface {
            crate::geom::Surface::Nurbs(n) => n.swept().is_some(),
            _ => false,
        };
        let revolution = |f| matches!(built.face(f).surface, crate::geom::Surface::Revolution(_));
        assert!(
            built.face_ids().any(swept)
                || (matches!(motion, Motion::Turn { .. }) && built.face_ids().any(revolution))
        );
        TRACE_ONLY.set(true);
        let traced = solid(&bar, &motion, "sw");
        TRACE_ONLY.set(false);
        assert_same_solid(&built, &traced.unwrap(), 1e-7);
    }
}

/// The volume a second that the frustum about `frame`'s z axis, of radius `bottom` at its origin
/// and `top` a `height` up, carries outward under the velocity `field`: the flow out through its
/// surface where that is outward, by the midpoint rule. A steady motion that never brings the body
/// back over where it was sweeps the body and this for as long as it runs.
pub(super) fn frustum_outflow(
    frame: &Frame,
    (bottom, top, height): (f64, f64, f64),
    field: &dyn Fn(Vec3) -> Vec3,
) -> f64 {
    let n = 1200;
    let mid = |k: usize| (k as f64 + 0.5) / n as f64;
    let at = |rho: f64, u: f64, z: f64| {
        frame.origin + (frame.x * u.cos() + frame.y * u.sin()) * rho + frame.z * z
    };
    let slope = (bottom - top) / height;
    let cell = 2.0 * PI / (n * n) as f64;
    let mut sum = 0.0;
    for i in 0..n {
        let u = 2.0 * PI * mid(i);
        let out = frame.x * u.cos() + frame.y * u.sin() + frame.z * slope;
        for j in 0..n {
            let z = height * mid(j);
            let rho = bottom - slope * z;
            sum += field(at(rho, u, z)).dot(out).max(0.0) * rho * height * cell;
            for (radius, z, out) in [(bottom, 0.0, -frame.z), (top, height, frame.z)] {
                let rho = radius * mid(j);
                sum += field(at(rho, u, z)).dot(out).max(0.0) * rho * radius * cell;
            }
        }
    }
    sum
}

// Far from a screw's axis a leaning drum or cone grazes nearly along two of its rulings: each
// curve crosses the side within a thousandth of a radian of `u`, from rim to rim or to the apex.
#[test]
fn a_leaning_drum_or_cone_screwed_far_from_the_axis_is_cut_along_its_steep_curves() {
    let frame = Frame::new(
        Vec3::new(10.0, -2.0, 0.0),
        Vec3::new(0.3, 0.0, 1.0),
        Vec3::X,
    )
    .unwrap();
    for (bottom, top, height, lead) in [(1.0, 1.0, 3.0, 40.0), (1.0, 0.0, 2.0, 10.0)] {
        let body = crate::primitive::cone(&frame, bottom, top, height, "body").unwrap();
        let motion = Motion::Screw {
            screw: screw_z(lead),
            from: 0.0,
            to: 1.0,
        };
        let b = solid(&body, &motion, "sw").unwrap();
        assert!(check::check(&b).is_empty());
        let field = |p: Vec3| Vec3::Z.cross(p) + Vec3::Z * (lead / (2.0 * PI));
        let want = measure::volume(&body) + frustum_outflow(&frame, (bottom, top, height), &field);
        let got = measure::volume(&b);
        assert!(rel(got, want) < 1e-5, "{got} {want}");
    }
}

// A cone screwed about a line that grazes it turns back through what it swept: the sheets its rim
// and its grazing curves sweep pass through themselves and each other, though they share edges.
// Sewn as they stand they bound the overlap twice, 6% more than the solid.
// Trimmed to what the cone never reaches into, they bound the swept solid. A point is in
// it where, at some instant, it lies between the cone's base and apex planes and within its side.
#[test]
fn a_cone_screwed_back_through_its_own_sweep_is_trimmed() {
    let frame = Frame::new(
        Vec3::new(-1.0, -0.5, -1.0),
        Vec3::new(1.0, 1.0, 1.0),
        Vec3::X,
    )
    .unwrap();
    let body = crate::primitive::cone(&frame, 1.0, 0.0, 2.0, "cone").unwrap();
    let motion = Motion::Screw {
        screw: screw_z(2.0),
        from: 0.0,
        to: 2.2,
    };
    let b = solid(&body, &motion, "sw").unwrap();
    // How deep the cone holds `q`: the least of its height above the base, below the apex, and
    // how far inside the side, square to it (whose half angle has tangent ½).
    let (o, axis) = (frame.origin, frame.z);
    bounded_where_never_held(&b, &motion, &|q: Point3| {
        let d = q - o;
        let z = d.dot(axis);
        let rho = (d - axis * z).norm();
        let lateral = (1.0 - 0.5 * z - rho) * 2.0 / 5f64.sqrt();
        z.min(2.0 - z).min(lateral)
    });
}

// A leaning block is screwed far from the axis. What its top sweeps stands on the
// block, and the sheet one top edge sweeps leaves the block's side at the top corner, a third of a
// degree off the corner's own path: their intersection runs out of the sheet there, so the two
// meet at the corner alone, and the parts share no volume.
#[test]
fn a_swept_top_joins_its_block_where_a_sheet_leaves_the_side_at_a_corner() {
    let frame = Frame::new(
        Vec3::new(10.0, -2.0, 0.0),
        Vec3::new(0.3, 0.0, 1.0),
        Vec3::X,
    )
    .unwrap();
    let body = block(&frame, Vec3::new(2.0, 1.0, 3.0), "block").unwrap();
    let motion = Motion::Screw {
        screw: screw_z(40.0),
        from: 0.0,
        to: 1.0,
    };
    let swept = solid(&body, &motion, "sw").unwrap();
    assert!(check::check(&swept).is_empty());
}

// A cone lying nearly across a far screw's axis grazes along a curve that runs into its apex a
// few thousandths of a radian from the seam: within the tolerance of the seam well short of the
// apex, and it ends at the apex all the same.
#[test]
fn a_grazing_curve_beside_a_cones_seam_runs_on_to_the_apex() {
    let frame = Frame::new(
        Vec3::new(10.0, -2.0, 0.0),
        Vec3::new(1.0, 0.0, 0.2),
        Vec3::X,
    )
    .unwrap();
    let body = crate::primitive::cone(&frame, 1.0, 0.0, 2.0, "cone").unwrap();
    let motion = Motion::Screw {
        screw: screw_z(10.0),
        from: 0.0,
        to: 1.0,
    };
    let b = solid(&body, &motion, "sw").unwrap();
    assert!(check::check(&b).is_empty());
    let field = |p: Vec3| Vec3::Z.cross(p) + Vec3::Z * (10.0 / (2.0 * PI));
    let want = measure::volume(&body) + frustum_outflow(&frame, (1.0, 0.0, 2.0), &field);
    let got = measure::volume(&b);
    assert!(rel(got, want) < 1e-5, "{got} {want}");
}

// A drum lying nearly across a screw's axis carries a sliver of its far end outward, and the rest
// of the drum then turns through where the sliver went: the faces the sliver's edges sweep pass
// through an end of the sweep, though they cross no swept face. No face of the solid
// may lie inside the drum anywhere along the way.
#[test]
fn a_drums_sliver_swept_under_the_drum_leaves_no_interior_wall() {
    let frame = Frame::new(Vec3::new(3.0, 1.0, -1.0), Vec3::new(1.0, 0.0, 0.2), Vec3::X).unwrap();
    let (r, h, rise) = (1.0, 3.0, 2.0 / (2.0 * PI));
    let body = cylinder(&frame, r, h, "drum").unwrap();
    let motion = Motion::Screw {
        screw: screw_z(2.0),
        from: 0.0,
        to: 1.0,
    };
    let b = solid(&body, &motion, "sw").unwrap();
    assert!(check::check(&b).is_empty());
    // Where the drum at turn `t` was when it started, and whether it holds a point by a margin.
    let held = |p: Vec3| {
        (0..=400).map(|k| k as f64 / 400.0).any(|t| {
            let q = p - Vec3::Z * (rise * t);
            let (s, c) = t.sin_cos();
            let l = frame.to_local(Vec3::new(c * q.x + s * q.y, c * q.y - s * q.x, q.z));
            (0.02..=h - 0.02).contains(&l.z) && l.x.hypot(l.y) <= r - 0.02
        })
    };
    for f in b.face_ids() {
        let d = crate::boolean::face_domain(&b, f);
        for i in 0..12 {
            for j in 0..12 {
                let at = |lo: f64, hi: f64, k: usize| lo + (hi - lo) * (k as f64 + 0.5) / 12.0;
                let uv = crate::math::Vec2::new(at(d.lo.x, d.hi.x, i), at(d.lo.y, d.hi.y, j));
                let p = d.surface.eval(uv.x, uv.y);
                assert!(d.winding(uv) == 0 || !held(p), "{p:?}");
            }
        }
    }
}

// A turn's axis pierces a cone's side. A point of the grazing curve a hundredth from the axis
// turns on a circle that leaves the side, and comes back to it where the sweep ends, at a shallow
// angle: its meeting with the side at the end is the path's own end, found a millionth short of
// it, and not a place the swept face passes through the side.
#[test]
fn a_path_that_ends_shallow_on_its_own_cap_does_not_pass_through_it() {
    let frame = Frame::new(Vec3::new(0.5, 0.5, 0.0), Vec3::new(0.4, 0.2, 1.0), Vec3::X).unwrap();
    let body = crate::primitive::cone(&frame, 1.0, 0.0, 2.0, "cone").unwrap();
    let motion = about_z(0.5);
    let piece = solid(&body, &motion, "sw").unwrap();
    assert!(check::check(&piece).is_empty());
}

// A leaning bar whose end, a 3 × 4 rectangle turned 5° in its plane, faces down and toward the z
// axis, turned from −140° to 140° about the axis through the curved block of radii 8 to 12, heights
// −1 to 1 and angles 0° to 60°.
//
// The bar's corners lie within 40° of the x axis, and the polar angles of a convex body clear of
// the axis lie between its corners', so every circle about the axis the bar meets at the start is
// swept over all of the block's angles: the turn cuts from the block everything within the bar's
// shadow on a half-plane through the axis. At height z that shadow runs from ρ_min(z), the bar's
// level section's distance from the axis, to its farthest corner, beyond 12 at every height of the
// block. So the cut block is, at each height, the annular sector from 8 to m(z) = min(ρ_min, 12):
// its volume is (π/3)∫(m² − 64)/2 dz, and its faces are the block's inner wall, its top and bottom
// out to m(±1), its two flat ends, ∫(m − 8) dz each, and the floor and what is left of the outer
// wall, which the curve ρ = m(z) sweeps through 60°: (π/3)∫m√(1 + m′²) dz. ρ_min and its rate are
// read exactly from the sides of the section, each a segment whose ends move straight as z does.
#[test]
fn a_bar_end_turned_into_a_floor_cuts_it_to_its_shadow() {
    use crate::math::{Point3, Vec2};
    let deg = |a: f64| a.to_radians();
    let (lean, twist) = (deg(20.0), deg(5.0));
    let (u, v) = (Vec3::new(lean.cos(), 0.0, -lean.sin()), Vec3::Y);
    let n = Vec3::new(lean.sin(), 0.0, lean.cos());
    let along = u * twist.cos() + v * twist.sin();
    let across = v * twist.cos() - u * twist.sin();
    let corner = Vec3::new(10.0, 0.0, 0.0) - across * 2.0;
    let end = Frame::new(corner, n, along).unwrap();
    let bar = block(&end, Vec3::new(3.0, 4.0, 3.0), "bar").unwrap();
    let turn = Motion::Turn {
        origin: Point3::ZERO,
        axis: Vec3::Z,
        from: deg(-140.0),
        to: deg(140.0),
    };
    let swept = solid(&bar, &turn, "turn").unwrap();
    assert!(check::check(&swept).is_empty());
    let sketch = Frame::new(Point3::ZERO, -Vec3::Y, Vec3::X).unwrap();
    let section = crate::profile::Profile::rect(Vec2::new(10.0, 0.0), 4.0, 2.0);
    let sector =
        crate::sweep::revolve(&section, &sketch, Point3::ZERO, Vec3::Z, deg(60.0), "block")
            .unwrap();
    let cut = crate::boolean::difference(&sector, &swept).unwrap();
    let issues = check::check(&cut);
    assert!(issues.is_empty(), "{issues:?}");

    // The bar's corners, and its edges, each a corner and the way to the next.
    let at = |i: usize| {
        let bit = |b: usize| f64::from(u8::from(i & b != 0));
        corner + along * (3.0 * bit(1)) + across * (4.0 * bit(2)) + n * (3.0 * bit(4))
    };
    let corners: Vec<Point3> = (0..8).map(at).collect();
    assert!(corners.iter().all(|c| c.y.atan2(c.x).abs() < deg(40.0)));
    let mut edges = Vec::new();
    for i in 0..8usize {
        for bit in [1, 2, 4] {
            if i & bit == 0 {
                edges.push((corners[i], corners[i | bit] - corners[i]));
            }
        }
    }
    // The bar's level section at height z: its corners in turn round it, with their rates in z.
    let level = |z: f64| {
        let mut pts: Vec<(Vec2, Vec2)> = edges
            .iter()
            .filter(|(a, d)| d.z != 0.0 && (0.0..=1.0).contains(&((z - a.z) / d.z)))
            .map(|&(a, d)| {
                let p = a + d * ((z - a.z) / d.z);
                (Vec2::new(p.x, p.y), Vec2::new(d.x / d.z, d.y / d.z))
            })
            .collect();
        let c = pts.iter().fold(Vec2::ZERO, |s, p| s + p.0) / pts.len() as f64;
        let angle = |p: &(Vec2, Vec2)| (p.0 - c).y.atan2((p.0 - c).x);
        pts.sort_by(|a, b| angle(a).total_cmp(&angle(b)));
        pts
    };
    // m(z) and its rate: the least distance from the axis to a side of the section, at most 12.
    let near = |z: f64| {
        let pts = level(z);
        let far = pts.iter().map(|p| p.0.norm()).fold(0.0, f64::max);
        assert!(far > 12.0, "{z} {far}");
        let mut best = (f64::INFINITY, 0.0);
        for i in 0..pts.len() {
            let ((p, dp), (q, dq)) = (pts[i], pts[(i + 1) % pts.len()]);
            let (w, dw) = (q - p, dq - dp);
            let t = -p.dot(w) / w.dot(w);
            let here = if t <= 0.0 {
                (p.norm(), p.dot(dp) / p.norm())
            } else if t >= 1.0 {
                (q.norm(), q.dot(dq) / q.norm())
            } else {
                // |p × w| / |w|
                let (c, len) = (p.cross(w), w.norm());
                let dc = dp.cross(w) + p.cross(dw);
                let dlen = w.dot(dw) / len;
                let rate = (c.signum() * dc * len - c.abs() * dlen) / (len * len);
                (c.abs() / len, rate)
            };
            if here.0 < best.0 {
                best = here;
            }
        }
        assert!(best.0 > 8.0, "{z} {best:?}");
        if best.0 >= 12.0 { (12.0, 0.0) } else { best }
    };
    // Integrals over the block's heights, split where a corner of the bar lies, where the section
    // changes its sides.
    let mut stops: Vec<f64> = corners
        .iter()
        .map(|c| c.z)
        .filter(|z| z.abs() < 1.0)
        .collect();
    stops.extend([-1.0, 1.0]);
    stops.sort_by(f64::total_cmp);
    let over = |f: &dyn Fn(f64) -> f64| {
        stops
            .windows(2)
            .map(|w| crate::numeric::integrate(&mut |z| f(z), w[0], w[1], 1e-13))
            .sum::<f64>()
    };
    let third = PI / 3.0;
    let volume = over(&|z| third * (near(z).0.powi(2) - 64.0) / 2.0);
    let (top, bottom) = (near(1.0).0, near(-1.0).0);
    let area = third * 16.0
        + third * (top * top - 64.0) / 2.0
        + third * (bottom * bottom - 64.0) / 2.0
        + 2.0 * over(&|z| near(z).0 - 8.0)
        + over(&|z| {
            let (m, dm) = near(z);
            third * m * (1.0 + dm * dm).sqrt()
        });
    let (got_v, got_a) = (measure::volume(&cut), measure::area(&cut));
    assert!(rel(got_v, volume) < 1e-9, "{got_v} {volume}");
    assert!(rel(got_a, area) < 1e-9, "{got_a} {area}");
}

// A cone whose apex lies 2 below the origin along w = (cos 30°, 0, sin 30°), 7 high with a half
// angle α of 25°, turned about the z axis, which passes through it. Its side's outward normal at
// the point a along the ruling u = cos α·w + sin α·e from the apex, e a unit vector square to w,
// is cos α·e − sin α·w, and the rate n·(z × p) with p = −2w + a·u is (a − 2 cos α)·(z × w)·e:
// the side grazes along its two rulings in the plane y = 0, and along the circle a = 2 cos α, of
// radius sin 2α, where the normal passes through the origin. So the side is cut in four, and the
// pieces the motion carries outward meet only where the circle crosses the rulings. Returned with
// the apex and the top and bottom of the base's rim, all in the plane y = 0.
fn cone_across_z() -> (Brep, [Vec3; 3]) {
    let (s, c) = 30f64.to_radians().sin_cos();
    let w = Vec3::new(c, 0.0, s);
    let alpha = 25f64.to_radians();
    let frame = Frame::from_axis(w * -2.0, w).unwrap();
    let body = crate::primitive::cone(&frame, 0.0, 7.0 * alpha.tan(), 7.0, "cone").unwrap();
    let rim = |sign: f64| w * 5.0 + Vec3::new(-s, 0.0, c) * (sign * 7.0 * alpha.tan());
    (body, [w * -2.0, rim(1.0), rim(-1.0)])
}

// A whole turn sweeps the cone's shadow on a half-plane through the axis, turned (Pappus): the
// region ρ_min(z) ≤ ρ ≤ ρ_max(z) of the distances from the axis to the cone's level section,
// which is convex. The section is symmetric about y = 0, where the axis meets its plane, so its
// nearest point is on that line, on the cone's triangle in y = 0, unless the axis passes through
// it. Its farthest point is on the triangle or the base's rim: the section is an ellipse longest
// along x, cut by a line x = const where it meets the base, and the square distance from a point
// on its long axis to its point at angle t is convex in cos t. Each of those squares is a
// quadratic in z: the triangle's sides move straight as z does, and the rim's point at height z
// has cos t linear in z. So the volume π∫(ρ_max² − ρ_min²) dz is exact by Simpson's rule between
// the heights where one quadratic overtakes another, and the area is 2π∫ρ ds along both curves.
#[test]
fn a_cone_turned_a_whole_turn_about_a_line_through_it_is_its_shadow_turned() {
    let (body, [apex, top, bottom]) = cone_across_z();
    let swept = solid(&body, &about_z(2.0 * PI), "spin").unwrap();
    let issues = check::check(&swept);
    assert!(issues.is_empty(), "{issues:?}");

    // a z² + b z + c, and the heights it holds over.
    let at = |q: &[f64; 3], z: f64| (q[0] * z + q[1]) * z + q[2];
    // The triangle's sides, x = m z + x0, and the squares of their x.
    let sides: Vec<(f64, f64, (f64, f64))> = [(apex, top), (apex, bottom), (bottom, top)]
        .iter()
        .map(|&(p, q)| {
            let m = (q.x - p.x) / (q.z - p.z);
            (m, p.x - m * p.z, (p.z.min(q.z), p.z.max(q.z)))
        })
        .collect();
    let mut quads: Vec<([f64; 3], (f64, f64))> = sides
        .iter()
        .map(|&(m, x0, span)| ([m * m, 2.0 * m * x0, x0 * x0], span))
        .collect();
    // The rim's point at angle t is o + r(cos t·e + sin t·y), e = (−sin 30°, 0, cos 30°): cos t is
    // k(z − o.z), x = o.x − sin 30°·r cos t, and ρ² = x² + r² sin² t.
    let (s, c) = 30f64.to_radians().sin_cos();
    let (o, r) = ((top + bottom) * 0.5, top.dist(bottom) * 0.5);
    let k = 1.0 / (r * c);
    let (x1, x0) = (-s * r * k, o.x + s * r * k * o.z);
    let rim = [
        x1 * x1 - r * r * k * k,
        2.0 * x1 * x0 + 2.0 * r * r * k * k * o.z,
        x0 * x0 + r * r * (1.0 - k * k * o.z * o.z),
    ];
    quads.push((rim, (bottom.z, top.z)));
    // Where the section's shape changes, where a side crosses the axis, and where one square
    // overtakes another.
    let mut stops = vec![apex.z, bottom.z, top.z];
    for &(m, x0, (z0, z1)) in &sides {
        let z = -x0 / m;
        if z > z0 && z < z1 {
            stops.push(z);
        }
    }
    for (i, (p, sp)) in quads.iter().enumerate() {
        for (q, sq) in &quads[i + 1..] {
            let d = [p[0] - q[0], p[1] - q[1], p[2] - q[2]];
            let disc = d[1] * d[1] - 4.0 * d[0] * d[2];
            let roots = if d[0].abs() < 1e-14 {
                vec![-d[2] / d[1]]
            } else if disc >= 0.0 {
                let e = disc.sqrt();
                vec![(-d[1] + e) / (2.0 * d[0]), (-d[1] - e) / (2.0 * d[0])]
            } else {
                vec![]
            };
            let (lo, hi) = (sp.0.max(sq.0), sp.1.min(sq.1));
            stops.extend(roots.into_iter().filter(|&z| z > lo && z < hi));
        }
    }
    stops.sort_by(f64::total_cmp);
    let (mut volume, mut area) = (0.0, 0.0);
    for win in stops.windows(2) {
        let (z0, z1) = (win[0], win[1]);
        let mid = 0.5 * (z0 + z1);
        let holds = |sp: (f64, f64)| sp.0 <= mid && mid <= sp.1;
        let largest = |qs: &mut dyn Iterator<Item = &[f64; 3]>, sign: f64| {
            qs.max_by(|p, q| (sign * at(p, mid)).total_cmp(&(sign * at(q, mid))))
                .copied()
                .unwrap()
        };
        let far = largest(&mut quads.iter().filter(|q| holds(q.1)).map(|q| &q.0), 1.0);
        let xs: Vec<f64> = sides
            .iter()
            .filter(|s| holds(s.2))
            .map(|&(m, x0, _)| m * mid + x0)
            .collect();
        let through = xs.iter().any(|&x| x <= 0.0) && xs.iter().any(|&x| x >= 0.0);
        let near = (!through).then(|| {
            largest(
                &mut quads[..3].iter().filter(|q| holds(q.1)).map(|q| &q.0),
                -1.0,
            )
        });
        let f = |z: f64| at(&far, z) - near.map_or(0.0, |q| at(&q, z));
        volume += PI * (z1 - z0) / 6.0 * (f(z0) + 4.0 * f(mid) + f(z1));
        for q in std::iter::once(far).chain(near) {
            // ρ ds = √(ρ² + (ρρ′)²) dz, and ρρ′ is half the square's rate.
            let mut g = |z: f64| {
                let half = q[0] * z + 0.5 * q[1];
                (at(&q, z) + half * half).max(0.0).sqrt()
            };
            area += 2.0 * PI * crate::numeric::integrate(&mut g, z0, z1, 1e-14);
        }
    }
    let (got_v, got_a) = (measure::volume(&swept), measure::area(&swept));
    assert!(rel(got_v, volume) < 1e-9, "{got_v} {volume}");
    assert!(rel(got_a, area) < 1e-9, "{got_a} {area}");
}

// Turned through θ = 150°, the cone sweeps the point at (ρ, φ, z) about the axis where it holds one
// at (ρ, φ − τ, z) for some τ in [0, θ]. So the swept volume is ∫∫ρ·|Ψ ⊕ [0, θ]| dρ dz, Ψ(ρ, z)
// the angles at which the circle of radius ρ about the axis at height z lies in the cone, and the
// measure of Ψ swept on through θ is Ψ's own plus each gap between its arcs, up to θ. On the circle
// the cone's conditions are on X = cos ψ alone, the cone being symmetric about y = 0: a quadratic
// q(X) ≤ 0 for its side, and X between two bounds for its nappe and its base. So Ψ is at most two
// pairs of arcs, ψ = ±acos X over the solutions, exact for each ρ and z. It changes its arcs only
// where a root of q or a bound reaches ±1 or another, or q's roots meet, each at a ρ from a
// quadratic; between those, the integrand is continuous.
#[test]
#[ignore = "extended solid sweep regression"]
fn a_cone_turned_partway_about_a_line_through_it_sweeps_each_circle_on() {
    let (body, [apex, top, bottom]) = cone_across_z();
    let theta = 150f64.to_radians();
    let swept = solid(&body, &about_z(theta), "spin").unwrap();
    let issues = check::check(&swept);
    assert!(issues.is_empty(), "{issues:?}");

    let (s, c) = 30f64.to_radians().sin_cos();
    let cos2 = 25f64.to_radians().cos().powi(2);
    let a = apex;
    // The base is (p − o)·w ≤ 0 with o its centre, so ρX ≤ (o·w − s z)/c.
    let ow = (top + bottom).dot(Vec3::new(c, 0.0, s)) * 0.5;
    // With k = (p − a)·w at X = 0, q(X) = cos²α·|p − a|² − (cρX + k)² is
    // −c²ρ²X² + ρ·l·X + cos²α·ρ² + g, and the bounds on ρX are −k/c and (o·w − s z)/c.
    let coefficients = |z: f64| {
        let k = s * (z - a.z) - c * a.x;
        let l = -2.0 * a.x * cos2 - 2.0 * c * k;
        let g = cos2 * (a.x * a.x + (z - a.z).powi(2)) - k * k;
        (k, l, g, [-k / c, (ow - s * z) / c])
    };
    // The solutions in X of the circle of radius ρ at height z.
    let solutions = |rho: f64, z: f64| -> Vec<(f64, f64)> {
        let (_, l, g, bounds) = coefficients(z);
        let (lo, hi) = ((bounds[0] / rho).max(-1.0), (bounds[1] / rho).min(1.0));
        if rho <= 0.0 || lo >= hi {
            return Vec::new();
        }
        let (q2, q1, q0) = (-c * c * rho * rho, rho * l, cos2 * rho * rho + g);
        let disc = q1 * q1 - 4.0 * q2 * q0;
        if disc <= 0.0 {
            return vec![(lo, hi)];
        }
        let (r0, r1) = (
            (-q1 + disc.sqrt()) / (2.0 * q2),
            (-q1 - disc.sqrt()) / (2.0 * q2),
        );
        [(lo, hi.min(r0.min(r1))), (lo.max(r0.max(r1)), hi)]
            .into_iter()
            .filter(|x| x.0 < x.1)
            .collect()
    };
    // |Ψ ⊕ [0, θ]|.
    let measure_on = |rho: f64, z: f64| -> f64 {
        let mut arcs: Vec<(f64, f64)> = solutions(rho, z)
            .into_iter()
            .flat_map(|(u, v)| {
                let (p, q) = (v.min(1.0).acos(), u.max(-1.0).acos());
                [(p, q), (-q, -p)]
            })
            .collect();
        if arcs.is_empty() {
            return 0.0;
        }
        arcs.sort_by(|x, y| x.0.total_cmp(&y.0));
        let mut merged: Vec<(f64, f64)> = Vec::new();
        for (p, q) in arcs {
            match merged.last_mut() {
                Some(last) if p <= last.1 => last.1 = last.1.max(q),
                _ => merged.push((p, q)),
            }
        }
        let own: f64 = merged.iter().map(|x| x.1 - x.0).sum();
        if own >= 2.0 * PI {
            return 2.0 * PI;
        }
        let n = merged.len();
        let gaps = (0..n).map(|i| (merged[(i + 1) % n].0 - merged[i].1).rem_euclid(2.0 * PI));
        own + gaps.map(|gap| gap.min(theta)).sum::<f64>()
    };
    // The radii at height z where Ψ changes its arcs.
    let changes = |z: f64| -> Vec<f64> {
        let (k, l, g, bounds) = coefficients(z);
        let mut out = Vec::new();
        // A root of q at X = ±1: (cos²α − c²)ρ² ± lρ + g = 0.
        for sign in [1.0, -1.0] {
            let (p2, p1) = (cos2 - c * c, sign * l);
            let disc = p1 * p1 - 4.0 * p2 * g;
            if disc >= 0.0 {
                out.push((-p1 + disc.sqrt()) / (2.0 * p2));
                out.push((-p1 - disc.sqrt()) / (2.0 * p2));
            }
        }
        // q's roots meeting.
        out.push((-(l * l + 4.0 * c * c * g) / (4.0 * c * c * cos2)).sqrt());
        // A bound at ±1, and a root of q at a bound, ρX = b.
        for b in bounds {
            out.push(b.abs());
            out.push(
                ((c * b + k).powi(2) / cos2 + 2.0 * a.x * b - a.x * a.x - (z - a.z).powi(2)).sqrt(),
            );
        }
        out
    };
    let reach = 7.0;
    let mut layer = |z: f64| {
        let mut radii: Vec<f64> = changes(z)
            .into_iter()
            .filter(|r| r.is_finite() && *r > 0.0 && *r < reach)
            .collect();
        radii.extend([0.0, reach]);
        radii.sort_by(f64::total_cmp);
        radii
            .windows(2)
            .map(|w| {
                let mut f = |rho: f64| rho * measure_on(rho, z);
                crate::numeric::integrate(&mut f, w[0], w[1], 1e-12)
            })
            .sum::<f64>()
    };
    let volume = crate::numeric::integrate(&mut layer, a.z, top.z, 1e-9);
    let got = measure::volume(&swept);
    assert!(rel(got, volume) < 1e-8, "{got} {volume}");
}

// A drum's end disc screwed about the z axis: the sheet its rim sweeps crosses itself, the rim
// turned a fifth of a radian on passing back through the rim where it started. The start body's rim
// lies on the sheet's first turn, where the sheet's later turn passes through it.
#[test]
#[ignore = "extended solid sweep regression"]
fn a_drum_screwed_four_turns_closes_where_its_sheet_crosses_the_rim() {
    let end = Frame::new(Vec3::new(4.0, 0.0, 0.0), Vec3::X, Vec3::Y).unwrap();
    let mill = cylinder(&end, 1.2, 8.0, "mill").unwrap();
    let motion = Motion::Screw {
        screw: screw_z(6.0),
        from: -0.5 * PI,
        to: 7.5 * PI,
    };
    let swept = solid(&mill, &motion, "sw").unwrap();
    assert!(check::check(&swept).is_empty());
}

/// A half turn about z while sliding 25 along x: a point 5 from the axis on the x axis runs along
/// the trochoid `c(t) = (5 cos πt + 25t, 5 sin πt)`, whose radius of curvature is at least 1.75.
fn turned_while_slid() -> Motion {
    Motion::Then(
        Box::new(Motion::Turn {
            origin: Point3::ZERO,
            axis: Vec3::Z,
            from: 0.0,
            to: PI,
        }),
        Box::new(Motion::Slide(Vec3::new(25.0, 0.0, 0.0))),
    )
}

/// The length of the trochoid of [`turned_while_slid`], `∫₀¹ |c′(t)| dt` with
/// `|c′|² = 625 − 250π sin πt + 25π²`, by Simpson's rule on 2,000 steps.
fn trochoid_length() -> f64 {
    let speed = |t: f64| (625.0 - 250.0 * PI * (PI * t).sin() + 25.0 * PI * PI).sqrt();
    let n = 2000;
    let h = 1.0 / n as f64;
    (0..=n)
        .map(|k| {
            let w = if k == 0 || k == n {
                1.0
            } else if k % 2 == 1 {
                4.0
            } else {
                2.0
            };
            w * speed(k as f64 * h)
        })
        .sum::<f64>()
        * h
        / 3.0
}

// A drum of radius 1 and height 2 standing on the trochoid's start: its disc turns about its own
// center as that runs along the trochoid, so each level sweeps the strip of half-width 1 about it
// with half a disc at each end, of area 2L + π, and the solid is that times the height. The drum
// whose side is an extrusion of the rational spline circle grazes along its rulings, which no
// closed form of the extrusion's reads: its curves are solved in its funnel's sheets.
#[test]
#[ignore = "extended solid sweep regression"]
fn a_drum_turned_while_slid_sweeps_the_strip_about_its_axis_s_path() {
    use crate::geom::NurbsCurve;
    use crate::profile::{NamedSegment, Profile, Segment};
    let h = std::f64::consts::FRAC_1_SQRT_2;
    let pts = [
        (1.0, 0.0),
        (1.0, 1.0),
        (0.0, 1.0),
        (-1.0, 1.0),
        (-1.0, 0.0),
        (-1.0, -1.0),
        (0.0, -1.0),
        (1.0, -1.0),
        (1.0, 0.0),
    ];
    let w = vec![1.0, h, 1.0, h, 1.0, h, 1.0, h, 1.0];
    let knots = vec![
        0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
    ];
    let ctrl = pts.iter().map(|&(x, y)| Point3::new(x, y, 0.0)).collect();
    let curve = NurbsCurve::new(2, knots, ctrl, Some(w)).unwrap();
    let rim = Profile::outline(vec![NamedSegment::new(
        Segment::Nurbs {
            curve,
            reversed: false,
        },
        "rim",
    )]);
    let at = Frame::WORLD.translated(Vec3::new(5.0, 0.0, 0.0));
    let extruded = crate::sweep::extrude(&rim, &at, 2.0, "d").unwrap();
    // The same drum with its side the spline surface the extrusion is, over a wider span of its
    // rulings than the side holds.
    let mut spline = extruded.clone();
    let mut swapped = 0;
    for f in extruded.face_ids() {
        let s = &extruded.face(f).surface;
        let wide = (
            crate::math::Vec2::new(0.0, -1.0),
            crate::math::Vec2::new(1.0, 3.0),
        );
        if let Some(n) = funnel::spline_form(s, wide) {
            spline.face_mut(f).surface = crate::geom::Surface::Nurbs(Box::new(n));
            swapped += 1;
        }
    }
    assert_eq!(swapped, 1);
    let round = cylinder(&at, 1.0, 2.0, "d").unwrap();
    let want = 2.0 * (2.0 * trochoid_length() + PI);
    for drum in [extruded, spline, round] {
        assert!(check::check(&drum).is_empty());
        let swept = solid(&drum, &turned_while_slid(), "sw").unwrap();
        let issues = check::check(&swept);
        assert!(issues.is_empty(), "{issues:?}");
        let got = measure::volume(&swept);
        assert!(rel(got, want) <= 1e-6, "{got} against {want}");
    }
}

// A ball turned half a turn about the z axis while it slides along x: in the ball's own frame
// its center's way turns half a turn and more, so no one axis of the ball keeps its grazing
// circle off the poles. The sweep is a tube about the center's path, which bends less tightly
// than the radius throughout, with half a ball at each end: `πr²L + 4πr³/3`, `L` the path's
// length, read here by Simpson's rule.
#[test]
fn a_ball_turned_while_slid_is_a_tube_about_its_centers_path() {
    let r = 1.0;
    let ball = sphere(
        &Frame::WORLD.translated(Vec3::new(5.0, 0.0, 0.0)),
        r,
        "ball",
    )
    .unwrap();
    let b = solid(&ball, &turned_while_slid(), "sw").unwrap();
    assert!(check::check(&b).is_empty());
    let want = PI * r * r * trochoid_length() + 4.0 * PI * r * r * r / 3.0;
    let got = measure::volume(&b);
    assert!(rel(got, want) < 1e-7, "{got} {want}");
}

/// A plus-shaped prism from z = −3 to 0, its four arms 9 long and 2 wide about the z axis, and
/// how deep it holds a point: the deeper of its two crossed bars.
pub(super) fn plus_prism() -> (Brep, impl Fn(Point3) -> f64) {
    use crate::math::Vec2;
    let (a, w) = (9.0, 1.0);
    let pts: Vec<Vec2> = [
        (a, -w),
        (a, w),
        (w, w),
        (w, a),
        (-w, a),
        (-w, w),
        (-a, w),
        (-a, -w),
        (-w, -w),
        (-w, -a),
        (w, -a),
        (w, -w),
    ]
    .iter()
    .map(|&(x, y)| Vec2::new(x, y))
    .collect();
    let plus = crate::profile::Profile::polygon(&pts, &["plus"]);
    let low = Frame::WORLD.translated(Vec3::new(0.0, 0.0, -3.0));
    let tool = crate::sweep::extrude(&plus, &low, 3.0, "tool").unwrap();
    let inside = move |p: Point3| {
        let bar = |hx: f64, hy: f64| (hx - p.x.abs()).min(hy - p.y.abs());
        bar(a, w).max(bar(w, a)).min(-p.z).min(p.z + 3.0)
    };
    (tool, inside)
}

/// The plus turned by `3π·f` about its own axis while that axis is carried by `2π·f` about the
/// upright line through (−14, 0), as a shaper's cutter turns in mesh with its wheel.
pub(super) fn in_mesh(f: f64) -> Motion {
    Motion::Then(
        Box::new(Motion::Turn {
            origin: Point3::ZERO,
            axis: Vec3::Z,
            from: 0.0,
            to: 3.0 * PI * f,
        }),
        Box::new(Motion::Turn {
            origin: Point3::new(-14.0, 0.0, 0.0),
            axis: Vec3::Z,
            from: 0.0,
            to: 2.0 * PI * f,
        }),
    )
}

// A prism that is not convex, turned about two upright lines at once: a tenth of the way round,
// where its arms' sweeps already run into one another, the solid is bounded where the plus never
// holds a point.
#[test]
fn a_plus_turned_in_mesh_is_bounded_where_it_never_holds_a_point() {
    let (tool, inside) = plus_prism();
    let motion = in_mesh(0.1);
    let b = solid(&tool, &motion, "cut").unwrap();
    bounded_where_never_held(&b, &motion, &inside);
}

// The same all the way round, where the plus ends on itself as it started: a closed ring of
// flat ends and upright sides, a hole through its middle.
#[test]
#[ignore = "extended solid sweep regression"]
fn a_plus_turned_in_mesh_all_the_way_round_is_a_ring() {
    let (tool, inside) = plus_prism();
    let motion = in_mesh(1.0);
    let b = solid(&tool, &motion, "cut").unwrap();
    let flat = b
        .face_ids()
        .filter(|&f| matches!(b.face(f).surface, crate::geom::Surface::Plane(_)))
        .count();
    assert_eq!(flat, 2);
    bounded_where_never_held(&b, &motion, &inside);
}

// A square 2 wide and 2 tall turned three times backward about its own upright axis while that
// axis is carried once round the z axis, 5 away, as a planet on its carrier: the solid is bounded
// where the square never holds a point. Its corners' paths run into one another, a quarter of
// the motion apart.
#[test]
fn a_square_on_a_planet_carrier_is_bounded_where_it_never_holds_a_point() {
    use crate::math::Vec2;
    let pts: Vec<Vec2> = [(4.0, -1.0), (6.0, -1.0), (6.0, 1.0), (4.0, 1.0)]
        .iter()
        .map(|&(x, y)| Vec2::new(x, y))
        .collect();
    let square = crate::profile::Profile::polygon(&pts, &["square"]);
    let tool = crate::sweep::extrude(&square, &Frame::WORLD, 2.0, "tool").unwrap();
    let inside = |p: Point3| {
        (1.0 - (p.x - 5.0).abs())
            .min(1.0 - p.y.abs())
            .min(p.z)
            .min(2.0 - p.z)
    };
    let hub = Point3::new(5.0, 0.0, 0.0);
    let motion = Motion::Then(
        Box::new(Motion::Turn {
            origin: hub,
            axis: Vec3::Z,
            from: 0.0,
            to: -6.0 * PI,
        }),
        Box::new(Motion::Turn {
            origin: Point3::ZERO,
            axis: Vec3::Z,
            from: 0.0,
            to: 2.0 * PI,
        }),
    );
    let b = solid(&tool, &motion, "cut").unwrap();
    bounded_where_never_held(&b, &motion, &inside);
}

/// A frame riding the cubic Bézier curve through (0, 0, 0), (10, 0, 0), (20, 20, 0) and
/// (30, 20, 0), its z up.
fn carried_along_a_bezier() -> Motion {
    let path = crate::geom::BSpline::new(
        3,
        vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
        vec![
            Vec3::new(0.0, 0.0, 0.0),
            Vec3::new(10.0, 0.0, 0.0),
            Vec3::new(20.0, 20.0, 0.0),
            Vec3::new(30.0, 20.0, 0.0),
        ],
    )
    .unwrap();
    Motion::Along {
        path: crate::geom::Curve::BSpline(path),
        range: (0.0, 1.0),
        up: Vec3::Z,
    }
}

// A leaning ring carried along a spline path, turning with the path's tangent: its grazing curves
// move over it as the path's bend changes. A point is in the sweep where, at some instant, it
// lies within the tube's radius of the ring's core circle.
#[test]
#[ignore = "extended solid sweep regression"]
fn a_leaning_ring_carried_along_a_spline_is_bounded_where_it_never_holds_a_point() {
    let (o, axis) = (
        Point3::new(0.0, 0.0, 0.5),
        Vec3::new(1.0, 0.3, 1.0).unit().unwrap(),
    );
    let (major, minor) = (1.5, 0.5);
    let wheel = Frame::new(o, axis, Vec3::Y).unwrap();
    let ring = crate::primitive::torus(&wheel, major, minor, "ring").unwrap();
    let motion = carried_along_a_bezier();
    let b = solid(&ring, &motion, "carried").unwrap();
    bounded_where_never_held(&b, &motion, &|p: Point3| {
        let h = (p - o).dot(axis);
        let rho = (p - o - axis * h).norm();
        minor - (rho - major).hypot(h)
    });
}

/// A block 1 by 0.8 by 0.6 about `at`, with a hole of radius 0.2 along z through its center.
fn holed_block(at: Vec3) -> Brep {
    let corner = Frame::WORLD.translated(at - Vec3::new(0.5, 0.4, 0.3));
    let b = block(&corner, Vec3::new(1.0, 0.8, 0.6), "block").unwrap();
    let foot = Frame::WORLD.translated(at - Vec3::new(0.0, 0.0, 1.0));
    crate::boolean::difference(&b, &cylinder(&foot, 0.2, 2.0, "hole").unwrap()).unwrap()
}

// The block turns with the path about z, and moves on by more than its hole is wide, so the hole is
// filled. At each distance from z the block spans an angle, wider by the turn once swept: the
// sweep is the block, half the turn times the difference of the squares of its farthest and
// nearest distances, and the sliver between its outer side and the arc through that side's corners.
#[test]
fn a_holed_block_carried_round_a_circle_fills_the_hole() {
    let turn = 0.8;
    let motion = Motion::Along {
        path: crate::geom::Curve::Circle(crate::geom::Circle {
            frame: Frame::WORLD,
            radius: 5.0,
        }),
        range: (0.0, turn),
        up: Vec3::Z,
    };
    let b = solid(&holed_block(Vec3::new(5.0, 0.0, 0.0)), &motion, "sw").unwrap();
    assert_eq!(check::check(&b), []);
    let far = 5.5f64.powi(2) + 0.4f64.powi(2);
    let sliver = far * (0.4f64 / 5.5).atan() - 0.4 * 5.5;
    let volume = 0.6 * (0.8 + sliver + 0.5 * turn * (far - 4.5f64.powi(2)));
    let got = measure::volume(&b);
    assert!(rel(got, volume) < 1e-9, "{got} {volume}");
}

// Carried along an arc without turning, each side of the block along x or y is held in its own
// surface for an instant. The sweep is the block and what its
// diagonal sweeps, the hole filled.
#[test]
fn a_holed_block_carried_along_an_arc_fills_the_hole() {
    let (r, a) = (5.0, 0.6);
    let b = solid(
        &holed_block(Vec3::new(r, 0.0, 0.0)),
        &along_arc(r, 0.0, a),
        "sw",
    )
    .unwrap();
    assert_eq!(check::check(&b), []);
    let volume = 0.6 * (0.8 + 0.8 * r * a.sin() + r * (1.0 - a.cos()));
    let got = measure::volume(&b);
    assert!(rel(got, volume) < 1e-9, "{got} {volume}");
}
