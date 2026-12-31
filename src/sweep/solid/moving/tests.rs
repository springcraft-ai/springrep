use std::f64::consts::PI;

use crate::{
    math::{Frame, Vec3},
    sweep::solid::Motion,
};

// A ball 5 from the z axis turned half a turn about it while it slides 25 along x: in the ball's
// own frame its center's way turns more than its axis's cone holds. The stretches the motion is
// cut into run end to end over the whole of it, each ball is the same ball about another axis,
// and at a thousand instants of each stretch the center's way lies within the cone about that
// stretch's axis: what the bounds proved, read here from the motion itself. A ball slid straight
// along its axis has one way throughout and is left alone.
#[test]
fn a_balls_stretches_each_keep_its_centers_way_within_the_cone_about_its_axis() {
    let motion = Motion::Then(
        Box::new(Motion::Turn {
            origin: crate::math::Point3::ZERO,
            axis: Vec3::Z,
            from: 0.0,
            to: PI,
        }),
        Box::new(Motion::Slide(Vec3::new(25.0, 0.0, 0.0))),
    );
    let center = crate::math::Point3::new(5.0, 0.0, 0.0);
    let ball = crate::primitive::sphere(
        &Frame::WORLD.translated(center - crate::math::Point3::ZERO),
        1.0,
        "ball",
    )
    .unwrap();
    let parts = super::seams::ball_spans(&ball, &motion).expect("the way leaves the axis's cone");
    assert!(parts.len() > 1);
    assert_eq!(parts[0].0.0, 0.0);
    assert_eq!(parts[parts.len() - 1].0.1, 1.0);
    for w in parts.windows(2) {
        assert_eq!(w[0].0.1, w[1].0.0);
    }
    for ((lo, hi), turned) in &parts {
        let f = turned.face_ids().next().unwrap();
        let crate::geom::Surface::Sphere(s) = &turned.face(f).surface else {
            panic!("a ball turned is a ball");
        };
        assert!(s.frame.origin.dist(center) <= 1e-12);
        for k in 0..=1000 {
            let way = motion
                .body_twist(lo + (hi - lo) * k as f64 / 1000.0)
                .at(center);
            assert!(s.frame.z.dot(way) >= 0.5 * way.norm(), "{lo} {hi} {k}");
        }
    }
    let slid = Motion::Slide(Vec3::new(0.0, 0.0, 7.0));
    assert!(super::seams::ball_spans(&ball, &slid).is_none());
}

// The round of an upright mill grazes along two whole meridians throughout a flat path, and is
// tangent to the flat below it, which does not sweep. Leaning, or as a whole ring, or where the path
// climbs, more of it grazes, or less.
#[test]
fn an_upright_round_grazes_along_two_meridians_throughout() {
    use crate::geom::{BSpline, Curve, Torus};
    let along = |z: f64| {
        let points = vec![
            Vec3::ZERO,
            Vec3::new(4.0, 1.0, 0.0),
            Vec3::new(5.0, 5.0, z),
            Vec3::new(2.0, 8.0, z),
        ];
        let knots = crate::sweep::solid::trim::tests::cubic_knots(&[]);
        Motion::Along {
            path: Curve::BSpline(BSpline::new(3, knots, points).unwrap()),
            range: (0.0, 1.0),
            up: Vec3::Z,
        }
    };
    let round = |lean: f64| {
        let axis = Vec3::new(lean.sin(), 0.0, lean.cos());
        Torus {
            frame: Frame::new(Vec3::ZERO, axis, Vec3::Y).unwrap(),
            major: 1.4,
            minor: 0.4,
        }
    };
    let quarter = (-0.5 * PI, 0.0);
    let taken = |t: &Torus, vs, z| super::whole::meridians(t, vs, &along(z)).is_some();
    assert!(taken(&round(0.0), quarter, 0.0));
    assert!(!taken(&round(0.4), quarter, 0.0));
    assert!(!taken(&round(0.0), quarter, 1.0));
    assert!(!taken(&round(0.0), (0.0, 2.0 * PI), 0.0));
    assert!(!taken(&round(0.0), (-0.75 * PI, 0.0), 0.0));
}

#[test]
fn a_grazing_meridian_can_be_regular_over_a_finite_tube_arc() {
    use super::charmap::{ClosedForm, closed_uv};
    use crate::{
        geom::{Surface, Torus},
        numeric::jet::{Jet, Jet3},
        sweep::Helix,
        tol,
    };
    // At the nearest core point the velocity (0,4,3) is
    // perpendicular to both radial and axial directions.
    let torus = Torus {
        frame: Frame::new(7. * Vec3::X, Vec3::new(0., 3., -4.), Vec3::X).unwrap(),
        major: 3.,
        minor: 1.,
    };
    let surface = Surface::Torus(torus.clone());
    for to in [2., -2.] {
        let motion = Motion::Screw {
            screw: Helix {
                axis: Vec3::Z,
                origin: Vec3::ZERO,
                rise: 3.,
                sign: 1.,
            },
            from: 0.,
            to,
        };
        assert!(super::whole::across(&torus, &motion, (PI - 1., PI + 1.)));
        // The two branches meet at the quarter turn.
        assert!(!super::whole::across(&torus, &motion, (0., PI)));
        let twist = motion.steady().unwrap();
        for v in [PI - 1., PI, PI + 1.] {
            let angles = [true, false].map(|minus| {
                let (u, _) = closed_uv(
                    &ClosedForm::Across { minus },
                    &surface,
                    1.,
                    (Jet3::constant(twist.omega), Jet3::constant(twist.v)),
                    Jet::constant(v),
                )
                .unwrap();
                let (p, du, dv) = surface.d1(u.value(), v);
                assert!(du.cross(dv).unit().unwrap().dot(twist.at(p)).abs() < tol::LINEAR);
                u.value()
            });
            assert!(
                (angles[0] - angles[1])
                    .sin()
                    .hypot(1. - (angles[0] - angles[1]).cos())
                    > tol::ANGULAR
            );
            assert!(angles.iter().any(|u| (u.cos() + 1.).abs() < tol::ANGULAR));
        }
    }
}
