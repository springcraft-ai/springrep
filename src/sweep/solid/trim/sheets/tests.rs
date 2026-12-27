use super::SheetMap;
use crate::{
    math::{Frame, Point3, Vec2, Vec3},
    primitive::block,
    sweep::solid::motion::Motion,
    topo::Brep,
};

#[test]
fn fit_keeps_the_cylinder_and_crosses_a_pole_outside_it() {
    use super::{ClosedForm, ExactSheet, Owner};
    use crate::{geom::Surface, primitive::cylinder, tol};

    // About x with unit advance per radian, the normal velocity on the
    // unit cylinder is cos(u) - v sin(u). Its root is cot(u).
    let body = cylinder(&Frame::WORLD, 1.0, 2.0, "drum").unwrap();
    let id = body
        .face_ids()
        .find(|&f| matches!(body.face(f).surface, Surface::Cylinder(_)))
        .unwrap();
    let sheet = ExactSheet {
        owner: Owner::Face(id),
        map: SheetMap::Graze {
            surface: body.face(id).surface.clone(),
            out: 1.0,
            form: ClosedForm::Linear { v: (0.0, 2.0) },
            still: None,
            over: None,
        },
        lo: Vec2::new(0.0, -1.0),
        hi: Vec2::new(1.0, 2.0),
        motion: Motion::Then(
            Box::new(Motion::Slide(Vec3::X)),
            Box::new(Motion::Turn {
                origin: Vec3::ZERO,
                axis: Vec3::X,
                from: 0.0,
                to: 1.0,
            }),
        ),
    };
    for v in [0.0, 0.5, 1.0, 2.0, 2.0 + tol::LINEAR * 0.5] {
        let q = Vec2::new(0.5, 1.0_f64.atan2(v));
        assert_eq!(sheet.fit_point(q).unwrap(), sheet.point(q).unwrap());
    }
    let middle = Vec3::new(1.0, 0.0, 1.0);
    assert!(sheet.fit_point(Vec2::ZERO).unwrap().dist(middle) <= f64::EPSILON);
    for u in [-tol::LINEAR, tol::LINEAR] {
        let q = Vec2::new(0.0, u);
        assert!(sheet.point(q).unwrap().z.abs() > 0.5 / tol::LINEAR);
        let p = sheet.fit_point(q).unwrap();
        // The sum has p+1 terms, each at most one. Allow one further
        // unit for the angular displacement and one for rounding and margin.
        let bound = (super::moving::fit::DEGREE + 3) as f64;
        assert!(p.dist(middle) < bound * tol::LINEAR);
        assert_eq!(p.z > middle.z, u > 0.0);
    }
}

/// The tumbling cube's motion, `trimmed_tumbling_cube`'s, turned `±deg` about x.
fn tumble(deg: f64) -> Motion {
    let (from, to) = (-deg.to_radians(), deg.to_radians());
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

fn cube() -> Brep {
    block(
        &Frame::WORLD.translated(Vec3::new(2.4, -0.6, 1.4)),
        Vec3::new(1.2, 1.2, 1.2),
        "cube",
    )
    .unwrap()
}

// Each grazing sheet's point is the body point carried to its instant, the body point's normal
// square to its velocity there; each edge's and each end's point is the body point carried.
#[test]
fn an_exact_sheet_carries_its_body_point_where_the_face_grazes() {
    let (body, motion) = (cube(), tumble(75.0));
    let sheets = crate::sweep::solid::moving::all_sheets(&body, &motion)
        .unwrap()
        .expect("the sheets are read");
    let mut kinds = [0; 3];
    for s in &sheets {
        kinds[match s.map {
            SheetMap::Graze { .. } => 0,
            SheetMap::Cap { .. } => 1,
            SheetMap::Edge { .. } => 2,
        }] += 1;
    }
    assert_eq!(kinds, [6, 12, 12]);
    for s in &sheets {
        for (i, j) in [(1, 1), (1, 3), (3, 2)] {
            let q = Vec2::new(
                s.lo.x + (s.hi.x - s.lo.x) * i as f64 / 4.0,
                s.lo.y + (s.hi.y - s.lo.y) * j as f64 / 4.0,
            );
            let (tau, b) = s.generator(q).unwrap();
            let p = s.point(q).unwrap();
            assert!(p.dist(motion.rate(tau).0.point(b)) <= 1e-12);
            if let SheetMap::Graze { surface, out, .. } = &s.map {
                let uv = s.face_uv(q).unwrap();
                let n = surface.normal(uv.x, uv.y) * *out;
                let w = motion.body_twist(tau).at(b);
                assert!(n.dot(w).abs() <= 1e-12 * w.norm().max(1.0), "{}", n.dot(w));
            }
        }
    }
}

// The bounds on the placement undone hold the derivatives the jets carry, at instants all along
// the tumble, for points about the cube.
#[test]
fn the_back_bounds_hold_the_derivatives_of_the_placement_undone() {
    use crate::numeric::jet::{Jet, Jet3};
    let motion = tumble(75.0);
    let b = motion.back_bounds().unwrap();
    for i in 0..=64 {
        let tau = i as f64 / 64.0;
        let pose = motion.pose_jet(Jet::var(0, tau)).unwrap();
        let tw = motion.body_twist_jet(Jet::var(0, tau)).unwrap();
        let (w, v) = (tw.0.d1(0), tw.1.d1(0));
        assert!(
            tw.0.value().norm() <= b.omega[0] && w.norm() <= b.omega[1],
            "{tau}"
        );
        assert!(tw.1.value().norm() <= b.v[0] && v.norm() <= b.v[1]);
        for p in [
            Point3::new(2.4, -0.6, 1.4),
            Point3::new(3.6, 0.6, 2.6),
            Point3::new(-1.0, 2.0, 0.5),
        ] {
            let y = pose.back_vector(Jet3::constant(p) - pose.t);
            for k in 1..=3u8 {
                let d = Vec3::new(y.x.d([k, 0, 0]), y.y.d([k, 0, 0]), y.z.d([k, 0, 0]));
                assert!(d.norm() <= b.of(k as usize, p.norm()), "{k} at {tau}");
                // And so do those along the point's own path, about instants beside it.
                for (m, h) in [(tau, 0.0), (tau - 0.03, 0.03), (tau + 0.2, 0.2), (0.5, 0.5)] {
                    let own = motion.back_path(p, m, h).unwrap()[k as usize - 1];
                    assert!(d.norm() <= own * (1.0 + 1e-12), "{k} at {tau} about {m}");
                }
            }
        }
    }
}
