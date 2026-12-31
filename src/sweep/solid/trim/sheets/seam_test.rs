#[test]
fn a_tube_seam_checks_the_normals_between_its_ends() {
    let (points, weights, knots) = crate::sweep::solid::funnel::tests::circle9();
    let make = |crease: f64| {
        let mut ctrl = Vec::new();
        for z in [0., 0.5, 1.] {
            for (j, (x, y)) in points.into_iter().enumerate() {
                let dx = if z == 0.5 && j == 1 { crease } else { 0. };
                ctrl.push(Point3::new(x + dx, y, z));
            }
        }
        NurbsSurface::new(
            (2, 2),
            (vec![0., 0., 0., 1., 1., 1.], knots.clone()),
            (3, 9),
            ctrl,
            Some(weights.repeat(3)),
        )
        .unwrap()
    };
    assert!(tube(&make(0.), 0., 1.));
    assert!(!tube(&make(0.5), 0., 1.));
}

#[test]
fn continuation_starts_on_the_last_span_when_a_trim_rounds_past_it() {
    // Extrude a parabolic arc (v, v²) along z. Under (1,1,0)
    // the normal rate vanishes at v=1/2 for every height.
    let knots = vec![0., 0., 0., 1., 1., 1.];
    let ctrl = [0., 0.5, 1.]
        .into_iter()
        .flat_map(|z| {
            [
                Point3::new(0., 0., z),
                Point3::new(0.5, 0., z),
                Point3::new(1., 1., z),
            ]
        })
        .collect();
    let surface = Surface::Nurbs(Box::new(
        NurbsSurface::new((2, 2), (knots.clone(), knots), (3, 3), ctrl, None).unwrap(),
    ));
    let d = Vec3::X + Vec3::Y;
    let rising = surface.normal(0., 0.).dot(d) < 0.;
    let parts = Boxes::parted(
        1,
        rising,
        (vec![([0.; 3], [1.; 3])], vec![]),
        ([-f64::EPSILON, 0., 0.], [1f64.next_up(), 1., 1.]),
        (false, [1.; 3]),
        [[None; 2]; 2],
        None,
    );
    for u in [-tol::LINEAR, 0., 1., 1. + tol::LINEAR] {
        let jet = parts[0]
            .jet(&surface, &Motion::Slide(d), Vec2::new(0., u))
            .unwrap();
        assert_eq!(jet[0].value(), u);
        assert!((jet[1].value() - 0.5).abs() < tol::ANGULAR);
    }
}

#[test]
fn a_clamped_seam_needs_agreement_along_the_whole_row() {
    let (points, weights, knots) = crate::sweep::solid::funnel::tests::circle9();
    let mut ctrl = vec![];
    let mut w = vec![];
    for ((x, y), weight) in points.into_iter().zip(weights) {
        for z in [0., 1.] {
            ctrl.push(Point3::new(x, y, z));
            w.push(weight);
        }
    }
    let closed = |points: Vec<Point3>, weights: Vec<f64>| {
        let s = NurbsSurface::new(
            (2, 1),
            (knots.clone(), vec![0., 0., 1., 1.]),
            (9, 2),
            points,
            Some(weights),
        )
        .unwrap();
        closed_rows(&s, 0., 1.)
    };
    assert!(closed(ctrl.clone(), w.clone()));
    for i in [2, 3, 15, 17] {
        let mut changed = ctrl.clone();
        changed[i].x = changed[i].x.next_up();
        assert!(!closed(changed, w.clone()));
    }
    let mut reversed = ctrl.clone();
    reversed[14..16].copy_from_slice(&ctrl[2..4]);
    assert!(!closed(reversed, w.clone()));
    w[3] = w[3].next_up();
    assert!(!closed(ctrl, w));
}

#[test]
fn grazing_boxes_meet_across_a_periodic_cut_only_over_shared_coordinates() {
    use std::f64::consts::TAU;
    let lo = -1.;
    let hi = lo + TAU;
    let ends = ([lo, 0., 0.], [hi, 1., 1.]);
    let spans = vec![
        ([lo, 0., 0.], [lo + 0.5, 0.5, 0.25]),
        ([hi - 0.5, 0.25, 0.125], [hi, 0.75, 0.5]),
        ([hi - 0.5, 0., 0.75], [hi, 0.5, 1.]),
        ([lo, 0.875, 0.], [lo + 0.5, 1., 0.25]),
    ];
    let neighbors = vec![
        ([lo + 0.5, 0., 0.], [lo + 1., 0.25, 0.25]),
        ([hi - 1., 0.5, 0.25], [hi - 0.5, 0.75, 0.5]),
    ];
    let parts = |turn| {
        Boxes::parted(
            2,
            true,
            (spans.clone(), neighbors.clone()),
            ends,
            (true, [1.; 3]),
            [[None; 2]; 2],
            turn,
        )
    };
    assert_eq!(parts(None).len(), 4);
    let round = parts(Some(Seam::Periodic(TAU)));
    assert_eq!(round.len(), 3);
    let pair = round.iter().find(|b| b.own == 2).unwrap();
    assert!(pair.boxes.contains(&spans[0]) && pair.boxes.contains(&spans[1]));
    assert_eq!(&pair.boxes[pair.own..], &neighbors);
    let swap = |[x, y, t]: [f64; 3]| [y, x, t];
    let tube = Boxes::parted(
        1,
        true,
        (
            spans.iter().map(|&(a, b)| (swap(a), swap(b))).collect(),
            vec![],
        ),
        (swap(ends.0), swap(ends.1)),
        (false, [1.; 3]),
        [[None; 2]; 2],
        Some(Seam::Tube),
    );
    assert_eq!(tube.len(), 3);
    let pair = tube.iter().find(|b| b.own == 2).unwrap();
    for &(a, b) in &spans[..2] {
        assert!(pair.boxes.contains(&(swap(a), swap(b))));
    }
    for along in 0..3 {
        let b = Boxes::branch(along, true, spans.clone(), ends, [1.; 3], Some(TAU)).unwrap();
        for i in -3..=3 {
            let u = lo + 0.25 + i as f64 * TAU;
            let at = |x| b.place(Vec2::new(x, 0.25), 0.125);
            assert!((b.home(at(u)) - at(lo + 0.25)).norm() <= tol::ANGULAR);
            if along == 0 {
                let lifted = b.lifted(Jet::var(1, u));
                assert!((lifted.value() - (lo + 0.25)).abs() <= tol::ANGULAR);
                assert_eq!(lifted.grad()[1], 1.);
            }
        }
    }
}
