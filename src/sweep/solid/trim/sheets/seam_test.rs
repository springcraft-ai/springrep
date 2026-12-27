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
    let round = parts(Some(TAU));
    assert_eq!(round.len(), 3);
    let pair = round.iter().find(|b| b.own == 2).unwrap();
    assert!(pair.boxes.contains(&spans[0]) && pair.boxes.contains(&spans[1]));
    assert_eq!(&pair.boxes[pair.own..], &neighbors);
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
