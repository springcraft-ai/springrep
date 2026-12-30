#[test]
fn a_clipped_flank_reaches_its_extreme_on_the_time_boundary() {
    use crate::tol;
    let band = Band {
        turns: 0,
        b: 6.,
        h: 0.,
        along: Iv::new(-0.5, 0.5),
        across: Iv::new(-0.5, 0.5),
        base: 2.,
        taper: 0.,
        rise: 1.,
        flanks: [[-0.125, 0.], [0.125, 0.]],
    };
    // At x=0 the shaft window is [pi-1/8, pi+1/8].
    // Both projected flanks have derivative 1-Y/2 < 0,
    // whereas the two time boundaries have derivative one.
    let a = TAU / 2. - 0.125;
    let b = TAU / 2. + 0.125;
    for path in [[[a, b], [0., -0.125]], [[b, a], [-0.125, 0.]]] {
        let arcs = band
            .projected(4., 0., path, tol::LINEAR / 10., super::super::MOST)
            .unwrap();
        let [inner] = arcs.inside[..] else { panic!() };
        let [outer] = arcs.outside_bound[..] else {
            panic!()
        };
        for right in [false, true] {
            let target = if right {
                Iv::new(inner.hi, outer.hi)
            } else {
                Iv::new(outer.lo, inner.lo)
            };
            let candidates = arcs
                .ends
                .iter()
                .filter(|e| e.right == right && e.range.meet(target).is_some())
                .collect::<Vec<_>>();
            let (alpha, spin, image, _) = band.contact_root(4., 0., path, &candidates).unwrap();
            assert_eq!(spin, Iv::point(if right { a } else { b }));
            assert!(image.meet(target).is_some());
            assert!((alpha.mid() - TAU / 4.).abs() < tol::ANGULAR);
        }
    }
}
