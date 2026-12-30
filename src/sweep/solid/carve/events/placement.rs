// Compare explicitly placed finite turns with a continuous winding.
// The latter is only a comparison: keep both actual endpoint pairs
// and the original placements for the contact and exposure queries.
struct Placement {
    winding: i32,
    radius: f64,
    travel: f64,
    spin: f64,
}

impl Placement {
    // The projection of the entire placed tool misses a coaxial
    // cylinder when its nearest possible Y lies outside. This test
    // applies even where the angular chart has no azimuth.
    fn misses_core(&self, band: &Band, radius: Iv) -> bool {
        let outer = Iv::point(band.base)
            .add(band.across)
            .add(band.along.scale(band.taper));
        let near = Iv::point(band.b.abs()).sub(outer);
        [radius, band.along, band.across, outer, near]
            .into_iter()
            .all(finite)
            && radius.hi >= 0.
            && radius.hi <= self.radius
            && radius.hi < near.lo
    }

    fn compare(radius: f64, path: [[f64; 2]; 2], shifts: &[f64]) -> Option<Self> {
        let [[a, b], [u, v]] = path;
        let winding = i32::try_from(shifts.len()).ok()?;
        if winding == 0
            || !(radius > 0. && radius.is_finite() && a < b && v < u)
            || !path.iter().flatten().chain(shifts).all(|x| x.is_finite())
        {
            return None;
        }
        let p = Iv::point;
        let tau = Iv::new(TAU.next_down(), TAU.next_up());
        let pitch = tau.div(p(f64::from(winding)))?;
        // Compare at the same fraction of each turn. The errors
        // are affine, so the endpoints bound the whole interval.
        // The first shaft and table angles set the reference frame.
        let spin = p(b).sub(p(a)).sub(tau);
        let step = p(v).sub(p(u)).add(pitch);
        let mut travel = 0_f64;
        for (j, &shift) in (0..winding).zip(shifts) {
            let delta = p(shift).sub(p(shifts[0])).add(pitch.scale(f64::from(j)));
            let angle = delta.hull(delta.add(step));
            let arc = angle.scale(radius);
            if !finite(arc) {
                return None;
            }
            travel = travel.max(arc.mag());
        }
        finite(spin).then_some(Self {
            winding,
            radius,
            travel,
            spin: spin.mag(),
        })
    }

    // Given a fixed-x section comparison on the entire active strip,
    // transport its radial and angular margins through the two turns.
    // A displacement L in the table plane changes x and r by at most L
    // and the lifted angle by at most L / min(r) along the chord.
    fn margins(&self, band: &Band, radial: f64, phase: f64) -> Option<[f64; 2]> {
        let radius = self.radius;
        if !(band.taper == 0.
            && band.rise > 0.
            && radial >= 0.
            && phase >= 0.
            && radius > 0.
            && finite(band.along)
            && finite(band.across))
            || ![band.rise, band.base, band.b, radius, radial, phase]
                .into_iter()
                .all(f64::is_finite)
            || !band.flanks.iter().flatten().all(|x| x.is_finite())
        {
            return None;
        }
        let p = Iv::point;
        let l = p(self.travel);
        let dr = p(radial).add(l);
        let floor = p(band.b).sub(p(radius)).sub(l);
        let ymin = p(band.b).sub(p(band.base)).sub(p(band.across.hi)).sub(dr);
        if floor.lo <= 0.
            || ymin.lo <= 0.
            || floor.lo <= p(band.base).add(p(band.across.lo)).add(p(radial)).hi
        {
            return None;
        }
        let x = p(radius).sqr().sub(p(ymin.lo).sqr()).sqrt()?.add(l);
        if !finite(x) || !band.along.holds_inside(Iv::new(-x.hi, x.hi)) {
            return None;
        }
        let m = band.flanks[0][1].abs().max(band.flanks[1][1].abs());
        let change = floor.recip()?.add(p(band.rise).recip()?).add(p(m));
        let dw = p(phase).add(l.mul(change)).add(p(self.spin));
        (finite(dr) && finite(dw)).then_some([dr.hi, dw.hi])
    }
}

#[test]
fn endpoints_bound_the_drift_of_each_placed_turn() {
    let n = 12;
    let pitch = TAU / f64::from(n);
    let path = [[0., TAU], [1., 1. - pitch]];
    let mut shifts = (0..n)
        .map(|j| 0.5 - f64::from(j) * pitch)
        .collect::<Vec<_>>();
    let band = Band {
        turns: 0,
        b: 20.,
        h: 0.,
        base: 5.,
        taper: 0.,
        rise: 2.,
        along: Iv::new(-12., 12.),
        across: Iv::new(-2., 2.),
        flanks: [[-1., 0.25], [1., -0.25]],
    };
    let compare = |path, shifts: &[f64]| Placement::compare(16., path, shifts).unwrap();
    let exact = compare(path, &shifts);
    assert_eq!(exact.winding, n);
    assert!(exact.misses_core(&band, Iv::point(0.)));
    assert!(exact.misses_core(&band, Iv::new(0., 12.)));
    assert!(!exact.misses_core(&band, Iv::new(0., 13.)));
    let [r, w] = exact.margins(&band, 0., 0.).unwrap();
    assert!(r < crate::tol::LINEAR && w < crate::tol::ANGULAR);
    let mut late = path;
    late[1][1] += crate::tol::LINEAR;
    let moved = compare(late, &shifts);
    assert!(moved.travel > crate::tol::LINEAR);
    assert!(moved.margins(&band, 0., 0.).unwrap()[1] > crate::tol::ANGULAR);
    shifts.swap(1, 2);
    assert!(compare(path, &shifts).margins(&band, 0., 0.).is_none());
    assert!(Placement::compare(16., path, &[]).is_none());
    shifts[1] = f64::NAN;
    assert!(Placement::compare(16., path, &shifts).is_none());
}
