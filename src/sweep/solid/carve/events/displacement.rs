struct Transfer {
    travel: [Iv; 2],
    volume_gap: f64,
}

impl Placement {
    // Conditional on the input section sandwich, compare cut and
    // retained sets within a cylindrical blank, at the same height.
    fn displacement(&self, band: &Band, heights: Iv, source: [f64; 2]) -> Option<Transfer> {
        let [rad, angle] = self.margins(band, source[0], source[1])?;
        if band.turns != self.winding {
            return None;
        }
        band.stationary_radii(self.radius, heights, rad, angle)?;
        let p = Iv::point;
        let radius = p(self.radius);
        let n = p(f64::from(self.winding));
        let b = p(band.b);
        let tip = p(band.base).add(p(band.across.hi));
        let small = tip.sub(p(rad));
        let large = tip.add(p(rad));
        let floor = b.sub(radius);
        let ymin = b.sub(large);
        let z = heights.sub(p(band.h));
        let d = small.sqr().sub(z.sqr()).sqrt()?;
        let ymax = b.sub(d);
        // At common z clip r to the smaller tip. This increases Y by
        // at most dy. Clip x to the shortened blank chord, bounding
        // its endpoint speed at the largest possible Y.
        let dy = p(rad).scale(2.).mul(large).div(d)?;
        let dx = dy.mul(ymax).div(radius.sqr().sub(ymax.sqr()).sqrt()?)?;
        let travel = dx.sqr().add(dy.sqr()).sqrt()?;
        let flank = p(angle).scale(2.);
        // Reducing r widens the unpadded interval on both sides.
        // Moving to the nearer admissible endpoint thus costs at
        // most twice the angular margin in addition to pose change.
        let spin = dx.div(p(band.rise))?.add(dy.div(floor)?).add(flank);
        // The actual point is (x,Y) rotated by the table angle.
        // Comparing the vectors before rotation already pays for
        // the change of atan2(Y,x); only the relative spin remains.
        let removed = travel.add(radius.mul(spin.div(n)?));
        // For retained material decrease rho by dy. At the same x
        // every feasible point of the wider cut there maps into the
        // narrower radial limit at the old rho. The remaining phase
        // change is bounded at this x; shift away from the reference
        // ray by that amount, stopping at the clear half pitch.
        let shift = dy.mul(radius).div(ymin)?;
        let m = band.flanks[0][1].abs().max(band.flanks[1][1].abs());
        let spin = floor.recip()?.add(p(m)).mul(shift).add(flank);
        let turn = shift.div(ymin)?.add(spin.div(n)?);
        let retained = dy.add(radius.mul(turn));
        // Compare the angular measures of the wider cut at rho and
        // the narrower cut at rho+dy. Up to the last dy of the rim
        // the same x is admissible: Y increases by at least dy and
        // at most shift. Each lift of the narrow cut is connected
        // (continuous intervals over the connected range of x).
        // Expanding both ends by turn therefore costs at most
        // 2*n*turn in angle. In the area integral, substituting
        // rho+dy only increases the radial weight on that narrow
        // cut. Charge the outermost strip at a full turn.
        let strip = p(TAU.next_up()).mul(radius).mul(dy);
        let phase = radius.sqr().sub(ymin.sqr()).mul(n).mul(turn);
        let gap = strip.add(phase).mul(p(heights.hi).sub(p(heights.lo)));
        (finite(removed) && finite(retained) && dy.hi < ymin.lo && finite(gap) && gap.hi >= 0.)
            .then_some(Transfer {
                travel: [removed, retained],
                volume_gap: gap.hi,
            })
    }
}

#[test]
fn both_sides_of_a_placed_cut_move_with_the_source_bounds() {
    let band = Band {
        turns: 15,
        b: 20.,
        h: 1.,
        along: Iv::new(-10., 10.),
        across: Iv::new(-1.25, 1.25),
        base: 5.,
        taper: 0.,
        rise: 1.,
        flanks: [[-1.1, 0.375], [1.1, -0.375]],
    };
    let n = f64::from(band.turns);
    let path = [[0., TAU], [0., -TAU / n]];
    let shifts = (0..band.turns)
        .map(|j| -TAU * f64::from(j) / n)
        .collect::<Vec<_>>();
    let placed = Placement::compare(16., path, &shifts).unwrap();
    let heights = Iv::new(-1.5, 3.5);
    let exact = placed.displacement(&band, heights, [0., 0.]).unwrap();
    let e = crate::tol::LINEAR;
    let padded = placed
        .displacement(&band, heights, [e, crate::tol::ANGULAR])
        .unwrap();
    // At shaft height, the two first-touch radii differ by 2e.
    // Each displacement bound must include that difference.
    for (small, large) in exact.travel.into_iter().zip(padded.travel) {
        assert!(small.hi < e && large.hi >= 2. * e);
    }
    // Between radii 15 and 16 the shaft reaches every height:
    // hypot(20-15,2.5) < 6.25. With angular padding alone each
    // of the n disjoint arcs widens by 4e/n between the bounds.
    let wider = placed.displacement(&band, heights, [0., e]).unwrap();
    let known = 4. * e * (16. * 16. - 15. * 15.) / 2. * 5.;
    assert!(exact.volume_gap < known && wider.volume_gap >= known);
    assert!(placed.displacement(&band, heights, [0., TAU]).is_none());
    let short = Placement::compare(16., path, &shifts[1..]).unwrap();
    assert!(short.displacement(&band, heights, [0., 0.]).is_none());
}
