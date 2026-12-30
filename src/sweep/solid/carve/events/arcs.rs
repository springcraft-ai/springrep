// Material on a circular section of the disk. Retain all gaps
// between witnessed cuts, including those at finite motion ends.
struct Arcs {
    removed: Vec<Iv>,
    possible: Vec<Iv>,
}

impl PlacedStock<'_> {
    fn arcs(&self, rho: f64, z: f64, window: Iv) -> Option<Arcs> {
        let p = Iv::point;
        if !(rho > 0.
            && rho <= self.radius
            && z >= self.heights.lo
            && z <= self.heights.hi
            && finite(window)
            && window.lo < window.hi)
        {
            return None;
        }
        let period = Iv::new(TAU.next_down(), TAU.next_up());
        let mut budget = super::super::MOST;
        let mut place = |spans: Vec<Iv>, inner: bool| -> Option<Vec<Iv>> {
            let mut result = Vec::new();
            for arc in spans {
                for &shift in self.shifts {
                    let turns = window.sub(arc).sub(p(shift)).div(period)?;
                    if !finite(turns) || turns.mag() >= 2_f64.powi(f64::MANTISSA_DIGITS as i32) {
                        return None;
                    }
                    for k in turns.lo.ceil() as i64..=turns.hi.floor() as i64 {
                        budget = budget.checked_sub(1)?;
                        let delta = p(shift).add(period.scale(k as f64));
                        // For a witness, round *into* the translated arc.
                        // An interval narrower than the shift uncertainty
                        // can lose its witness but remains possible.
                        let span = if inner {
                            Iv {
                                lo: p(arc.lo).add(delta).hi,
                                hi: p(arc.hi).add(delta).lo,
                            }
                        } else {
                            arc.add(delta)
                        };
                        if !span.lo.is_finite() || !span.hi.is_finite() {
                            return None;
                        }
                        if span.lo <= span.hi
                            && let Some(part) = window.meet(span)
                        {
                            insert(&mut result, part);
                        }
                    }
                }
            }
            Some(result)
        };
        let project = |band: &Band| {
            band.projected(
                rho,
                z,
                self.path,
                crate::tol::LINEAR / 10.,
                super::super::MOST,
            )
        };
        let possible = place(project(&self.outer)?.outside_bound, false)?;
        let removed = place(project(&self.inner)?.inside, true)?;
        if !removed
            .iter()
            .all(|&cut| possible.iter().any(|&arc| encloses(arc, cut)))
        {
            return None;
        }
        Some(Arcs { removed, possible })
    }
}
