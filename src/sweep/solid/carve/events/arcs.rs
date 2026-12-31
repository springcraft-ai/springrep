// Material on a circular section of the disk. Retain all gaps
// between witnessed cuts, including those at finite motion ends.
struct Arcs {
    removed: Vec<Iv>,
    possible: Vec<Iv>,
}

#[derive(Clone, Copy)]
enum Crossing {
    FirstTouch,
    Angular { right: bool },
}

impl PlacedStock<'_> {
    // Bound a change of cutter occupancy within LINEAR of every
    // placed image of this contact. Keep the union of all finite turns
    // on one real interval so a different placement can bury it.
    // This brackets a crossing; it does not count the roots inside.
    fn exposed(&self, rho: f64, z: f64, angle: Iv, crossing: Crossing) -> Option<()> {
        let p = Iv::point;
        if !finite(angle) || !rho.is_finite() || rho <= 0. || !z.is_finite() {
            return None;
        }
        let r = rho.min(self.radius);
        let h = z.clamp(self.heights.lo, self.heights.hi);
        let room = p(crate::tol::LINEAR)
            .sub(p(p(rho).sub(p(r)).mag()))
            .sub(p(p(z).sub(p(h)).mag()))
            .lo;
        if room <= 0. {
            return None;
        }
        let mut bounds = p(*self.shifts.first()?);
        for &shift in self.shifts {
            bounds = bounds.hull(p(shift));
        }
        let delta = p(room).div(p(r))?.lo;
        let window = angle.add(bounds).spread(delta).spread(delta);
        let probe = |a: Iv, arcs: &Arcs, inside: bool| {
            self.shifts.iter().all(|&shift| {
                let image = a.add(p(shift));
                window.holds_inside(image)
                    && if inside {
                        arcs.removed.iter().any(|arc| arc.holds_inside(image))
                    } else {
                        arcs.possible.iter().all(|arc| arc.meet(image).is_none())
                    }
            })
        };
        let hit = match crossing {
            Crossing::FirstTouch => {
                let low = p(r).sub(p(room)).hi;
                let high = p(r).add(p(room)).lo;
                low < r
                    && high > r
                    && probe(angle, &self.arcs(low, h, window)?, false)
                    && probe(angle, &self.arcs(high, h, window)?, true)
            }
            Crossing::Angular { right } => {
                let arcs = self.arcs(r, h, window)?;
                let step = p(if right { delta } else { -delta });
                probe(angle.sub(step), &arcs, true) && probe(angle.add(step), &arcs, false)
            }
        };
        hit.then_some(())
    }
}

impl Arcs {
    // Bracket both ends of every cut, in increasing azimuth. The
    // window must start and end in clear material. Each possible
    // component must contain exactly one witnessed component with
    // positive length. This confines all remaining uncertainty to
    // the returned strips; it does not count roots within a strip.
    fn fronts(&self, rho: f64, window: Iv) -> Option<Vec<[Iv; 2]>> {
        if !rho.is_finite()
            || rho <= 0.
            || !finite(window)
            || window.lo >= window.hi
            || self.possible.len() != self.removed.len()
        {
            return None;
        }
        let mut last = window.lo;
        self.possible
            .iter()
            .zip(&self.removed)
            .map(|(&outer, &inner)| {
                if !finite(outer)
                    || !finite(inner)
                    || outer.lo <= last
                    || outer.hi >= window.hi
                    || inner.lo >= inner.hi
                    || !encloses(outer, inner)
                {
                    return None;
                }
                last = outer.hi;
                let ends = [Iv::new(outer.lo, inner.lo), Iv::new(inner.hi, outer.hi)];
                // Arc length bounds every chord distance in the strip.
                ends.iter()
                    .all(|e| {
                        Iv::point(e.hi).sub(Iv::point(e.lo)).scale(rho).hi <= crate::tol::LINEAR
                    })
                    .then_some(ends)
            })
            .collect()
    }
}

impl PlacedStock<'_> {
    fn arcs(&self, rho: f64, z: f64, window: Iv) -> Option<Arcs> {
        self.section_arcs(
            rho,
            z,
            window,
            [&self.inner, &self.outer],
            crate::tol::LINEAR / 10.,
        )
    }

    fn section_arcs(
        &self,
        rho: f64,
        z: f64,
        window: Iv,
        [inner, outer]: [&Band; 2],
        precision: f64,
    ) -> Option<Arcs> {
        if !(rho > 0.
            && rho <= self.radius
            && z >= self.heights.lo
            && z <= self.heights.hi
            && finite(window)
            && window.lo < window.hi)
        {
            return None;
        }
        Arcs::placed(
            rho,
            z,
            window,
            [inner, outer],
            precision,
            self.path,
            self.shifts,
        )
    }
}

impl Arcs {
    fn placed(
        rho: f64,
        z: f64,
        window: Iv,
        [inner, outer]: [&Band; 2],
        precision: f64,
        path: [[f64; 2]; 2],
        shifts: &[f64],
    ) -> Option<Self> {
        if shifts.is_empty() || !finite(window) || window.lo >= window.hi {
            return None;
        }
        let p = Iv::point;
        let period = Iv::new(TAU.next_down(), TAU.next_up());
        let mut budget = super::super::MOST;
        let mut place = |spans: Vec<Iv>, inner: bool| -> Option<Vec<Iv>> {
            let mut result = Vec::new();
            for arc in spans {
                for &shift in shifts {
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
        let project = |band: &Band| band.projected(rho, z, path, precision, super::super::MOST);
        let possible = place(project(outer)?.outside_bound, false)?;
        let removed = place(project(inner)?.inside, true)?;
        if !removed
            .iter()
            .all(|&cut| possible.iter().any(|&arc| encloses(arc, cut)))
        {
            return None;
        }
        Some(Arcs { removed, possible })
    }
}

impl PlacedStock<'_> {
    // At the same table azimuth and time, changes in shaft x are
    // bounded by the change in disk radius. In the shaft cross
    // section the displacement is at most the meridian box reach.
    // The entire segment stays at least b-rho.hi from the shaft.
    // Integrate the angular gradient along it and pay separately
    // for axial advance and the slope of either flank.
    fn cell_arcs(&self, rho: Iv, z: Iv, window: Iv) -> Option<Arcs> {
        let p = Iv::point;
        if ![rho, z, window].into_iter().all(finite)
            || rho.lo < 0.
            || rho.hi > self.radius
            || !encloses(self.heights, z)
            || window.lo >= window.hi
            || self.outer.taper != 0.
        {
            return None;
        }
        let floor = p(self.outer.b).sub(p(rho.hi));
        if floor.lo <= 0. {
            return None;
        }
        let dz = z.sub(p(self.outer.h));
        if floor.sqr().add(dz.sqr()).lo > p(self.outer.base).add(self.outer.across).sqr().hi {
            return Some(Arcs {
                removed: Vec::new(),
                possible: Vec::new(),
            });
        }
        let (r, h) = (rho.mid(), z.mid());
        let dx = p(rho.sub(p(r)).mag());
        let reach = dx.sqr().add(z.sub(p(h)).sqr()).sqrt()?;
        let envelope = |band: &Band, outside: bool| band.cell_bound(dx, reach, floor, outside);
        let inner = envelope(&self.inner, false)?;
        let outer = envelope(&self.outer, true)?;
        self.section_arcs(
            r,
            h,
            window,
            [&inner, &outer],
            reach.hi.max(crate::tol::LINEAR / 10.),
        )
    }
}

impl Band {
    // At fixed table angle the axial displacement is bounded by
    // dx. Taper contributes to the change of radial offset but
    // does not change the polar angle around the shaft.
    fn cell_bound(&self, dx: Iv, reach: Iv, floor: Iv, outside: bool) -> Option<Self> {
        let band = self;
        let p = Iv::point;
        let offset = if self.taper == 0. {
            reach
        } else {
            reach.add(dx.scale(self.taper.abs()))
        };
        let m = band.flanks[0][1].abs().max(band.flanks[1][1].abs());
        let phase = dx
            .div(p(band.rise))?
            .add(reach.mul(floor.recip()?.add(p(m))));
        let phase = if self.taper == 0. {
            phase
        } else {
            phase.add(dx.scale(self.taper.abs()).scale(m))
        };
        let mut padded = band.offset([offset.hi, phase.hi], outside)?;
        padded.along = if outside {
            band.along.spread(dx.hi)
        } else {
            Iv {
                lo: p(band.along.lo).add(dx).hi,
                hi: p(band.along.hi).sub(dx).lo,
            }
        };
        finite(padded.along).then_some(padded)
    }
}

impl PlacedStock<'_> {
    // The angular intervals give lower and upper bounds on the
    // removed fraction throughout the meridian rectangle. Integrate
    // rho d(rho) dz exactly and enclose the uncertain end of a turn.
    fn retained_volume(&self, rho: Iv, z: Iv) -> Option<Iv> {
        let p = Iv::point;
        let period = Iv::new(TAU.next_down(), TAU.next_up());
        let arcs = self.cell_arcs(rho, z, Iv::new(0., period.hi))?;
        let angle = arcs.retained_angle(period);
        let volume = p(rho.hi)
            .sqr()
            .sub(p(rho.lo).sqr())
            .scale(0.5)
            .mul(p(z.hi).sub(p(z.lo)))
            .mul(angle);
        finite(volume).then_some(volume)
    }
}

impl Arcs {
    fn retained_angle(&self, period: Iv) -> Iv {
        let p = Iv::point;
        let length = |spans: &[Iv], end: f64| {
            spans.iter().fold(Iv::ZERO, |sum, a| {
                sum.add(p(a.hi.min(end)).sub(p(a.lo.min(end))))
            })
        };
        let mut angle = period.sub(Iv {
            lo: length(&self.removed, period.lo).lo,
            hi: length(&self.possible, period.hi).hi,
        });
        angle.lo = angle.lo.max(0.);
        angle
    }
}
