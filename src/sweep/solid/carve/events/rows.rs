impl PlacedStock<'_> {
    // Propose two adjoining rows at fixed height, first along the
    // radial limit, then along the stationary flank to the rim.
    // The proposal is only a chart hint. Require a solved contact
    // and a change of occupancy at every placed image.
    fn flank_rows(
        &self,
        z: f64,
        right: bool,
        sites: &[f64],
    ) -> Option<[Vec<Vec<crate::math::Vec3>>; 2]> {
        if sites.first() != Some(&0.)
            || sites.last() != Some(&1.)
            || !sites.windows(2).all(|w| w[0] < w[1])
            || sites.len().checked_mul(self.shifts.len())? > super::super::MOST
            || !(self.heights.lo <= z && z <= self.heights.hi)
        {
            return None;
        }
        let at = self.flank_chart(z, right)?;
        let band = &self.band;
        let mut rows = [Vec::new(), Vec::new()];
        let mut last = 0.;
        for (branch, row) in rows.iter_mut().enumerate() {
            let radial = branch == 0;
            for &s in sites {
                let (x, y) = at(s)[branch];
                let rho = x.hypot(y);
                if !(band.along.lo < x && x < band.along.hi && rho.is_finite()) {
                    return None;
                }
                if !radial && s == 0. {
                    if rho != last {
                        return None;
                    }
                } else if rho <= last {
                    return None;
                }
                last = rho;
                let site = if radial && s == 0. {
                    Site::Tip(TipEvent::Tangent)
                } else if (radial && s == 1.) || (!radial && s == 0.) {
                    Site::Tip(TipEvent::Switch)
                } else {
                    Site::Regular {
                        alpha: y.atan2(x),
                        radial,
                    }
                };
                row.push(self.contact_row(rho, z, right, site)?);
            }
        }
        (Iv::point(last).sub(Iv::point(self.radius)).mag() <= crate::tol::LINEAR / 10.)
            .then_some(rows)
    }

    fn flank_chart(&self, z: f64, right: bool) -> Option<impl Fn(f64) -> [(f64, f64); 2]> {
        let band = &self.band;
        let h = z - band.h;
        let tip = band.base + band.across.hi;
        let depth = (tip * tip - h * h).sqrt();
        let [[a, b], [u, v]] = self.path;
        let ratio = (v - u) / (b - a);
        let slope = band.flanks[usize::from(!right)][1];
        // At d=b-Y, the phase derivative along a circle vanishes
        // when x*(h/r² + slope*d/r) = Y/rise + 1/ratio.
        let stationary = move |d: f64| {
            let r = d.hypot(h);
            let y = band.b - d;
            let x = (y / band.rise + 1. / ratio) / (h / (r * r) + slope * d / r);
            (x, y)
        };
        let (join, y) = stationary(depth);
        let (mut lo, mut hi) = (band.b - self.radius, depth);
        if !(0. < lo && lo < hi && join.hypot(y) < self.radius) {
            return None;
        }
        for _ in 0..f64::MANTISSA_DIGITS {
            let mid = (lo + hi) * 0.5;
            let (x, y) = stationary(mid);
            if x.hypot(y) > self.radius {
                lo = mid
            } else {
                hi = mid
            }
        }
        Some(move |s| [(join * s, y), stationary(depth + s * (hi - depth))])
    }
}
