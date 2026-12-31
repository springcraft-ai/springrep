// Sample both directions between interpolation sites. This selects
// candidates only; it does not bound the error between probes.
fn fit_contacts<const N: usize, R: AsRef<[crate::math::Vec3]>>(
    count: usize,
    copies: usize,
    map: impl Fn(f64, f64) -> Option<R>,
) -> Option<([usize; 2], Vec<crate::geom::NurbsSurface>)> {
    let total = count.checked_mul(copies)?;
    if total == 0 {
        return None;
    }
    let mut spans = [1usize; 2];
    let limit = crate::tol::LINEAR / 100.;
    loop {
        let grid = super::grid::Grid::<N>::new(spans)?;
        let (x, y) = grid.sites();
        let size = x.len().checked_mul(y.len())?;
        if size.checked_mul(total)? > super::super::MOST {
            return None;
        }
        let mut samples: Vec<_> = (0..count).map(|_| Vec::with_capacity(size)).collect();
        for &s in x {
            for &t in y {
                let row = map(s, t)?;
                if row.as_ref().len() != count {
                    return None;
                }
                for (points, &q) in samples.iter_mut().zip(row.as_ref()) {
                    points.push(q);
                }
            }
        }
        let surfaces = samples
            .iter()
            .map(|points| grid.interpolate(points, limit))
            .collect::<Option<Vec<_>>>()?;
        let mut worst = [0_f64; 2];
        for (dir, other) in [y, x].into_iter().enumerate() {
            let n = spans[dir] * (N - 1);
            for i in 0..n {
                let q = (i as f64 + 0.5) / n as f64;
                for &r in other {
                    let (s, t) = if dir == 0 { (q, r) } else { (r, q) };
                    let row = map(s, t)?;
                    if row.as_ref().len() != count {
                        return None;
                    }
                    for (surface, &point) in surfaces.iter().zip(row.as_ref()) {
                        let error = surface.eval(s, t).dist(point);
                        if !error.is_finite() {
                            return None;
                        }
                        worst[dir] = worst[dir].max(error);
                    }
                }
            }
        }
        if worst[0] + worst[1] <= limit {
            return Some((spans, surfaces));
        }
        spans[usize::from(worst[1] > worst[0])] *= 2;
    }
}

#[test]
fn a_missing_contact_between_sites_rejects_the_fit() {
    use crate::math::Vec3;
    let row = |u, v| Some([Vec3::new(u, v, 0.), Vec3::new(u, v, 1.)]);
    let (spans, fits) = fit_contacts::<2, _>(2, 1, row).unwrap();
    assert_eq!(spans, [1, 1]);
    assert_eq!(fits.len(), 2);
    for axis in [0, 1] {
        let missing = |u, v| {
            let mut points = row(u, v)?.to_vec();
            if [u, v][axis] == 0.5 {
                points.pop();
            }
            Some(points)
        };
        assert!(fit_contacts::<2, _>(2, 1, missing).is_none());
    }
}

impl PlacedStock<'_> {
    // A smooth continuation of the unplaced flank suggests spacing.
    // It never determines the owner of a site or supplies a fitted
    // point. At the Greville sites of one direction, estimate error
    // along the other, sampling degree-many subinterval midpoints
    // per span. Refine the direction with the larger discrepancy.
    fn spacing<const N: usize>(&self) -> Option<[usize; 2]> {
        use crate::math::Vec3;
        let [[a, b], [u, v]] = self.path;
        let ratio = (v - u) / (b - a);
        let band = &self.band;
        let map = |s, t| {
            let z = self.heights.lo + (self.heights.hi - self.heights.lo) * t;
            let h = z - band.h;
            let mut points = [Vec3::ZERO; 4];
            for (side, [offset, slope]) in band.flanks.into_iter().enumerate() {
                let chart = self.flank_chart(z, side == 0)?;
                for (branch, (x, y)) in chart(s).into_iter().enumerate() {
                    let d = band.b - y;
                    let spin = TAU / 2. - h.atan2(d) - x / band.rise
                        + offset
                        + slope * (d.hypot(h) - band.base);
                    let angle = y.atan2(x) + u + ratio * (spin - a);
                    let rho = x.hypot(y);
                    points[2 * side + branch] = Vec3::new(rho * angle.cos(), rho * angle.sin(), z);
                }
            }
            Some(points)
        };
        Some(fit_contacts::<N, _>(4, self.shifts.len(), map)?.0)
    }

    // Interpolation candidates only. In each sector store first
    // the lower then the upper azimuth, radial before stationary.
    // The contacts check the sites, not the intervening rectangles.
    fn flanks<const N: usize>(
        &self,
        spans: [usize; 2],
    ) -> Option<Vec<[crate::geom::NurbsSurface; 4]>> {
        use crate::math::Vec3;
        let grid = super::grid::Grid::<N>::new(spans)?;
        let (u, v) = grid.sites();
        let size = u.len().checked_mul(v.len())?;
        let count = self.shifts.len().checked_mul(4)?;
        if size.checked_mul(count)? > super::super::MOST {
            return None;
        }
        let mut samples = vec![vec![Vec3::ZERO; size]; count];
        for (side, right) in [false, true].into_iter().enumerate() {
            for (j, &t) in v.iter().enumerate() {
                let z = self.heights.lo + (self.heights.hi - self.heights.lo) * t;
                let rows = self.flank_rows(z, right, u)?;
                if rows[0].last() != rows[1].first() {
                    return None;
                }
                for (branch, row) in rows.into_iter().enumerate() {
                    if row.len() != u.len() {
                        return None;
                    }
                    for (i, points) in row.into_iter().enumerate() {
                        if points.len() != self.shifts.len() {
                            return None;
                        }
                        for (sector, point) in points.into_iter().enumerate() {
                            samples[4 * sector + 2 * side + branch][i * v.len() + j] = point;
                        }
                    }
                }
            }
        }
        samples
            .as_chunks::<4>()
            .0
            .iter()
            .map(|sector| {
                let fit = |i: usize| grid.interpolate(&sector[i], crate::tol::LINEAR / 100.);
                Some([fit(0)?, fit(1)?, fit(2)?, fit(3)?])
            })
            .collect()
    }
}
