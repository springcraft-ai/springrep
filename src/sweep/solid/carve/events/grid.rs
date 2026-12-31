//! Interpolate a rectangular patch of contact positions. The solve
//! checks interpolation only. Enclosing the wall between these sites
//! and proving exposure are separate steps.
use crate::{
    geom::{NurbsSurface, basis_derivatives},
    math::Vec3,
    numeric::BandLu,
};

struct Axis {
    knots: Vec<f64>,
    sites: Vec<f64>,
    lu: BandLu,
}

impl Axis {
    // Clamped uniform knots, collocated at Greville abscissae.
    // Use the order N for the active basis row in both directions.
    fn new<const N: usize>(spans: usize) -> Option<Self> {
        let degree = N - 1;
        let count = spans + degree;
        let knots: Vec<_> = (0..count + N)
            .map(|i| i.saturating_sub(degree).min(spans) as f64 / spans as f64)
            .collect();
        let sites: Vec<_> = (0..count)
            .map(|i| knots[i + 1..i + N].iter().sum::<f64>() / degree as f64)
            .collect();
        let rows: Vec<_> = sites
            .iter()
            .map(|&t| {
                let i = knots.partition_point(|&k| k <= t).min(count) - 1;
                let values = basis_derivatives::<N>(degree, &knots, i, t, 0);
                (i - degree, values[0].to_vec())
            })
            .collect();
        Some(Self {
            knots,
            sites,
            lu: BandLu::factor(&rows).ok()?,
        })
    }
}

pub(super) struct Grid<const N: usize> {
    u: Axis,
    v: Axis,
}

impl<const N: usize> Grid<N> {
    pub(super) fn new([u, v]: [usize; 2]) -> Option<Self> {
        if !(2..=crate::geom::MAX_NURBS_DEGREE + 1).contains(&N)
            || u == 0
            || v == 0
            || u.checked_add(N - 1)?.checked_mul(v.checked_add(N - 1)?)? > super::super::MOST
        {
            return None;
        }
        Some(Self {
            u: Axis::new::<N>(u)?,
            v: Axis::new::<N>(v)?,
        })
    }

    pub(super) fn sites(&self) -> (&[f64], &[f64]) {
        (&self.u.sites, &self.v.sites)
    }

    pub(super) fn interpolate(&self, points: &[Vec3], limit: f64) -> Option<NurbsSurface> {
        let (u, v) = self.sites();
        if !(limit > 0. && limit.is_finite())
            || points.len() != u.len() * v.len()
            || !points.iter().all(|q| q.is_finite())
        {
            return None;
        }
        let mut net: Vec<_> = points.iter().map(|q| [q.x, q.y, q.z]).collect();
        for row in net.chunks_exact_mut(v.len()) {
            self.v.lu.solve(row);
        }
        let mut column = vec![[0.; 3]; u.len()];
        for j in 0..v.len() {
            for (value, row) in column.iter_mut().zip(net.chunks_exact(v.len())) {
                *value = row[j];
            }
            self.u.lu.solve(&mut column);
            for (&value, row) in column.iter().zip(net.chunks_exact_mut(v.len())) {
                row[j] = value;
            }
        }
        let ctrl = net
            .into_iter()
            .map(|[x, y, z]| Vec3::new(x, y, z))
            .collect();
        let patch = NurbsSurface::new(
            (N - 1, N - 1),
            (self.u.knots.clone(), self.v.knots.clone()),
            (u.len(), v.len()),
            ctrl,
            None,
        )
        .ok()?;
        for (&s, row) in u.iter().zip(points.chunks_exact(v.len())) {
            for (&t, &q) in v.iter().zip(row) {
                let gap = patch.eval(s, t).dist(q);
                if !gap.is_finite() || gap > limit {
                    return None;
                }
            }
        }
        Some(patch)
    }
}

#[test]
fn a_contact_grid_reproduces_a_twisted_cubic_between_sites() {
    let surface = |s: f64, t: f64| Vec3::new(s, t, s * t * (s - t));
    let grid = Grid::<4>::new([2, 4]).unwrap();
    let (u, v) = grid.sites();
    let mut data: Vec<_> = u
        .iter()
        .flat_map(|&s| v.iter().map(move |&t| surface(s, t)))
        .collect();
    let limit = crate::tol::LINEAR / 100.;
    let patch = grid.interpolate(&data, limit).unwrap();
    for a in u.windows(2) {
        for b in v.windows(2) {
            let (s, t) = ((a[0] + a[1]) / 2., (b[0] + b[1]) / 2.);
            assert!(patch.eval(s, t).dist(surface(s, t)) < limit);
        }
    }
    assert!(grid.interpolate(&data[1..], limit).is_none());
    data[0].x = f64::NAN;
    assert!(grid.interpolate(&data, limit).is_none());
    assert!(Grid::<4>::new([usize::MAX, 1]).is_none());
    assert!(Grid::<4>::new([0, 1]).is_none());
}
