//! Split a body at a geometric event and verify the union of the two sweeps.

use super::super::grazing::FIT;
use crate::{
    Error, Result,
    ctx::{Ctx as Run, boolean, check},
    geom::Curve,
    math::{Point3, Vec3},
    measure, tol,
    topo::Brep,
};

/// `part` with each of its edges on a curve of intersection fitted to within [`FIT`] of both its
/// surfaces, where one can be.
fn finely_edged(mut part: Brep) -> Brep {
    for e in part.edge_ids().collect::<Vec<_>>() {
        let edge = part.edge(e);
        let Some(Curve::Intersection(c)) = &edge.curve else {
            continue;
        };
        let ends = [edge.start, edge.end].map(|v| part.vertex(v).point);
        if edge.start == edge.end {
            continue;
        }
        if let Some(fine) = c.within(edge.range, ends, FIT) {
            let range = fine.approx.domain();
            part.recurve_edge(e, Curve::Intersection(Box::new(fine)), range);
        }
    }
    part
}

pub(super) fn across(run: &Run, body: &Brep, at: Point3, n: Vec3) -> Result<[Brep; 2]> {
    let (a, b) = boolean::split(run, body, at, n)?;
    Ok([a, b].map(finely_edged))
}

pub(super) fn join(run: &Run, a: Brep, b: Brep) -> Result<Brep> {
    run.poll()?;
    let whole = boolean::union(run, &a, &b)?;
    let common = boolean::intersection(run, &a, &b)?;
    let sum = |f: &dyn Fn(&Brep) -> f64| f(&a) + f(&b);
    let off = measure::volume(&whole) + measure::volume(&common) - sum(&measure::volume);
    if off.abs() > tol::LINEAR * sum(&measure::area) || !check::check(run, &whole)?.is_empty() {
        return Err(Error::Unsupported(
            "a sweep by carving: its two parts are not joined to a whole".into(),
        ));
    }
    Ok(whole)
}
