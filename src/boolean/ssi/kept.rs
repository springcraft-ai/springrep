//! The traces this thread made last, kept with everything each was worked out from, so a boolean
//! that meets the same two faces again (the union, intersection and differences of one pair of
//! solids all trace the same face pairs from the same seeds) takes the trace it made before.
//!
//! [`super::march::trace`] reads nothing but its surfaces, its region and its seeds: no clock, no
//! count and no state another call leaves behind that changes its answer. What a surface works out
//! of itself on first use depends on that surface alone, so it comes out alike whichever call
//! asks first. The same inputs to the last bit therefore give the same answer to the last bit,
//! and an answer is given again only where all of them are the same to the bit.

use std::cell::RefCell;
use std::collections::VecDeque;

use super::SsiCurve;
use crate::{
    Result,
    codec::{Codec, Writer},
    geom::Surface,
    math::{Aabb, Point3},
};

/// What one trace returns.
pub(super) type Traced = Result<(Vec<SsiCurve>, Vec<Point3>)>;

/// How many traces are kept: a boolean of two solids traces a few face pairs, and the next
/// boolean of the same two traces them again.
const KEPT: usize = 16;

/// One kept trace: its two surfaces, the bits of its region and seeds, and its answer.
struct Entry {
    a: Surface,
    b: Surface,
    rest: Vec<u8>,
    answer: Traced,
}

thread_local! {
    /// A surface does not cross threads with its boolean, so the traces are kept per thread and
    /// need no lock.
    static TRACES: RefCell<VecDeque<Entry>> = const { RefCell::new(VecDeque::new()) };
}

/// Whether `a` and `b` are one surface to the last bit, for every surface the trace keeps: a
/// spline by [`crate::geom::NurbsSurface::same_bits`], which holds the sweep it was made by to the
/// same one, and a plane, cylinder, cone, sphere or torus by the bits of every field. Any other
/// surface is never kept, as one built on a curve could carry a spline whose sweep its bits omit.
fn same(a: &Surface, b: &Surface) -> bool {
    match (a, b) {
        (Surface::Nurbs(x), Surface::Nurbs(y)) => x.same_bits(y),
        _ => keeps(a) && keeps(b) && bytes(a) == bytes(b),
    }
}

/// Whether a trace on `s` is kept: a spline, or a surface whose fields are all numbers.
fn keeps(s: &Surface) -> bool {
    matches!(
        s,
        Surface::Nurbs(_)
            | Surface::Plane(_)
            | Surface::Cylinder(_)
            | Surface::Cone(_)
            | Surface::Sphere(_)
            | Surface::Torus(_)
    )
}

fn bytes<T: Codec>(x: &T) -> Vec<u8> {
    let mut w = Writer::default();
    x.put(&mut w);
    w.0
}

/// The bits of the region and the seeds, in order.
fn rest(region: &Aabb, seeds: &[Point3]) -> Vec<u8> {
    let mut w = Writer::default();
    region.put(&mut w);
    seeds.len().put(&mut w);
    for s in seeds {
        s.put(&mut w);
    }
    w.0
}

/// `trace(a, b, region, seeds)`, given again where this thread traced the same inputs lately.
pub(super) fn traced(
    a: &Surface,
    b: &Surface,
    region: &Aabb,
    seeds: &[Point3],
    trace: impl FnOnce() -> Traced,
) -> Traced {
    if !(keeps(a) && keeps(b)) {
        return trace();
    }
    let key = rest(region, seeds);
    let found = TRACES.with(|t| {
        t.borrow()
            .iter()
            .find(|e| e.rest == key && same(&e.a, a) && same(&e.b, b))
            .map(|e| e.answer.clone())
    });
    if let Some(answer) = found {
        // In tests every kept answer is held to the one traced again.
        #[cfg(test)]
        HITS.with(|h| h.set(h.get() + 1));
        #[cfg(test)]
        {
            let again = trace();
            assert!(
                matches!(again, Err(crate::Error::Canceled)) || alike(&answer, &again),
                "a kept trace differs from the trace made again"
            );
        }
        return answer;
    }
    let answer = trace();
    // A trace that was canceled found nothing, and is traced again when next asked.
    if matches!(answer, Err(crate::Error::Canceled)) {
        return answer;
    }
    TRACES.with(|t| {
        let mut t = t.borrow_mut();
        if t.len() == KEPT {
            t.pop_front();
        }
        t.push_back(Entry {
            a: a.clone(),
            b: b.clone(),
            rest: key,
            answer: answer.clone(),
        });
    });
    answer
}

/// Whether two traces' answers are the same to the last bit.
#[cfg(test)]
fn alike(x: &Traced, y: &Traced) -> bool {
    let bits = |r: &(Vec<SsiCurve>, Vec<Point3>)| {
        let mut w = Writer::default();
        for c in &r.0 {
            c.curve.put(&mut w);
            c.range.put(&mut w);
            c.closed.put(&mut w);
            c.tangent.put(&mut w);
        }
        r.1.put(&mut w);
        w.0
    };
    match (x, y) {
        (Ok(x), Ok(y)) => x.0.len() == y.0.len() && bits(x) == bits(y),
        (Err(x), Err(y)) => x == y,
        _ => false,
    }
}

#[cfg(test)]
thread_local! {
    /// How many traces this thread has given again.
    static HITS: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
}

/// Forgets every kept trace, for a test that counts traces made or must trace afresh.
#[cfg(test)]
pub(crate) fn forget() {
    TRACES.with(|t| t.borrow_mut().clear());
}

/// How many traces this thread keeps.
#[cfg(test)]
pub(crate) fn kept() -> usize {
    TRACES.with(|t| t.borrow().len())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        boolean,
        geom::{BSpline, Curve},
        math::{Frame, Vec2, Vec3},
        measure, primitive,
        profile::Profile,
        sweep,
    };

    fn tube(seed: u64) -> (crate::topo::Brep, crate::topo::Brep) {
        // A hand-written LCG, so every run draws the same paths and boxes.
        let mut s = seed;
        let mut next = move || {
            s = s
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            (s >> 11) as f64 / (1u64 << 53) as f64
        };
        let mut ctrl = vec![Vec3::ZERO, Vec3::new(0.0, 0.0, 1.5 + next())];
        while ctrl.len() < 5 {
            let l = ctrl[ctrl.len() - 1];
            ctrl.push(l + Vec3::new(next() - 0.5, next() - 0.5, 1.5 + next()));
        }
        let knots = vec![0.0, 0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0, 1.0];
        let path = Curve::BSpline(BSpline::new(3, knots, ctrl).unwrap());
        let disc = Profile::circle(Vec2::ZERO, 0.3 + 0.2 * next());
        let twist = 2.0 * next() - 1.0;
        let a = sweep::along_curve(&disc, &Frame::WORLD, &path, (0.0, 1.0), twist, "sw").unwrap();
        // Tilted a little, so its lower and upper faces cut the tube across.
        let d = Vec3::new(0.3 * (next() - 0.5), 0.3 * (next() - 0.5), 1.0)
            .unit()
            .unwrap();
        let x = Vec3::Y.cross(d).unit().unwrap();
        let frame = Frame::new(Vec3::new(-3.0, -3.0, 1.5 + next()), d, x).unwrap();
        let b = primitive::block(&frame, Vec3::new(6.0, 6.0, 6.0), "b").unwrap();
        (a, b)
    }

    /// The bits of every entity's geometry and its links, in order: what a solid is, without
    /// what its faces' memos have worked out about it so far.
    fn geometry(b: &crate::topo::Brep) -> Vec<u8> {
        let mut w = Writer::default();
        for v in b.vertex_ids() {
            b.vertex(v).point.put(&mut w);
        }
        for e in b.edge_ids() {
            let e = b.edge(e);
            e.curve.put(&mut w);
            e.range.put(&mut w);
            (e.start.index(), e.end.index()).put(&mut w);
        }
        for f in b.face_ids() {
            let f = b.face(f);
            f.surface.put(&mut w);
            f.reversed.put(&mut w);
            for &lp in &f.loops {
                for &c in &b.lp(lp).coedges {
                    let c = b.coedge(c);
                    (c.edge.index(), c.reversed).put(&mut w);
                    c.pcurve.put(&mut w);
                }
            }
        }
        w.0
    }

    #[test]
    fn a_boolean_repeated_on_the_same_solids_gives_the_same_solid_to_the_last_bit() {
        // Each operation once with nothing kept, then all three again in turn, each taking the
        // traces the others made: `traced` holds every kept trace to the trace made again, and
        // each result must be the first to the bit.
        let ops = [
            boolean::Op::Intersection,
            boolean::Op::Union,
            boolean::Op::Difference,
        ];
        for seed in 1..=3 {
            let (a, b) = tube(seed);
            let first: Vec<Vec<u8>> = ops
                .iter()
                .map(|&op| {
                    forget();
                    let r = boolean::boolean(&a, &b, op).unwrap();
                    assert!(measure::volume(&r) > 0.0, "seed {seed}, {op:?}");
                    geometry(&r)
                })
                .collect();
            HITS.with(|h| h.set(0));
            for (op, want) in ops.iter().zip(&first) {
                let again = boolean::boolean(&a, &b, *op).unwrap();
                assert!(geometry(&again) == *want, "seed {seed}, {op:?}");
            }
            assert!(
                HITS.with(|h| h.get()) >= ops.len(),
                "seed {seed} kept no trace"
            );
        }
    }
}
