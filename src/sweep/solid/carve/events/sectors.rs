// Check one interior point of every definite angular component.
// This tests the labels independently of the fitted walls. It does
// not exclude a boundary passing between the points.
struct SectorCheck<'a> {
    stock: PlacedStock<'a>,
    motion: &'a crate::sweep::Motion,
    cutter: crate::rays::Rays<'a>,
}

impl<'a> SectorCheck<'a> {
    fn new(
        blank: &crate::topo::Brep,
        tool: &'a crate::topo::Brep,
        motion: &'a crate::sweep::Motion,
        shifts: &'a [f64],
    ) -> Option<Self> {
        Some(Self {
            stock: PlacedStock::read(blank, tool, motion, shifts)?,
            motion,
            cutter: crate::rays::Rays::new(tool).ok()?,
        })
    }

    fn sample(&self, rho: Iv, z: Iv, span: Iv, removed: bool) -> Option<crate::math::Vec3> {
        use crate::math::{Transform, Vec3 as V};
        let p = Iv::point;
        let (s, c) = span.mid().sin_cos();
        let q = V::new(rho.mid() * c, rho.mid() * s, z.mid());
        // Recompute the polar box from the actual point sent to the
        // rays. A rounded midpoint may miss a narrow component.
        let r = p(q.x).sqr().add(p(q.y).sqr()).sqrt()?;
        let h = p(q.z);
        let principal = angle(p(q.x), p(q.y))?;
        // Choose a lift near this component, including windows
        // starting below zero. Require strict inclusion below.
        let turns = ((span.mid() - principal.mid()) / TAU).round();
        let phi = principal.add(Iv::new(TAU.next_down(), TAU.next_up()).scale(turns));
        if !rho.holds_inside(r) || !z.holds_inside(h) || !span.holds_inside(phi) {
            return None;
        }
        if !removed {
            return (!self.stock.removed(r, h, phi)?).then_some(q);
        }
        for &shift in self.stock.shifts {
            if let Some(Decision::Covered(t)) = self.stock.inner.interval(
                r,
                h,
                phi.sub(p(shift)),
                self.stock.path,
                super::super::MOST,
            ) {
                let (pose, _) = self.motion.try_rate(t.mid())?;
                let placed = pose.then(&Transform::rotation(V::ZERO, V::Z, shift));
                if self.cutter.parity(placed.inverse().point(q)) == Some(true) {
                    return Some(q);
                }
            }
        }
        None
    }

    // Return counts of retained and removed probes. Failure to
    // resolve even one probe leaves the whole check undecided.
    fn cell(&self, rho: Iv, z: Iv, result: &crate::rays::Rays<'_>) -> Option<[usize; 2]> {
        let arcs = self.stock.cell_arcs(rho, z, Iv::new(0., TAU))?;
        let mut counts = [0; 2];
        let mut test = |span: Iv, removed: bool| {
            let q = self.sample(rho, z, span, removed)?;
            if result.parity(q)? == removed {
                return None;
            }
            counts[usize::from(removed)] += 1;
            Some(())
        };
        let mut start = 0.;
        for arc in arcs.possible {
            if start < arc.lo {
                test(Iv::new(start, arc.lo), false)?
            }
            start = arc.hi;
        }
        if start < TAU {
            test(Iv::new(start, TAU), false)?
        }
        for arc in arcs.removed {
            test(arc, true)?
        }
        Some(counts)
    }
}
