//! Angular contact events for a helical band turning about a shaft
//! perpendicular to the table axis. Coordinates here are in the frame
//! of the two axes: table along z, shaft along x through (0,b,h).
//!
//! In the shaft frame write r,theta for polar coordinates about x.
//! The finite band has x in `along`, radial offset d=r-base-taper*x
//! in `across`, and x/rise-theta (modulo a turn) between two affine
//! functions of d. Angles at the ends of the band need not coincide.
//!
//! For n full shaft turns during one negative table turn, undo the
//! latter first. A point at table angle phi is then at alpha=phi+t/n,
//! with t the shaft angle. Undoing the shaft turn subtracts t from
//! theta. Hence at each alpha one interval of n*phi is cut. All
//! alpha modulo a turn occur; integral n makes each lift equivalent.
//! This uses the specified winding, never a rounded ratio of speeds.
use crate::numeric::iv::Iv;
use std::f64::consts::TAU;
include!("transfer.rs");
include!("angular.rs");
include!("contact_root.rs");
include!("cap_contact.rs");
include!("stationary.rs");
include!("seams.rs");
include!("tip.rs");
include!("site.rs");
include!("rows.rs");
include!("flanks.rs");
include!("rim.rs");
include!("face_extrema.rs");
include!("face_stock.rs");
include!("placement.rs");
include!("displacement.rs");
include!("stock.rs");
include!("arcs.rs");
include!("sectors.rs");

struct Band {
    turns: i32,
    b: f64,
    h: f64,
    along: Iv,
    across: Iv,
    base: f64,
    taper: f64,
    rise: f64,
    // Constant and slope of each bound on x/rise-theta.
    flanks: [[f64; 2]; 2],
}

struct Contact {
    // Bounds on the low and high phase, not reduced modulo a turn.
    ends: [Iv; 2],
    whole: bool,
}

enum Reach {
    Clear,
    Split,
    Hits(Contact),
}

#[derive(Debug, PartialEq)]
enum Decision {
    Clear,
    Covered(Iv),
}

impl Decision {
    fn removed(self) -> bool {
        matches!(self, Self::Covered(_))
    }
}

fn encloses(a: Iv, b: Iv) -> bool {
    a.lo <= b.lo && b.hi <= a.hi
}

fn finite(a: Iv) -> bool {
    a.lo.is_finite() && a.hi.is_finite() && a.lo <= a.hi
}

// atan2 proposes a lift. A positive dot product and the tangent
// of the residual angle bound it, including across the polar seam.
fn angle(y: Iv, z: Iv) -> Option<Iv> {
    let a = Iv::point(z.mid().atan2(y.mid()));
    let (c, s) = (a.cos(), a.sin());
    let dot = c.mul(y).add(s.mul(z));
    if dot.lo <= 0. {
        return None;
    }
    let tan = c.mul(z).sub(s.mul(y)).div(dot)?;
    Some(a.spread(tan.mag()))
}

impl Band {
    fn over(&self, radius: Iv, height: Iv, alpha: Iv, spin: Iv) -> Reach {
        let x = radius.mul(alpha.cos());
        let y = radius.mul(alpha.sin()).sub(Iv::point(self.b));
        let z = height.sub(Iv::point(self.h));
        let mut r2 = y.sqr().add(z.sqr());
        r2.lo = r2.lo.max(0.);
        let Some(r) = r2.sqrt() else {
            return Reach::Split;
        };
        let d = r.sub(Iv::point(self.base)).sub(x.scale(self.taper));
        if ![x, y, z, r, d].into_iter().all(finite) {
            return Reach::Split;
        }
        if self.along.meet(x).is_none() || self.across.meet(d).is_none() {
            return Reach::Clear;
        }
        let Some(theta) = angle(y, z) else {
            return Reach::Split;
        };
        let Some(axial) = x.div(Iv::point(self.rise)) else {
            return Reach::Split;
        };
        let center = axial.add(spin).sub(theta);
        let [lo, hi] = self.flanks.map(|[a, b]| Iv::point(a).add(d.scale(b)));
        let ends = [center.sub(hi), center.sub(lo)];
        if !ends.into_iter().all(finite) {
            return Reach::Split;
        }
        Reach::Hits(Contact {
            ends,
            whole: encloses(self.along, x) && encloses(self.across, d),
        })
    }

    // For a box of stationary material, an outer interval encloses
    // every hit. An inner one is cut across the entire box, for
    // possibly different instants on the same alpha section.
    fn classify(&self, radius: Iv, height: Iv, phase: Iv, alpha: Iv, spin: Iv) -> Reach {
        let hit = match self.over(radius, height, alpha, spin) {
            Reach::Hits(h) => h,
            other => return other,
        };
        let [low, high] = hit.ends;
        let period = Iv::new(TAU.next_down(), TAU.next_up());
        // Integers k for which phase + k*2pi can lie in the cut.
        let Some(k) = Iv::new(low.lo, high.hi).sub(phase).div(period) else {
            return Reach::Split;
        };
        if !finite(k) {
            return Reach::Split;
        }
        if k.lo.ceil() > k.hi.floor() {
            return Reach::Clear;
        }
        if hit.whole {
            let center = low.hi * 0.5 + high.lo * 0.5;
            let lift = ((center - phase.mid()) / TAU).round();
            let q = phase.add(period.scale(lift));
            if finite(q) && low.hi < q.lo && q.hi < high.lo {
                return Reach::Hits(hit);
            }
        }
        Reach::Split
    }

    // Material is removed if one alpha covers it and retained if
    // every alpha misses it. Unresolved contact must keep both sides.
    fn removed(&self, radius: Iv, height: Iv, phase: Iv, budget: usize) -> Option<bool> {
        if self.turns == 0 {
            return None;
        }
        self.search(
            radius,
            height,
            phase,
            Iv::new(0., TAU.next_up()),
            budget,
            |a| (a, a.scale(self.turns as f64)),
        )
        .map(Decision::removed)
    }

    // A finite motion, with no winding assumption. At a common
    // time undo the table angle, then the shaft angle. Here the
    // period comparison is against zero: spin already includes
    // the azimuth contribution through the given instant.
    fn during(
        &self,
        radius: Iv,
        height: Iv,
        azimuth: Iv,
        angles: [[f64; 2]; 2],
        budget: usize,
    ) -> Option<bool> {
        self.interval(radius, height, azimuth, angles, budget)
            .map(Decision::removed)
    }

    fn interval(
        &self,
        radius: Iv,
        height: Iv,
        azimuth: Iv,
        angles: [[f64; 2]; 2],
        budget: usize,
    ) -> Option<Decision> {
        if !finite(azimuth) || !angles.into_iter().flatten().all(f64::is_finite) {
            return None;
        }
        self.search(radius, height, Iv::ZERO, Iv::new(0., 1.), budget, |t| {
            let [shaft, table] =
                angles.map(|[a, b]| Iv::point(a).add(t.mul(Iv::point(b).sub(Iv::point(a)))));
            (azimuth.sub(table), shaft)
        })
    }

    // Every point within `reach` of the query stays inside this
    // cylindrical box. At each pose the entire box must miss, or
    // one pose must contain it all. A material offset can include
    // a separately established enclosure of both boundary errors
    // provided inside and outside correspond on each section.
    fn during_ball(
        &self,
        center: crate::math::Vec3,
        reach: f64,
        angles: [[f64; 2]; 2],
        budget: usize,
    ) -> Option<Decision> {
        if !center.is_finite() || !reach.is_finite() || reach < 0. {
            return None;
        }
        let [x, y, z] = crate::numeric::iv::Iv3::point(center).0;
        let radius = x.sqr().add(y.sqr()).sqrt()?.spread(reach);
        if radius.lo <= 0. {
            return None;
        }
        // Integrate |grad atan2|=1/r along the segment from the centre.
        let azimuth = angle(x, y)?.spread(Iv::point(reach).div(radius)?.hi);
        self.interval(radius, z.spread(reach), azimuth, angles, budget)
    }

    fn search(
        &self,
        radius: Iv,
        height: Iv,
        phase: Iv,
        domain: Iv,
        budget: usize,
        pose: impl Fn(Iv) -> (Iv, Iv),
    ) -> Option<Decision> {
        if self.rise == 0.
            || radius.lo <= 0.
            || ![self.b, self.h, self.base, self.taper, self.rise]
                .into_iter()
                .all(f64::is_finite)
            || ![radius, height, phase, self.along, self.across]
                .into_iter()
                .all(finite)
        {
            return None;
        }
        let [[a, b], [c, d]] = self.flanks;
        let gap = Iv::point(c)
            .sub(Iv::point(a))
            .add(self.across.mul(Iv::point(d).sub(Iv::point(b))));
        if !finite(gap) || gap.lo <= 0. {
            return None;
        }
        let mut ranges = std::collections::VecDeque::from([domain]);
        for _ in 0..budget {
            let Some(range) = ranges.pop_front() else {
                return Some(Decision::Clear);
            };
            let (alpha, spin) = pose(range);
            if !finite(alpha) || !finite(spin) {
                return None;
            }
            match self.classify(radius, height, phase, alpha, spin) {
                Reach::Clear => continue,
                Reach::Hits(_) => return Some(Decision::Covered(range)),
                Reach::Split => {}
            }
            let m = range.mid();
            if !(range.lo < m && m < range.hi) {
                return None;
            }
            ranges.extend([Iv::new(range.lo, m), Iv::new(m, range.hi)]);
        }
        ranges.is_empty().then_some(Decision::Clear)
    }
}

#[test]
fn a_finite_shaft_bounds_every_angular_image() {
    // A narrow annulus of material about the table, reached from
    // either end of a turn. At alpha=pi/2 its nearest shaft point
    // has x=0, r=2 and theta=pi. Twice alpha cancels theta.
    let band = Band {
        turns: 2,
        b: 6.,
        h: 0.,
        along: Iv::new(-0.25, 0.25),
        across: Iv::new(-0.5, 0.5),
        base: 2.,
        taper: 0.,
        rise: 1.,
        flanks: [[-0.5, 0.], [0.5, 0.]],
    };
    let at = |q: f64| {
        band.removed(
            Iv::new(3.99, 4.01),
            Iv::new(-0.01, 0.01),
            Iv::point(q).spread(0.01),
            super::super::MOST,
        )
    };
    for q in [-TAU, 0., TAU] {
        assert_eq!(at(q), Some(true));
    }
    // The finite end planes restrict |x|, and hence |alpha-pi/2|
    // to asin(.25/3.99) on the only reachable half of the circle.
    assert_eq!(at(0.5 * TAU), Some(false));
    // Only the second half turn of the table reaches this azimuth.
    let during = |angles| {
        band.during(
            Iv::point(4.),
            Iv::ZERO,
            Iv::point(-TAU / 2.),
            angles,
            super::super::MOST,
        )
    };
    assert_eq!(during([[0., TAU], [0., -TAU / 2.]]), Some(false));
    assert_eq!(during([[TAU, 2. * TAU], [-TAU / 2., -TAU]]), Some(true));
    assert_eq!(during([[2. * TAU, TAU], [-TAU, -TAU / 2.]]), Some(true));
    assert_eq!(during([[0., 0.], [0., -TAU]]), Some(false));
    let ball = |r, reach| {
        band.during_ball(
            crate::math::Vec3::new(0., r, 0.),
            reach,
            [[TAU / 2., TAU / 2.], [0., 0.]],
            16,
        )
    };
    assert_eq!(ball(4., 0.01), Some(Decision::Covered(Iv::new(0., 1.))));
    assert_eq!(ball(4.5, 0.01), None);
    assert_eq!(ball(5., 0.01), Some(Decision::Clear));
    assert_eq!(ball(0., 0.01), None);
    assert_eq!(band.removed(Iv::point(4.), Iv::ZERO, Iv::ZERO, 0), None);
    assert_eq!(
        band.removed(Iv::point(4.), Iv::ZERO, Iv::new(0., TAU), 16),
        None
    );
}
