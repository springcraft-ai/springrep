// A finite time end can cut the stationary branch once at every
// height, and cut both branches again up to their common switch.
// Keep the two time ends separate even if their lifts overlap.
struct EndCrossings {
    stationary: i32,
    pair: i32,
    switch: Iv,
}

impl Band {
    // For cylindrical flanks, certify this pattern or decline.
    // This concerns the contact locus before neighbouring placements
    // are considered. The signed spin is s*(theta-x/rise+flank-pi).
    fn end_crossings(
        &self,
        outer: f64,
        heights: Iv,
        path: [[f64; 2]; 2],
        right: bool,
        finish: bool,
    ) -> Option<EndCrossings> {
        let p = Iv::point;
        let [[a, b], [u, v]] = path;
        if !(finite(heights)
            && finite(self.across)
            && finite(self.along)
            && self.taper == 0.
            && self.rise > 0.
            && outer > 0.
            && b > a
            && u > v
            && [a, b, u, v, outer, self.b, self.base, self.h, self.rise]
                .into_iter()
                .all(f64::is_finite))
        {
            return None;
        }
        let sign = if right { 1 } else { -1 };
        let s = f64::from(sign);
        let [c, slope] = self.flanks[usize::from(!right)];
        let m = p(s * slope);
        let tip = p(self.base).add(p(self.across.hi));
        let floor = p(self.b).sub(p(outer));
        let h = heights.sub(p(self.h)).scale(s);
        let rise = p(self.rise);
        let n = p(b).sub(p(a)).div(p(u).sub(p(v)))?;
        let ymin = p(self.b).sub(tip);
        let rr = p(outer).sqr();
        if !(m.lo > 0.
            && finite(m)
            && c.is_finite()
            && ymin.lo > 0.
            && floor.lo > 0.
            && floor.lo > p(self.base).add(p(self.across.lo)).hi
            && tip.lo > floor.sqr().add(h.sqr()).sqrt()?.hi
            && p(outer).div(rise)?.lo > n.hi)
        {
            return None;
        }
        let limit = rr.sub(ymin.sqr()).sqrt()?.hi;
        if !self.along.holds_inside(Iv::new(-limit, limit)) {
            return None;
        }
        let period = Iv::new(TAU.next_down(), TAU.next_up());
        let end = p(if finish { b } else { a });
        let zero = end.sub(period.scale(0.5)).scale(s);
        let start = p(s * c).add(m.scale(self.across.hi));
        // Choose an adjacent pair of levels about first touch. The
        // interval tests below must confirm it at every height.
        let d = tip.sqr().sub(h.sqr()).sqrt()?;
        let tangent = start.sub(angle(d, h)?);
        let j = zero.sub(tangent).div(period)?.mid().ceil();
        let stationary = (s * j) as i32;
        if f64::from(stationary) != s * j {
            return None;
        }
        let pair = stationary.checked_sub(sign)?;
        let low = zero.sub(period.scale(j));
        let high = low.add(period);
        if !(low.hi < tangent.lo && tangent.hi < high.lo) {
            return None;
        }
        let switch = self.switch_height(heights, path, right, pair, finish)?;
        let mut stack = vec![(Iv::new(floor.lo, tip.hi), h)];
        for _ in 0..super::super::MOST {
            let Some((d, h)) = stack.pop() else {
                return Some(EndCrossings {
                    stationary,
                    pair,
                    switch,
                });
            };
            let r2 = d.sqr().add(h.sqr());
            if r2.lo > tip.sqr().hi {
                continue;
            }
            let proof = || -> Option<()> {
                let r = r2.sqrt()?;
                let y = p(self.b).sub(d);
                let beta = h.div(r2)?.add(m.mul(d).div(r)?);
                if beta.lo <= 0. {
                    return None;
                }
                let k = y.div(rise)?.sub(n).div(beta)?;
                let db = m
                    .mul(h.sqr())
                    .div(r.mul(r2))?
                    .sub(h.mul(d).scale(2.).div(r2.sqr())?);
                let dk = rise.recip()?.add(k.mul(db)).neg().div(beta)?;
                // Along the stationary graph rho decreases in d
                // and signed spin increases with derivative B-K'/rise.
                if !(k.mul(dk).hi < y.lo && beta.sub(dk.div(rise)?).lo > 0.) {
                    return None;
                }
                let radius = k.sqr().add(y.sqr());
                let spin = p(s * c)
                    .add(m.mul(r.sub(p(self.base))))
                    .sub(angle(d, h)?)
                    .sub(k.div(rise)?);
                if !finite(spin) {
                    return None;
                }
                if radius.meet(rr).is_some() && !(low.sub(period).hi < spin.lo && spin.hi < low.lo)
                {
                    return None;
                }
                // On the radial branch spin increases linearly as
                // k decreases from zero to the negative tip value.
                if r.meet(tip).is_some()
                    && !(k.hi < 0. && radius.hi < rr.lo && spin.hi < high.add(period).lo)
                {
                    return None;
                }
                Some(())
            };
            if proof().is_some() {
                continue;
            }
            let radial = d.rad() > h.rad();
            let w = if radial { d } else { h };
            let mid = w.mid();
            if !(w.lo < mid && mid < w.hi) {
                return None;
            }
            for sub in [Iv::new(w.lo, mid), Iv::new(mid, w.hi)] {
                stack.push(if radial { (sub, h) } else { (d, sub) });
            }
        }
        None
    }
}
