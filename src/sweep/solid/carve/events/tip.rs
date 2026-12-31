// Where the two radial solutions coalesce, or the outer radial
// limit also satisfies the stationary equation. Neither event has
// a unique regular owner in contact_root.
#[derive(Clone, Copy)]
enum TipEvent {
    Tangent,
    Switch,
}

struct TipImage {
    turn: i32,
    spin: Iv,
    angle: Iv,
    // Overlap with a time boundary leaves existence undecided.
    interior: bool,
}

struct TipContact {
    radius: Iv,
    images: Vec<TipImage>,
}

impl Band {
    // Candidates on the near side of a cylindrical tool. Compute
    // the unwrapped shaft angle first, then clip every integer lift
    // to the finite motion. Exposure is a separate question.
    fn tip_contact(
        &self,
        z: Iv,
        path: [[f64; 2]; 2],
        right: bool,
        event: TipEvent,
    ) -> Option<TipContact> {
        let p = Iv::point;
        let [[a, b], [u, v]] = path;
        if !(finite(z)
            && self.taper == 0.
            && self.rise > 0.
            && a < b
            && v < u
            && finite(self.along)
            && finite(self.across)
            && path.into_iter().flatten().all(f64::is_finite))
        {
            return None;
        }
        let tip = p(self.base).add(p(self.across.hi));
        let h = z.sub(p(self.h));
        if tip.lo <= h.mag() {
            return None;
        }
        let d = tip.sqr().sub(h.sqr()).sqrt()?;
        let y = p(self.b).sub(d);
        if y.lo <= 0. || d.lo <= 0. {
            return None;
        }
        let [offset, slope] = self.flanks[usize::from(!right)];
        let ratio = p(v).sub(p(u)).div(p(b).sub(p(a)))?;
        let x = match event {
            TipEvent::Tangent => Iv::ZERO,
            TipEvent::Switch => {
                // Y/rise - n - x*(h/r² + slope*d/r) = 0.
                let n = p(b).sub(p(a)).div(p(u).sub(p(v)))?;
                let beta = h.div(tip.sqr())?.add(d.scale(slope).div(tip)?);
                let x = y.div(p(self.rise))?.sub(n).div(beta)?;
                if if right { x.hi >= 0. } else { x.lo <= 0. } {
                    return None;
                }
                x
            }
        };
        if !self.along.holds_inside(x) {
            return None;
        }
        let radius = x.sqr().add(y.sqr()).sqrt()?;
        let alpha = angle(x, y)?;
        let period = Iv::new(TAU.next_down(), TAU.next_up());
        let base = period
            .scale(0.5)
            .sub(angle(d, h)?)
            .sub(x.div(p(self.rise))?)
            .add(p(offset))
            .add(p(slope).scale(self.across.hi));
        let time = Iv::new(a, b);
        let lifts = time.sub(base).div(period)?;
        if ![radius, alpha, ratio, base, lifts].into_iter().all(finite)
            || lifts.lo < i32::MIN as f64
            || lifts.hi > i32::MAX as f64
        {
            return None;
        }
        let first = lifts.lo.ceil() as i32;
        let last = lifts.hi.floor() as i32;
        if i64::from(last) - i64::from(first) >= super::super::MOST as i64 {
            return None;
        }
        let mut images = Vec::new();
        for turn in first..=last {
            let range = base.add(period.scale(f64::from(turn)));
            let Some(spin) = range.meet(time) else {
                continue;
            };
            let angle = alpha.add(p(u)).add(ratio.mul(spin.sub(p(a))));
            if !finite(angle) {
                return None;
            }
            images.push(TipImage {
                turn,
                spin,
                angle,
                interior: time.holds_inside(range),
            });
        }
        Some(TipContact { radius, images })
    }
}
