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

// For each placed start, find the unique placed finish within
// LINEAR in arc length. The signed difference is positive for an
// overlap. This pairs proposed ends only; other turns may bury them.
fn placed_joins(rho: f64, start: Iv, finish: Iv, shifts: &[f64]) -> Option<Vec<(usize, Iv)>> {
    let p = Iv::point;
    let n = shifts.len();
    if !(rho > 0.
        && rho.is_finite()
        && finite(start)
        && finite(finish)
        && n > 0
        && n.checked_mul(n)? <= super::super::MOST)
    {
        return None;
    }
    let period = Iv::new(TAU.next_down(), TAU.next_up());
    let room = p(crate::tol::LINEAR).div(p(rho))?;
    if !finite(room) || room.hi >= period.lo / 2. {
        return None;
    }
    let mut paired = vec![false; n];
    let mut result = Vec::with_capacity(n);
    for &a in shifts {
        let mut hit = None;
        for (i, &b) in shifts.iter().enumerate() {
            let gap = finish.sub(start).add(p(b).sub(p(a)));
            let lifts = gap.neg().spread(room.hi).div(period)?;
            if !finite(lifts) || lifts.mag() >= 2_f64.powi(f64::MANTISSA_DIGITS as i32) {
                return None;
            }
            let k = lifts.lo.ceil();
            if k > lifts.hi.floor() {
                continue;
            }
            let difference = gap.add(period.scale(k));
            if k != lifts.hi.floor() || difference.mag() > room.lo || hit.is_some() || paired[i] {
                return None;
            }
            hit = Some((i, difference));
        }
        let pair = hit?;
        paired[pair.0] = true;
        result.push(pair);
    }
    Some(result)
}

#[test]
fn an_angular_join_can_wrap_and_must_have_one_partner() {
    let p = Iv::point;
    let shifts = [0., -TAU / 3., -2. * TAU / 3.];
    let distance = crate::tol::LINEAR / 2.;
    for sign in [-1., 1.] {
        let end = p(TAU / 3. + sign * distance);
        let pairs = placed_joins(1., Iv::ZERO, end, &shifts).unwrap();
        for (i, (j, gap)) in pairs.into_iter().enumerate() {
            assert_eq!(j, (i + 1) % 3);
            assert!(gap.scale(sign).lo > 0.);
        }
        assert!(placed_joins(1., Iv::ZERO, end, &shifts[..2]).is_none());
        assert!(placed_joins(3., Iv::ZERO, end, &shifts).is_none());
    }
    assert!(placed_joins(1., Iv::ZERO, Iv::ZERO, &[0., 0.]).is_none());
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
        let slope = self.flanks[usize::from(!right)][1];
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
        let theta = Iv::new(TAU.next_down(), TAU.next_up())
            .scale(0.5)
            .sub(angle(d, h)?);
        self.tip_images(x, y, theta, right, path)
    }

    // Unlike a disk cut on the near side, this transition uses
    // positive shaft coordinates and a section below the shaft.
    fn face_tip(&self, rho: f64, near: f64, path: [[f64; 2]; 2]) -> Option<(Iv, TipContact)> {
        let p = Iv::point;
        let [[a, b], [u, v]] = path;
        let n = p(b).sub(p(a)).div(p(u).sub(p(v)))?;
        let [t, h] = self.face_switch(rho, near, n)?;
        self.face_limit(rho, t.neg(), h, true, path)
    }

    // Parameterize the tip by transverse distance, including the
    // first touch at zero. Height is poorly conditioned as an input
    // there. The two flanks still have distinct angles at that level.
    fn face_radial(
        &self,
        rho: f64,
        t: f64,
        right: bool,
        path: [[f64; 2]; 2],
    ) -> Option<(Iv, TipContact)> {
        let p = Iv::point;
        let tip = p(self.base).add(p(self.across.hi));
        if !(t >= 0. && t < tip.lo) {
            return None;
        }
        let h = tip.sqr().sub(p(t).sqr()).sqrt()?;
        self.face_limit(rho, p(if right { -t } else { t }), h, right, path)
    }

    fn face_limit(
        &self,
        rho: f64,
        q: Iv,
        h: Iv,
        right: bool,
        path: [[f64; 2]; 2],
    ) -> Option<(Iv, TipContact)> {
        let p = Iv::point;
        let y = p(self.b).add(q);
        let z = p(self.h).sub(h);
        if !(self.taper == 0.
            && self.rise > 0.
            && rho > y.hi
            && y.lo > 0.
            && h.lo > 0.
            && finite(z)
            && finite(self.across)
            && finite(self.along)
            && path.into_iter().flatten().all(f64::is_finite))
        {
            return None;
        }
        let x = p(rho).sqr().sub(y.sqr()).sqrt()?;
        if x.lo <= 0. {
            return None;
        }
        let theta = angle(q, h.neg())?;
        let contact = self.tip_images(x, y, theta, right, path)?;
        Some((z, contact))
    }

    fn tip_images(
        &self,
        x: Iv,
        y: Iv,
        theta: Iv,
        right: bool,
        path: [[f64; 2]; 2],
    ) -> Option<TipContact> {
        let p = Iv::point;
        let [[a, b], [u, v]] = path;
        if !(a < b && v < u && self.along.holds_inside(x)) {
            return None;
        }
        let [offset, slope] = self.flanks[usize::from(!right)];
        let ratio = p(v).sub(p(u)).div(p(b).sub(p(a)))?;
        let radius = x.sqr().add(y.sqr()).sqrt()?;
        let alpha = angle(x, y)?;
        let period = Iv::new(TAU.next_down(), TAU.next_up());
        let base = theta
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
