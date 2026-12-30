impl Band {
    // One full table turn with a specified integral winding. At every
    // height of the outer cylinder, bound both signed phase extents
    // from first touch to the rim. Each side must start on the radial
    // limit, switch once to a stationary contact and stay short of
    // half a pitch. Include uncertainties in outer level and flanks.
    fn stationary_radii(&self, outer: f64, heights: Iv, radial: f64, angular: f64) -> Option<Iv> {
        let p = Iv::point;
        if self.turns <= 0
            || self.taper != 0.
            || self.rise <= 0.
            || ![outer, self.rise, self.base, self.b, self.h, radial, angular]
                .into_iter()
                .all(f64::is_finite)
            || ![heights, self.along, self.across].into_iter().all(finite)
            || radial < 0.
            || angular < 0.
            || self.across.lo >= self.across.hi
            || !self.flanks.iter().flatten().all(|x| x.is_finite())
        {
            return None;
        }
        let n = p(f64::from(self.turns));
        let radius = p(outer);
        let b = p(self.b);
        let rise = p(self.rise);
        let tip = p(self.base).add(p(self.across.hi)).spread(radial);
        let floor = b.sub(radius);
        let z = heights.sub(p(self.h));
        let pi = Iv::new(TAU.next_down(), TAU.next_up()).scale(0.5);
        let ymin = b.sub(tip);
        // Exclude the shaft ends, inner radius and opposite side
        // of the shaft on the entire cylinder, including its caps.
        if floor.lo <= p(self.base).add(p(self.across.lo)).hi
            || floor.lo <= 0.
            || ymin.lo <= 0.
            || tip.lo <= 0.
            || radius.div(rise)?.lo <= n.hi
            || floor.sqr().add(z.sqr()).hi >= tip.sqr().lo
        {
            return None;
        }
        let xmax = radius.sqr().sub(ymin.sqr()).sqrt()?.hi;
        if !self.along.holds_inside(Iv::new(-xmax, xmax)) {
            return None;
        }
        let [[a, u], [c, v]] = self.flanks;
        let least = p(c)
            .sub(p(a))
            .add(p(v).sub(p(u)).mul(tip.sub(p(self.base))))
            .sub(p(angular).scale(2.));
        if least.lo <= 0. {
            return None;
        }
        let mut pending = vec![(Iv::new(floor.lo, tip.hi), z)];
        let mut bounds = Iv {
            lo: f64::INFINITY,
            hi: f64::NEG_INFINITY,
        };
        for _ in 0..super::super::MOST {
            let Some((d, z)) = pending.pop() else {
                return finite(bounds).then_some(bounds);
            };
            let y = b.sub(d);
            let r2 = d.sqr().add(z.sqr());
            if r2.lo > tip.sqr().hi {
                continue;
            }
            let r = r2.sqrt()?;
            let at_tip = tip.sqr().sub(z.sqr()).sqrt()?;
            let yt = b.sub(at_tip);
            let prove = || -> Option<Iv> {
                let mut extent = Iv {
                    lo: f64::INFINITY,
                    hi: f64::NEG_INFINITY,
                };
                for (s, [c, slope]) in [1., -1.].into_iter().zip(self.flanks) {
                    let m = p(s * slope);
                    let h = z.scale(s);
                    let offset = p(s * c).spread(angular);
                    if m.lo <= 0. {
                        return None;
                    }
                    // Write Y=b-d and k=s*x, so rho²=Y²+k². Relative
                    // to n*pi/2-pi the signed endpoint is
                    // k/rise-n atan(k/Y)+atan(h/d)-s*c-m*(r-base).
                    // Its derivative in k at fixed rho, times Y,
                    // is Y/rise-n-k*B. A zero requires k=K(d).
                    let beta = |d: Iv, r: Iv, r2: Iv| Some(h.div(r2)?.add(m.mul(d).div(r)?));
                    let v = beta(d, r, r2)?;
                    let vt = beta(at_tip, tip, tip.sqr())?;
                    if v.lo <= 0. || vt.lo <= 0. {
                        return None;
                    }
                    let dv = m
                        .mul(h.sqr())
                        .div(r.mul(r2))?
                        .sub(h.mul(d).scale(2.).div(r2.sqr())?);
                    let k = y.div(rise)?.sub(n).div(v)?;
                    let dk = rise.recip()?.add(k.mul(dv)).neg().div(v)?;
                    // K²+Y² strictly decreases in d. At a zero the
                    // numerator slope is B*(K*K'-Y)/Y < 0. At the
                    // smallest d, Y=outer and K>0, so the locus
                    // reaches beyond the rim.
                    if k.mul(dk).hi >= y.lo {
                        return None;
                    }
                    let kt = yt.div(rise)?.sub(n).div(vt)?;
                    let switch = kt.sqr().add(yt.sqr());
                    if kt.hi >= 0. || switch.hi >= radius.sqr().lo {
                        return None;
                    }
                    // Before the switch the maximum occurs at the
                    // left endpoint k=-L on the tip. Its derivative
                    // in L is n*Y/(L²+Y²)-1/rise, least at the switch.
                    if n.mul(yt).mul(rise).lo <= switch.hi {
                        return None;
                    }
                    // On the stationary branch the derivative in
                    // rho has numerator n*K+rho²*B.
                    let rr = k.sqr().add(y.sqr());
                    if n.mul(k).add(rr.mul(v)).lo <= 0. {
                        return None;
                    }
                    let start = angle(at_tip, h)?
                        .sub(offset)
                        .sub(m.mul(tip.sub(p(self.base))));
                    if start.lo <= 0. {
                        return None;
                    }
                    extent.lo = extent.lo.min(start.lo);
                    if rr.meet(radius.sqr()).is_some() {
                        let phase = k
                            .div(rise)?
                            .sub(n.mul(angle(y, k)?))
                            .add(angle(d, h)?)
                            .sub(offset)
                            .sub(m.mul(r.sub(p(self.base))));
                        if phase.hi >= pi.lo {
                            return None;
                        }
                        extent.hi = extent.hi.max(phase.hi);
                    }
                }
                Some(extent)
            };
            if let Some(extent) = prove() {
                bounds.lo = bounds.lo.min(extent.lo);
                bounds.hi = bounds.hi.max(extent.hi);
            } else {
                let along = d.rad() > z.rad();
                let t = if along { d } else { z };
                let mid = t.mid();
                if !(t.lo < mid && mid < t.hi) {
                    return None;
                }
                for w in [Iv::new(t.lo, mid), Iv::new(mid, t.hi)] {
                    pending.push(if along { (w, z) } else { (d, w) });
                }
            }
        }
        None
    }
}

#[test]
fn the_radial_endpoint_gives_way_to_one_stationary_contact() {
    let mut band = Band {
        turns: 15,
        b: 20.,
        h: 1.,
        along: Iv::new(-10., 10.),
        across: Iv::new(-1.25, 1.25),
        base: 5.,
        taper: 0.,
        rise: 1.,
        flanks: [[-1.1, 0.375], [1.1, -0.375]],
    };
    let heights = Iv::new(-1.5, 3.5);
    let bound = band
        .stationary_radii(16., heights, crate::tol::LINEAR, crate::tol::ANGULAR)
        .unwrap();
    // At shaft height, first touch is x=0, r=6.25. The
    // transition is at k=(13.75-15)/0.375.
    let k = (13.75_f64 - 15.) / 0.375;
    let start = 1.1 - 1.25 * 0.375;
    let switch = start + k - 15. * k.atan2(13.75);
    assert!(
        bound.lo > 0.
            && bound.lo < start
            && start < switch
            && switch < bound.hi
            && bound.hi < TAU / 2.
    );
    assert!(
        band.stationary_radii(16., Iv::new(1., 7.25), 0., 0.)
            .is_none()
    );
    assert!(band.stationary_radii(16.25, heights, 0., 0.).is_none());
    band.along = Iv::new(-1., 1.);
    assert!(band.stationary_radii(16., heights, 0., 0.).is_none());
    band.along = Iv::new(-10., 10.);
    band.turns = 0;
    assert!(band.stationary_radii(16., heights, 0., 0.).is_none());
}
