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

impl Band {
    // Height where the radial and stationary contacts coincide on
    // an end of the finite motion. Lift theta about pi; `turn` adds
    // whole turns to theta-x/rise+flank. The rate here is that of
    // the actual motion, independent of any comparison winding.
    // This identifies a candidate; other placements may cover it.
    fn switch_height(
        &self,
        heights: Iv,
        path: [[f64; 2]; 2],
        right: bool,
        turn: i32,
        finish: bool,
    ) -> Option<Iv> {
        let p = Iv::point;
        let [[a, b], [u, v]] = path;
        if self.taper != 0.
            || !(self.rise > 0. && a < b && v < u)
            || ![heights, self.along, self.across].into_iter().all(finite)
            || !path.iter().flatten().all(|x| x.is_finite())
        {
            return None;
        }
        let n = p(b).sub(p(a)).div(p(u).sub(p(v)))?;
        let s = if right { 1. } else { -1. };
        let [c, slope] = self.flanks[usize::from(!right)];
        let m = p(s * slope);
        let tip = p(self.base).add(p(self.across.hi));
        let rise = p(self.rise);
        let period = Iv::new(TAU.next_down(), TAU.next_up());
        let target = p(if finish { b } else { a })
            .sub(period.scale(f64::from(turn) + 0.5))
            .scale(s);
        let domain = heights.sub(p(self.h)).scale(s);
        if !(m.lo > 0. && tip.lo > domain.mag() && finite(n) && finite(target)) {
            return None;
        }
        // On the tip d²+h²=tip², so d'=-h/d. The signed spin
        // derivative is -1/d-K'/rise. Prove that every possible
        // crossing is descending before bisecting the unique one.
        let at = |h: Iv| {
            let d = tip.sqr().sub(h.sqr()).sqrt()?;
            let beta = h.div(tip.sqr())?.add(m.mul(d).div(tip)?);
            if beta.lo <= 0. {
                return None;
            }
            let k = p(self.b).sub(d).div(rise)?.sub(n).div(beta)?;
            let db = tip.sqr().recip()?.sub(m.mul(h).div(d.mul(tip))?);
            let dk = h.div(d)?.div(rise)?.sub(k.mul(db)).div(beta)?;
            let f = p(s * c)
                .add(m.scale(self.across.hi))
                .sub(angle(d, h)?)
                .sub(k.div(rise)?)
                .sub(target);
            let df = d.recip()?.neg().sub(dk.div(rise)?);
            [f, df, k, d]
                .into_iter()
                .all(finite)
                .then_some((f, df, k, d))
        };
        let (mut l, mut r) = (domain.lo, domain.hi);
        if at(p(l))?.0.lo <= 0. || at(p(r))?.0.hi >= 0. {
            return None;
        }
        let mut stack = vec![domain];
        for _ in 0..super::super::MOST {
            let Some(h) = stack.pop() else { break };
            if let Some((f, df, _, _)) = at(h)
                && (!f.holds_zero() || df.hi < 0.)
            {
                continue;
            }
            let mid = h.mid();
            if !(h.lo < mid && mid < h.hi) {
                return None;
            }
            stack.extend([Iv::new(h.lo, mid), Iv::new(mid, h.hi)]);
        }
        if !stack.is_empty() {
            return None;
        }
        for _ in 0..f64::MANTISSA_DIGITS {
            let range = Iv::new(l, r);
            let mid = range.mid();
            let f = at(p(mid))?.0;
            if let Some((_, df, k, d)) = at(range)
                && df.hi < 0.
            {
                let root = range.meet(p(mid).sub(f.div(df)?))?;
                let (_, _, x, y) = at(root)?;
                let width = |t: Iv| p(t.hi).sub(p(t.lo));
                let z = root.scale(s).add(p(self.h));
                let size = width(x).sqr().add(width(y).sqr()).add(width(z).sqr());
                if size.hi <= p(crate::tol::LINEAR).sqr().lo
                    && k.hi < 0.
                    && d.lo > 0.
                    && self.along.holds_inside(x.scale(s))
                    && heights.holds_inside(z)
                {
                    return Some(z);
                }
                (l, r) = (root.lo, root.hi);
            } else if f.lo > 0. {
                l = mid;
            } else if f.hi < 0. {
                r = mid;
            } else {
                return None;
            }
        }
        None
    }
}

#[test]
fn a_radial_switch_can_land_on_either_motion_end() {
    let mut band = Band {
        turns: 0,
        b: 20.,
        h: 1.,
        along: Iv::new(-10., 10.),
        across: Iv::new(-1.25, 1.25),
        base: 5.,
        taper: 0.,
        rise: 1.,
        flanks: [[-1.1, 0.375], [1.1, -0.375]],
    };
    let heights = Iv::new(0.5, 1.5);
    // At shaft height the radial offset is 1.25, theta=pi and
    // the signed axial position is (13.75-15)/0.375.
    let shift = 1.25 * 0.375 - 1.1 - (13.75 - 15.) / 0.375;
    let a = TAU / 2. + shift;
    let b = TAU / 2. - shift;
    let start = [[a, a + 15.], [1., 0.]];
    let end = [[b - 15., b], [1., 0.]];
    for (path, right, finish) in [(start, true, false), (end, false, true)] {
        let root = band.switch_height(heights, path, right, 0, finish).unwrap();
        assert!(root.holds_inside(Iv::point(1.)));
        let near = Iv::point(1.).spread(crate::tol::LINEAR.sqrt());
        let seams = band.end_crossings(16., near, path, right, finish).unwrap();
        assert_eq!(seams.stationary, if right { 1 } else { -1 });
        assert_eq!(seams.pair, 0);
        assert!(seams.switch.holds_inside(Iv::point(1.)));
        assert!(band.end_crossings(15., near, path, right, finish).is_none());
        let contact = band
            .tip_contact(root, path, right, TipEvent::Switch)
            .unwrap();
        let k = (13.75_f64 - 15.) / 0.375;
        assert!(contact.radius.holds_inside(Iv::point(k.hypot(13.75))));
        let image = contact.images.iter().find(|im| im.turn == 0).unwrap();
        assert!(!image.interior);
        assert!(encloses(image.spin, Iv::point(if finish { b } else { a })));
        assert_eq!(contact.images.iter().filter(|im| im.interior).count(), 2);
        let point = band
            .tip_contact(
                Iv::point(1.),
                [[0., TAU], [0., -TAU / 15.]],
                right,
                TipEvent::Tangent,
            )
            .unwrap();
        assert!(point.radius.holds_inside(Iv::point(13.75)));
        let [image] = point.images.as_slice() else {
            panic!()
        };
        let phase = if right {
            1.1 - 1.25 * 0.375
        } else {
            1.25 * 0.375 - 1.1
        };
        assert!(image.interior && image.turn == 0);
        let cycle = [[0., TAU], [0., -TAU / 15.]];
        let tangent = || Site::Tip(TipEvent::Tangent);
        let (_, angle) = band.site(cycle, right, 1., 13.75, tangent()).unwrap();
        assert_eq!(angle, image.angle);
        assert!(band.site(path, right, 1., 13.75, tangent()).is_none());
        assert!(
            band.site(cycle, right, 1., 13.75 + crate::tol::LINEAR, tangent())
                .is_none()
        );
        let switch = Site::Tip(TipEvent::Switch);
        assert!(
            band.site(cycle, right, 1., k.hypot(13.75), switch)
                .is_some()
        );
        // Half the switch's axial distance lies on the radial branch.
        let x = if right { k / 2. } else { -k / 2. };
        let rho = x.hypot(13.75);
        let alpha = 13.75_f64.atan2(x);
        let regular = |radial| Site::Regular { alpha, radial };
        let (_, world) = band.site(cycle, right, 1., rho, regular(true)).unwrap();
        let phi = alpha - (TAU / 2. - x - phase) / 15.;
        assert!(world.holds_inside(Iv::point(phi)));
        if right {
            // Start in the preceding material interval. Its clipped
            // radial end has the same alpha as the later flank.
            let a = TAU / 2. - x - TAU;
            let path = [[a, a + TAU], cycle[1]];
            let projected = band
                .projected(rho, 1., path, crate::tol::LINEAR / 10., super::super::MOST)
                .unwrap();
            assert!(
                projected
                    .ends
                    .iter()
                    .any(|e| e.right && e.owners[2] && encloses(e.alpha, Iv::point(alpha)))
            );
            let (spin, _) = band.site(path, true, 1., rho, regular(true)).unwrap();
            assert!(spin.holds_inside(Iv::point(TAU / 2. - x - phase)));
        }
        assert!(band.site(cycle, right, 1., rho, regular(false)).is_none());
        assert!(
            image
                .angle
                .holds_inside(Iv::point(TAU / 4. - (TAU / 2. - phase) / 15.))
        );
        assert!(
            band.switch_height(heights, path, right, 1, finish)
                .is_none()
        );
        assert!(
            band.switch_height(heights, path, right, 0, !finish)
                .is_none()
        );
    }
    band.along = Iv::new(-1., 1.);
    assert!(band.switch_height(heights, start, true, 0, false).is_none());
    assert!(
        band.tip_contact(Iv::point(1.), start, true, TipEvent::Switch)
            .is_none()
    );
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
