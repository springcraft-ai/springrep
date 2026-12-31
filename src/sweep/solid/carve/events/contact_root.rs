struct ContactPair {
    // Radial first, stationary second. Keep both times even where
    // the world angles cannot be ordered.
    alpha: [Iv; 2],
    spin: [Iv; 2],
    image: [Iv; 2],
    radial_lead: Iv,
}

#[test]
fn two_separate_contacts_exchange_the_outer_angle() {
    let band = Band {
        turns: 0,
        b: 7.,
        h: 0.,
        along: Iv::new(-4., 4.),
        across: Iv::new(-0.5, 1.),
        base: 2.,
        taper: 0.,
        rise: 1.,
        flanks: [[-0.125, 0.], [0.125, 0.]],
    };
    // On the near arc Y >= 4 the right angle is
    // alpha - (pi - x - 1/8)/n. Its derivative is 1 - Y/n.
    // The positive-x stationary point and the negative-x trim
    // endpoint are both local maxima.
    for n in [4.6_f64, 4.9] {
        let path = [[0., TAU], [0., -TAU / n]];
        let x = (25. - n * n).sqrt();
        let angle_at = |s: f64| (s / 5.).acos() - (TAU / 2. - s - 0.125) / n;
        let window = Iv::new(0.5, 1.5);
        let propose = |s: f64, radial: bool| AngularEnd {
            right: true,
            range: window,
            alpha: Iv::point((s / 5.).acos()).spread(crate::tol::ANGULAR),
            turn: 0,
            shaft: Iv::new(0., TAU),
            owners: [false, radial, false, !radial],
        };
        let r = propose(-3., true);
        let s = propose(x, false);
        let pair = band.contact_pair(5., 0., path, &[&s, &r], window).unwrap();
        assert_eq!(pair.radial_lead.lo > 0., angle_at(-3.) > angle_at(x));
        assert!(!pair.radial_lead.holds_zero());
        assert!(pair.alpha[0].lo > pair.alpha[1].hi);
        assert!(pair.spin[0].lo > pair.spin[1].hi);
        for (image, at) in pair.image.into_iter().zip([-3., x]) {
            assert!((image.mid() - angle_at(at)).abs() < crate::tol::ANGULAR);
        }
        let mixed = AngularEnd {
            owners: [false, true, false, true],
            ..r
        };
        for group in [
            &[&mixed, &s][..],
            &[&s],
            &[&r, &s, &AngularEnd { turn: 1, ..s }],
        ] {
            assert!(band.contact_pair(5., 0., path, group, window).is_none());
        }
        assert!(
            band.contact_pair(5., 0., path, &[&r, &s], window.spread(TAU))
                .is_none()
        );
    }
}

#[test]
fn a_radial_minimum_can_be_clipped_only_on_its_last_turn() {
    // On Y>1 the upper shaft angle is c-x plus complete turns.
    // At the rim Y=4, x=3 it has just passed zero. On the last
    // turn it meets the stop earlier, at x=c instead. Both
    // compete with the stationary minimum at Y=3, x=-4.
    let step = crate::tol::LINEAR;
    let c = 3. + step;
    let mut band = Band {
        turns: 0,
        b: 1.,
        h: 0.,
        along: Iv::new(-5., 5.),
        across: Iv::new(-1., 1.),
        base: 2.,
        taper: 0.,
        rise: 1.,
        flanks: [[2., 0.], [c, 0.]],
    };
    let stop = 3. * TAU;
    let path = [[0., stop], [0., -TAU]];
    let window = Iv::new(0., 1.);
    let first = AngularEnd {
        right: false,
        alpha: Iv::point(0.6_f64.acos()).spread(step),
        range: window,
        shaft: Iv::new(0., step * 5.),
        turn: 0,
        owners: [false, true, true, false],
    };
    let last = AngularEnd {
        range: window.sub(Iv::point(TAU)),
        shaft: Iv::new(stop - step * 5., stop),
        turn: 3,
        ..first
    };
    let stationary = AngularEnd {
        alpha: Iv::point((-0.8_f64).acos()).spread(step),
        shaft: Iv::point(c + 4.).spread(step * 5.),
        owners: [false, false, false, true],
        ..first
    };
    let candidates = [&stationary, &last, &first];
    let (pair, [corner, time, image]) = band
        .clipped_pair(5., 0., path, &candidates, window)
        .unwrap();
    assert_eq!(time, Iv::point(stop));
    assert!((corner.mid() - (c / 5.).acos()).abs() < crate::tol::ANGULAR);
    assert!(corner.hi < pair.alpha[0].lo && image.lo > pair.image[0].hi);
    assert!(
        band.clipped_pair(5., 0., path, &candidates[1..], window)
            .is_none()
    );
    band.flanks[1][0] = 3.;
    assert!(
        band.clipped_pair(5., 0., path, &candidates, window)
            .is_none()
    );
}

impl Band {
    // Two images of the same radial end can meet opposite time
    // boundaries. The maximum allowed spin increases through the
    // window, while its table image decreases. At the first time
    // this opens an interval; at the last time clipping turns the
    // image back. Keep that corner as well as the radial minimum.
    fn clipped_pair(
        &self,
        rho: f64,
        z: f64,
        path: [[f64; 2]; 2],
        candidates: &[&AngularEnd],
        window: Iv,
    ) -> Option<(ContactPair, [Iv; 3])> {
        let [[a, b], [u, v]] = path;
        if !(a < b && u > v) {
            return None;
        }
        let mut ends = [None; 2];
        let mut pair = Vec::new();
        for &e in candidates {
            if e.right {
                return None;
            }
            match e.owners {
                [false, false, false, true] => pair.push(e),
                [false, true, true, false] => {
                    let i = match (
                        encloses(e.shaft, Iv::point(a)),
                        encloses(e.shaft, Iv::point(b)),
                    ) {
                        (true, false) => 0,
                        (false, true) => 1,
                        _ => return None,
                    };
                    if ends[i].replace(e).is_some() {
                        return None;
                    }
                }
                _ => return None,
            }
        }
        let [Some(start), Some(end)] = ends else {
            return None;
        };
        if start.alpha != end.alpha || start.turn >= end.turn {
            return None;
        }
        let p = Iv::point;
        let x = start.alpha.cos().scale(rho);
        let y = start.alpha.sin().scale(rho);
        let h = p(z).sub(p(self.h));
        let q = y.sub(p(self.b));
        let r2 = q.sqr().add(h.sqr());
        let r = r2.sqrt()?;
        let d = r.sub(p(self.base)).sub(x.scale(self.taper));
        let dd = q.mul(x).div(r)?.add(y.scale(self.taper));
        let [lo, hi] = self.flanks.map(|[c, m]| p(c).add(d.scale(m)));
        let rate = h
            .neg()
            .mul(x)
            .div(r2)?
            .add(y.div(p(self.rise))?)
            .add(dd.scale(self.flanks[1][1]));
        let f = p(1.).add(p(v).sub(p(u)).div(p(b).sub(p(a)))?.mul(rate));
        if !(self.along.holds_inside(x)
            && d.lo > self.across.lo
            && dd.lo > 0.
            && f.hi < 0.
            && lo.hi < hi.lo
            && hi.sub(lo).hi < TAU.next_down())
        {
            return None;
        }
        let rim = AngularEnd {
            owners: [false, true, false, false],
            ..*start
        };
        let cap = AngularEnd {
            owners: [false, false, true, false],
            ..*end
        };
        pair.push(&rim);
        let both = self.contact_pair(rho, z, path, &pair, window)?;
        let (corner, spin, world, _) = self.contact_root(rho, z, path, &[&cap])?;
        if corner.hi >= both.alpha[0].lo {
            return None;
        }
        let image = Self::window_image(window, world)?;
        Some((both, [corner, spin, image]))
    }

    fn window_image(window: Iv, world: Iv) -> Option<Iv> {
        let period = Iv::new(TAU.next_down(), TAU.next_up());
        let turns = window.sub(world).div(period)?;
        let k = turns.lo.ceil();
        if !finite(turns)
            || k != turns.hi.floor()
            || k.abs() >= 2_f64.powi(f64::MANTISSA_DIGITS as i32)
        {
            return None;
        }
        let image = world.add(period.scale(k));
        image.meet(window)?;
        Some(image)
    }

    // Compare two competing extrema in the same angular window.
    // Neither the projection nor this comparison proves exposure
    // against other components or the uncertainty in the tool.
    fn contact_pair(
        &self,
        rho: f64,
        z: f64,
        path: [[f64; 2]; 2],
        candidates: &[&AngularEnd],
        window: Iv,
    ) -> Option<ContactPair> {
        let right = candidates.first()?.right;
        let mut groups = [Vec::new(), Vec::new()];
        for &e in candidates {
            if e.right != right {
                return None;
            }
            let i = match e.owners {
                [false, true, false, false] => 0,
                [false, false, false, true] => 1,
                _ => return None,
            };
            groups[i].push(e);
        }
        let solve = |group: &[&AngularEnd]| {
            let (alpha, spin, world, _) = self.contact_root(rho, z, path, group)?;
            let image = Self::window_image(window, world)?;
            Some((alpha, spin, image))
        };
        let (a, t, x) = solve(&groups[0])?;
        let (b, u, y) = solve(&groups[1])?;
        if a.meet(b).is_some() {
            return None;
        }
        Some(ContactPair {
            alpha: [a, b],
            spin: [t, u],
            image: [x, y],
            radial_lead: if right { x.sub(y) } else { y.sub(x) },
        })
    }

    // A cluster is only a proposal. Require strict monotonicity on
    // its entire hull and strict Newton inclusion for existence
    // (Moore, Kearfott and Cloud, Introduction to Interval Analysis).
    fn contact_root(
        &self,
        rho: f64,
        z: f64,
        path: [[f64; 2]; 2],
        candidates: &[&AngularEnd],
    ) -> Option<(Iv, Iv, Iv, bool)> {
        let p = Iv::point;
        let [[a, b], [u, v]] = path;
        let ratio = p(v).sub(p(u)).div(p(b).sub(p(a)))?;
        let first = *candidates.first()?;
        let radial = first.owners == [false, true, false, false];
        let plane = first.owners == [true, false, false, false];
        let cap = first.owners == [false, false, true, false];
        if !radial && !plane && !cap && first.owners != [false, false, false, true] {
            return None;
        }
        let mut domain = first.alpha;
        for e in candidates {
            if (first.right, first.turn, first.owners) != (e.right, e.turn, e.owners) {
                return None;
            }
            domain = domain.hull(e.alpha);
        }
        let [intercept, slope] = self.flanks[usize::from(first.right == (ratio.lo > 0.))];
        let height = p(z).sub(p(self.h));
        let polar = |t: Iv| angle(t.sin().scale(rho).sub(p(self.b)), height);
        let lift = polar(domain)?;
        let period = Iv::new(TAU.next_down(), TAU.next_up());
        let (stop, table) = if first.right == (u > v) {
            (a, u)
        } else {
            (b, v)
        };
        let shaft_at = |t: Iv, x: Iv, d: Iv| {
            let theta = polar(t)?;
            if lift.sub(theta).mag() >= period.lo * 0.5 {
                return None;
            }
            Some(
                theta
                    .sub(x.div(p(self.rise))?)
                    .add(p(intercept))
                    .add(d.scale(slope))
                    .add(period.scale(first.turn as f64)),
            )
        };
        for e in candidates {
            if lift.sub(polar(e.alpha)?).mag() >= period.lo * 0.5 {
                return None;
            }
        }
        let eval = |t: Iv| -> Option<_> {
            let x = t.cos().scale(rho);
            let y = t.sin().scale(rho);
            let q = y.sub(p(self.b));
            let r2 = q.sqr().add(height.sqr());
            let r = r2.sqrt()?;
            let d = r.sub(p(self.base)).sub(x.scale(self.taper));
            let dr = q.mul(x).div(r)?;
            let dd = dr.add(y.scale(self.taper));
            let d2 = x
                .sqr()
                .sub(q.mul(y))
                .sub(dr.sqr())
                .div(r)?
                .add(x.scale(self.taper));
            let w = height.neg().mul(x).div(r2)?;
            let w2 = height.mul(y).div(r2)?.sub(w.mul(dr).scale(2.).div(r)?);
            let f = p(1.).add(ratio.mul(w.add(y.div(p(self.rise))?).add(dd.scale(slope))));
            let df = ratio.mul(w2.add(x.div(p(self.rise))?).add(d2.scale(slope)));
            Some((x, d, dd, f, df))
        };
        let (x, d, _, _, _) = eval(domain)?;
        let (value, limits) = if plane {
            (x, self.along)
        } else {
            (d, self.across)
        };
        let level = match (
            value.sub(p(limits.lo)).holds_zero(),
            value.sub(p(limits.hi)).holds_zero(),
        ) {
            (true, false) => limits.lo,
            (false, true) => limits.hi,
            _ if radial || plane => return None,
            _ => 0.,
        };
        let mut root = domain;
        let mut proved = false;
        for _ in 0..f64::MANTISSA_DIGITS {
            let m = p(root.mid());
            let (xm, dm, _, fm, _) = eval(m)?;
            let (_, _, dd, slope, df) = eval(root)?;
            let next = m.sub(if cap {
                // A flank and the clipping line exchange ownership.
                shaft_at(m, xm, dm)?
                    .sub(p(stop))
                    .mul(ratio)
                    .div(slope.sub(p(1.)))?
            } else if plane {
                xm.sub(p(level)).div(root.sin().scale(-rho))?
            } else if radial {
                dm.sub(p(level)).div(dd)?
            } else {
                fm.div(df)?
            });
            proved |= root.lo < next.lo && next.hi < root.hi;
            let old = root;
            root = root.meet(next)?;
            if old == root {
                break;
            }
        }
        if !proved {
            return None;
        }
        let (x, d, dd, f, df) = eval(root)?;
        if (!plane && !self.along.holds_inside(x)) || (!radial && !self.across.holds_inside(d)) {
            return None;
        }
        let sign = if first.right { 1. } else { -1. };
        if cap {
            // The time boundary increases with alpha. The flank
            // must decrease to give a strict extremum at the join.
            if f.hi >= 0. {
                return None;
            }
        } else if radial || plane {
            let rate = if plane { root.sin().scale(-rho) } else { dd };
            let outward = if level == limits.hi { rate } else { rate.neg() };
            if f.mul(outward).scale(sign).lo <= 0. {
                return None;
            }
        } else if df.scale(sign).hi >= 0. {
            return None;
        }
        let spin = shaft_at(root, x, d)?;
        let (spin, world) = if cap {
            (spin.meet(p(stop))?, root.add(p(table)))
        } else {
            if spin.lo <= a.min(b) || spin.hi >= a.max(b) {
                return None;
            }
            (spin, root.add(p(u)).add(ratio.mul(spin.sub(p(a)))))
        };
        if !candidates.iter().any(|e| {
            e.alpha.meet(root).is_some()
                && e.shaft.meet(spin).is_some()
                && e.range.meet(world).is_some()
        }) {
            return None;
        }
        Some((root, spin, world, radial))
    }
}

#[test]
fn an_exposed_angle_can_come_from_a_plane_a_rim_or_a_stationary_flank() {
    use crate::tol;
    let path = [[0., TAU], [0., -TAU / 4.]];
    // At height zero on the near half circle theta is pi. For a
    // constant flank the world angle has derivative 1-Y/4. Its
    // right extremum occurs at x=3, Y=4 unless a trim intervenes.
    for (limit, rim, x, owner) in [
        (3.25, 1.5, 3., 3),
        (2., 1.5, 2., 0),
        (3.25, 0.2, (25. - 4.8_f64.powi(2)).sqrt(), 1),
    ] {
        let band = Band {
            turns: 0,
            b: 7.,
            h: 0.,
            along: Iv::new(-limit, limit),
            across: Iv::new(-0.5, rim),
            base: 2.,
            taper: 0.,
            rise: 1.,
            flanks: [[-0.125, 0.], [0.125, 0.]],
        };
        let project = |angles, budget| band.projected(5., 0., angles, tol::LINEAR / 10., budget);
        assert!(project(path, 0).is_none());
        for angles in [path, [[TAU, 0.], [-TAU / 4., 0.]]] {
            let arcs = project(angles, super::super::MOST).unwrap();
            // Extending the shaft past pi-1/8 allows a second lift
            // at each end of the motion. Keep both extra arcs.
            let y_min = 5. - rim;
            let count =
                if limit > TAU / 2. - 0.125 && (25. - y_min * y_min).sqrt() > TAU / 2. - 0.125 {
                    3
                } else {
                    1
                };
            assert_eq!(arcs.inside.len(), count);
            assert_eq!(arcs.outside_bound.len(), count);
            let inner = arcs.inside[count / 2];
            let outer = arcs.outside_bound[count / 2];
            assert!(encloses(outer, inner));
            for right in [false, true] {
                let target = if right {
                    Iv::new(inner.hi, outer.hi)
                } else {
                    Iv::new(outer.lo, inner.lo)
                };
                let candidates = arcs
                    .ends
                    .iter()
                    .filter(|e| e.right == right && e.range.meet(target).is_some())
                    .collect::<Vec<_>>();
                assert!(candidates.iter().all(|e| e.owners[owner]));
                let (alpha, spin, image, radial) =
                    band.contact_root(5., 0., angles, &candidates).unwrap();
                let signed = if right { x } else { -x };
                assert_eq!(radial, owner == 1);
                assert!(image.meet(target).is_some());
                assert!((5. * alpha.mid().cos() - signed).abs() < tol::LINEAR);
                assert!(
                    (spin.mid() - (TAU / 2. - signed + if right { -0.125 } else { 0.125 })).abs()
                        < tol::ANGULAR
                );
            }
        }
    }
}
