// The cutter lies above an annulus. Give the least vertical
// separation at its two radii (linear between them) and the most
// anywhere. These are bounds in the frame of the two axes.
struct Annulus {
    radii: Iv,
    near: [f64; 2],
    far: f64,
}

#[derive(Debug, PartialEq)]
enum LowerEnd {
    Decreasing,
    // Compare both endpoints and the descending zero, if any.
    ConcaveSlope,
}

impl Band {
    // On the upper cylindrical flank below the shaft, seek an
    // interior maximum with x>0 and 0<Y<b. The opposite radial
    // end at Y>b can meet a motion stop without an interior witness.
    // It is handled separately and cannot block this root search.
    fn face_stationary(&self, rho: f64, z: f64, path: [[f64; 2]; 2]) -> Option<[Iv; 3]> {
        let (alpha, image) = self.stationary_image(rho, z, path)?;
        Some([alpha, image.spin, image.angle])
    }

    fn stationary_image(&self, rho: f64, z: f64, path: [[f64; 2]; 2]) -> Option<(Iv, TipImage)> {
        let p = Iv::point;
        if !(self.taper == 0.
            && self.b > 0.
            && rho > self.b
            && z < self.h
            && path[0][1] > path[0][0]
            && path[1][0] > path[1][1])
        {
            return None;
        }
        let x = p(rho).sqr().sub(p(self.b).sqr()).sqrt()?;
        let stop = angle(x, p(self.b))?;
        let chart = Iv::new(0., stop.hi);
        let projected =
            self.projected_in(chart, rho, z, path, crate::tol::ANGULAR, super::super::MOST)?;
        let candidates = projected
            .ends
            .iter()
            .filter(|e| e.right && e.owners[3])
            .collect::<Vec<_>>();
        let (alpha, spin, world, radial) = self.contact_root(rho, z, path, &candidates)?;
        let turn = candidates.first()?.turn;
        let time = Iv::new(path[0][0], path[0][1]);
        (!radial
            && alpha.lo > 0.
            && alpha.hi < stop.lo
            && candidates.iter().all(|e| e.turn == turn))
        .then_some((
            alpha,
            TipImage {
                turn: i32::try_from(turn).ok()?,
                spin,
                angle: world,
                interior: time.holds_inside(spin),
            },
        ))
    }

    // On the cylindrical tip put q=-t, Y=b-t, x²=rho²-Y²,
    // a²=T²-t². The upper phase derivative in q there is
    // F=(N-Y/rise)/x + m*t/T - a/T². As the section widens,
    // F'=(rho²/rise-N*Y)/x³ + m/T + t/(a*T²).
    // A change from negative to positive moves the maximum off
    // the radial end when face_extrema has proved descending zeros.
    // This concerns the uncut flank; time limits and adjacent
    // periods can still hide it.
    fn face_switch(&self, rho: f64, near: f64, ratio: Iv) -> Option<[Iv; 2]> {
        let p = Iv::point;
        let tip = p(self.base).add(p(self.across.hi));
        let m = self.flanks[0][1];
        if !(self.taper == 0.
            && self.rise > 0.
            && ratio.lo > 0.
            && m > 0.
            && rho > self.b
            && self.b > tip.hi
            && tip.lo > near
            && near > 0.
            && finite(ratio)
            && finite(self.along))
        {
            return None;
        }
        let rr = p(rho).sqr();
        let tt = tip.sqr();
        let height = |t: Iv| tt.sub(t.sqr()).sqrt();
        let mut span = Iv::new(0., tt.sub(p(near).sqr()).sqrt()?.lo);
        let at = |t: Iv| {
            let y = p(self.b).sub(t);
            let x = rr.sub(y.sqr()).sqrt()?;
            let a = height(t)?;
            let f = ratio
                .sub(y.div(p(self.rise))?)
                .div(x)?
                .add(t.scale(m).div(tip)?)
                .sub(a.div(tt)?);
            Some((x, y, a, f))
        };
        if !(at(p(0.))?.3.hi < 0. && at(p(span.hi))?.3.lo > 0.) {
            return None;
        }
        for _ in 0..f64::MANTISSA_DIGITS {
            let (x, y, a, _) = at(span)?;
            let slope = rr
                .div(p(self.rise))?
                .sub(ratio.mul(y))
                .div(x.sqr().mul(x))?
                .add(p(m).div(tip)?)
                .add(span.div(a.mul(tt))?);
            if slope.lo <= 0. || !finite(slope) || !self.along.holds_inside(x) {
                return None;
            }
            let mid = p(span.mid());
            let root = mid.sub(at(mid)?.3.div(slope)?);
            let next = span.meet(root)?;
            let (x, y, sep, _) = at(next)?;
            let width = |q: Iv| p(q.hi).sub(p(q.lo)).sqr();
            let size = width(x).add(width(y)).add(width(sep));
            if span.holds_inside(root) && size.hi <= p(crate::tol::LINEAR / 10.).sqr().lo {
                // The shaft spin also changes the table angle. Bound
                // its image before stopping; a full lift adds a constant.
                let spin = angle(next.neg(), sep.neg())?.sub(x.div(p(self.rise))?);
                let world = angle(x, y)?.sub(spin.div(ratio)?);
                let travel = width(world).mul(rr).add(width(sep));
                if travel.hi <= p(crate::tol::LINEAR / 10.).sqr().lo {
                    return Some([next, sep]);
                }
            }
            span = next;
        }
        None
    }

    // Count candidates on the unclipped phase curves. The finite
    // motion can impose additional ends and another period can hide
    // the result. No derivative of the source fit is inferred here.
    fn face_extrema(&self, stock: Annulus, ratio: Iv) -> Option<LowerEnd> {
        use crate::numeric::iv::{Ad, D2};
        let p = Iv::point;
        let Annulus {
            radii,
            near: [a, b],
            far,
        } = stock;
        let [[_, upper], [_, lower]] = self.flanks;
        let least = a.min(b);
        if ![radii, ratio, self.along, self.across]
            .into_iter()
            .all(finite)
            || ![
                a, b, far, self.base, self.taper, self.rise, self.b, upper, lower,
            ]
            .into_iter()
            .all(f64::is_finite)
            || !(radii.lo > 0.
                && radii.hi > radii.lo
                && least > 0.
                && far >= a.max(b)
                && self.along.lo >= 0.
                && self.taper >= 0.
                && self.rise > 0.
                && upper > 0.
                && lower < 0.
                && ratio.lo > 0.)
        {
            return None;
        }
        let reach = p(self.base)
            .add(p(self.along.hi).scale(self.taper))
            .add(p(self.across.hi));
        if !(reach.hi > 0. && reach.hi < self.b) {
            return None;
        }
        let slope = p(b).sub(p(a)).div(p(radii.hi).sub(p(radii.lo)))?;
        let separation = Iv::new(least, far);
        // A split proposal only. On the left require the lower
        // phase to decrease. On the right require its derivative
        // to be strictly concave throughout, even away from zeros.
        let split = if self.taper == 0. {
            reach.hi
        } else {
            (least * 0.5).min(reach.hi)
        };
        let mut stack = vec![[radii, Iv::new(-reach.hi, split), separation]];
        if split < reach.hi {
            stack.push([radii, Iv::new(split, reach.hi), separation])
        }
        let mut kind = LowerEnd::Decreasing;
        for _ in 0..super::super::MOST {
            let Some(cell @ [rho, q, h]) = stack.pop() else {
                return Some(kind);
            };
            if h.hi < p(a).add(rho.sub(p(radii.lo)).mul(slope)).lo {
                continue;
            }
            // Y=b+q, x²=rho²-Y², r²=q²+h². For x positive the
            // radial offset r-base-taper*x is strictly convex:
            // its second derivative is h²/r³+taper*rho²/x³.
            let y = q.add(p(self.b));
            let x2 = rho.sqr().sub(y.sqr());
            if x2.hi < 0. {
                continue;
            }
            let x = Iv::new(x2.lo.max(0.), x2.hi).sqrt()?;
            if self.along.meet(x).is_none() {
                continue;
            }
            let r2 = q.sqr().add(h.sqr());
            let delta = r2.sqrt()?.sub(p(self.base)).sub(x.scale(self.taper));
            if delta.lo > self.across.hi {
                continue;
            }
            let proof = || -> Option<LowerEnd> {
                if !self.along.holds_inside(x) || delta.lo <= self.across.lo {
                    return None;
                }
                // Differentiate the scaled angular ends in q:
                // (N-Y/rise)/x - h/r² - flank*(q/r+taper*Y/x).
                let fixed = |v| D2 {
                    v,
                    ..D2::constant(0.)
                };
                let t = D2::var(q.lo, q.hi);
                let y = t.plus(self.b);
                let ix = fixed(rho.sqr()).sub(y.mul(y)).root()?.inverse()?;
                let square = t.mul(t).add(fixed(h.sqr())).within(r2);
                let c = fixed(ratio)
                    .sub(y.mul(fixed(p(self.rise).recip()?)))
                    .mul(ix)
                    .sub(fixed(h).mul(square.inverse()?));
                let d = t
                    .mul(square.root()?.inverse()?)
                    .add(y.mul(ix).scale(self.taper));
                let top = c.sub(d.scale(upper));
                let bottom = c.sub(d.scale(lower));
                if ![top.v, top.d, bottom.v, bottom.dd].into_iter().all(finite) {
                    return None;
                }
                // All upper zeros must cross downwards. Two would
                // require another zero between them crossing upwards.
                if top.v.holds_zero() && top.d.hi >= 0. {
                    return None;
                }
                if q.hi <= split {
                    (bottom.v.hi < 0.).then_some(LowerEnd::Decreasing)
                } else {
                    (bottom.dd.hi < 0.).then_some(if bottom.v.hi < 0. {
                        LowerEnd::Decreasing
                    } else {
                        LowerEnd::ConcaveSlope
                    })
                }
            };
            if let Some(bound) = proof() {
                if bound == LowerEnd::ConcaveSlope {
                    kind = bound
                }
                continue;
            }
            let i = (0..3).max_by(|&i, &j| cell[i].rad().total_cmp(&cell[j].rad()))?;
            let w = cell[i];
            let mid = w.mid();
            if !(w.lo < mid && mid < w.hi) {
                return None;
            }
            for half in [Iv::new(w.lo, mid), Iv::new(mid, w.hi)] {
                let mut child = cell;
                child[i] = half;
                stack.push(child);
            }
        }
        None
    }
}

#[test]
fn the_upper_flank_leaves_the_tip_at_a_stationary_contact() {
    let mut band = Band {
        turns: 0,
        b: 10.,
        h: 0.,
        along: Iv::new(0., 25.),
        across: Iv::new(-1., 1.),
        base: 4.,
        taper: 0.,
        rise: 1.,
        flanks: [[-1., 4. / 15.], [1., -0.25]],
    };
    // t=3, a=4, Y=N=7, x=24. The remaining terms are both 4/25.
    let ratio = Iv::point(7.);
    let [t, a] = band.face_switch(25., 2., ratio).unwrap();
    assert!(t.holds_inside(Iv::point(3.)) && a.holds_inside(Iv::point(4.)));
    let path = [[0., TAU], [0., -TAU / 7.]];
    let (z, cut) = band.face_tip(25., 2., path).unwrap();
    assert!(z.holds_inside(Iv::point(-4.)) && cut.radius.holds_inside(Iv::point(25.)));
    let [image] = cut.images.as_slice() else {
        panic!()
    };
    let spin = (-4_f64).atan2(-3.) - 24. - 1. + 4. / 15. + 5. * TAU;
    assert!(image.interior && image.turn == 5 && image.spin.holds_inside(Iv::point(spin)));
    let phi = 7_f64.atan2(24.) - spin / 7.;
    assert!(image.angle.holds_inside(Iv::point(phi)));
    let (_, radial) = band.face_radial(25., 3., true, path).unwrap();
    assert_eq!(radial.images.len(), 1);
    assert!(radial.images[0].angle.holds_inside(Iv::point(phi)));
    // At first touch x=24, Y=10, theta=-pi/2 on both flanks.
    for right in [true, false] {
        let (z, cut) = band.face_radial(26., 0., right, path).unwrap();
        assert!(z.holds_inside(Iv::point(-5.)));
        let [image] = cut.images.as_slice() else {
            panic!()
        };
        let flank = if right { -1. + 4. / 15. } else { 1. - 0.25 };
        let spin = -TAU / 4. - 24. + flank + f64::from(image.turn) * TAU;
        assert!(image.interior && image.spin.holds_inside(Iv::point(spin)));
    }
    assert!(band.face_radial(13., 3., false, path).is_none());
    assert!(band.face_radial(25., 5., true, path).is_none());
    assert!(band.face_radial(25., -1., true, path).is_none());
    assert!(band.face_switch(25., 4.5, ratio).is_none());
    assert!(band.face_switch(25., 2., Iv::point(20.)).is_none());
    band.along.hi = 24.;
    assert!(band.face_switch(25., 2., ratio).is_none());
}

#[test]
fn a_radial_stop_does_not_block_the_opposite_stationary_contact() {
    // At height -4 the radius-six tip reaches q=sqrt(20).
    // Set the flank intercept so this point meets a time stop.
    let q = 20_f64.sqrt();
    let x = (25_f64.powi(2) - (10. + q).powi(2)).sqrt();
    let intercept = x - (-4_f64).atan2(q) - 3. * TAU + 2. * 0.25;
    let band = Band {
        turns: 0,
        b: 10.,
        h: 0.,
        along: Iv::new(0., 26.),
        across: Iv::new(-1., 2.),
        base: 4.,
        taper: 0.,
        rise: 1.,
        flanks: [[-1., 4. / 15.], [intercept, -0.25]],
    };
    let path = [[0., TAU], [0., -TAU / 7.]];
    let (_, radial) = band.face_radial(25., q, false, path).unwrap();
    let [start, finish] = radial.images.as_slice() else {
        panic!()
    };
    assert!(!start.interior && !finish.interior);
    assert_eq!((start.turn, finish.turn), (3, 4));
    // At q=-3, Y=N=7, x=24, r=5. The phase derivative is
    // zero strictly inside the flank, at radial offset one.
    let spin = (-4_f64).atan2(-3.) - 24. - 1. + 4. / 15. + 5. * TAU;
    let phi = 7_f64.atan2(24.) - spin / 7.;
    let [alpha, time, world] = band.face_stationary(25., -4., path).unwrap();
    assert!(alpha.holds_inside(Iv::point(7_f64.atan2(24.))));
    assert!(time.holds_inside(Iv::point(spin)) && world.holds_inside(Iv::point(phi)));
    assert!(band.face_stationary(25., -7., path).is_none());
}

#[test]
fn a_face_cut_clear_of_the_shaft_ends_has_ordered_extrema() {
    let mut band = Band {
        turns: 0,
        b: 12.,
        h: 0.,
        along: Iv::new(0., 20.),
        across: Iv::new(-1., 1.),
        base: 4.,
        taper: 0.,
        rise: 1.,
        flanks: [[-1., 0.25], [1., -0.25]],
    };
    let stock = || Annulus {
        radii: Iv::new(17., 19.),
        near: [4.9, 4.95],
        far: 6.,
    };
    // At r <= 5 and h >= 4.9, |q| < 1 and x > 10.
    // Both slopes are below 1/10 - 4.9/25 + 1/(4*4.9).
    let n = Iv::point(12.);
    assert_eq!(band.face_extrema(stock(), n), Some(LowerEnd::Decreasing));
    assert!(band.face_extrema(stock(), Iv::ZERO).is_none());
    band.along = Iv::new(0., 13.);
    // At rho=sqrt(12²+13²), q=0, the end itself is in reach.
    assert!(band.face_extrema(stock(), n).is_none());
}
