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
