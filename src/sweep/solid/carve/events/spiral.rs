// Both rails turn by the same angle. Their axial separation and
// radial offsets from the cone are constant along a ruling.
struct Spiral {
    axis: Vec3,
    base: f64,
    slope: f64,
    rise: f64,
    rails: [[f64; 2]; 2],
    start: f64,
    rate: f64,
}

struct MatchedWall {
    index: usize,
    reversed: bool,
    reach: f64,
    model: Spiral,
    errors: [f64; 2],
}

impl MatchedWall {
    // At fixed x, use (w,d) = (x/rise - theta, r - base - slope*x).
    // Require the actual side to turn strictly about the comparison
    // quadrilateral's centre, including either limit at a knot.
    // The short joins between different charts are separate.
    fn section_direction(&self, ends: Iv, corners: [[f64; 2]; 4]) -> Option<()> {
        let s = &self.model;
        let p = Iv::point;
        let [error, speed] = self.errors.map(p);
        let rise = p(s.rise);
        let advance = rise.scale(s.rate).sub(speed);
        let [[d, w], [f, v]] = s.rails;
        let dw = p(v).sub(p(w));
        let dd = p(f).sub(p(d));
        let r = p(s.base)
            .add(ends.spread(error.hi).scale(s.slope))
            .add(Iv::new(d, f));
        let lower = r.sub(error);
        if !(advance.lo > 0. && lower.lo > 0. && rise.lo > 0.) {
            return None;
        }
        // u runs from rail to rail, t along the screw. At fixed x,
        // t' = -X_u/X_t. The error in X_u is at most the sum of
        // the two rail errors. Hence |rise*(rate*t'+dw)| <= e.
        let time = rise.scale(dw.mag()).add(error.scale(2.)).div(advance)?;
        let e = error.scale(2.).add(time.mul(speed));
        let dr = e.scale(s.slope.abs()).add(e);
        let tangent = e.add(e.mul(r).div(rise)?).add(error.scale(dw.mag()));
        // Compare the transverse velocity with (dd,-dw*radius).
        // The rotation of the radial frame is at most error/lower
        // by integration of the angular gradient along the gap.
        let rotate = p(dd.mag())
            .add(dr)
            .add(r.add(error).scale(dw.mag()))
            .add(tangent)
            .mul(error)
            .div(lower)?;
        let radial = dr.add(rotate);
        let angular = tangent.add(rotate).div(lower)?;
        let pos_d = error.add(error.scale(s.slope.abs()));
        let pos_w = error.div(rise)?.add(error.div(lower)?);
        let centre = |i: usize| {
            corners
                .iter()
                .fold(Iv::ZERO, |a, c| a.add(p(c[i])))
                .scale(0.25)
        };
        let (a, b) = (centre(0), centre(1));
        let (x, y) = (p(w).sub(b), p(d).sub(a));
        let det = x.mul(dd).sub(y.mul(dw));
        let oriented = if self.reversed { det.scale(-1.) } else { det };
        // The comparison determinant is constant along a segment.
        let loss = pos_w
            .scale(dd.mag())
            .add(pos_d.scale(dw.mag()))
            .add(radial.mul(p(x.hull(p(v).sub(b)).mag()).add(pos_w)))
            .add(angular.mul(p(y.hull(p(f).sub(a)).mag()).add(pos_d)));
        (bounded(oriented) && bounded(loss) && oriented.lo > loss.hi).then_some(())
    }
}

#[test]
fn a_section_turns_about_its_centre_on_either_chart_orientation() {
    let corners = [[-1., 2.], [-1., 4.], [1., 3.5], [1., 2.5]];
    let ends = Iv::new(-1., 1.);
    for i in 0..4 {
        let mut side = MatchedWall {
            index: i,
            reversed: false,
            reach: 0.,
            errors: [tol::LINEAR; 2],
            model: Spiral {
                axis: Vec3::ZERO,
                base: 4.,
                slope: 0.25,
                rise: 2.,
                rails: [corners[i], corners[(i + 1) % 4]],
                start: 0.,
                rate: 0.5,
            },
        };
        side.section_direction(ends, corners).unwrap();
        side.model.rails.swap(0, 1);
        assert!(side.section_direction(ends, corners).is_none());
        side.reversed = true;
        side.section_direction(ends, corners).unwrap();
        side.errors[1] = 1.;
        assert!(side.section_direction(ends, corners).is_none());
        side.errors = [0., 0.];
        side.model.rails = [[-1., 3.], [1., 3.]];
        assert!(side.section_direction(ends, corners).is_none());
    }
}

impl Wall<'_> {
    // On each knot span interpolate the difference at eight Chebyshev
    // roots. The spline contributes no eighth derivative. The norm of
    // the interpolation operator is bounded by 1 + 2 ln(8)/pi < 3
    // (Trefethen, Approximation Theory and Approximation Practice).
    // Bound the derivative independently, including both knot limits.
    fn correspondence(&self, model: &Spiral) -> Option<[f64; 2]> {
        let n = self.surface;
        let (ku, kv) = n.knots();
        let (p, q) = n.degrees();
        let (nu, nv) = n.counts();
        let (k, p, count, (l, h)) = if self.along_v {
            (kv, q, nv, n.domain().0)
        } else {
            (ku, p, nu, n.domain().1)
        };
        if !(1..=7).contains(&p) || model.axis.x != 0. || model.rate <= 0. || model.rise <= 0. {
            return None;
        }
        let val = Iv::point;
        let rate = val(model.rate);
        let dx = rate.scale(model.rise);
        let dr = dx.scale(model.slope);
        let point = |i: usize, j: usize| {
            Iv3::point(
                n.control_points()[if self.along_v {
                    count * j + i
                } else {
                    2 * i + j
                }],
            )
        };
        let mut errors = [0_f64; 2];
        let mut cursor = self.domain.lo;
        for i in p..count {
            let (a, b) = (k[i], k[i + 1]);
            if a == b || b <= self.domain.lo || a >= self.domain.hi {
                continue;
            }
            if a != cursor || b > self.domain.hi {
                return None;
            }
            cursor = b;
            let length = val(b).sub(val(a));
            let half_angle = length.mul(rate).scale(0.5);
            let mut factor = val(1. / 128.);
            for j in 1..=8 {
                factor = factor.mul(half_angle).div(val(j as f64))?;
            }
            for (side, [d, w]) in [self.across.lo, self.across.hi]
                .into_iter()
                .zip(model.rails)
            {
                let u = val(side).sub(val(l)).div(val(h).sub(val(l)))?;
                let rail = |j| point(j, 0).scale(val(1.).sub(u)).add(point(j, 1).scale(u));
                let axial = |theta: Iv| theta.add(val(w)).scale(model.rise);
                let radius = |x: Iv| val(model.base).add(val(d)).add(x.scale(model.slope));
                let angle = |t: Iv| t.mul(rate).add(val(model.start));
                let r = radius(axial(angle(Iv::new(a, b))));
                if !bounded(r) || r.lo <= 0. {
                    return None;
                }
                // For affine r(theta), |(r exp(i theta))^(m)| is
                // at most |r|+m|dr/dtheta|. The first coordinate
                // is affine. The monic root polynomial on [-1,1]
                // has maximum magnitude 2^(1-8).
                let radial = val(model.rise).scale(model.slope.abs());
                let rem = [
                    r.add(radial.scale(8.)).mul(factor),
                    r.add(radial.scale(9.)).mul(factor).mul(rate),
                ];
                let mut ctrl = [Iv3::ZERO; 8];
                let mut deriv = [Iv3::ZERO; 7];
                for j in 0..=p {
                    let z = i - p + j;
                    ctrl[j] = rail(z);
                    if j > 0 {
                        let den = val(k[z + p]).sub(val(k[z]));
                        deriv[j - 1] = ctrl[j].sub(ctrl[j - 1]).scale(val(p as f64).div(den)?);
                    }
                }
                for j in 0..8 {
                    let beta = val(std::f64::consts::PI).scale((2 * j + 1) as f64 / 16.);
                    let t = val(a).add(length.mul(val(1.).add(beta.cos())).scale(0.5));
                    let theta = angle(t);
                    let (c, s) = (theta.cos(), theta.sin());
                    let x = axial(theta);
                    let r = radius(x);
                    let ideal = [
                        Iv3([x, r.mul(c), r.mul(s)]).add(Iv3::point(model.axis)),
                        Iv3([
                            dx,
                            dr.mul(c).sub(rate.mul(r).mul(s)),
                            dr.mul(s).add(rate.mul(r).mul(c)),
                        ]),
                    ];
                    // Active basis functions on this span, by the
                    // Cox-de Boor recurrence (The NURBS Book, ch. 2).
                    let mut row = [Iv::ZERO; 8];
                    row[0] = val(1.);
                    for level in 0..=p {
                        if level >= p - 1 {
                            let order = p - level;
                            let controls = if order == 0 { &ctrl[..] } else { &deriv[..] };
                            let mut y = Iv3::ZERO;
                            for m in 0..=level {
                                y = y.add(controls[m].scale(row[m]))
                            }
                            let residual = y.sub(ideal[order]);
                            if !residual.0.into_iter().all(bounded) || !bounded(rem[order]) {
                                return None;
                            }
                            let bound = val(residual.mag()).scale(3.).add(rem[order]);
                            if !bounded(bound) {
                                return None;
                            }
                            errors[order] = errors[order].max(bound.hi);
                        }
                        if level == p {
                            break;
                        }
                        let mut next = [Iv::ZERO; 8];
                        for m in 0..=level {
                            let left = val(k[i - level + m]);
                            let right = val(k[i + 1 + m]);
                            let w = row[m].div(right.sub(left))?;
                            next[m] = next[m].add(w.mul(right.sub(t)));
                            next[m + 1] = next[m + 1].add(w.mul(t.sub(left)));
                        }
                        row = next;
                    }
                }
            }
        }
        (cursor == self.domain.hi && self.domain.lo < cursor).then_some(errors)
    }
}

impl Spiral {
    // At a fixed shaft coordinate x, the two rails are evaluated
    // at a common longitudinal parameter on the actual surface.
    // The ideal screw point there differs in x by at most error.
    // Transport it to x at constant transverse fraction. Its radius
    // changes by at most |slope|*error and its azimuth by at most
    // error/rise. This does not require inverting a fitted angle.
    fn section_bound(&self, ends: Iv, error: f64) -> Option<f64> {
        if !bounded(ends) || !(self.rise > 0. && error >= 0.) {
            return None;
        }
        let delta = Iv::new(self.rails[0][0], self.rails[1][0]);
        let radius = Iv::point(self.base).add(ends.scale(self.slope)).add(delta);
        if !bounded(radius) || radius.lo <= error {
            return None;
        }
        let speed = radius
            .div(Iv::point(self.rise))?
            .add(Iv::point(self.slope.abs()));
        let reach = Iv::point(error).mul(Iv::point(1.).add(speed));
        (bounded(reach) && reach.hi < radius.lo).then_some(reach.hi)
    }
}

impl Wall<'_> {
    // Each adjacent pair of corners defines a possible ruling. Recover
    // a starting angle and a rate from endpoint projections. Their
    // error need not be known: verify each proposal over all spans.
    fn candidate(
        &self,
        axis: Vec3,
        base: f64,
        slope: f64,
        rise: f64,
        corners: [[f64; 2]; 4],
        limit: f64,
    ) -> Option<MatchedWall> {
        if !axis.is_finite()
            || ![base, slope, rise, limit].into_iter().all(f64::is_finite)
            || rise <= 0.
            || limit <= 0.
            || !corners.iter().flatten().all(|x| x.is_finite())
        {
            return None;
        }
        let at = |t| {
            if self.along_v {
                self.surface.eval(self.across.lo, t)
            } else {
                self.surface.eval(t, self.across.lo)
            }
        };
        let p = at(self.domain.lo);
        let q = at(self.domain.hi);
        let rate = (q.x - p.x) / (rise * (self.domain.hi - self.domain.lo));
        let mut hit = None;
        for i in 0..4 {
            for reverse in [false, true] {
                let mut rails = [corners[i], corners[(i + 1) % 4]];
                if reverse {
                    rails.swap(0, 1)
                }
                let start = p.x / rise - rails[0][1] - rate * self.domain.lo;
                let model = Spiral {
                    axis,
                    base,
                    slope,
                    rise,
                    rails,
                    start,
                    rate,
                };
                // Endpoint check only rejects proposals. It does not
                // accept a corner or exclude any moving material.
                let theta = start + rate * self.domain.lo;
                let r = base + slope * p.x + rails[0][0];
                let first = axis + Vec3::new(p.x, r * theta.cos(), r * theta.sin());
                if p.dist(first) > limit {
                    continue;
                }
                let Some(errors) = self.correspondence(&model) else {
                    continue;
                };
                let Some(reach) = model.section_bound(self.ends, errors[0]) else {
                    continue;
                };
                if reach > limit {
                    continue;
                }
                if hit.is_some() {
                    return None;
                }
                hit = Some(MatchedWall {
                    index: i,
                    reversed: reverse,
                    reach,
                    model,
                    errors,
                });
            }
        }
        hit
    }
}
