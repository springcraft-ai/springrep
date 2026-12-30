// Bound the axial coordinate of a polygon in the wall chart. Checking
// its vertices on the carrier alone misses the bow of each UV chord.
// Subtract an affine function, whose range on a chord is the hull of
// its endpoint values, then bound the residual by its control hull.
impl Wall<'_> {
    fn axial_polygon(&self, points: &[crate::math::Vec2]) -> Option<Iv> {
        self.axial_neighborhood(points, 0.)
    }

    // Include points in the finite chart within `pad` in each
    // coordinate. Only the affine part needs enlarging: the residual
    // already covers the whole chart.
    fn axial_neighborhood(&self, points: &[crate::math::Vec2], pad: f64) -> Option<Iv> {
        if !pad.is_finite() || pad < 0. {
            return None;
        }
        let n = self.surface;
        let (k, degree, count, (a, b)) = if self.along_v {
            (n.knots().1, n.degrees().1, n.counts().1, n.domain().0)
        } else {
            (n.knots().0, n.degrees().0, n.counts().0, n.domain().1)
        };
        if degree == 0 || points.is_empty() || a >= b {
            return None;
        }
        let first = k
            .partition_point(|&t| t < self.domain.lo)
            .saturating_sub(degree + 1);
        let last = k
            .partition_point(|&t| t <= self.domain.hi)
            .min(count)
            .checked_sub(1)?;
        let x = |i: usize, j: usize| {
            n.control_points()[if self.along_v {
                j * count + i
            } else {
                2 * i + j
            }]
            .x
        };
        // Linear precision: the coefficients of t are the means of
        // the interior knots of the basis supports (Piegl and Tiller,
        // The NURBS Book, ch. 2). The two slopes are only proposals.
        let p = Iv::point;
        let mean = |i: usize| {
            k[i + 1..=i + degree]
                .iter()
                .fold(p(0.), |s, &t| s.add(p(t)))
                .div(p(degree as f64))
        };
        let rate = (x(last, 0) - x(first, 0)) / (mean(last)?.mid() - mean(first)?.mid());
        let slope = (x(first, 1) - x(first, 0)) / (b - a);
        let model = |t: Iv, s: f64| t.scale(rate).add(p(s).scale(slope));
        let mut residual: Option<Iv> = None;
        for i in first..=last {
            let t = mean(i)?;
            for (j, s) in [a, b].into_iter().enumerate() {
                let r = p(x(i, j)).sub(model(t, s));
                if !bounded(r) {
                    return None;
                }
                residual = Some(residual.map_or(r, |h| h.hull(r)));
            }
        }
        let mut span: Option<Iv> = None;
        for q in points {
            let (t, s) = if self.along_v { (q.y, q.x) } else { (q.x, q.y) };
            if !(self.domain.lo <= t && t <= self.domain.hi && a <= s && s <= b) {
                return None;
            }
            let at = model(p(t), s);
            if !bounded(at) {
                return None;
            }
            span = Some(span.map_or(at, |h| h.hull(at)));
        }
        let mut range = span?.add(residual?);
        if pad > 0. {
            range = range.spread(p(rate.abs()).add(p(slope.abs())).scale(pad).hi);
        }
        bounded(range).then_some(range)
    }
}

impl MatchedWall {
    // Bound the displacement from the comparison cap to any constrained
    // local minimum within LINEAR of its trimming curve. This is a
    // geometric bound; a projection algorithm must still check its foot.
    fn foot_bound(&self, wall: &Wall<'_>, curve: f64) -> Option<f64> {
        use std::f64::consts::TAU;
        let p = Iv::point;
        let m = &self.model;
        let [position, velocity] = self.errors;
        let [[d, w], [e, v]] = m.rails;
        let dw = p(v).sub(p(w));
        let dd = p(e).sub(p(d));
        let (a, b) = if wall.along_v {
            wall.surface.domain().0
        } else {
            wall.surface.domain().1
        };
        let fraction = Iv::new(a, b)
            .sub(p(wall.across.lo))
            .div(p(wall.across.hi).sub(p(wall.across.lo)))?;
        // Include the entire transverse extension. The error along
        // each ruling is affine, with known bounds at fractions 0,1.
        let weight = p(1.).sub(fraction.scale(2.)).mag().max(1.);
        let error = p(position).scale(weight);
        let near = p(curve).add(error);
        if !(curve >= 0. && bounded(near) && near.hi <= tol::LINEAR) {
            return None;
        }
        let angle = |t: Iv| p(m.start).add(t.scale(m.rate));
        let span = Iv {
            lo: angle(p(wall.domain.lo)).hi,
            hi: angle(p(wall.domain.hi)).lo,
        };
        let target = wall.ends.div(p(m.rise))?.sub(Iv::new(w, v));
        if !bounded(span) || !bounded(target) || !span.holds_inside(target) {
            return None;
        }
        let x = angle(wall.domain)
            .add(p(w))
            .add(dw.mul(fraction))
            .scale(m.rise);
        let radius = p(m.base)
            .add(x.scale(m.slope))
            .add(p(d))
            .add(dd.mul(fraction));
        // A minimizer belongs to the retained spans: the curve is
        // within LINEAR of the end plane and finite_strip includes
        // all control hulls meeting the doubled band. Compare with
        // the spline point W at the ideal cap parameters.
        let sep = p(tol::LINEAR).add(error).scale(2.);
        if !bounded(radius) || radius.lo <= sep.hi {
            return None;
        }
        // Integrate the angle gradient on the chord between ideal
        // images. Axial separation excludes all other windings.
        let da = sep.div(p(radius.lo).sub(sep))?;
        let phase = sep.div(p(m.rise))?.add(da);
        let width = p(fraction.hi).sub(p(fraction.lo));
        let lift = phase.add(width.scale(dw.mag()));
        if !bounded(lift) || lift.hi >= TAU.next_down() {
            return None;
        }
        let ds = if dw.mig() > dd.mig() {
            phase.div(p(dw.mig()))?
        } else {
            sep.add(sep.scale(m.slope.abs())).div(p(dd.mig()))?
        };
        // On the straight parameter path to W, ideal X and radius
        // are affine. Bound its second derivative and the first
        // derivative of the error along every intervening knot span.
        let bend = radius.mul(da.sqr()).add(sep.mul(da).scale(2.));
        let speed = p(velocity)
            .scale(weight)
            .div(p(m.rate))?
            .mul(da)
            .add(ds.scale(position).scale(2.));
        // At a foot F of Q the one-sided derivative toward W has
        // (F-Q) dot S' >= 0. Replacing S' by W-F costs at most
        // bend/2 + 2 speed. Expand |W-Q|² to bound |W-F|².
        let slack = bend.scale(0.5).add(speed.scale(2.)).scale(2. * tol::LINEAR);
        let mut square = near.sqr().add(slack);
        if !bounded(square) {
            return None;
        }
        square.lo = square.lo.max(0.);
        let reach = square.sqrt()?.add(error);
        (bounded(reach) && reach.hi <= tol::LINEAR).then_some(reach.hi)
    }
}
