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
