impl Net<'_> {
    fn join_jobs(&self, p: Point3, c: &Contact, e: usize, out: &mut Vec<(Slot, Job)>) {
        let [f, g] = self.edges[e].faces;
        if self.edges[e].side.is_none() || self.eased(e).is_some() {
            return;
        }
        for a in self.grazes(f) {
            for b in self.grazes(g) {
                let sys = Sys::Cross(a.min(b), a.max(b));
                let sheets = self.sheets_of(sys);
                let Some([x, y]) = self
                    .inverse(sheets[0], c.tau, c.y, None)
                    .zip(self.inverse(sheets[1], c.tau, c.y, None))
                    .map(|(x, y)| [x, y])
                else {
                    continue;
                };
                // Both sheets must actually pass through this contact.
                if sheets
                    .iter()
                    .zip([x, y])
                    .any(|(&s, q)| self.sheets[s].point(q).is_none_or(|v| v.dist(p) > SAME))
                {
                    continue;
                }
                for i in 0..2 {
                    if let Some(w) = self.joined_fold(sys, e, i, [x, y])
                        && w.p.dist(p) <= SAME
                        && self
                            .contacts(sys, &w)
                            .is_some_and(|cs| cs.iter().all(|at| self.same(p, c, at)))
                    {
                        let slot = Slot {
                            sys,
                            way: Vec3::ZERO,
                            by: vec![],
                        };
                        out.push((slot, Job::Part(sys, Pinch::Join(e, i), w)));
                    }
                }
            }
        }
    }

    /// At a smooth join the normal agrees, but the normal curvature
    /// across the edge can jump. One grazing sheet can fold at the
    /// edge while its neighbor is regular.
    fn joined_fold(&self, sys: Sys, e: usize, i: usize, q: [Vec2; 2]) -> Option<Node> {
        let sheets = self.sheets_of(sys);
        let (s, other) = (sheets[i], sheets[1 - i]);
        let (f, g) = (self.face_of(s)?, self.face_of(other)?);
        let w = self.onto(Sys::On(s, Con::Side(e)), [q[i]; 2], &[(0, Con::Bend(f))])?;
        let (t, y) = self.sheets[s].generator(w.q[0])?;
        if !self.on_edge(e, y) {
            return None;
        }
        let mut pair = q;
        pair[i] = w.q[0];
        pair[1 - i] = self.inverse(other, t, y, Some(q[1 - i]))?;
        let (u, x) = self.sheets[other].generator(pair[1 - i])?;
        if x.dist(y) > SAME
            || self.carve.speed(w.p) * (t - u).abs() > SAME
            || self.con(other, pair[1 - i], Con::Bend(g))?.0 <= 0.
        {
            return None;
        }
        self.node(sys, pair)
    }

    /// Predict the two grazing contacts a signed time d apart. The
    /// first face's inverse height at the second contact starts as
    /// a d²/2 + c d³/6. The second contact is O(d²) past the join
    /// (its nonzero bend cancels the O(d²) normal speed), so replacing
    /// its face by the first changes height only by O(d⁴). Thus
    /// a = -c d/3 to first order. Require the actual crossing after
    /// prediction, including its two charts and the order of contact.
    fn step_from_join(&self, sys: Sys, w: Node, e: usize, i: usize, h: f64) -> Option<Node> {
        let sheets = self.sheets_of(sys);
        let (s, other) = (sheets[i], sheets[1 - i]);
        let f = self.face_of(s)?;
        let t = self.sheets[s].instant(w.q[i])?.0;
        let pose = self.carve.motion.pose_jet(Jet::var(2, t))?;
        let y = pose.back_vector(Jet3::constant(w.p) - pose.t);
        let c = self.level(f, y).0.d([0, 0, 3]);
        let crossing = self.over_side(e, self.edges[e].side.as_ref()?, y).grad()[2];
        if c == 0. || crossing == 0. {
            return None;
        }
        let d = (h / self.carve.speed(w.p)).copysign(-c);
        let (_, a) = self.con(s, w.q[i], Con::Bend(f))?;
        let (_, b) = self.con(s, w.q[i], Con::Side(e))?;
        let det = a.x * b.y - a.y * b.x;
        let da = -c * d / 3.;
        let db = -crossing * d;
        let dq = Vec2::new(da * b.y - db * a.y, db * a.x - da * b.x) * (1. / det);
        if !dq.x.is_finite() || !dq.y.is_finite() {
            return None;
        }
        let mut q = w.q;
        q[i] = q[i] + dq;
        let first = self.sheets[s].instant(q[i])?.0;
        let second = first + d;
        if !(0.0..=1.0).contains(&first) || !(0.0..=1.0).contains(&second) {
            return None;
        }
        let p = self.sheets[s].point(q[i])?;
        let x = self.carve.pose(second).inverse().point(p);
        q[1 - i] = self.inverse(other, second, x, Some(q[1 - i]))?;
        let (j, time) = if (first - t).abs() > (second - t).abs() {
            (i, first)
        } else {
            (1 - i, second)
        };
        let z = self.onto(sys, q, &[(j, Con::Tau(time))])?;
        let times = self.contacts(sys, &z)?;
        ((times[1 - i].tau - times[i].tau) * d > 0.
            && z.p.dist(w.p) > SAME
            && self.charted(sys, &z))
        .then_some(z)
    }
}
