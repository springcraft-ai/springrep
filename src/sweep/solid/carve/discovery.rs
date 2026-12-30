include!("order_starts.rs");
include!("quarter.rs");
impl Net<'_> {
    fn end_curves(&self, s: usize, end: f64) -> Vec<Sys> {
        if self.sheets[s]
            .strip(Vec2::ZERO)
            .is_some_and(|(t, _)| t.value() == end)
        {
            return [true, false]
                .map(|circle| Sys::On(s, Con::CapBranch(end, circle)))
                .to_vec();
        }
        vec![Sys::On(s, Con::Tau(end))]
    }

    fn discover_charts(&mut self, crew: &Crew) -> Result<()> {
        let mut junctions = vec![];
        let mut candidates = vec![];
        let mut regular = vec![];
        for (f, face) in self.faces.iter().enumerate() {
            if face.held || !matches!(face.surface, Surface::Cylinder(_) | Surface::Torus(_)) {
                continue;
            }
            for end in [0., 1.] {
                let Some(cap) = self.cap_sheet(f, end) else {
                    continue;
                };
                let sh = &self.sheets[cap];
                let (lo, hi) = if matches!(face.surface, Surface::Cylinder(_)) {
                    (sh.lo.y, sh.hi.y)
                } else {
                    (sh.lo.x, sh.hi.x)
                };
                let Some(starts) = crate::sweep::solid::funnel::cap_span(
                    self.run,
                    &face.surface,
                    self.carve.motion,
                    end,
                    lo,
                    hi,
                    self.side,
                ) else {
                    self.run.poll()?;

                    continue;
                };

                regular.push((f, end, starts));
            }
        }
        for (s, sh) in self.sheets.iter().enumerate() {
            self.run.poll()?;
            // Use the same owners as the tracer. A factor of the
            // grazing equation can already belong to an end rim.
            if matches!(sh.map, SheetMap::Graze { .. })
                && let Some(f) = self.face_of(s)
                && !self.grazes(f).any(|g| g == s)
            {
                continue;
            }
            if matches!(sh.map, SheetMap::Cap { .. }) {
                continue;
            }
            if let Some((t, _)) = sh.strip(Vec2::ZERO) {
                let tau = t.value();
                if tau == 0. || tau == 1. {
                    // At an endpoint pole, time minus endpoint is r times
                    // a first harmonic. Both zeros on r=0 are junctions.
                    let l = t.diff(0);
                    let phi = (-l.value()).atan2(l.grad()[1]);
                    for angle in [phi, phi + std::f64::consts::PI] {
                        let q = Vec2::new(0., angle);
                        let Some((_, y)) = sh.generator(q) else {
                            continue;
                        };
                        let p = self.carve.pose(tau).point(y);
                        if self.face_of(s).is_some_and(|f| self.on_face(f, y))
                            && self.past(s, tau, y, None) == 0.
                            && self.buried(p)?.is_none()
                        {
                            junctions.push((p, Contact { tau, y }));
                        }
                    }
                }
            }
            // Diagnostic transversals in each chart. They propose starts;
            // they cannot rule out a component between transversals.
            for end in [0., 1.] {
                if self
                    .face_of(s)
                    .is_some_and(|f| regular.iter().any(|&(i, t, _)| (i, t) == (f, end)))
                    && matches!(sh.map, SheetMap::Graze { .. })
                {
                    continue;
                }
                for sys in self.end_curves(s, end) {
                    for i in 0..4 {
                        let f = (i as f64 + 0.5) / 4.;
                        let q = sh.lo + (sh.hi - sh.lo) * f;
                        let at = match sys {
                            Sys::On(_, Con::CapBranch(_, true)) => Vec2::new(0., q.y),
                            Sys::On(_, Con::CapBranch(_, false)) => {
                                let l = sh.strip(Vec2::ZERO).unwrap().0.diff(0);
                                let phi = (-l.value()).atan2(l.grad()[1]);
                                candidates.push((sys, Vec2::new(q.x, phi + std::f64::consts::PI)));
                                Vec2::new(q.x, phi)
                            }
                            _ => {
                                if sh.strip(q).is_some() {
                                    let spot = sh.spot(q);
                                    let to = Vec2::new(end, spot.y);
                                    candidates.push((sys, sh.at_spot(to, Vec2::new(-q.x, q.y))));
                                }
                                sh.at_instant(end, q)
                            }
                        };
                        candidates.push((sys, at));
                    }
                }
            }
        }
        let mut todo = vec![];
        for (p, c) in junctions {
            self.corner(p, vec![c], &mut todo);
        }
        self.spread(todo, crew)?;
        // Cap starts precede the diagnostic transversals. Read them
        // in subdivision order, retaining only one root at a time.
        for (f, end, starts) in regular {
            let surface = self.faces[f].surface.clone();
            let sheets: Vec<_> = self.grazes(f).collect();
            starts.visit(&surface, self.carve.motion, end, |uv| {
                self.run.poll()?;
                let y = surface.eval(uv.x, uv.y);
                if self.on_face(f, y) {
                    for &s in &sheets {
                        let Some(q) = self.inverse(s, end, y, None) else {
                            continue;
                        };
                        if self.sheets[s]
                            .generator(q)
                            .is_none_or(|(_, b)| b.dist(y) > tol::LINEAR)
                        {
                            continue;
                        }
                        self.chart_start(Sys::On(s, Con::Tau(end)), q, crew)?;
                    }
                }
                Ok(())
            })?;
        }
        for (sys, q) in candidates {
            self.chart_start(sys, q, crew)?;
        }
        self.returning_caps(crew)?;
        self.start_interior(crew)?;
        Ok(())
    }

    fn chart_start(&mut self, sys: Sys, q: Vec2, crew: &Crew) -> Result<()> {
        self.run.poll()?;
        let Sys::On(s, _) = sys else { return Ok(()) };
        let Some(z) = self.onto(sys, [q, q], &[]) else {
            return Ok(());
        };
        if !self.charted(sys, &z) || self.flanks(sys, &z).is_none() {
            return Ok(());
        }
        let Some((t, _)) = self.sheets[s].instant(z.q[0]) else {
            return Ok(());
        };
        let Sys::On(_, Con::Tau(end) | Con::CapBranch(end, _)) = sys else {
            return Ok(());
        };
        if (t - end).abs() > tol::ANGULAR {
            return Ok(());
        }
        if self
            .curves
            .iter()
            .any(|c| c.sys == sys && self.on_nodes(sys, &c.nodes, z.p).is_some())
        {
            return Ok(());
        }
        if self.hidden(sys, z.p)?.is_some() {
            return Ok(());
        }

        self.seed(sys, z, crew)?;
        Ok(())
    }

    // A sphere pierced by the turn axis meets both caps on a circle
    // through the two fixed points. Opposite the mid-travel centre,
    // distance squared to the centre at time t is
    // ρ² + R² + 2ρR cos((2t-1)h), with h half the angle. Its minima
    // occur at the ends. Seed the positive root on this exposed arc,
    // and each cap's grazing rim at its outermost point. The fixed
    // points alone cannot distinguish the two ends of the motion.
    fn returning_caps(&mut self, crew: &Crew) -> Result<()> {
        let crate::sweep::Motion::Turn {
            origin,
            axis,
            from,
            to,
        } = self.carve.motion
        else {
            return Ok(());
        };
        let half = (to - from).abs() * 0.5;
        if half == 0. || half >= std::f64::consts::PI {
            return Ok(());
        }
        let Some(k) = axis.unit() else { return Ok(()) };
        let mut todo = vec![];
        for f in 0..self.faces.len() {
            let face = &self.faces[f];
            let Surface::Sphere(ball) = &face.surface else {
                continue;
            };
            if face.out <= 0. {
                continue;
            }
            let center = ball.frame.origin;
            let r = ball.radius;
            let hub = *origin + k * k.dot(center - *origin);
            let arm = center - hub;
            let big = arm.norm();
            if big <= tol::LINEAR || r - big <= tol::LINEAR {
                continue;
            }
            let (Some(a), Some(b)) = (self.cap_sheet(f, 0.), self.cap_sheet(f, 1.)) else {
                continue;
            };
            let h = (r - big) * (r + big);
            let d = big * half.cos();
            let root = d.hypot(h.sqrt());
            let rho = if d > 0. { h / (root + d) } else { root - d };
            let p = self.carve.pose(0.5).point(hub - arm * (rho / big));
            let y = self.carve.pose(0.).inverse().point(p);
            let x = self.carve.pose(1.).inverse().point(p);
            if !self.on_face(f, y) || !self.on_face(f, x) {
                continue;
            }
            let sys = Sys::Cross(a, b);
            let (Some(u), Some(v)) = (self.inverse(a, 0., y, None), self.inverse(b, 1., x, None))
            else {
                continue;
            };
            let Some(z) = self.onto(sys, [u, v], &[]) else {
                continue;
            };
            if z.p.dist(p) > crate::sweep::solid::grazing::FIT
                || self.hidden(sys, z.p)?.is_some()
                || self.flanks(sys, &z).is_none()
                || self
                    .curves
                    .iter()
                    .any(|c| c.sys == sys && self.on_nodes(sys, &c.nodes, z.p).is_some())
            {
                continue;
            }
            self.corner(
                p,
                vec![Contact { tau: 0., y }, Contact { tau: 1., y: x }],
                &mut todo,
            );
            let y = center + arm * (r / big);
            if self.on_face(f, y) {
                for tau in [0., 1.] {
                    let w = self.carve.pose(tau).point(y);
                    if self.buried(w)?.is_none() {
                        self.corner(w, vec![Contact { tau, y }], &mut todo);
                    }
                }
            }
        }
        self.spread(todo, crew)
    }
}
