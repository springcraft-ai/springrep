impl Net<'_> {
    fn start_chords(&mut self, crew: &Crew) -> Result<()> {
        for f in 0..self.faces.len() {
            let pairs = crate::sweep::solid::funnel::normal_chords(
                &self.faces[f].surface,
                self.carve.motion,
            );
            for (points, times) in pairs {
                for p in points {
                    self.run.poll()?;
                    let place = |t| {
                        let y = self.carve.pose(t).inverse().point(p);
                        if !self.on_face(f, y) {
                            return None;
                        }
                        let s = self.graze_at(f, t, y, tol::LINEAR, None)?;
                        Some((s, self.inverse(s, t, y, None)?))
                    };
                    let [Some((a, x)), Some((b, y))] = times.map(place) else {
                        continue;
                    };
                    let sys = Sys::Cross(a, b);
                    let Some(z) = self.onto(sys, [x, y], &[]) else {
                        continue;
                    };
                    if z.p.dist(p) > tol::LINEAR
                        || !self.charted(sys, &z)
                        || self.one_contact(sys, &z)
                        || self.flanks(sys, &z).is_none()
                        || self
                            .curves
                            .iter()
                            .any(|c| c.sys == sys && self.on_nodes(sys, &c.nodes, p).is_some())
                        || self.hidden(sys, p)?.is_some()
                    {
                        continue;
                    }
                    self.seed(sys, z, crew)?;
                }
            }
        }
        Ok(())
    }

    fn start_triples(&mut self, todo: &mut Vec<usize>) -> Result<()> {
        for f in 0..self.faces.len() {
            let Some((points, times)) = crate::sweep::solid::funnel::triple_contacts(
                &self.faces[f].surface,
                self.carve.motion,
            ) else {
                continue;
            };
            for p in points {
                let mut contacts = vec![];
                for tau in times {
                    let y = self.carve.pose(tau).inverse().point(p);
                    if !self.on_face(f, y) || self.graze_at(f, tau, y, tol::LINEAR, None).is_none()
                    {
                        break;
                    }
                    let c = Contact { tau, y };
                    if contacts.iter().any(|a| self.same(p, a, &c)) {
                        break;
                    }
                    contacts.push(c);
                }
                if contacts.len() == 3 && self.buried(p)?.is_none() {
                    self.corner(p, contacts, todo);
                }
            }
        }
        Ok(())
    }

    fn start_interior(&mut self, crew: &Crew) -> Result<()> {
        let mut todo = Vec::new();
        for f in 0..self.faces.len() {
            if self.faces[f].held || self.faces[f].still.is_some() {
                continue;
            }
            let Some(s) = self.cap_sheet(f, 0.).or_else(|| self.cap_sheet(f, 1.)) else {
                continue;
            };
            let sh = &self.sheets[s];
            let range = match &self.faces[f].surface {
                Surface::Torus(_) => (sh.lo.x, sh.hi.x),
                Surface::Cylinder(_) => (sh.lo.y, sh.hi.y),
                _ => continue,
            };
            let roots = crate::sweep::solid::funnel::interior_contacts(
                self.run,
                &self.faces[f].surface,
                self.carve.motion,
                range,
                &mut self.unresolved,
            )?;
            for (tau, uv) in roots {
                let y = self.faces[f].surface.eval(uv.x, uv.y);
                if !self.on_face(f, y) {
                    continue;
                }
                let p = self.carve.pose(tau).point(y);
                if self.corners.iter().any(|v| v.p.dist(p) <= SAME) || self.buried(p)?.is_some() {
                    continue;
                }
                // Require the same contact independently in the original
                // sheet coordinates before adding it to the graph.
                let found = self.grazes(f).find_map(|g| {
                    let q = self.inverse(g, tau, y, None)?;
                    let sys = Sys::Cross(g, g);
                    let w = self.pinched(sys, Pinch::Swallowtail(f), [q, q])?;
                    if w.p.dist(p) > tol::LINEAR || !self.charted(sys, &w) {
                        return None;
                    }
                    let (t, y) = self.sheets[g].generator(w.q[0])?;
                    Some((w.p, Contact { tau: t, y }))
                });
                if let Some((p, c)) = found {
                    self.corner(p, vec![c], &mut todo);
                }
            }
        }
        self.spread(todo, crew)?;
        self.start_chords(crew)
    }
}
