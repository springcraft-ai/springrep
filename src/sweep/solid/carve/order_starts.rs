impl Net<'_> {
    fn start_interior(&mut self, crew: &Crew) -> Result<()> {
        let mut todo = Vec::new();
        let mut exposed = 0;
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
                Surface::Sphere(_) if false => {
                    let half = std::f64::consts::FRAC_PI_2;
                    (-half, half)
                }
                _ => continue,
            };
            let roots = crate::sweep::solid::funnel::interior_contacts(
                self.run,
                &self.faces[f].surface,
                self.carve.motion,
                range,
            )?;
            for (tau, uv) in roots {
                let y = self.faces[f].surface.eval(uv.x, uv.y);
                if !self.on_face(f, y) {
                    continue;
                }
                let p = self.carve.pose(tau).point(y);
                if matches!(self.faces[f].surface, Surface::Sphere(_)) {}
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
                    exposed += 1;
                } else {
                }
            }
        }
        let before = self.curves.len();
        self.spread(todo, crew)?;

        Ok(())
    }
}
