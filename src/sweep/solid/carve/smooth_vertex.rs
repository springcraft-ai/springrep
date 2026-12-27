impl Net<'_> {
    /// When the point of a smooth edge reaches its end while grazing,
    /// the vertex and normal are known. Solve just for the instant.
    /// A crossing between tangent faces can give that same corner
    /// poorly: the gap of the faces is quadratic in the displacement.
    fn grazing_vertex(&self, v: usize, ends: &[(usize, usize)]) -> Option<(Contact, Vec<Node>)> {
        let vertex = &self.corners[v];
        let c = *vertex.contacts.first()?;
        let mut sources = self.verts.iter().filter(|vert| vert.p.dist(c.y) <= SAME);
        let source = sources.next()?;
        if sources.next().is_some() {
            return None;
        }
        let y = source.p;
        let mut on = None;
        let mut crossing = false;
        for &(k, j) in ends {
            let cv = &self.curves[k];
            match cv.sys {
                Sys::On(s, Con::Rate(_)) => {
                    let e = self.edge_of(s)?;
                    if self.edges[e].side.is_none() || !source.edges.contains(&e) {
                        return None;
                    }
                    let q = self.inverse(s, c.tau, y, Some(cv.nodes[j].q[0]))?;
                    on.get_or_insert((cv.sys, q));
                }
                Sys::Cross(a, b)
                    if [a, b]
                        .iter()
                        .all(|&s| matches!(self.sheets[s].map, SheetMap::Graze { .. })) =>
                {
                    crossing = true;
                }
                _ => return None,
            }
        }
        if !crossing {
            return None;
        }
        let (sys, q) = on?;
        let z = self.onto(sys, [q, q], &[(0, Con::Par(q.y))])?;
        let tau = z.q[0].x;
        if !(0.0..=1.0).contains(&tau) {
            return None;
        }
        let p = self.carve.pose(tau).point(y);
        let contact = Contact { tau, y };
        if !(FIT..=SAME).contains(&p.dist(vertex.p))
            || vertex.contacts.iter().any(|a| !self.same(p, a, &contact))
        {
            return None;
        }
        self.incident_nodes(v, ends, contact)
    }

    // At a cap the time is fixed. Solve for the point along the
    // smooth edge, avoiding the quadratic gap between tangent faces.
    fn cap_join(&self, v: usize, ends: &[(usize, usize)]) -> Option<(Contact, Vec<Node>)> {
        if ends.len() != 3 {
            return None;
        }
        let mut edge = None;
        let mut graze = None;
        let mut cross = None;
        for &(k, j) in ends {
            let cv = &self.curves[k];
            match cv.sys {
                Sys::On(s, Con::Tau(t)) if self.edge_of(s).is_some() => {
                    edge = Some((s, t, cv.nodes[j]))
                }
                Sys::On(s, Con::Tau(t)) => graze = Some((s, t)),
                Sys::Cross(a, b) => cross = Some([a, b]),
                _ => return None,
            }
        }
        let (s, t, z) = edge?;
        let (g, end) = graze?;
        let pair = cross?;
        if t != end || !matches!(t, 0.0 | 1.0) || !pair.contains(&g) {
            return None;
        }
        let cap = pair.into_iter().find(|&i| i != g)?;
        if !matches!(self.sheets[g].map, SheetMap::Graze { .. })
            || !matches!(self.sheets[cap].map,SheetMap::Cap{tau,..} if tau==t)
        {
            return None;
        }
        let ed = &self.edges[self.edge_of(s)?];
        ed.side.as_ref()?;
        let f = self.face_of(g)?;
        let h = self.face_of(cap)?;
        if f == h || !ed.faces.contains(&f) || !ed.faces.contains(&h) {
            return None;
        }
        let sys = Sys::On(s, Con::Tau(t));
        let at = self.onto(sys, z.q, &[(0, Con::Rate(f))])?;
        // Fitted smooth faces can agree in position without their
        // normals locating the same zero along the shared edge.
        let other = self.onto(sys, z.q, &[(0, Con::Rate(h))])?;
        let range = ed.range.0..=ed.range.1;

        if !range.contains(&other.q[0].y) || !(0.0..=FIT).contains(&at.p.dist(other.p)) {
            return None;
        }
        let u = at.q[0].y;
        if !(ed.range.0..=ed.range.1).contains(&u) {
            return None;
        }
        let y = ed.curve.eval(u);
        let p = self.carve.pose(t).point(y);
        if !(FIT..=SAME).contains(&p.dist(self.corners[v].p)) || p.dist(at.p) > FIT {
            return None;
        }
        self.incident_nodes(v, ends, Contact { tau: t, y })
    }

    fn incident_nodes(
        &self,
        v: usize,
        ends: &[(usize, usize)],
        contact: Contact,
    ) -> Option<(Contact, Vec<Node>)> {
        let Contact { tau, y } = contact;
        let p = self.carve.pose(tau).point(y);
        if self.corners[v]
            .contacts
            .iter()
            .any(|a| !self.same(p, a, &contact))
        {
            return None;
        }
        let mut nodes = Vec::new();
        for &(k, j) in ends {
            let cv = &self.curves[k];
            let old = cv.nodes[j];
            let mut q = old.q;
            for (i, s) in self.sheets_of(cv.sys).into_iter().enumerate() {
                q[i] = self.inverse(s, tau, y, Some(old.q[i]))?;
                let sh = &self.sheets[s];
                if !(sh.point(q[i])?.dist(p) <= FIT && sh.generator(q[i])?.1.dist(y) <= FIT) {
                    return None;
                }
            }
            let node = self.node(cv.sys, q)?;
            if self
                .contacts(cv.sys, &old)?
                .iter()
                .any(|a| !self.same(p, a, &contact))
            {
                return None;
            }
            nodes.push(node);
        }
        Some((contact, nodes))
    }

    fn align_smooth_vertices(&mut self) -> Result<()> {
        let mut ends = vec![vec![]; self.corners.len()];
        for (k, cv) in self.curves.iter().enumerate() {
            for (v, j) in cv.ends.into_iter().zip([0, cv.nodes.len() - 1]) {
                ends[v].push((k, j));
            }
        }
        for (v, at) in ends.iter().enumerate() {
            let solved = if at
                .iter()
                .any(|&(k, _)| matches!(self.curves[k].sys, Sys::On(_, Con::Tau(_))))
            {
                self.cap_join(v, at)
            } else {
                self.grazing_vertex(v, at)
            };
            if let Some((contact, nodes)) = solved {
                let p = self.carve.pose(contact.tau).point(contact.y);
                if (contact.tau == 0. || contact.tau == 1.) && self.buried(p)?.is_some() {
                    continue;
                }

                self.corners[v].p = p;
                self.corners[v].contacts = vec![contact];
                for (&(k, j), z) in at.iter().zip(nodes) {
                    self.curves[k].nodes[j] = z;
                }
            }
        }
        Ok(())
    }
}
