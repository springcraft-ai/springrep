impl Net<'_> {
    /// Recover both parameter pairs at the vertex before fitting the
    /// crossing. A small sideways error in the last point is otherwise
    /// added to all nearby points when the curve moves to the vertex.
    fn at_vertex(&self, sys: Sys, trace: Node, vertex: Point3) -> Result<Option<Node>> {
        let Sys::Cross(a, b) = sys else {
            return Ok(None);
        };
        if !(FIT..=SAME).contains(&trace.p.dist(vertex)) {
            return Ok(None);
        }
        let mut q = trace.q;
        for (s, at) in [a, b].into_iter().zip(&mut q) {
            let Some(foot) = self.foot(s, vertex, *at)? else {
                return Ok(None);
            };
            if !self.sheets[s]
                .point(foot)
                .is_some_and(|p| p.dist(vertex) <= FIT)
            {
                return Ok(None);
            }
            *at = foot;
        }
        let Some(next) = self.node(sys, q) else {
            return Ok(None);
        };
        // Only a crossing ending in one contact can take that contact's
        // vertex. A return at another time must keep its own trace: near
        // tangency the separate feet need not lie on the intersection.
        let old = self.contacts(sys, &trace);
        let Some(new) = self.contacts(sys, &next) else {
            return Ok(None);
        };
        let same = self.at_once(vertex, &new[0], &new[1])
            && old.is_some_and(|old| old.iter().zip(&new).all(|(x, y)| self.same(vertex, x, y)));
        Ok(same.then_some(next))
    }
}
