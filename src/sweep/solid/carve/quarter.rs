impl Net<'_> {
    // A free vertex of a periodic boundary is chosen by the first seed,
    // independently of either adjacent sheet. Supply seam candidates on
    // the other quadrants as well when a fixed corner needs a connection.
    #[cfg(test)]
    fn periodic_vertices(&mut self) {
        let mut fixed = vec![false; self.sheets.len()];
        for c in &self.curves {
            if c.ends[0] != c.ends[1] {
                for &s in &c.beside {
                    fixed[s] = true;
                }
            }
        }
        let mut extra = vec![];
        for i in 0..self.curves.len() {
            let c = &self.curves[i];
            let Sys::On(s, Con::Tau(_)) = c.sys else {
                continue;
            };
            let v = c.ends[0];
            if c.ends[1] != v
                || !self.corners[v].contacts.is_empty()
                || !c.beside.iter().any(|&g| fixed[g])
            {
                continue;
            }
            let Some(period) = self.periods(s)[1] else {
                continue;
            };
            let start = c.nodes[0].q[0].y;
            let last = c.nodes.len() - 1;
            let turn = c.nodes[last].q[0].y - start;
            if (turn.abs() - period).abs() > tol::ANGULAR {
                continue;
            }
            let mut cuts = vec![0];
            for k in 1..4 {
                let at = start + turn * (k as f64 / 4.);
                let nearest = (0..=last)
                    .min_by(|&a, &b| {
                        (c.nodes[a].q[0].y - at)
                            .abs()
                            .total_cmp(&(c.nodes[b].q[0].y - at).abs())
                    })
                    .unwrap();
                if nearest > *cuts.last().unwrap() && nearest < last {
                    cuts.push(nearest)
                }
            }
            cuts.push(last);
            if cuts.len() != 5 {
                continue;
            }
            let mut ends = vec![v];
            for &k in &cuts[1..4] {
                ends.push(self.corners.len());
                self.corners.push(Vertex::bare(c.nodes[k].p));
            }
            ends.push(v);
            for k in 1..4 {
                extra.push(WallCurve {
                    sys: c.sys,
                    nodes: c.nodes[cuts[k]..=cuts[k + 1]].to_vec(),
                    ends: [ends[k], ends[k + 1]],
                    beside: c.beside.clone(),
                    eased: [None; 2],
                });
            }

            self.curves[i].ends[1] = ends[1];
            self.curves[i].nodes.truncate(cuts[1] + 1);
        }
        self.curves.extend(extra);
    }
}
