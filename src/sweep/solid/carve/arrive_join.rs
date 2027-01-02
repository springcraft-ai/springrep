impl Net<'_> {
    fn scaled_pair(&self, f: usize, g: usize) -> bool {
        let (Surface::Cylinder(c), Surface::Sphere(ball)) =
            (&self.faces[f].surface, &self.faces[g].surface)
        else {
            return false;
        };
        c.radius == ball.radius
            && (ball.frame.origin - c.frame.origin).cross(c.frame.z).norm()
                <= crate::sweep::solid::grazing::FIT
    }
    // Distinct faces of a smooth vertex can have the same normal but
    // meet only at the vertex. Where the two contacts coalesce there,
    // solve the rate on the fixed source vertex, since the gap of the
    // two extended surfaces is only second order in the displacement.
    fn vertex_arrival(&self, sys: Sys, z: &Node, w: &Node, i: usize, e: usize) -> Option<Node> {
        use crate::sweep::solid::grazing::FIT;
        let Sys::Cross(a, b) = sys else { return None };
        let ss = [a, b];
        if !ss
            .iter()
            .all(|&s| matches!(self.sheets[s].map, SheetMap::Graze { .. }))
        {
            return None;
        }
        let fs = [self.face_of(a)?, self.face_of(b)?];
        let edge = &self.edges[e];
        if fs[0] == fs[1]
            || edge.side.is_none()
            || !edge.faces.contains(&fs[i])
            || self.faces[fs[0]]
                .edges
                .iter()
                .any(|&k| self.edges[k].faces.contains(&fs[1]))
            || !self.one_contact(sys, w)
        {
            return None;
        }
        let cs = self.contacts(sys, w)?;
        let mut ends = edge.verts.iter().enumerate().filter(|&(_, &v)| {
            let src = &self.verts[v];
            cs.iter().all(|c| c.y.dist(src.p) <= SAME)
                && src.edges.iter().any(|&k| {
                    self.edges[k].side.is_some() && self.edges[k].faces.contains(&fs[1 - i])
                })
        });
        let (end, &v) = ends.next()?;
        if ends.next().is_some() {
            return None;
        }
        let y = self.verts[v].p;
        let s = self.edge_sheet(e)?;
        let t = [edge.range.0, edge.range.1][end];
        let q = Vec2::new(cs[i].tau, t);
        let hit = self.onto(Sys::On(s, Con::Rate(fs[i])), [q, q], &[(0, Con::Par(t))])?;
        let tau = hit.q[0].x;
        let from = self.contacts(sys, z)?;
        if !(0.0..=1.0).contains(&tau) || (from[0].tau - tau) * (from[1].tau - tau) > 0. {
            return None;
        }
        let p = self.carve.pose(tau).point(y);
        if hit.p.dist(p) > FIT || (p - z.p).dot(w.p - z.p) <= 0. {
            return None;
        }
        let mut q = w.q;
        for k in 0..2 {
            let sh = &self.sheets[ss[k]];
            q[k] = self.inverse(ss[k], tau, y, Some(q[k]))?;
            let (at, x) = sh.generator(q[k])?;
            if x.dist(y) > FIT
                || sh.point(q[k])?.dist(p) > FIT
                || (at - tau).abs() * self.carve.speed(p) > FIT
            {
                return None;
            }
        }
        let n = self.node(sys, q)?;
        if !self.charted(sys, &n) {
            return None;
        }

        Some(n)
    }

    // A regular step through a smooth trim can already locate the join.
    // Both sides of the same finite edge, the cap rate and the grazing
    // time must all cross there, with no other border intervening.
    fn crosses_join(&self, at: &Walked, n: Node, values: &[f64], w: Node) -> bool {
        let sys = at.sys;
        let Some(Pinch::Across(end, f, i)) = self.pinch(sys) else {
            return false;
        };
        let Some(join) = self.contacts(sys, &w) else {
            return false;
        };
        let mut sides = [None; 2];
        let (mut rate, mut time) = (false, false);
        for (k, &(j, c, _)) in at.borders.iter().enumerate() {
            if (at.vals[k] > 0.) == (values[k] > 0.) {
                continue;
            }
            let Crossed::At(x) = self.crossed(sys, (at.z, at.vals[k]), (n, values[k]), (j, c))
            else {
                return false;
            };
            let Some(cs) = self.contacts(sys, &x) else {
                return false;
            };
            if !self.charted(sys, &x)
                || x.p.dist(w.p) > tol::LINEAR
                || !self.same(x.p, &cs[0], &cs[1])
                || !cs.iter().zip(&join).all(|(a, b)| self.same(w.p, a, b))
            {
                return false;
            }
            match c {
                Con::Rate(g) if j != i && g == f => rate = true,
                Con::Tau(t) if j == i && t == end => time = true,
                Con::Side(e)
                    if sides[j].is_none()
                        && self.on_edge(e, cs[j].y)
                        && self.on_edge(e, join[j].y) =>
                {
                    sides[j] = Some(e)
                }
                _ => return false,
            }
        }
        rate && time && sides[0].is_some() && sides[0] == sides[1]
    }

    // Follow the two distinct contacts toward the shared edge in time.
    // Check the predicted order and the direction of travel, then solve
    // intermediate points on both sheets until the join is within SAME.
    fn arrive_join(&self, sys: Sys, start: &Node, way: Vec3, h: f64) -> Option<(Node, Vec<Node>)> {
        let Sys::Cross(a, b) = sys else { return None };
        // At a smooth trim the cap and the adjacent grazing sheet
        // can meet tangentially. The cap rate then vanishes at the
        // trim, but solving for that rate on the crossing loses the
        // first-order separation of the contacts. Solve on the trim
        // itself and follow the crossing in grazing time to it.
        if let Some(m @ Pinch::Across(end, f, i)) = self.pinch(sys) {
            let g = self.face_of([a, b][i])?;
            let w = self.pinched(sys, m, start.q)?;
            let delta = w.p - start.p;
            if delta.dot(way) <= 0. || delta.norm() > h || !self.charted(sys, &w) {
                return None;
            }
            let at = self.contacts(sys, &w)?;
            if !self
                .smooth_between(f, g)
                .any(|e| self.eased(e).is_none() && at.iter().all(|c| self.on_edge(e, c.y)))
            {
                return None;
            }
            let mut path = Vec::new();
            let mut z = *start;
            for _ in 0..HALVINGS {
                let t = self.contacts(sys, &z)?[i].tau;
                if z.p.dist(w.p) <= SAME {
                    return Some((w, path));
                }
                let q = std::array::from_fn(|k| z.q[k].lerp(w.q[k], 0.5));
                // Use the same displacement from the join as the
                // fitter. Subtracting positions here can put the last
                // trace samples off the branch the fitter follows.
                let mid = self.across_mid(sys, [a, b], i, (t + end) * 0.5, &w, q)?;
                let cs = self.contacts(sys, &mid)?;
                if (cs[i].tau - end) * (cs[i].tau - t) >= 0.
                    || mid.p.dist(w.p) >= z.p.dist(w.p)
                    || (mid.p - z.p).dot(w.p - z.p) <= 0.
                    || !self.charted(sys, &mid)
                    || !self.on_face(f, cs[1 - i].y)
                    || !self.on_face(g, cs[i].y)
                    || self.flanks(sys, &mid).is_none()
                {
                    return None;
                }
                path.push(mid);
                z = mid;
            }
            return None;
        }
        if !matches!(self.sheets[a].map, SheetMap::Graze { .. })
            || !matches!(self.sheets[b].map, SheetMap::Graze { .. })
        {
            return None;
        }
        let (f, g) = (self.face_of(a)?, self.face_of(b)?);
        if f == g {
            return None;
        }
        let first = self.contacts(sys, start)?;
        let d = first[1].tau - first[0].tau;
        for e in self
            .smooth_between(f, g)
            .filter(|&e| self.eased(e).is_none())
        {
            for i in 0..2 {
                let Some(w) = self.joined_fold(sys, e, i, start.q) else {
                    continue;
                };
                let delta = w.p - start.p;
                if delta.dot(way) <= 0. || delta.norm() > h || !self.charted(sys, &w) {
                    continue;
                }
                let end = self.contacts(sys, &w)?[i].tau;
                let pose = self.carve.motion.pose_jet(Jet::var(2, end))?;
                let y = pose.back_vector(Jet3::constant(w.p) - pose.t);
                let c = self.level([f, g][i], y).0.d([0, 0, 3]);
                if c * (first[1 - i].tau - first[i].tau) >= 0. {
                    continue;
                }
                let together = (first[1].tau - end) * (first[0].tau - end) > 0.;
                let j = if together || self.scaled_pair([f, g][i], [f, g][1 - i]) {
                    1 - i
                } else {
                    usize::from((first[1].tau - end).abs() > (first[0].tau - end).abs())
                };
                let mut z = *start;
                let mut gap = d;
                let mut t = first[j].tau;
                let mut path = vec![];
                for _ in 0..HALVINGS {
                    if z.p.dist(w.p) <= SAME {
                        return Some((w, path));
                    }
                    t = (t + end) * 0.5;
                    let q = std::array::from_fn(|k| z.q[k].lerp(w.q[k], 0.5));
                    let m = self.join_at(sys, q, j, t)?;
                    let cs = self.contacts(sys, &m)?;
                    let next = cs[1].tau - cs[0].tau;
                    if next * gap <= 0.
                        || next.abs() >= gap.abs()
                        || m.p.dist(w.p) >= z.p.dist(w.p)
                        || (m.p - z.p).dot(w.p - z.p) <= 0.
                        || !self.charted(sys, &m)
                        || !self.on_face(f, cs[0].y)
                        || !self.on_face(g, cs[1].y)
                        || self.flanks(sys, &m).is_none()
                    {
                        return None;
                    }
                    gap = next;
                    path.push(m);
                    z = m;
                }
            }
        }
        None
    }
}

impl Net<'_> {
    // At an approach to a shared fold the contacts converge from opposite
    // directions. Use the larger time interval as the continuation coordinate.
    // A successful solve must stay between both pairs of times and on the
    // same two trimmed faces. None means this parameterization does not apply.
    pub(super) fn join_mid(&self, sys: Sys, a: &Node, b: &Node) -> Option<Option<Node>> {
        let Sys::Cross(i, j) = sys else { return None };
        if let Some(m @ Pinch::Across(end, f, k)) = self.pinch(sys) {
            let s = [i, j][k];
            let g = self.face_of(s)?;
            let u = self.sheets[s].instant(a.q[k])?.0;
            let v = self.sheets[s].instant(b.q[k])?.0;
            let t = (u + v) * 0.5;
            if (t - u) * (t - v) >= 0. {
                return None;
            }
            let near = if (u - end).abs() < (v - end).abs() {
                a
            } else {
                b
            };
            let w = self.pinched(sys, m, near.q)?;
            if a.p.dist(w.p).max(b.p.dist(w.p)) > self.side
                || !self.smooth_between(f, g).any(|e| {
                    self.eased(e).is_none()
                        && self.on_edge(e, self.carve.pose(end).inverse().point(w.p))
                })
            {
                return None;
            }
            let q = std::array::from_fn(|l| a.q[l].lerp(b.q[l], 0.5));
            let mid = self.across_mid(sys, [i, j], k, t, &w, q)?;
            let cs = self.contacts(sys, &mid)?;
            let chord = b.p - a.p;
            if (cs[k].tau - u) * (cs[k].tau - v) < 0.
                && (mid.p - a.p).dot(chord) > 0.
                && (b.p - mid.p).dot(chord) > 0.
                && self.charted(sys, &mid)
                && self.on_face(f, cs[1 - k].y)
                && self.on_face(g, cs[k].y)
            {
                return Some(Some(mid));
            }
            return None;
        }
        if ![i, j]
            .iter()
            .all(|&s| matches!(self.sheets[s].map, SheetMap::Graze { .. }))
        {
            return None;
        }
        let (f, g) = (self.face_of(i)?, self.face_of(j)?);
        if f == g || !self.smooth_between(f, g).any(|e| self.eased(e).is_none()) {
            return None;
        }
        let (u, v) = (self.contacts(sys, a)?, self.contacts(sys, b)?);
        let delta = [0, 1].map(|k| v[k].tau - u[k].tau);
        let together = delta[0] * delta[1] > 0.;
        if delta[0] * delta[1] == 0. || (u[1].tau - u[0].tau) * (v[1].tau - v[0].tau) < 0. {
            return None;
        }
        let mut k = usize::from(delta[1].abs() > delta[0].abs());
        let q = std::array::from_fn(|j| a.q[j].lerp(b.q[j], 0.5));
        // Opposite rates alone do not identify an approach to the join.
        // Recover its fold on the shared edge and require the entire step
        // to lie within a tracing step of it, with the contacts bracketing it.
        let nearby = self
            .smooth_between(f, g)
            .filter(|&e| self.eased(e).is_none())
            .any(|e| {
                (0..2).any(|l| {
                    let Some(w) = self.joined_fold(sys, e, l, q) else {
                        return false;
                    };
                    if a.p.dist(w.p).max(b.p.dist(w.p)) > self.side {
                        return false;
                    }
                    let Some((end, _)) = self.sheets[[i, j][l]].instant(w.q[l]) else {
                        return false;
                    };
                    if together {
                        let (far, near) = if a.p.dist(w.p) > b.p.dist(w.p) {
                            (&u, &v)
                        } else {
                            (&v, &u)
                        };
                        if (far[0].tau - far[1].tau).abs() <= (near[0].tau - near[1].tau).abs()
                            || !(0..2).all(|c| {
                                (far[c].tau - end) * (near[c].tau - end) >= 0.
                                    && (far[c].tau - end).abs() > (near[c].tau - end).abs()
                            })
                        {
                            return false;
                        }
                        k = 1 - l;
                        return true;
                    }
                    // The regular contact fixes the time of the squared
                    // distance equations even when its time span is shorter.
                    if self.scaled_pair([f, g][l], [f, g][1 - l]) {
                        k = 1 - l;
                    }
                    [(&u, a), (&v, b)].iter().all(|(c, z)| {
                        z.p.dist(w.p) <= SAME || (c[0].tau - end) * (c[1].tau - end) < 0.
                    })
                })
            });
        if !nearby {
            return None;
        }
        let t = (u[k].tau + v[k].tau) * 0.5;
        let solve = || {
            let m = self.join_at(sys, q, k, t)?;
            let cs = self.contacts(sys, &m)?;
            for l in 0..2 {
                if (cs[l].tau - u[l].tau) * (cs[l].tau - v[l].tau) >= 0. {
                    return None;
                }
            }
            let chord = b.p - a.p;
            if (m.p - a.p).dot(chord) <= 0.
                || (b.p - m.p).dot(chord) <= 0.
                || !self.charted(sys, &m)
                || !self.on_face(f, cs[0].y)
                || !self.on_face(g, cs[1].y)
            {
                return None;
            }
            Some(m)
        };
        Some(solve())
    }
}

impl Net<'_> {
    // At a tangent cap join the normal separation is quadratic in
    // time. Subtracting world positions loses it. Integrate each
    // sheet's differential from the common join instead, fixing time
    // on the grazing sheet. Check the resulting points directly too.
    fn across_mid(
        &self,
        sys: Sys,
        sheets: [usize; 2],
        k: usize,
        t: f64,
        w: &Node,
        mut q: [Vec2; 2],
    ) -> Option<Node> {
        use crate::sweep::solid::grazing::FIT;
        let cap = &self.sheets[sheets[1 - k]];
        let graze = &self.sheets[sheets[k]];
        for _ in 0..NEWTON {
            let mut gap = Vec3::ZERO;
            for (x, weight) in gauss5() {
                let delta = |i: usize| {
                    let d = q[i] - w.q[i];
                    let (_, a, b) = self.sheets[sheets[i]].d1(w.q[i] + d * x)?;
                    Some(a * d.x + b * d.y)
                };
                gap += (delta(1 - k)? - delta(k)?) * weight;
            }
            let (p, a, b) = cap.d1(q[1 - k])?;
            let (r, c, d) = graze.d1(q[k])?;
            let (now, dt) = graze.instant(q[k])?;
            let time = dt * ((t - now) / dt.dot(dt));
            let shift = c * time.x + d * time.y;
            let along = Vec2::new(-dt.y, dt.x);
            let e = c * along.x + d * along.y;
            let rhs = shift - gap;
            let det = a.dot(b.cross(e));
            if det == 0. {
                return None;
            }
            let du = rhs.dot(b.cross(e)) / det;
            let dv = rhs.dot(e.cross(a)) / det;
            let dl = -rhs.dot(a.cross(b)) / det;
            if (a * du + b * dv).norm() <= FIT
                && (shift + e * dl).norm() <= FIT
                && p.dist(r) <= FIT
                && gap.norm() <= FIT
                && shift.norm() <= FIT
            {
                return self.node(sys, q);
            }
            q[1 - k] = q[1 - k] + Vec2::new(du, dv);
            q[k] = q[k] + time + along * dl;
        }
        None
    }

    // The two levels, in half squared distance, differ by sigma²/2,
    // sigma the displacement along the ruling from the shared circle.
    // In particular sigma tends to zero quadratically in the time gap d.
    // Solve for sigma/d² without dividing a rounded position by d².
    fn join_at(&self, sys: Sys, mut q: [Vec2; 2], j: usize, t: f64) -> Option<Node> {
        use crate::sweep::solid::grazing::FIT;
        let sheets = self.sheets_of(sys);
        let i = 1 - j;
        let (s, b) = (sheets[i], sheets[j]);
        let (f, g) = (self.face_of(s)?, self.face_of(b)?);
        let (Surface::Cylinder(c), Surface::Sphere(ball)) =
            (&self.faces[f].surface, &self.faces[g].surface)
        else {
            return self.onto(sys, q, &[(j, Con::Tau(t))]);
        };
        let axis = c.frame.z;
        let center = ball.frame.origin;
        if !self.scaled_pair(f, g) {
            return self.onto(sys, q, &[(j, Con::Tau(t))]);
        }
        let sh = &self.sheets[s];
        let pose = sh.motion.pose_jet(Jet::var(2, t))?;
        let linear = |v: f64, dx: f64, dy: f64| {
            Jet::constant(v) + Jet::var(0, 0.) * dx + Jet::var(1, 0.) * dy
        };
        let mut lambda = None;
        for _ in 0..NEWTON {
            let u = q[i];
            let (a, da) = sh.instant(u)?;
            let d = linear(t - a, -da.x, -da.y);
            let [one, two] = self.twice(s, u, f, t)?;
            let lift = |(v, h, _): (f64, Vec2, f64)| linear(v, h.x, h.y) * self.faces[f].out;
            let (h, k) = (lift(one), lift(two));
            // Net::twice uses signed distance. Convert H to r H + H²/2.
            let big_q = h * c.radius + d * d * h * h * 0.5;
            let big_p = k * c.radius + d * h * h + d * d * h * k;
            let y = pose.back_vector(sh.jet(u)? - pose.t);
            let axial = (y - Jet3::constant(center)).dot(Jet3::constant(axis));
            let coord = |x: Jet| linear(x.value(), x.grad()[0], x.grad()[1]);
            let sigma = coord(axial);
            let rate = coord(axial.diff(2));
            let l = Jet::var(2, lambda.unwrap_or_else(|| -big_p.value() / rate.value()));
            let eq = [
                big_q + d * d * l * l * 0.5,
                big_p - d * l * l + l * rate,
                sigma - d * d * l,
            ];
            let values = eq.map(|x| x.value());
            let step = min_norm_step(&eq.map(|x| x.grad().to_vec()), &values)?;
            if step.iter().any(|x| !x.is_finite()) {
                return None;
            }
            let (p, du, dv) = sh.d1(u)?;
            q[i] = u - Vec2::new(step[0], step[1]);
            lambda = Some(l.value() - step[2]);
            if (du * step[0] + dv * step[1]).norm() <= FIT
                && step[2].abs() * d.value().powi(2) <= FIT
            {
                let point = sh.point(q[i])?;
                if p.dist(point) > FIT {
                    continue;
                }
                let source = sh.motion.rate(t).0.inverse().point(point);
                q[j] = self.inverse(b, t, source, Some(q[j]))?;
                let (actual, _) = self.sheets[b].instant(q[j])?;
                if self.sheets[b].point(q[j])?.dist(point) <= FIT
                    && (actual - t).abs() * self.carve.speed(point) <= FIT
                {
                    return self.node(sys, q);
                }
            }
        }
        None
    }
}
