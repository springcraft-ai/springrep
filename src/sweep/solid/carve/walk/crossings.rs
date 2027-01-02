//! Find intervening contacts and split traces at crossings.

use super::*;

impl Net<'_> {
    /// The curve's way at `z` in the sense `sense`: its determinants' own, or against it.
    pub(super) fn heading(&self, sys: Sys, z: &Node, sense: f64) -> Option<([Vec2; 2], Vec3)> {
        let (r, x) = self.tangent(sys, z)?;
        Some((r.map(|r| r * sense), x * sense))
    }

    /// How far, across the chord from `z` to `n`, the curve's own point nearest halfway stands
    /// from the cubic with the curve's points and ways at both (Hermite's, over the chord's
    /// length). A step that jumped to another branch, or cut a bend, does not find the curve
    /// there; one that holds the curve does, to the fourth power of its length.
    pub(super) fn strays(&self, sys: Sys, z: &Node, n: &Node, sense: f64) -> Option<f64> {
        let ((r0, x0), (r1, x1)) = (self.heading(sys, z, sense)?, self.heading(sys, n, sense)?);
        let l = z.p.dist(n.p);
        let half = |k: usize| z.q[k].lerp(n.q[k], 0.5) + (r0[k] - r1[k]) * (l / 8.0);
        let m = self.onto(sys, [half(0), half(1)], &[])?;
        let d = m.p - (z.p.lerp(n.p, 0.5) + (x0 - x1) * (l / 8.0));
        let u = (n.p - z.p) / l;
        // Beyond either end is no point between them.
        let at = (m.p - z.p).dot(u);
        (at > 0.0 && at < l).then(|| (d - u * d.dot(u)).norm())
    }

    /// Whether the way from the one contact to the other has turned about between `z` and `n`.
    pub(super) fn swapped(&self, sys: Sys, z: &Node, n: &Node) -> bool {
        // Between their places on the sheet, the same one: they are changed over where it turns.
        let apart = |z: &Node| self.on_first(sys, z).map(|q| q[1] - q[0]);
        self.pinch(sys).is_some_and(Pinch::turns)
            && (apart(z).zip(apart(n))).is_some_and(|(a, b)| a.dot(b) < 0.0)
    }

    /// The start of the curve, as the end of a step from `z` to `n` that comes back to it: the
    /// curve's point between the two, moved along it to where it stands nearest, is the start,
    /// touched by the same points of the body.
    pub(super) fn returns(&self, sys: Sys, z: &Node, n: &Node, start: &Node) -> Option<Node> {
        let d = n.p - z.p;
        let share = (start.p - z.p).dot(d) / d.dot(d);
        // Between the two, not across the curve's far side: no farther from either than they are
        // from each other.
        let far = z.p.dist(start.p).max(n.p.dist(start.p));
        if !(share > 0.0 && share <= 1.0 && far <= d.norm()) {
            return None;
        }
        let w = self.nearest(sys, z, n, share, start.p)?;
        let same = w.p.dist(start.p) <= SAME && {
            let (own, first) = (self.contacts(sys, &w)?, self.contacts(sys, start)?);
            own.iter().zip(&first).all(|(a, b)| a.y.dist(b.y) <= SAME)
        };
        same.then_some(Node { q: w.q, p: start.p })
    }

    /// The curve's point nearest `p`, from the one `share` of the way from its point `z` to its
    /// point `n`.
    fn nearest(&self, sys: Sys, z: &Node, n: &Node, share: f64, p: Point3) -> Option<Node> {
        let mut w = self.onto(
            sys,
            [z.q[0].lerp(n.q[0], share), z.q[1].lerp(n.q[1], share)],
            &[],
        )?;
        for _ in 0..NEWTON {
            let (r, x) = self.tangent(sys, &w)?;
            let a = (p - w.p).dot(x);
            let Some(to) = self.onto(sys, [w.q[0] + r[0] * a, w.q[1] + r[1] * a], &[]) else {
                break;
            };
            if to.p.dist(p) >= w.p.dist(p) {
                break;
            }
            w = to;
        }
        Some(w)
    }

    /// The step of the curve followed through `nodes` that runs through `p`, and its point there.
    pub(in super::super) fn on_nodes(
        &self,
        sys: Sys,
        nodes: &[Node],
        p: Point3,
    ) -> Option<(usize, Node)> {
        nodes.windows(2).enumerate().find_map(|(i, w)| {
            let d = w[1].p - w[0].p;
            // A step's curve strays from its chord by far less than its length.
            if off_chord(p, w[0].p, w[1].p) > d.norm() {
                return None;
            }
            let share = ((p - w[0].p).dot(d) / d.dot(d)).clamp(0.0, 1.0);
            let at = self.nearest(sys, &w[0], &w[1], share, p)?;
            let far = at.p.dist(w[0].p).max(at.p.dist(w[1].p));
            (at.p.dist(p) <= SAME && far <= d.norm() + SAME).then_some((i, at))
        })
    }

    /// Cuts every curve at the corners it runs through. A step along a curve tells nothing of a
    /// stretch between its two ends that the body holds: another curve that ends at the corners
    /// either end of such a stretch does. Of the pieces those the body holds are let go, and those
    /// followed twice, from either side of such a stretch, kept once.
    pub(super) fn cut_at_corners(&mut self) -> Result<()> {
        let mut out: Vec<WallCurve> = Vec::new();
        for c in std::mem::take(&mut self.curves) {
            self.run.poll()?;
            let mut cuts = Vec::new();
            for (k, v) in self.corners.iter().enumerate() {
                if c.ends.contains(&k) || v.contacts.is_empty() {
                    continue;
                }
                let Some((i, at)) = self.on_nodes(c.sys, &c.nodes, v.p) else {
                    continue;
                };
                // A held plane's chart is fixed at one instant, even
                // where the finite face arrives at another. Accept
                // that material contact on the same held face while
                // still requiring the moving cap's own contact.
                let same = self.contacts(c.sys, &at).is_some_and(|own| {
                    own.iter().enumerate().all(|(i, o)| {
                        if v.contacts.iter().any(|c| self.same(v.p, c, o)) {
                            return true;
                        }
                        let Sys::Cross(a, b) = c.sys else {
                            return false;
                        };
                        let Some(h) = self.held_face([a, b][i]) else {
                            return false;
                        };
                        self.faces[h].turn_plane == TurnPlane::Transverse
                            && matches!(self.sheets[[b, a][i]].map, SheetMap::Cap { .. })
                            && self
                                .face_of([b, a][i])
                                .is_some_and(|f| self.faces[f].turn_plane == TurnPlane::Axial)
                            && v.contacts.iter().any(|c| {
                                self.carve.pose(c.tau).point(c.y).dist(v.p)
                                    <= crate::sweep::solid::grazing::FIT
                                    && self.covers(h, c.y).is_some()
                            })
                    })
                });
                if same {
                    cuts.push((i, at.p.dist(c.nodes[i].p), at, k));
                }
            }
            if cuts.is_empty() {
                out.push(c);
                continue;
            }
            cuts.sort_by(|a, b| (a.0, a.1).partial_cmp(&(b.0, b.1)).unwrap());
            let (mut from, mut nodes, mut next) = (c.ends[0], vec![c.nodes[0]], 1);
            let last = (
                c.nodes.len() - 1,
                f64::INFINITY,
                c.nodes[c.nodes.len() - 1],
                c.ends[1],
            );
            for (i, _, at, k) in cuts.into_iter().chain([last]) {
                let upto = if k == c.ends[1] { i } else { i + 1 };
                nodes.extend(
                    c.nodes[next..upto.max(next)]
                        .iter()
                        .filter(|n| n.p.dist(at.p) > SAME),
                );
                nodes.push(at);
                next = upto.max(next);
                // The ones by the cut before are it.
                let first = nodes[0].p;
                let mut n = 0;
                nodes.retain(|w| (std::mem::replace(&mut n, 1) == 0) || w.p.dist(first) > SAME);
                let whole = std::mem::replace(&mut nodes, vec![at]);
                let ends = [std::mem::replace(&mut from, k), k];
                if whole.len() < 2 {
                    continue;
                }
                let Some((_, m)) = self.middle(c.sys, &whole) else {
                    return Err(unsupported(&format!(
                        "{} cut at a corner it runs through, with no middle",
                        self.title(c.sys)
                    )));
                };
                if self.hidden(c.sys, m.p)?.is_none() {
                    let beside = self.parted(c.sys, &whole);
                    out.push(WallCurve {
                        sys: c.sys,
                        nodes: whole,
                        ends,
                        beside,
                        eased: [None; 2],
                    });
                }
            }
        }
        for c in out {
            let twice = (self.curves.iter()).any(|o| {
                o.sys == c.sys
                    && (o.ends == c.ends || o.ends == [c.ends[1], c.ends[0]])
                    && c.ends[0] != c.ends[1]
                    && (self.middle(c.sys, &c.nodes))
                        .is_some_and(|(_, m)| self.on_nodes(c.sys, &o.nodes, m.p).is_some())
            });
            if !twice {
                self.curves.push(c);
            }
        }
        Ok(())
    }

    /// The pinch the curve runs into from `z` the way `way`, where it does: followed to it by
    /// halves of the way left, its two contacts come nearer each other each time, until the points
    /// found run into the pinch itself. Neither contact passes a fold on the way to a swallowtail:
    /// where one's bend changes its sign the points found are another pair's.
    pub(super) fn runs_into(&self, sys: Sys, z: &Node, way: Vec3) -> Option<Node> {
        let m = self
            .pinch(sys)
            .filter(|m| m.turns() || matches!(m, Pinch::Fold(..)))?;
        let w = self
            .pinched(sys, m, z.q)
            .filter(|w| (w.p - z.p).dot(way) > 0.0)?;
        let sheets = self.sheets_of(sys);
        if let Pinch::Fold(end, f, i) = m {
            let sh = &self.sheets[sheets[i]];
            // A zero of the extended surface can be beyond a trim.
            // There is then a side to meet before the contacts coalesce.
            if !self.on_face(f, sh.generator(w.q[i])?.1) {
                return None;
            }
            let mut z = *z;
            for _ in 0..HALVINGS {
                let d = z.p.dist(w.p);
                if d <= SAME {
                    return Some(w);
                }
                let t = sh.instant(z.q[i])?.0;
                let mid = t + (end - t) * 0.5;
                let q = [z.q[0].lerp(w.q[0], 0.5), z.q[1].lerp(w.q[1], 0.5)];
                let half = self.onto(sys, q, &[(i, Con::Tau(mid))])?;
                if half.p.dist(w.p) >= d || !self.charted(sys, &half) {
                    return None;
                }
                z = half;
            }
            return None;
        }
        let gap =
            |n: &Node| (self.on_first(sys, n)).map_or(f64::INFINITY, |q| (q[1] - q[0]).norm());
        let folds = |n: &Node| match m {
            Pinch::Swallowtail(f) => {
                let bend = |k: usize| self.con(sheets[k], n.q[k], Con::Bend(f)).map(|b| b.0 > 0.0);
                Some([bend(0), bend(1)])
            }
            _ => None,
        };
        let side = folds(z);
        let mut z = *z;
        let mut g = gap(&z);
        for _ in 0..HALVINGS {
            if z.p.dist(w.p) <= SAME {
                return Some(w);
            }
            let half = self.onto(
                sys,
                [z.q[0].lerp(w.q[0], 0.5), z.q[1].lerp(w.q[1], 0.5)],
                &[],
            )?;
            let then = gap(&half);
            if then >= g || half.p.dist(w.p) >= z.p.dist(w.p) || folds(&half) != side {
                return None;
            }
            // Where the last two points say the contacts meet: the two sheets' equations lose
            // their rank at the pinch, so no point much nearer it is solved. The curve turns back
            // there with its contacts changed over, so its way from the pinch goes with the square
            // of the way between their places on the sheet, and their fourth power is left out.
            let met = half.p + (half.p - z.p) * (then * then / (g * g - then * then));
            if met.dist(w.p) <= SAME {
                return Some(w);
            }
            (z, g) = (half, then);
        }
        None
    }

    /// The curve that leaves the pinch `w`, where it turns back, as its two contacts part, followed; `None` where none
    /// does on the wall. The two contacts lie on one line along the point's velocity through the
    /// body's frame there, which gives where Newton's method starts from.
    pub(super) fn parting(
        &self,
        sys: Sys,
        m: Pinch,
        w: Node,
        crew: &Crew,
    ) -> Result<Option<(Vec<Node>, Stop)>> {
        let Sys::Cross(a, b) = sys else {
            return Ok(None);
        };
        let Some((tau, y)) = self.sheets[a].generator(w.q[0]) else {
            return Ok(None);
        };
        if let Pinch::Join(e, i) = m {
            return self.parting_at(sys, w, &|h| self.step_from_join(sys, w, e, i, h), crew);
        }
        if let Pinch::Fold(end, f, i) = m {
            // At a cap fold the first two time derivatives vanish.
            // A negative cubic into the motion places the corner inside.
            // Confirm it on the trimmed solid, allowing for the residual
            // of the solved corner as well as coordinate rounding.
            if self.inward_fold(sys, &w, end, f).is_some() {
                return Ok(None);
            }
            // At higher order contact the return curve may have zero
            // spatial velocity. Continue in contact time at departure.
            let s = [a, b][i];
            let speed = self.carve.speed(w.p);
            let at = |h: f64| {
                let t = end + (h / speed).min(0.5).copysign(0.5 - end);
                let mut q = w.q;
                let (_, dt) = self.sheets[s].instant(q[i])?;
                q[i] = q[i] + dt * ((t - end) / dt.dot(dt));
                let z = self.onto(sys, q, &[(i, Con::Tau(t))])?;
                (z.p.dist(w.p) > SAME && self.charted(sys, &z)).then_some(z)
            };
            return self.parting_at(sys, w, &at, crew);
        }
        if let Pinch::Across(end, _, i) = m {
            // The point's place in the body at the end lies past the edge on its way through the body,
            // and the one it touched before on the near side: from as far off either way.
            let (cap, graze) = if i == 1 { (a, b) } else { (b, a) };
            let speed = self.carve.motion.body_twist(end).at(y).norm();
            let at = |h: f64| {
                let gone = (h / speed).min(0.5);
                let tau = if end > 0.5 { end - gone } else { end + gone };
                let half = (self.carve.pose(tau).inverse().point(w.p) - y) * 0.5;
                let on = self.inverse(cap, end, y - half, Some(w.q[1 - i]))?;
                let by = self.inverse(graze, tau, y + half, Some(w.q[i]))?;
                let q = if i == 1 { [on, by] } else { [by, on] };
                self.onto(sys, q, &[(i, Con::Tau(tau))])
            };
            return self.parting_at(sys, w, &at, crew);
        }
        let v = self.carve.motion.body_twist(tau).at(y);
        // The two contacts' ways from the pinch along the sheet: there its map drops rank, and the
        // points either way along the way it does run into one, `d·Δx + u·Δτ = 0` for the sheet's
        // slopes. (The point may be at rest, `u = 0`: the instants alone part the two then.)
        if !matches!(m, Pinch::Along(..) | Pinch::Swallowtail(_)) {
            return Ok(None);
        }
        let Some(((_, u, x), (_, dt))) = self.sheets[a]
            .d1(w.q[0])
            .zip(self.sheets[a].instant(w.q[0]))
        else {
            return Ok(None);
        };
        // By a length of the point's way through the body, but no more than the motion's time.
        let scale = v.norm().recip().min(0.5 / self.side);
        let r = if dt.y == 0.0 {
            Vec2::new(1.0, -u.dot(x) / x.dot(x))
        } else {
            // Of a sheet whose first parameter is no instant, the way the map drops rank along.
            let (uu, uv, vv) = (u.dot(u), u.dot(x), x.dot(x));
            if uu > vv {
                Vec2::new(-uv / uu, 1.0)
            } else {
                Vec2::new(1.0, -uv / vv)
            }
        };
        let r = r * (scale / dt.dot(r));
        if !(r.x.is_finite() && r.y.is_finite()) {
            return Ok(None);
        }
        let at = |h: f64| {
            let q = [w.q[0] + r * h, w.q[1] - r * h];
            let tau = self.sheets[a].instant(q[0])?.0;
            self.onto(sys, q, &[(0, Con::Tau(tau))])
        };
        self.parting_at(sys, w, &at, crew)
    }

    /// The curve of `sys` out of its point `w`, where its sheets are tangent, followed from the
    /// farthest place short of the stated resolution at which `at` finds it on the wall, by the
    /// length to look for it at; `None` where it finds none.
    pub(super) fn parting_at(
        &self,
        sys: Sys,
        w: Node,
        at: &dyn Fn(f64) -> Option<Node>,
        crew: &Crew,
    ) -> Result<Option<(Vec<Node>, Stop)>> {
        // Of two charts of one set, those that hold the place part there; another's curve starts
        // farther off, where a side of it is crossed.
        if !self.charted(sys, &w) {
            return Ok(None);
        }
        let mut h = self.side;
        while h > SAME {
            if let Some(z) = at(h)
                && z.p.dist(w.p) <= self.side
                && !self.one_contact(sys, &z)
                && self.flanks(sys, &z).is_some()
                && self.hidden(sys, z.p)?.is_none()
            {
                let (rest, stop) = self.walk(sys, z, z.p - w.p, false, crew)?;
                let mut nodes = vec![w];
                nodes.extend(rest);
                return Ok(Some((nodes, stop)));
            }
            h *= 0.5;
        }
        Ok(None)
    }

    /// The face of a grazing sheet of `sys`, a cylinder or a cone, that whole rulings of graze at
    /// one instant between `z` and `n`.
    ///
    /// The rate runs along each ruling as a line does, `n·(A₀ + l·A₁)` ([`ruled`]). A sheet by the
    /// instant and the place round the face solves that for the one place `l`, and has none where
    /// `n·A₁` is nothing. A grazing point there has `n·A₀` nothing too, so its whole ruling grazes,
    /// and `A₀` and `A₁` run along one line, so that the circle where they cancel does as well.
    pub(super) fn whole_rulings(&self, sys: Sys, z: &Node, n: &Node) -> Option<usize> {
        let sheets = self.sheets_of(sys);
        sheets.iter().enumerate().find_map(|(i, &s)| {
            let SheetMap::Graze {
                form: ClosedForm::Linear { .. },
                ..
            } = &self.sheets[s].map
            else {
                return None;
            };
            let f = self.face_of(s)?;
            let turned = |z: &Node| {
                let (tau, y) = self.sheets[s].generator_jet(z.q[i])?;
                let tw = self.carve.motion.body_twist_jet(tau)?;
                Some(ruled::factors(&self.faces[f].surface, tw, y)?.1.value())
            };
            (turned(z)? * turned(n)? <= 0.0).then_some(f)
        })
    }

    /// Whether border `k`'s value at the start of a step `h` long stands within [`SAME`] of zero
    /// along the step, by its change over it.
    pub(super) fn near_zero(&self, a: &[f64], b: &[f64], k: usize, h: f64) -> bool {
        a[k].abs() * h <= SAME * (a[k] - b[k]).abs()
    }

    /// Whether the corner `start` of a curve is held by the contact that holds `bad`, its first place,
    /// less than `tol::LINEAR` deep but deeper than rounding: the curve then goes from it under the wall
    /// that contact is on, and there is no place between where it comes out. Where the wall does go
    /// this way after all, its regions do not close, or run on over the gap, and are refused.
    pub(super) fn sunk(&self, sys: Sys, start: &Node, bad: &Node) -> Result<bool> {
        if self.ball_entry(sys, start, bad).is_some() {
            return Ok(true);
        }
        let Some((t, _)) = self.hidden(sys, bad.p)? else {
            return Ok(false);
        };
        let t = self.deepest_about(sys, start.p, self.deepest_about(sys, bad.p, t));
        Ok(self.held_past_rounding(start.p, t))
    }

    /// Where between `good`, on the wall, and `bad`, held by the body, a third contact first
    /// comes: the point the curve's sheets share with the sheet of the body feature the body
    /// holds it deepest by there.
    pub(super) fn triple(
        &self,
        sys: Sys,
        good: Node,
        bad: Node,
    ) -> Result<Option<(Node, Contact)>> {
        let (mut good, mut bad) = (good, bad);
        let Some((mut t, _)) = self.hidden(sys, bad.p)? else {
            return Ok(None);
        };
        for _ in 0..HALVINGS {
            let d = bad.p - good.p;
            if d.norm() <= tol::LINEAR {
                break;
            }
            let half = |a: &Node, b: &Node| {
                self.onto(
                    sys,
                    [a.q[0].lerp(b.q[0], 0.5), a.q[1].lerp(b.q[1], 0.5)],
                    &[],
                )
            };
            // The sheet that hides the one may be solved for from afar: it is what first does where
            // it meets the curve between the two, and what is past that is hidden too.
            if let Some((w, more)) = self.third_at(sys, bad, t)?
                && (0.0..=d.norm2()).contains(&(w.p - good.p).dot(d))
            {
                let past = match half(&w, &bad) {
                    _ if w.p.dist(bad.p) <= SAME => true,
                    Some(past) => self.hidden(sys, past.p)?.is_some(),
                    None => false,
                };
                if past {
                    return Ok(Some((w, more)));
                }
            }
            let Some(m) = half(&good, &bad) else {
                return Ok(None);
            };
            match self.hidden(sys, m.p)? {
                Some(at) => (bad, t) = (m, at.0),
                None => good = m,
            }
        }
        self.third_at(sys, bad, t)
    }

    /// The point near `bad`, on the curve of `sys`, that a third sheet meets it at: the nearest
    /// that nothing hides, of the sheets of what of the body is at `bad` at the instant `t`; and
    /// that sheet's contact there. No farther than a cell is wide, as `bad` is an end of the one step of
    /// the curve it is looked for on, or nearer its other end, and no step is longer; what lies farther is
    /// no answer, and the curve is refused as lost.
    fn third_at(&self, sys: Sys, bad: Node, t: f64) -> Result<Option<(Node, Contact)>> {
        let t = self.deepest_about(sys, bad.p, t);
        let y = self.carve.motion.rate(t).0.inverse().point(bad.p);
        let sheets = self.sheets_of(sys);
        let own = self.contacts(sys, &bad).unwrap_or_default();
        let (fs, es) = self.parts(y, self.side);
        let mut named: Vec<usize> = es
            .iter()
            .filter(|&&e| self.sweeps(e))
            .filter_map(|&e| self.edge_sheet(e))
            .collect();
        for &f in &fs {
            if self.faces[f].held {
                named.extend(self.cap_sheet(f, 0.0));
                continue;
            }
            named.extend(self.grazes(f));
            for end in [0.0, 1.0] {
                if (t - end).abs() * self.carve.speed(bad.p) <= self.side {
                    named.extend(self.cap_sheet(f, end));
                }
            }
            named.extend(self.faces[f].still.and_then(|at| self.cap_sheet(f, at)));
        }
        let mut best: Option<(f64, Node, Contact)> = None;

        for c in named {
            let Some(q) = self.inverse(c, t, y, None) else {
                continue;
            };
            // A contact the curve has already is no third one.
            if sheets.contains(&c)
                && own
                    .iter()
                    .any(|o| self.same(bad.p, o, &Contact { tau: t, y }))
            {
                continue;
            }
            // Told from the contact it may run into, where there is one.
            let i = (0..sheets.len()).find(|&i| self.shared(sheets[i], c).is_some());

            let Some((w, more)) = self.third(sys, &bad, i.unwrap_or(0), c, q, t) else {
                continue;
            };
            let far = w.p.dist(bad.p);

            if far > self.side || best.as_ref().is_some_and(|b| b.0 <= far) {
                continue;
            }
            if self.hidden(sys, w.p)?.is_none() {
                best = Some((far, w, more));
            }
        }
        Ok(best.map(|b| (b.1, b.2)))
    }

    /// The point near `from` where the curve of `sys` meets the sheet `c`, near its parameters `q`,
    /// the third contact told from that of the curve's sheet `i`; and that contact, where it lies on
    /// the sheet's own face or edge and is none of the curve's. `t` is the instant a held face's
    /// sheet is touched at.
    pub(super) fn third(
        &self,
        sys: Sys,
        from: &Node,
        i: usize,
        c: usize,
        q: Vec2,
        t: f64,
    ) -> Option<(Node, Contact)> {
        let sheets = self.sheets_of(sys);
        let (mut meet, cons) = Self::eqs_of(sys);
        let mut all = sheets.clone();
        all.push(c);
        let mut qs = from.q[..sheets.len()].to_vec();
        qs.push(q);
        meet.push((i, sheets.len()));
        self.solve(&all, &mut qs, &meet, &cons)?;
        let w = self.node(sys, [qs[0], qs[sheets.len() - 1]])?;
        let qc = qs[sheets.len()];
        let (tau, y) = match self.held_face(c) {
            // On a held face's sheet, the point the body holds there at the instant itself.
            Some(_) => (t, self.carve.pose(t).inverse().point(w.p)),
            None => self.sheets[c].generator(qc)?,
        };
        let twice = |o: &Contact| {
            o.y.dist(y) <= SAME && (o.tau - tau).abs() * self.carve.speed(w.p) <= SAME
        };

        (self.held(c, qc, y) && !self.contacts(sys, &w)?.iter().any(twice))
            .then_some((w, Contact { tau, y }))
    }

    /// Where the curve of `sys` ends that comes to `w`, on a fold of its sheet `i`, a grazing sheet
    /// of face `f`: the point just short of it that an edge of the face touches too (the module's
    /// words on folds). The place of the point in the body's frame runs in the face there, and first
    /// reaches the edge after as long as its way to it takes. Or, beside a swallowtail, that the
    /// face itself touches again. As in [`Net::third_at`] no farther off than a step is long.
    pub(super) fn before_fold(
        &self,
        sys: Sys,
        i: usize,
        f: usize,
        w: &Node,
    ) -> Result<Option<(Node, Contact)>> {
        let s = self.sheets_of(sys)[i];
        let Some(at) = self.contacts(sys, w).map(|c| c[i]) else {
            return Ok(None);
        };
        let way = -self.carve.motion.body_twist(at.tau).at(at.y);
        let n = self.normal(f, at.y);
        let mut best: Option<(f64, Node, Contact)> = None;
        for &e in self.faces[f].edges.iter().filter(|&&e| self.sweeps(e)) {
            let ed = &self.edges[e];
            let foot = |y: Point3| {
                let t = ed.curve.project(y, ed.range.0, ed.range.1);
                let (p, d) = ed.curve.d1(t);
                (t, p, n.cross(d))
            };
            let (_, p, m) = foot(at.y);
            let after = (p - at.y).dot(m) / way.dot(m);
            let Some(c) = self.edge_sheet(e).filter(|_| after.is_finite()) else {
                continue;
            };
            let q = Vec2::new(at.tau + after, foot(at.y + way * after).0);
            let Some((z, more)) = self.third(sys, w, i, c, q, q.x) else {
                continue;
            };
            let far = z.p.dist(w.p);
            let short = self.con(s, z.q[i], Con::Bend(f)).is_some_and(|b| b.0 > 0.0);
            if !short || far > self.side || best.as_ref().is_some_and(|b| b.0 <= far) {
                continue;
            }
            if self.hidden(sys, z.p)?.is_none() {
                best = Some((far, z, more));
            }
        }
        for (from, c, q, t) in self.before_swallowtail(sys, i, f, w).unwrap_or_default() {
            let Some((z, more)) = self.third(sys, &from, i, c, q, t) else {
                continue;
            };
            let far = z.p.dist(w.p);
            let short = self.con(s, z.q[i], Con::Bend(f)).is_some_and(|b| b.0 > 0.0);
            if !short || far > self.side || best.as_ref().is_some_and(|b| b.0 <= far) {
                continue;
            }
            if self.hidden(sys, z.p)?.is_none() {
                best = Some((far, z, more));
            }
        }
        Ok(best.map(|b| (b.1, b.2)))
    }

    /// Where to look from for the place at which the curve of `sys`, which comes to `w` on a fold of
    /// its grazing sheet `i` beside a swallowtail, touches face `f` a second time: a point of the curve,
    /// and that contact's sheet, its parameters and its instant.
    ///
    /// Short of the fold the height of the point's place over the face goes, `σ` after its contact, as
    /// `a·σ²/2 + c·σ³/6 + d·σ⁴/24`. Where `c` is small and `d` over zero that is under zero only between
    /// two zeros near its contact, too little to show, and touches zero at one more place just where
    /// `a = c²/(3d)`, at `σ = −2c/d`. `d` is read by central differences of `c`, the cube root of
    /// rounding apart ([`Con::Turn`]): it says only where to look from.
    fn before_swallowtail(
        &self,
        sys: Sys,
        i: usize,
        f: usize,
        w: &Node,
    ) -> Option<Vec<(Node, usize, Vec2, f64)>> {
        let s = self.sheets_of(sys)[i];
        let at = self.contacts(sys, w)?[i];
        let third = |t: f64| {
            let pose = self.carve.motion.pose_jet(Jet::var(2, t))?;
            let y = pose.back_vector(Jet3::constant(w.p - Point3::ZERO) - pose.t);
            Some(self.level(f, y).0.d([0, 0, 3]))
        };
        let step = f64::EPSILON.cbrt();
        let c = third(at.tau)?;
        let d = (third(at.tau + step)? - third(at.tau - step)?) / (2.0 * step);
        if d.is_nan() || d <= 0.0 {
            return None;
        }
        let (r, _) = self.tangent(sys, w)?;
        let slope = self.con(s, w.q[i], Con::Bend(f))?.1.dot(r[i]);
        let l = c * c / (3.0 * d) / slope;
        let from = self.onto(sys, [w.q[0] + r[0] * l, w.q[1] + r[1] * l], &[])?;
        let t = self.contacts(sys, &from)?[i].tau - 2.0 * c / d;
        let y = self.carve.pose(t).inverse().point(from.p);
        let seen = |s: usize| Some((from, s, self.inverse(s, t, y, None)?, t));
        Some(self.grazes(f).filter_map(seen).collect())
    }

    /// Whether `q`, touched by the body point `y`, lies on sheet `s`'s own face or edge, within the
    /// motion.
    pub(super) fn held(&self, s: usize, q: Vec2, y: Point3) -> bool {
        if let Some(h) = self.held_face(s) {
            return self.covers(h, y).is_some();
        }
        let sh = &self.sheets[s];
        let Some((tau, _)) = sh.generator(q) else {
            return false;
        };
        let slack = tol::LINEAR
            / self
                .carve
                .speed(sh.point(q).unwrap_or(y))
                .max(f64::MIN_POSITIVE);
        tau >= -slack
            && tau <= 1.0 + slack
            && match (self.face_of(s), self.edge_of(s)) {
                (Some(f), _) => self.on_face(f, y),
                (_, Some(e)) => self.on_edge(e, y),
                _ => false,
            }
    }

    /// The instant of the depth's top about `t`, climbed to by steps halved until the point moves
    /// less than `tol::LINEAR` through the body's frame over one.
    pub(super) fn deepest_about(&self, sys: Sys, p: Point3, t: f64) -> f64 {
        let s = self.carve.speed(p).max(f64::MIN_POSITIVE);
        let on = (self.on_held(sys)).filter(|_| self.carve.depth(p, t) <= tol::LINEAR);
        let depth = |t: f64| on.map_or_else(|| self.carve.depth(p, t), |h| self.within(h, p, t));
        let (mut t, mut d) = (t, depth(t));
        let mut h = self.side / s;
        while h * s > tol::LINEAR {
            let mut moved = false;
            for x in [t - h, t + h] {
                let x = x.clamp(0.0, 1.0);
                let dx = depth(x);
                if dx > d {
                    (t, d, moved) = (x, dx, true);
                }
            }
            if !moved {
                h *= 0.5;
            }
        }
        t
    }

    // The corners.
}
