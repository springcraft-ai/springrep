//! Follow the curves leaving each corner and identify repeated contacts.

use super::*;

impl Net<'_> {
    /// Every system whose curve may pass through a point with `contacts`, its features those
    /// within `within` of each, with its parameters there.
    fn candidates(&self, contacts: &[Contact], within: f64, slack: f64) -> Vec<(Sys, [Vec2; 2])> {
        let mut out: Vec<(Sys, [Vec2; 2])> = Vec::new();
        let mut through: Vec<Vec<(usize, Vec2)>> = Vec::new();
        for c in contacts {
            let (fs, es) = self.parts(c.y, within);
            let at_end = [0.0, 1.0].into_iter().find(|e| (c.tau - e).abs() <= slack);
            let mut mine = Vec::new();
            for &e in &es {
                if let Some(own) = self.slid_with(e) {
                    let e = own[0];
                    let faces = self.edges[e].faces;
                    let on = faces.iter().find(|&&f| self.faces[f].flow.is_some());
                    if let Some(s) = on.and_then(|&f| self.cap_sheet(f, 0.0))
                        && let Some(q) = self.inverse(s, c.tau, c.y, None)
                    {
                        out.push((Sys::On(s, Con::Side(e)), [q, q]));
                    }
                    continue;
                }
                let Some(s) = self.edge_sheet(e) else {
                    continue;
                };
                let Some(q) = self.inverse(s, c.tau, c.y, None) else {
                    continue;
                };
                if let Some(end) = at_end
                    && (!self.cycles_at(c.y) || (self.held_by(e).is_none() && end == 0.))
                {
                    out.push((Sys::On(s, Con::Tau(end)), [q, q]));
                }
                let stills = self.edges[e].faces.map(|f| self.faces[f].still);
                for at in stills.into_iter().flatten() {
                    if (c.tau - at).abs() <= slack {
                        out.push((Sys::On(s, Con::Tau(at)), [q, q]));
                    }
                }
                if let Some(h) = self.held_by(e) {
                    let g = self.other(e, h);
                    if !self.faces[g].held {
                        let on = self.trim_rates(e, g).into_iter();
                        out.extend(on.map(|c| (Sys::On(s, c), [q, q])));
                    }
                } else if self.edges[e].side.is_some() || self.shared_latitude(e) {
                    out.push((Sys::On(s, Con::Rate(self.edges[e].faces[0])), [q, q]));
                } else if self.edges[e].convex {
                    mine.push((s, q));
                    for f in self.edges[e].faces {
                        let on = self.grazing(f).into_iter();
                        out.extend(on.map(|c| (Sys::On(s, c), [q, q])));
                    }
                }
            }
            for &f in &fs {
                for s in self.grazes(f) {
                    if let Some(v) = self.ridge(s)
                        && self.grazes(f).find(|&g| self.ridge(g).is_some()) == Some(s)
                    {
                        let q = Vec2::new(c.tau, v);
                        if self.sheets[s]
                            .generator(q)
                            .is_some_and(|(_, y)| y.dist(c.y) <= within.max(SAME))
                        {
                            out.push((Sys::On(s, Con::Par(v)), [q, q]));
                        }
                    }
                    let Some(q) = self.inverse(s, c.tau, c.y, None) else {
                        continue;
                    };
                    if self.sheets[s]
                        .generator(q)
                        .is_none_or(|g| g.1.dist(c.y) > within.max(SAME))
                    {
                        continue;
                    }
                    // Where the sheet meets itself its curves leave from either side.
                    for q in [Some(q), self.around_from(s, q)].into_iter().flatten() {
                        mine.push((s, q));
                        out.extend(self.own_cuts(s).map(|c| (Sys::On(s, c), [q, q])));
                        if self.folded(s, q) {
                            // A fixed ruling along a smooth plane trim already
                            // has the edge's inward rate as its border equation.
                            let covered = self.at.face_sheets[f].iter().any(|&g| {
                                self.plane_ruling(f, g)
                                    && self.inverse(g, c.tau, c.y, None).is_some_and(|u| {
                                        self.sheets[g].generator(u).is_some_and(|(_, p)| {
                                            p.dist(c.y) <= crate::sweep::solid::grazing::FIT
                                        })
                                    })
                            }) && self.faces[f]
                                .edges
                                .iter()
                                .any(|&e| self.eased(e) == Some(f) && self.on_edge(e, c.y));
                            if !covered {
                                out.push((Sys::On(s, Con::Part(f, true)), [q, q]));
                            }
                        }
                        if let Some(end) = at_end
                            && (!self.cycles_at(c.y) || end == 0.)
                        {
                            for sys in self.end_curves(s, end) {
                                out.push((sys, [q, q]));
                            }
                        }
                    }
                }
                if let Some(end) = at_end
                    .filter(|_| !self.cycles_at(c.y))
                    .or(self.faces[f].held.then_some(0.0))
                    && let Some(s) = self.cap_sheet(f, end)
                    && let Some(q) = self.inverse(s, c.tau, c.y, None)
                {
                    mine.push((s, q));
                }
                if let Some(at) = self.faces[f].still
                    && (c.tau - at).abs() <= slack
                    && let Some(s) = self.cap_sheet(f, at)
                    && let Some(q) = self.inverse(s, c.tau, c.y, None)
                {
                    mine.push((s, q));
                }
            }
            for v in &self.verts {
                if v.p.dist(c.y) <= within.max(SAME)
                    && let Some(&e) = v.edges.iter().min()
                    && !self.edges[e].closed
                    && let Some(s) = self.edge_sheet(e)
                {
                    let ed = &self.edges[e];
                    let t = if self.verts[ed.verts[0]].p.dist(v.p) == 0.0 {
                        ed.range.0
                    } else {
                        ed.range.1
                    };
                    let q = Vec2::new(c.tau, t);
                    out.push((Sys::On(s, Con::Par(t)), [q, q]));
                }
            }
            through.push(mine);
        }
        for i in 0..through.len() {
            for j in i + 1..through.len() {
                if self.cycles_at(contacts[i].y) && (contacts[i].tau - contacts[j].tau).abs() == 1.
                {
                    continue;
                }
                for &(a, qa) in &through[i] {
                    for &(b, qb) in &through[j] {
                        if self.touch(a, b) || (a != b && self.home(a) == self.home(b)) {
                            continue;
                        }
                        out.push(if (a, qa.x) <= (b, qb.x) {
                            (Sys::Cross(a, b), [qa, qb])
                        } else {
                            (Sys::Cross(b, a), [qb, qa])
                        });
                    }
                }
            }
        }
        out
    }

    /// The corner at `p`, found or made, its contacts joined with `contacts`.
    pub(in super::super) fn corner(
        &mut self,
        p: Point3,
        mut contacts: Vec<Contact>,
        todo: &mut Vec<usize>,
    ) -> usize {
        if self.cycles_at(p) {
            for i in 0..contacts.len() {
                let t = contacts[i].tau;
                if (t == 0. || t == 1.) && !contacts.iter().any(|c| c.tau == 1. - t) {
                    contacts.push(Contact {
                        tau: 1. - t,
                        y: self.carve.pose(1. - t).inverse().point(p),
                    });
                }
            }
        }
        // At a change of ownership the next curve may leave by a
        // different body point, at a different instant on the orbit.
        for i in 0..contacts.len() {
            let c = contacts[i];
            for &s in self.members.values().flatten() {
                if self.full_cycle() && self.orbit_strip(s) {
                    continue;
                }
                let sh = &self.sheets[s];
                let Some(q) = self.inverse(s, c.tau, c.y, None) else {
                    continue;
                };
                if q.y < sh.lo.y - tol::LINEAR
                    || q.y > sh.hi.y + tol::LINEAR
                    || sh.point(q).is_none_or(|z| z.dist(p) > tol::LINEAR)
                {
                    continue;
                }
                let at = self.in_home(s, q);
                for (b, d) in self.copies(s) {
                    let at = at - d;
                    let (_, shift, scale) = self.charts[b].unwrap_or((b, Vec2::ZERO, 1.0));
                    let other = Vec2::new(at.x - shift.x, (at.y - shift.y) / scale);
                    let mate = &self.sheets[b];
                    if other.y < mate.lo.y - tol::LINEAR || other.y > mate.hi.y + tol::LINEAR {
                        continue;
                    }
                    let other = Vec2::new(other.x.clamp(0.0, 1.0), other.y);
                    if mate.point(other).is_some_and(|z| z.dist(p) <= tol::LINEAR)
                        && let Some((tau, y)) = mate.generator(other)
                    {
                        contacts.push(Contact { tau, y });
                    }
                }
            }
        }
        let k = match self.corners.iter().position(|v| v.p.dist(p) <= SAME) {
            Some(k) => k,
            None => {
                self.corners.push(Vertex::bare(p));
                self.corners.len() - 1
            }
        };
        let mut grew = false;
        for c in contacts {
            let known = |d: &Contact| self.same(p, d, &c) || self.over_smooth(p, d, &c);
            if !self.corners[k].contacts.iter().any(known) {
                self.corners[k].contacts.push(c);
                grew = true;
            }
        }
        if grew && !todo.contains(&k) {
            todo.push(k);
        }
        k
    }

    /// What comes of `job`.
    pub(in super::super) fn follow_one(&self, job: Job, crew: &Crew) -> Followed {
        match job {
            Job::Walk(sys, z, way) => {
                (self.walk(sys, z, way, true, crew)).map(|c| Found::Curve(Some(c)))
            }
            Job::Rise(sys, z, way) => self.risen(sys, z, way, crew).map(Found::Curve),
            Job::Unfold(sys, z, i) => self.unfolded(sys, z, i, crew).map(Found::Curve),
            Job::Part(sys, m, w) => self.parting(sys, m, w, crew).map(Found::Curve),

            Job::Leaving(p, contacts) => Ok(Found::Leaving(self.leaving(p, &contacts))),
            Job::Near(near) => self.curve_near(&near),
        }
    }

    /// Follows every curve through each corner in `todo`, and through the corners they reach.
    pub(super) fn spread(&mut self, mut todo: Vec<usize>, crew: &Crew) -> Result<()> {
        // Each corner's curves are found, and each followed, by whichever thread is free, and what comes
        // of them is taken in the order they were asked for.
        let mut orders: VecDeque<(usize, usize, Option<Slot>)> = VecDeque::new();
        loop {
            for k in std::mem::take(&mut todo).into_iter().rev() {
                let v = &self.corners[k];
                let i = crew.order(Job::Leaving(v.p, v.contacts.clone()));
                orders.push_back((k, i, None));
            }
            let Some((k, i, from)) = orders.pop_front() else {
                return Ok(());
            };
            self.run.poll()?;
            let found = (crew.ask(self, i)).ok_or_else(thread_lost)?;
            let Some(slot) = from else {
                let Found::Leaving(out) = found? else {
                    continue;
                };
                for (slot, job) in out {
                    let v = &self.corners[k];
                    if self.among(v.p, &v.slots, &slot) || self.among(v.p, &v.ordered, &slot) {
                        continue;
                    }
                    self.corners[k].ordered.push(slot.clone());
                    orders.push_back((k, crew.order(job), Some(slot)));
                }
                continue;
            };
            // It has come here from its other end since.
            let v = &self.corners[k];
            if self.among(v.p, &v.slots, &slot) {
                continue;
            }
            let found = found.map_err(|e| self.tip(v.p, &v.contacts, e))?;
            let sys = slot.sys;
            self.corners[k].slots.push(slot);
            if let Found::Curve(Some((nodes, stop))) = found {
                self.keep(k, sys, nodes, stop, &mut todo);
            }
        }
    }

    /// The curves that may leave a corner at `p`, of `contacts`; the way out is nothing where it is a
    /// pinch the curve turns back at.
    pub(super) fn leaving(&self, p: Point3, contacts: &[Contact]) -> Vec<(Slot, Job)> {
        let mut out = Vec::new();
        let slack = SAME / self.carve.speed(p).max(f64::MIN_POSITIVE);
        let mut done: Vec<Sys> = Vec::new();
        let mut candidates = self.candidates(contacts, tol::LINEAR, slack);
        // At a pole the material time is indeterminate. Both
        // equator lifts and the cap crossing still depart there.
        let mut pole = None;
        if let Some((o, k, _, _)) = self.ring_diameter()
            && 2. * (p - o).cross(k).norm() <= crate::sweep::solid::grazing::FIT
            && let Some((a, b)) = self.cap_sheet(0, 0.).zip(self.cap_sheet(0, 1.))
            && let Some((u, v)) = self
                .inverse(a, 0., p, None)
                .zip(self.inverse(b, 1., p, None))
        {
            pole = Some(Sys::Cross(a, b));
            candidates.push((Sys::Cross(a, b), [u, v]));
            for s in self.grazes(0).filter(|&s| self.factor(s) == Some(false)) {
                for t in [0., 1.] {
                    if let Some(q) = self.inverse(s, t, p, None)
                        && self.sheets[s]
                            .point(q)
                            .is_some_and(|w| w.dist(p) <= tol::LINEAR)
                    {
                        candidates.push((Sys::On(s, Con::Tau(t)), [q, q]));
                    }
                }
            }
        }
        // At a fixed point both end times describe one contact.
        // The two end cylinders can still cross along distinct
        // branches through it. Recover both lifts on the finite face.
        if let crate::sweep::Motion::Turn { origin, axis, .. } = *self.carve.motion
            && let Some(k) = axis.unit()
            && 2. * (p - origin).cross(k).norm() <= crate::sweep::solid::grazing::FIT
        {
            let (from, to) = self.carve.span;
            for (f, face) in self.faces.iter().enumerate() {
                if !matches!(face.surface, Surface::Cylinder(_)) || !self.on_face(f, p) {
                    continue;
                }
                let Some((a, b)) = self.cap_sheet(f, from).zip(self.cap_sheet(f, to)) else {
                    continue;
                };
                let sys = Sys::Cross(a, b);
                if let Some((w, _)) = self
                    .touches(sys)
                    .into_iter()
                    .find(|(w, _)| w.p.dist(p) <= SAME)
                {
                    candidates.push((sys, w.q));
                }
            }
        }
        for (sys, q) in candidates {
            if self.inner_time_cut(sys)
                || self.shared_zone_crossing(sys)
                || self.folded_contact(sys)
            {
                continue;
            }
            if let Some((w, ways)) =
                (self.touches(sys).into_iter()).find(|(w, _)| w.p.dist(p) <= SAME)
            {
                if !done.contains(&sys) {
                    done.push(sys);
                    let by = self.contacts(sys, &w).unwrap_or_default();
                    for way in ways.into_iter().flat_map(|t| [t, -t]) {
                        if !self.goes_in(contacts, sys, &w, way) {
                            let by = by.clone();
                            out.push((Slot { sys, way, by }, Job::Rise(sys, w, way)));
                        }
                    }
                }
                continue;
            }
            let Some(z) = self.onto(sys, q, &[]).filter(|z| {
                z.p.dist(p) <= SAME
                    && (pole == Some(sys) || !self.one_contact(sys, z))
                    && self.charted(sys, z)
            }) else {
                continue;
            };
            let by = self.contacts(sys, &z).unwrap_or_default();
            let slot = |way: Vec3| Slot {
                sys,
                way,
                by: by.clone(),
            };
            if let Some(way) = self.rising(sys, &z) {
                out.extend(way.map(|way| (slot(way), Job::Rise(sys, z, way))));
                continue;
            }
            if let Some(i) = self.on_fold(sys, &z) {
                let slot = slot(Vec3::ZERO);
                out.push((slot, Job::Unfold(sys, z, i)));
                continue;
            }
            let Some((_, x)) = self.tangent(sys, &z) else {
                // Two sheets tangent here, as an edge's sheet and its face's are where the
                // face starts to graze: they share no curve by crossing.
                continue;
            };
            for way in [x, -x] {
                if !self.goes_in(contacts, sys, &z, way) && !self.turns_out(sys, &z, way) {
                    out.push((slot(way), Job::Walk(sys, z, way)));
                }
            }
        }
        for c in contacts {
            let (fs, es) = self.parts(c.y, tol::LINEAR);
            for &e in &es {
                if let Some((sys, z, way)) = self.reflected_ledge(c, e, &es) {
                    let by = self.contacts(sys, &z).unwrap_or_default();
                    out.push((Slot { sys, way, by }, Job::Walk(sys, z, way)));
                }
                self.join_jobs(p, c, e, &mut out);
            }
            let mut pairs: Vec<Sys> = Vec::new();
            let swept: Vec<usize> = es
                .iter()
                .filter(|&&e| self.sweeps(e))
                .filter_map(|&e| self.edge_sheet(e))
                .collect();
            for (i, &a) in swept.iter().enumerate() {
                pairs.extend(swept[i..].iter().map(|&b| Sys::Cross(a.min(b), a.max(b))));
                for &f in &fs {
                    pairs.extend(self.grazes(f).map(|b| Sys::Cross(a.min(b), a.max(b))));
                    for end in [0.0, 1.0].into_iter().chain(self.faces[f].still) {
                        if (c.tau - end).abs() <= slack {
                            pairs.extend(
                                self.cap_sheet(f, end)
                                    .map(|b| Sys::Cross(a.min(b), a.max(b))),
                            );
                        }
                    }
                }
            }
            pairs.extend(
                fs.iter()
                    .flat_map(|&f| self.grazes(f))
                    .map(|a| Sys::Cross(a, a)),
            );
            for &f in &fs {
                for end in [0.0, 1.0].into_iter().chain(self.faces[f].still) {
                    if (c.tau - end).abs() > slack {
                        continue;
                    }
                    let Some(b) = self.cap_sheet(f, end) else {
                        continue;
                    };
                    let across = es
                        .iter()
                        .filter(|&&e| self.edges[e].side.is_some() && self.held_by(e).is_none())
                        .filter(|&&e| self.edges[e].faces.contains(&f))
                        .map(|&e| self.other(e, f));
                    let own = std::iter::once(f).chain(across);
                    let grazes = own.flat_map(|g| self.grazes(g));
                    pairs.extend(grazes.map(|a| Sys::Cross(a.min(b), a.max(b))));
                }
            }
            for sys in pairs {
                let (Some(m), Sys::Cross(a, b)) = (self.pinch(sys), sys) else {
                    continue;
                };
                let Some(w) = self
                    .inverse(a, c.tau, c.y, None)
                    .zip(self.inverse(b, c.tau, c.y, None))
                    .and_then(|(qa, qb)| self.pinched(sys, m, [qa, qb]))
                    .filter(|w| w.p.dist(p) <= SAME)
                else {
                    continue;
                };
                if !m.tangent() && !matches!(m,Pinch::Fold(t,_,_) if t==0. || t==1.) {
                    let Some((_, x)) = self.tangent(sys, &w) else {
                        continue;
                    };
                    let by = self.contacts(sys, &w).unwrap_or_default();
                    for way in [x, -x] {
                        let slot = Slot {
                            sys,
                            way,
                            by: by.clone(),
                        };
                        out.push((slot, Job::Walk(sys, w, way)));
                    }
                    continue;
                }
                let slot = Slot {
                    sys,
                    way: Vec3::ZERO,
                    by: Vec::new(),
                };
                out.push((slot, Job::Part(sys, m, w)));
            }
        }
        out
    }

    /// The way out of `z` of the crossing of two grazing sheets there, where it is by two contacts on
    /// smooth edges ([`Net::eased`]) beside faces held in one surface, and whether it goes any way;
    /// `None` where it is not by such contacts.
    ///
    /// Both sheets are tangent to that surface there, so to each other, and their own way is nothing
    /// but rounding. Each leaves the surface by `κᵢdᵢ²/2`, `dᵢ` the way from its edge into its face
    /// `nᵢ` and `κᵢ` how the face bends along it: the two meet where `√κ₁ n₁·t = √κ₂ n₂·t`, and
    /// within both faces where that is positive.
    fn rising(&self, sys: Sys, z: &Node) -> Option<Option<Vec3>> {
        let Sys::Cross(a, b) = sys else { return None };
        let side = |i: usize, s: usize| {
            let f = self.face_of(s).filter(|&f| !self.faces[f].held)?;
            let (tau, y) = self.sheets[s].generator(z.q[i])?;
            let (_, edges) = self.parts(y, SAME);
            let e = (edges.into_iter()).find(|&e| self.eased(e) == Some(f))?;
            let way = self.into(f, e, y).unit()?;
            // To one side, as [`EdgeRec::behind`] is read.
            let h = self.carve.rho * f64::EPSILON.sqrt();
            let bend = (self.normal(f, y + way * h) - self.normal(f, y)).dot(way) / h;
            let pose = self.carve.pose(tau);
            let (way, up) = (pose.vector(way), pose.vector(self.normal(f, y)));
            let home = self.faces[self.held_by(e)?].home;
            Some((home, way * bend.max(0.0).sqrt(), up))
        };
        let ((ha, wa, up), (hb, wb, _)) = (side(0, a)?, side(1, b)?);
        if ha != hb {
            return None;
        }
        let t = (wa - wb).cross(up).unit();
        let t = t.map(|t| if wa.dot(t) < 0.0 { -t } else { t });
        Some(t.filter(|t| wa.dot(*t) > 0.0 && wb.dot(*t) > 0.0))
    }

    /// The crossing `sys` out of `w` along `t` ([`Net::rising`]), followed; `None` where it is not
    /// on the wall.
    pub(super) fn risen(
        &self,
        sys: Sys,
        w: Node,
        t: Vec3,
        crew: &Crew,
    ) -> Result<Option<(Vec<Node>, Stop)>> {
        let sheets = self.sheets_of(sys);
        // The change of each sheet's parameters that moves its point along `t` by one.
        let along = |i: usize| {
            let (_, u, v) = self.sheets[sheets[i]].d1(w.q[i])?;
            let form = FirstForm::of(u, v);
            let det = form.det();
            (det > 0.0).then(|| form.raised(u.dot(t), v.dot(t)) * det.recip())
        };
        let (Some(da), Some(db)) = (along(0), along(1)) else {
            return Ok(None);
        };
        let at = |h: f64| self.onto(sys, [w.q[0] + da * h, w.q[1] + db * h], &[]);
        self.parting_at(sys, w, &at, crew)
    }

    /// Which sheet of the crossing `sys` is of the grazing rulings of a face that ends on its grazing
    /// circle, folded there ([`FaceRec::folds`]), with its place `z` on that circle.
    fn on_fold(&self, sys: Sys, z: &Node) -> Option<usize> {
        let Sys::Cross(a, b) = sys else { return None };
        [a, b].iter().zip(z.q).position(|(&s, q)| {
            let ruling = matches!(self.sheets[s].map, SheetMap::Graze { .. });
            (self.face_of(s).filter(|&f| ruling && self.faces[f].folds))
                .and_then(|f| self.con(s, q, Con::Part(f, false)))
                .is_some_and(|l| l.0.abs() <= tol::LINEAR)
        })
    }

    /// The crossing `sys` out of `w`, a place at which its sheet `i` is folded ([`Net::on_fold`]),
    /// followed; `None` where it is not on the wall.
    ///
    /// The sheet's map drops rank there: its slope with the instant runs along the ruling, as the
    /// points of the circle go. The other sheet crosses the ruling, so the crossing leaves by the change
    /// of the folded sheet's parameters that moves its point nowhere, and in space goes with the
    /// square of that: it has no way out to the first order, but a place on it is found by that change.
    pub(super) fn unfolded(
        &self,
        sys: Sys,
        w: Node,
        i: usize,
        crew: &Crew,
    ) -> Result<Option<(Vec<Node>, Stop)>> {
        let s = self.sheets_of(sys)[i];
        let Some((p, u, x)) = self.sheets[s].d1(w.q[i]) else {
            return Ok(None);
        };
        // By a length of the point's way through the body, to the side of the circle the face is on.
        let scale = self.carve.speed(p).max(f64::MIN_POSITIVE).recip();
        let r = Vec2::new(1.0, -u.dot(x) / x.dot(x)) * scale;
        let side = |f: usize| {
            let off = self.con(s, w.q[i], Con::Part(f, false))?.1.dot(r);
            Some(off * self.faces[f].beside?)
        };
        let Some(side) = self.face_of(s).and_then(side) else {
            return Ok(None);
        };
        let at = |h: f64| {
            let mut q = w.q;
            q[i] = q[i] + r * h.copysign(side);
            let tau = self.sheets[s].instant(q[i])?.0;
            self.onto(sys, q, &[(i, Con::Tau(tau))])
        };
        self.parting_at(sys, w, &at, crew)
    }

    /// The reason `e` that no curve is followed out of the corner `p`, named where it is that one
    /// face touches `p` throughout the motion, as a ball does a point of the axis it turns about:
    /// every grazing curve of the face runs through it, so a whole line of the grazing sheet's
    /// parameters comes to the one point, a tip of the wall's face, and the sheet's slopes tell no
    /// way out of it.
    fn tip(&self, p: Point3, contacts: &[Contact], e: Error) -> Error {
        let (a, b) = self.carve.span;
        let on = |f: usize, t: f64| {
            let y = self.carve.pose(t).inverse().point(p);
            self.level(f, Jet3::constant(y)).0.value().abs() <= SAME
        };
        let whole = |f: &usize| [a, 0.5 * (a + b), b].iter().all(|&t| on(*f, t));

        let touched = |c: &Contact| {
            self.parts(c.y, SAME)
                .0
                .iter()
                .filter(|&&f| !self.faces[f].held)
                .any(whole)
        };
        if e == Error::Canceled || !contacts.iter().any(touched) {
            return e;
        }
        unsupported(&format!(
            "a face that comes to a tip at {p:?}, which it touches throughout the motion"
        ))
    }

    /// Whether the curve `c` runs under the wall all its way from its end `z`, as one of the `contacts` of
    /// the corner there that is not its own and is tangent to it holds each of its places, less than
    /// `tol::LINEAR` deep but deeper than rounding: what [`Net::goes_in`] cannot tell by the slope there.
    fn runs_under(&self, contacts: &[Contact], c: &WallCurve, z: &Node) -> bool {
        let own = self.contacts(c.sys, z).unwrap_or_default();
        let one = |o: &Contact, x: &Contact| self.same(z.p, o, x) || self.at_once(z.p, o, x);
        let others = contacts.iter().filter(|x| !own.iter().any(|o| one(o, x)));
        let mut places: Vec<Point3> = c.nodes.iter().map(|n| n.p).collect();
        if places[0].dist(z.p) > 0.0 {
            places.reverse();
        }
        others.into_iter().any(|x| {
            let mut t = x.tau;
            places[1..].iter().all(|&p| {
                t = self.deepest_about(c.sys, p, t);
                self.held_past_rounding(p, t)
            })
        })
    }

    /// Whether the body holds `p` at the instant `t` deeper than rounding makes of a point on its
    /// boundary.
    pub(super) fn held_past_rounding(&self, p: Point3, t: f64) -> bool {
        // The point's place in the body's frame is out by no more than seven half roundings of the
        // lengths it is made of, and its height over a face by the few of another three products: under
        // the 32 of [`ROUNDED`].
        let far = p.norm() + self.carve.pose(t).inverse().t.norm() + self.carve.size;
        self.carve.depth(p, t) > ROUNDED * far
    }

    /// Drops the curves that leave a corner they end at into the body ([`Net::goes_in`]): one followed
    /// past the corner before it was found, and cut there since.
    pub(super) fn drop_hidden(&mut self) {
        let hidden = |c: &WallCurve| {
            let n = c.nodes.len();
            [(0, 1, 0), (n - 1, n - 2, 1)]
                .into_iter()
                .any(|(i, j, end)| {
                    let (z, next) = (&c.nodes[i], &c.nodes[j]);
                    self.tangent(c.sys, z).is_some_and(|(_, x)| {
                        let way = if x.dot(next.p - z.p) < 0.0 { -x } else { x };
                        // A cut made after tracing creates a new departure.
                        // Apply the same held-plane test as at a walk start.
                        self.enters_rim(c.sys, z.p, way)
                            || self.goes_in(&self.corners[c.ends[end]].contacts, c.sys, z, way)
                    }) || self.runs_under(&self.corners[c.ends[end]].contacts, c, z)
                })
        };
        let keep: Vec<bool> = self
            .curves
            .iter()
            .map(|c| {
                !hidden(c)
                    && !self.covered_rim(c)
                    && !self.covered_zone_cut(c)
                    && !self.covered_vertex(c)
                    && !self.beyond_polygon(c.sys)
                    && !self.beyond_cap(c)
            })
            .collect();
        let mut keep = keep.into_iter();
        self.curves.retain(|_| keep.next().unwrap_or(true));
    }

    /// Whether the curve of `sys` out of `z` the way `way` goes at once into the body as one of the
    /// corner's `contacts` that is not its own places it: behind the face the body touches the
    /// corner with there. Near a swallowtail it may come out again before it is deep enough for its
    /// depth to tell ([`Net::hidden`]).
    fn goes_in(&self, contacts: &[Contact], sys: Sys, z: &Node, way: Vec3) -> bool {
        let own = self.contacts(sys, z).unwrap_or_default();
        contacts.iter().any(|c| {
            let (faces, edges) = self.parts(c.y, SAME);
            let &[f] = &faces[..] else { return false };
            if !edges.is_empty() || own.iter().any(|o| self.same(z.p, o, c)) {
                return false;
            }
            let pose = self.carve.pose(c.tau);
            if let Some(v) = self.faces[f].ridge
                && let Surface::Cone(cone) = &self.faces[f].surface
            {
                let (sin, cos) = cone.half_angle.sin_cos();
                let axis = cone.frame.z;
                let tip = cone.frame.origin + axis * (v * cos);
                if c.y.dist(tip) <= SAME {
                    // At an apex the projected longitude is arbitrary.
                    // A direction enters the cone only if it goes
                    // behind every limiting tangent plane.
                    let k = pose.vector(axis);
                    return way.cross(k).norm() * cos.abs() - way.dot(k) * sin * self.faces[f].out
                        < -tol::TANGENT;
                }
            }
            way.dot(pose.vector(self.normal(f, c.y))) < -tol::TANGENT
        })
    }

    /// Whether the curve `slot` out of a corner at `p` is among `of`; where it leaves only one way,
    /// that is nothing. A sheet that crosses itself has its two contacts in either order.
    fn among(&self, p: Point3, of: &[Slot], slot: &Slot) -> bool {
        let one = |a: &Slot| {
            let known = |b: &Contact| a.by.iter().any(|a| self.same(p, a, b));
            a.by.is_empty() || slot.by.iter().all(known)
        };
        // Keep directions within half the acute angle between the two lines.
        let near = match self.touching(slot.sys, p) {
            Some([a, b]) => ((1. + a.dot(b).abs()) * 0.5).sqrt(),
            None => 0.0,
        };
        of.iter().any(|s| {
            s.sys == slot.sys && (slot.way == Vec3::ZERO || s.way.dot(slot.way) > near && one(s))
        })
    }

    /// Keeps a curve followed from corner `k` to where it stopped, and that corner.
    pub(super) fn keep(
        &mut self,
        k: usize,
        sys: Sys,
        nodes: Vec<Node>,
        stop: Stop,
        todo: &mut Vec<usize>,
    ) {
        let Stop::At(w, cs) = stop else { return };
        let e = self.corner(w.p, cs, todo);
        let way = self.way_from(sys, &w, nodes[nodes.len() - 2].p - w.p);
        let by = self.contacts(sys, &w).unwrap_or_default();
        self.corners[e].slots.push(Slot { sys, way, by });
        let beside = self.parted(sys, &nodes);
        self.curves.push(WallCurve {
            sys,
            nodes,
            ends: [k, e],
            beside,
            eased: [None; 2],
        });
    }

    /// The way the curve of `sys` leaves its end `w` by, `chord` the way to a point of it near by:
    /// along that where its sheets are tangent.
    fn way_from(&self, sys: Sys, w: &Node, chord: Vec3) -> Vec3 {
        if let Some(ways) = self.touching(sys, w.p) {
            let ways = ways.into_iter().flat_map(|t| [t, -t]);
            return ways
                .max_by(|a, b| a.dot(chord).total_cmp(&b.dot(chord)))
                .unwrap_or(chord);
        }
        match (self.tangent(sys, w)).filter(|_| self.rising(sys, w).is_none()) {
            Some((_, t)) if t.dot(chord) < 0.0 => -t,
            Some((_, t)) => t,
            None => chord,
        }
    }

    /// Whether two contacts at `p` are one: by the same point of the body, which stays there between
    /// their instants too. A point of the body may come back to where it was, on an edge that turns
    /// about a point of its own above all, and touches it then a second time. One that rides along a
    /// path touches every place with one point of its rim, and a place it touches three times may be
    /// touched midway between two of them: so each part of the time between is halved until the point is
    /// found elsewhere, or moves no farther than two solutions of one point stand apart.
    pub(in super::super) fn same(&self, p: Point3, a: &Contact, b: &Contact) -> bool {
        if a.y.dist(b.y) > SAME {
            return false;
        }
        let mut parts = vec![(a.tau.min(b.tau), a.tau.max(b.tau))];
        while let Some((x, y)) = parts.pop() {
            let m = 0.5 * (x + y);
            if self.carve.pose(m).inverse().point(p).dist(a.y) > SAME {
                return false;
            }
            if m > x && m < y && self.carve.speed_over(p, (x, y)) * (y - x) > SAME {
                parts.extend([(x, m), (m, y)]);
            }
        }
        true
    }

    /// Whether two contacts at `p` are one, over a smooth edge.
    ///
    /// The faces beside it may meet there at an angle of `tol::TANGENT` and be `tol::LINEAR` apart, and
    /// where the edge starts to graze is told by each a little elsewhere. Between the two instants the
    /// point crosses the edge near it. Where its height over each of the two faces is bounded to change by
    /// no more than `tol::LINEAR` either way of the middle ([`Net::height`]), it touches the body all the
    /// while.
    fn over_smooth(&self, p: Point3, a: &Contact, b: &Contact) -> bool {
        let far = a.y.dist(b.y);
        // Farther apart, the two faces are told from each other whatever angle they meet at.
        if far > tol::RESOLVED {
            return false;
        }
        let near = self.parts(a.y, far + tol::LINEAR).1;
        let mut smooth = near
            .into_iter()
            .filter(|&e| self.edges[e].side.is_some())
            .peekable();
        if smooth.peek().is_none() {
            return false;
        }
        let (x, y) = (a.tau.min(b.tau), a.tau.max(b.tau));
        let (m, h) = (0.5 * (x + y), 0.5 * (y - x));
        let s = self.carve.speed_over(p, (x, y));
        let c = self.carve.pose(m).inverse().point(p);
        let t = s * h + SAME;
        let still = |f: usize| {
            // Over a face held in its own surface the height stays as it is.
            self.faces[f].held
                || (self.height(f, None, (c, p), self.bend(f, c, t), t, (m, h), s))
                    .is_some_and(|a| a.slope.abs() * h + 0.5 * a.bend * h * h <= tol::LINEAR)
        };
        smooth.any(|e| self.edges[e].faces.iter().all(|&f| still(f)))
    }

    /// Whether the body moves by `p` less than twice [`SAME`] between the instants of two contacts: `p`,
    /// which lies on it at both, is then no farther from it than that all the while between, and the two
    /// are one contact, solved for twice. Where an edge slides along itself its place on the body is
    /// known no better.
    pub(in super::super) fn at_once(&self, p: Point3, a: &Contact, b: &Contact) -> bool {
        let (first, last) = if a.tau <= b.tau { (a, b) } else { (b, a) };
        let gone = self.carve.speed_over(p, (first.tau, last.tau)) * (last.tau - first.tau);
        gone <= 2.0 * SAME
    }

    /// Whether edge `e` of the face `f`, which lies beside its grazing circle ([`FaceRec::beside`]),
    /// runs along that circle.
    pub(super) fn ends_on(&self, f: usize, e: usize) -> bool {
        let ed = &self.edges[e];
        (0..2).any(|k| ed.faces[k] == f && ed.on_circle[k])
    }

    /// [`Net::ends_on`], found.
    pub(super) fn on_circle(&self, f: usize, e: usize) -> bool {
        let (a, b) = self.edges[e].range;
        self.faces[f].beside.is_some()
            && self.edge_sheet(e).is_some_and(|s| {
                [a, 0.5 * (a + b), b].iter().all(|&t| {
                    let from = self.con(s, Vec2::new(0.5, t), Con::Part(f, false));
                    from.is_some_and(|c| c.0.abs() <= tol::LINEAR)
                })
            })
    }

    /// Whether the sheets `a` and `b` are the grazing rulings of a face that ends on its grazing circle,
    /// folded there ([`FaceRec::folds`]), and the sweep of that end. They touch all along it, by one
    /// contact, and a point of the rulings comes back to the face past the end by as much as it stands
    /// short of it: next to it they do not cross, and Newton's method sent to find where they do closes
    /// in on it from all about. The two part there by the curve on which the end grazes.
    fn touch(&self, a: usize, b: usize) -> bool {
        [(a, b), (b, a)].into_iter().any(|(graze, edge)| {
            let (Some(f), Some(e)) = (self.face_of(graze), self.edge_of(edge)) else {
                return false;
            };
            matches!(self.sheets[graze].map, SheetMap::Graze { .. })
                && self.faces[f].folds
                && self.edges[e].faces.contains(&f)
                && self.ends_on(f, e)
        })
    }

    /// Whether the two sheets of `sys` share the point at `z` by one contact of the body, which
    /// both hold wherever their features meet, and not by two: no crossing.
    ///
    /// A sheet meets itself at every point of its own by one contact, and Newton's method sent to
    /// find a crossing may close in on such a pair and stop short of it, the two places still
    /// apart. Then what gap is left between their points is what the sheet's slope makes of the
    /// way between the places, and going that way by the slope alone closes it; at a crossing the
    /// points meet to rounding, and the slope alone opens a gap that the sheet's bend closes.
    pub(in super::super) fn one_contact(&self, sys: Sys, z: &Node) -> bool {
        let Sys::Cross(a, b) = sys else { return false };
        if !self.members.is_empty()
            && (self.on_axial_border(a, b, z.q[1]) || self.on_axial_border(b, a, z.q[0]))
        {
            return true;
        }
        // The increasing-height half covers each latitude exactly once.
        if a == b && self.zone_axis(a).is_some() {
            return true;
        }
        // A vertex trajectory may be named by an edge ending on a
        // strip. Inside a mate's domain it is already accounted for
        // by the shared rim, even when that mate arrives later.
        if !self.members.is_empty() {
            for (s, strip, q) in [(a, b, z.q[0]), (b, a, z.q[1])] {
                let Some(e) = self.edge_of(s) else { continue };
                let range = self.edges[e].range;
                for v in [range.0, range.1] {
                    if self.sheets[s]
                        .point(Vec2::new(q.x, v))
                        .is_none_or(|p| p.dist(z.p) > tol::LINEAR)
                    {
                        continue;
                    }
                    for (owner, mate, y, d) in self.rims(s, Con::Par(v)) {
                        let y = y - d.y;
                        if mate != strip {
                            continue;
                        }
                        let (lo, hi) = self.domain_of_strip(mate);
                        if !(lo.y < y && y < hi.y) {
                            continue;
                        }
                        // This rim also reaches the mate's first or
                        // last instant. Test the finite strip in space
                        // so a rounded phase cannot start a second walk.
                        let t = self.domain_of_strip(owner).0.x + q.x - d.x;
                        let (_, shift, scale) =
                            self.charts[mate].unwrap_or((mate, Vec2::ZERO, 1.0));
                        let other = Vec2::new((t - shift.x).clamp(0.0, 1.0), (y - shift.y) / scale);
                        if self.sheets[mate]
                            .point(other)
                            .is_some_and(|p| p.dist(z.p) <= tol::LINEAR)
                        {
                            return true;
                        }
                    }
                }
            }
        }
        // A cap can meet a strip along the end of another member.
        // That contact is already named by the member's Tau border,
        // including where the union makes the border interior.
        for (cap, strip, i) in [(a, b, 1), (b, a, 0)] {
            let SheetMap::Cap { tau, .. } = self.sheets[cap].map else {
                continue;
            };
            let Some(f) = self.face_of(cap) else { continue };
            // The sphere of a radial rim meets its end plane only
            // along the rim. Its coaxial cylinder cuts that sphere
            // in two circles, one on each side of the centre. Only
            // the one on the rim's side belongs to this end trim.
            // A reflected contact can arrive at a different time.
            if let Some(e) = self.edge_of(strip)
                && self.edges[e].faces.contains(&f)
                && self.partial_zone(strip).is_some()
                && let Curve::Circle(c) = &self.edges[e].curve
                && let crate::sweep::Motion::Turn { origin, .. } = *self.carve.motion
            {
                let y = self.carve.pose(tau).inverse().point(z.p);
                let n = c.frame.z;
                if matches!(self.faces[f].surface, Surface::Plane(_))
                    || (matches!(self.faces[f].surface, Surface::Cylinder(_))
                        && n.dot(y - origin) * n.dot(c.frame.origin - origin) > 0.)
                    || self.on_edge(e, y)
                {
                    return true;
                }
            }
            for (m, d) in self.copies(strip) {
                // A plane also meets its own grazing cylinder along
                // the finite end ruling. Another strip can trace the
                // same line at an interior time.
                let incident = self
                    .edge_of(m)
                    .is_some_and(|e| self.edges[e].faces.contains(&f))
                    || self.orbit_strip(m) && self.face_of(m) == Some(f);
                if !incident {
                    continue;
                }
                let at = self.in_home(strip, z.q[i]) - d;
                let (_, shift, scale) = self.charts[m].unwrap_or((m, Vec2::ZERO, 1.0));
                let v = (at.y - shift.y) / scale;
                let sh = &self.sheets[m];
                // Test the nearest point on the finite end itself:
                // a lifted corner can round beyond its parameter range.
                if sh
                    .point(Vec2::new(tau, v.clamp(sh.lo.y, sh.hi.y)))
                    .is_some_and(|p| p.dist(z.p) <= tol::LINEAR)
                {
                    return true;
                }
            }
        }
        // The time on a held face locates its chart. A cap at the
        // same time can meet that plane outside the finite face,
        // where the face only arrives at another instant.
        if self.contacts(sys, z).is_none_or(|c| {
            self.held_face(a).is_some() == self.held_face(b).is_some()
                && self.same(z.p, &c[0], &c[1])
        }) {
            return true;
        }
        // A held face touches a place all the while it covers it: another feature's contact there
        // that is a point of the face is the same.
        for (h, o, i) in [(a, b, 1), (b, a, 0)] {
            if let Some(f) = self.held_face(h)
                && self.sheets[o]
                    .generator(z.q[i])
                    .is_none_or(|(_, y)| self.covers(f, y).is_some())
            {
                return true;
            }
        }
        if !self.one_set(a, b) {
            return false;
        }
        let Some([_, near]) = self.on_first(sys, z) else {
            return false;
        };
        self.sheets[a]
            .d1(z.q[0])
            .zip(self.sheets[b].point(z.q[1]))
            .is_none_or(|((p, u, v), o)| {
                let d = near - z.q[0];
                let there = p + u * d.x + v * d.y;
                there.dist(o) <= p.dist(o)
            })
    }

    // A parallel cylinder meets its outermost orbit only on the
    // outward radial ruling. A sphere of the same radius centred on
    // that axis attains this radius only at the ruling's end. In a
    // shared chart those contacts already belong to the time border
    // or the smooth trim, even when another strip visits them later.
    fn on_axial_border(&self, strip: usize, other: usize, q: Vec2) -> bool {
        let Some(g) = self.face_of(other) else {
            return false;
        };
        if self.face_of(strip).is_none() {
            return false;
        }
        let Some((t, y)) = self.sheets[other].generator(q) else {
            return false;
        };
        self.mates(strip).any(|s| {
            let Some(f) = self.face_of(s) else {
                return false;
            };
            let Surface::Cylinder(c) = &self.faces[f].surface else {
                return false;
            };
            let v = (y - c.frame.origin).dot(c.frame.z);
            let sh = &self.sheets[s];
            let Some((_, p)) = sh.generator(Vec2::new(t, v)) else {
                return false;
            };
            let axis = c.frame.z;
            match &self.sheets[other].map {
                SheetMap::Cap { .. } if f == g => self.on_face(f, p),
                SheetMap::Graze { .. } if s == other => true,
                SheetMap::Graze {
                    surface: Surface::Sphere(ball),
                    ..
                }
                | SheetMap::Cap {
                    surface: Surface::Sphere(ball),
                    ..
                } => {
                    let offset = ball.frame.origin - c.frame.origin;
                    if c.radius != ball.radius || offset.cross(axis) != Vec3::ZERO {
                        return false;
                    }
                    let Some((_, tip)) = sh.generator(Vec2::new(t, offset.dot(axis))) else {
                        return false;
                    };
                    self.smooth_between(f, g).any(|e| self.on_edge(e, tip))
                }
                _ => false,
            }
        })
    }

    /// The curve's point at the middle of its longest step, which stands farthest from its ends,
    /// where the body's rates change sign, and that step.
    pub(in super::super) fn middle(&self, sys: Sys, nodes: &[Node]) -> Option<(usize, Node)> {
        let long = |i: usize| nodes[i].p.dist(nodes[i + 1].p);
        let k = (0..nodes.len() - 1).max_by(|&i, &j| long(i).total_cmp(&long(j)))?;
        let (a, b) = (&nodes[k], &nodes[k + 1]);
        Some((k, self.halfway(sys, a, b)?))
    }

    /// The two sheets a followed curve parts; none where it parts none.
    pub(super) fn parted(&self, sys: Sys, nodes: &[Node]) -> Vec<usize> {
        self.middle(sys, nodes)
            .and_then(|(_, m)| self.flanks(sys, &m))
            .unwrap_or_default()
    }

    pub(super) fn curve_near(&self, near: &Near) -> Followed {
        let Near {
            mid,
            reach,
            ref contacts,
        } = *near;
        let slack = reach / self.carve.speed(mid).max(f64::MIN_POSITIVE);
        for (sys, q) in self.candidates(contacts, reach, slack) {
            let Some(z) = self.onto(sys, q, &[]).filter(|z| z.p.dist(mid) <= reach) else {
                continue;
            };
            if self.one_contact(sys, &z) || !self.charted(sys, &z) {
                continue;
            }
            if self.flanks(sys, &z).is_some() && self.hidden(sys, z.p)?.is_none() {
                return Ok(Found::Near(Some((sys, z))));
            }
        }
        Ok(Found::Near(None))
    }

    /// Follows the curve of `sys` through `z`, and all that hang on it; whether it could be followed.
    pub(in super::super) fn seed(&mut self, sys: Sys, z: Node, crew: &Crew) -> Result<bool> {
        let Some((_, x)) = self.tangent(sys, &z) else {
            return Ok(false);
        };
        let (fwd, stop) = self.walk(sys, z, x, false, crew)?;
        match stop {
            Stop::Closed => {
                // It starts and ends at a vertex of its own, where no other curve runs.
                let k = self.corner(z.p, Vec::new(), &mut Vec::new());
                let beside = self.parted(sys, &fwd);
                self.curves.push(WallCurve {
                    sys,
                    nodes: fwd,
                    ends: [k, k],
                    beside,
                    eased: [None; 2],
                });
            }
            Stop::None => return Ok(false),
            Stop::At(w, cs) => {
                // The corner it ends at follows it back.
                let mut todo = Vec::new();
                self.corner(w.p, cs, &mut todo);
                self.spread(todo, crew)?;
            }
        }
        Ok(true)
    }

    /// The sheet a label names, and the wall point's parameters on it; none for a body edge at an
    /// end of the motion, which is a curve.
    pub(in super::super) fn place(&self, w: &WallPoint) -> Option<Place> {
        let (s, q) = self.contact_place(w)?;
        for &(h, a) in &self.periodic {
            if self.home(s) == h
                && let SheetMap::Cap { surface, tau, .. } = &self.sheets[a].map
            {
                let uv = surface.project(self.carve.pose(*tau).inverse().point(w.p));
                return Some((a, uv));
            }
        }
        Some((self.home(s), self.in_home(s, q)))
    }

    fn contact_place(&self, w: &WallPoint) -> Option<Place> {
        let seam = |e: &EdgeId| self.seams.get(e).map(|&f| Part::Face(self.faces[f].id));
        let part = match &w.part {
            Part::Edge(e) => seam(e).unwrap_or(w.part),
            part => *part,
        };
        match (w.kind, part) {
            (Kind::Cap(_), Part::Edge(_)) => None,
            (_, Part::Face(f))
                if self
                    .at
                    .face_index
                    .get(&f)
                    .is_some_and(|&f| self.faces[f].held) =>
            {
                let s = self.cap_sheet(*self.at.face_index.get(&f)?, 0.0)?;
                Some((s, self.inverse(s, w.tau, w.foot, None)?))
            }
            (Kind::Cap(end), Part::Face(f)) => {
                let f = *self.at.face_index.get(&f)?;
                let end = f64::from(u8::from(end));
                let s = self.cap_sheet(f, end)?;
                Some((s, self.inverse(s, end, w.foot, None)?))
            }
            (_, Part::Edge(e)) => {
                let e = *self.at.edge_index.get(&e)?;
                if self.edges[e].side.is_some() && self.held_by(e).is_none() {
                    // The grazing sheets of its faces run into each other there: either is as good.
                    return self.edges[e].faces.iter().find_map(|&f| {
                        let s = self.graze_at(f, w.tau, w.foot, f64::INFINITY, None)?;
                        Some((s, self.inverse(s, w.tau, w.foot, None)?))
                    });
                }
                let s = match self.held_by(e) {
                    Some(h) => self.cap_sheet(h, 0.0)?,
                    None if self.edges[e].convex => self.edge_sheet(e)?,
                    // A hollow edge comes to the wall at its ends alone, where others start.
                    None => {
                        let faces = self.edges[e].faces.into_iter();
                        let beside = faces.flat_map(|f| self.left_over(f, w));
                        let near = beside.min_by(|a, b| a.1.total_cmp(&b.1));
                        return near.map(|x| x.0).or_else(|| {
                            let s = self.edge_sheet(e)?;
                            Some((s, self.inverse(s, w.tau, w.foot, None)?))
                        });
                    }
                };
                Some((s, self.inverse(s, w.tau, w.foot, None)?))
            }
            (_, Part::Face(f)) => {
                let f = *self.at.face_index.get(&f)?;
                let on = |s: usize| Some((s, self.inverse(s, w.tau, w.foot, None)?));
                let graze = self
                    .graze_at(f, w.tau, w.foot, f64::INFINITY, None)
                    .and_then(on);
                // About an instant the face is held it touches all it covers, not one curve.
                let whole = (self.faces[f].still).and_then(|at| on(self.cap_sheet(f, at)?));
                let far = |p: &Place| {
                    self.sheets[p.0]
                        .point(p.1)
                        .map_or(f64::INFINITY, |p| p.dist(w.p))
                };
                let near = (graze.into_iter().chain(whole))
                    .map(|p| (far(&p), p))
                    .min_by(|a, b| a.0.total_cmp(&b.0));
                // A face that ends on its grazing circle is as near a place all along that end, where
                // it is the end's own sweep that touches it.
                let ends = (self.faces[f].edges.iter())
                    .filter(|&&e| self.sweeps(e) && self.ends_on(f, e))
                    .filter_map(|&e| on(self.edge_sheet(e)?));
                let astray = near.as_ref().is_none_or(|x| x.0 > SAME);
                let left = astray.then(|| self.left_over(f, w));
                let left = left.into_iter().flatten().map(|x| x.0);
                (near
                    .into_iter()
                    .chain(ends.chain(left).map(|p| (far(&p), p))))
                .min_by(|a, b| a.0.total_cmp(&b.0))
                .map(|x| x.1)
            }
        }
    }

    /// The places on the sweeps of the edges of `f` at which the wall point `w`, read as one that face
    /// touches, leaves the face, and how far it stands from each. Where the face does not graze at the point the body holds it deepest
    /// not there but where its path through the body runs out over an edge, and a face that moves
    /// along its normal by next to nothing, as one does beside its grazing circle, is within the
    /// tolerance of the point a long way before. The path may cross two edges, on its way in and on
    /// its way out: the one it comes to as the face comes nearer is taken. And beside a sharp edge the
    /// point may stand as far off it as the wedge there is thinner than the tolerance: the nearest is
    /// taken, however far.
    fn left_over(&self, f: usize, w: &WallPoint) -> Vec<(Place, f64)> {
        let ahead = self.rate(f, w.tau, w.foot).signum();
        let s = self.carve.speed(w.p).max(f64::MIN_POSITIVE);
        let out = |e: usize| {
            let (sheet, ed) = (self.edge_sheet(e)?, &self.edges[e]);
            let (mut tau, mut last) = (w.tau, f64::INFINITY);
            for _ in 0..NEWTON {
                let y = self.carve.pose(tau).inverse().point(w.p);
                let way = -self.carve.motion.body_twist(tau).at(y);
                let t = ed.curve.project(y, ed.range.0, ed.range.1);
                let (p, d) = ed.curve.d1(t);
                let m = self.normal(f, p).cross(d);
                let after = (p - y).dot(m) / way.dot(m);
                tau += after;
                if after.abs() * s <= tol::LINEAR {
                    let place = (sheet, Vec2::new(tau, t));
                    return Some((place, p.dist(y), (tau - w.tau) * ahead >= 0.0));
                }
                // Newton's steps toward a crossing shrink.
                if after.abs() >= last || !after.is_finite() || !(0.0..=1.0).contains(&tau) {
                    return None;
                }
                last = after.abs();
            }
            None
        };
        let edges = self.faces[f].edges.iter().filter(|&&e| self.sweeps(e));
        let mut found: Vec<(Place, f64, bool)> = edges.filter_map(|&e| out(e)).collect();
        let least = found.iter().map(|x| x.1).fold(f64::INFINITY, f64::min);
        found.retain(|x| x.1 <= least + SAME);
        if found.iter().any(|x| x.2) {
            found.retain(|x| x.2);
        }
        found.into_iter().map(|x| (x.0, x.1)).collect()
    }
}
