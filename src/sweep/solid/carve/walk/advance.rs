//! Advance a trace and stop at its first border.

use super::*;

impl Net<'_> {
    // A straight end trim tangent to a grazing cylinder leaves
    // the circle towards larger radii in both directions. If a
    // second wall sweeps this same rim at an interior time, the
    // point of tangency is already continued on both sides. Its
    // tangent trim lies on the material side of that wall.
    fn tangent_inside_rim(&self, s: usize, t: f64, z: &Node) -> Option<bool> {
        use crate::sweep::solid::grazing::FIT;
        let e = self.edge_of(s)?;
        let h = self.held_by(e)?;
        let g = self.other(e, h);
        let Curve::Line(line) = &self.edges[e].curve else {
            return None;
        };
        if self.faces[h].turn_plane != TurnPlane::Transverse
            || self.faces[g].turn_plane != TurnPlane::Axial
        {
            return None;
        }
        let (_, y) = self.sheets[s].generator(z.q[0])?;
        let a = self.graze_at(g, t, y, FIT, None)?;
        if !self.orbit_strip(a) {
            return None;
        }
        let (c, angle, _) = self.axial(a)?;
        if self.normal(g, y).dot(c.frame.x) >= 0.
            || line.dir.dot(c.frame.z).abs() > ROUNDED * line.dir.norm()
        {
            return None;
        }
        let x = self.domain_of_strip(a).0.x + t;
        Some(self.copies(a).any(|(b, d)| {
            let (lo, _) = self.domain_of_strip(b);
            let u = x - d.x - lo.x;
            if u.min(1. - u) * angle.abs() * c.radius <= SAME {
                return false;
            }
            // Require the other finite end to meet this held face.
            [self.sheets[b].lo.y, self.sheets[b].hi.y]
                .into_iter()
                .any(|v| {
                    let Some((_, q)) = self.sheets[b].generator(Vec2::new(u, v)) else {
                        return false;
                    };
                    self.carve.pose(u).point(q).dist(z.p) <= FIT
                        && self
                            .parts(q, FIT)
                            .0
                            .into_iter()
                            .any(|f| self.faces[f].held && self.faces[f].home == self.faces[h].home)
                })
        }))
    }

    pub(super) fn lost(&self, sys: Sys, z: &Node, why: &str) -> Error {
        Error::Unsupported(format!(
            "a sweep by carving: a curve of {} lost at {:?}: {why}",
            self.title(sys),
            z.p
        ))
    }

    /// The values at `z` of the borders `borders` of the sheets of `sys`.
    pub(super) fn values(
        &self,
        sys: Sys,
        borders: &[(usize, Con, f64)],
        z: &Node,
    ) -> Option<Vec<f64>> {
        let sheets = self.sheets_of(sys);
        borders
            .iter()
            .map(|&(i, c, _)| self.con(sheets[i], z.q[i], c).map(|v| v.0))
            .collect()
    }

    /// The curve of `sys` followed from `start` the way `way` in space. `from` says that it
    /// starts at a corner, whose own conditions then hold at the start.
    ///
    /// It is followed by its sheets alone for [`LEG`] places and more at a time, and then `crew` tells
    /// the first of them the body holds: that asks far more work, and of each place by itself.
    pub(super) fn walk(
        &self,
        sys: Sys,
        start: Node,
        way: Vec3,
        from: bool,
        crew: &Crew,
    ) -> Result<(Vec<Node>, Stop)> {
        if self.folded_contact(sys) || (from && self.enters_rim(sys, start.p, way)) {
            return Ok((vec![start], Stop::None));
        }
        if let Sys::On(s, Con::Part(f, ruling)) = sys
            && self.face_of(s) == Some(f)
            && self.factor(s) == Some(!ruling)
            && matches!(self.faces[f].surface, Surface::Cylinder(_))
            && let crate::sweep::Motion::Turn { origin, axis, .. } = *self.carve.motion
            && let Some(k) = axis.unit()
            && let Some((_, y)) = self.sheets[s].generator(start.q[0])
            && 2. * (y - origin).cross(k).norm() <= crate::sweep::solid::grazing::FIT
        {
            // The circle and ruling of a steady twist intersect at
            // a fixed body point. Its orbit fits in the pole, with
            // diameter twice the distance to the turn axis.
            return Ok((vec![start], Stop::None));
        }
        if matches!(sys, Sys::On(s, Con::Part(..)) if self.edge_of(s).is_none()) {
            return Err(self.lost(
                sys,
                &start,
                "the rulings that graze with it are folded there, and bound the solid twice",
            ));
        }
        // An interior disk in a held plane covers an open initial
        // segment of every incident trim lying in that plane.
        if from
            && let Sys::On(s, Con::Tau(_) | Con::Par(_)) = sys
            && let Some(e) = self.edge_of(s)
            && let Some(h) = self.on_held(sys)
            && (self.held_by(e) == Some(h)
                || matches!(sys, Sys::On(_, Con::Par(_)))
                    && self.faces[h].turn_plane == TurnPlane::Transverse)
            && matches!(self.faces[h].surface, Surface::Plane(_))
            && let Some((_, d)) = self.held_cover(h, start.p)?
            && d > tol::LINEAR
        {
            return Ok((vec![start], Stop::None));
        }
        if from
            && let Sys::On(s, Con::Tau(t)) = sys
            && self.tangent_inside_rim(s, t, &start) == Some(true)
        {
            return Ok((vec![start], Stop::None));
        }
        // The determinants [`Net::tangent`] takes the curve's way from never pass through zero on
        // it, so the sense chosen at the start holds all along it.
        let sense = match self.tangent(sys, &start) {
            Some((_, x)) if x.dot(way) < 0.0 => -1.0,
            _ => 1.0,
        };
        let mut borders = self.borders_of(sys);
        self.axial_borders(sys, way, &mut borders);
        let ledge = self.ledge_limit(sys, &start).map(|(i, t, sign, contact)| {
            let index = borders.len();
            borders.push((i, Con::Tau(t), sign));
            (index, contact)
        });
        let vals = (self.values(sys, &borders, &start))
            .ok_or_else(|| self.lost(sys, &start, "no value of a border"))?;
        let mut at = Walked {
            sys,
            start,
            from,
            sense,
            borders,
            ledge,
            z: start,
            vals,
            h: self.side,
            nodes: vec![start],
            pending: Vec::new(),
        };
        // Many a curve ends where it starts: the first place on it is asked by itself.
        let mut leg = 1;
        // On a translating edge the normal speed at each material
        // parameter is constant in time. A regular zero therefore
        // follows a straight ruling as long as the slide itself.
        // Allow its full steps in addition to the usual budget for
        // shortened steps, within the carve's storage limit.
        let steps = match (self.carve.motion, sys) {
            (crate::sweep::Motion::Slide(d), Sys::On(s, Con::Rate(_) | Con::Par(_)))
                if self.edge_of(s).is_some() =>
            {
                STEPS
                    .saturating_add((d.norm() / self.side).ceil() as usize)
                    .min(super::super::MOST)
            }
            _ => STEPS,
        };
        for _ in 0..steps {
            let step = self.step(&mut at);
            if matches!(step, Ok(Step::On)) && at.pending.len() < leg {
                continue;
            }
            leg = (2 * leg).min(LEG);
            let places = at.pending.iter().map(|x| x.1.p).collect();
            if let Some((i, _)) = crew.first_held(self, sys, places)? {
                let (good, bad, n) = at.pending[i];
                at.nodes.truncate(n);
                let third = self
                    .triple(sys, good, bad)?
                    .or_else(|| self.rim_vertex(sys, good, bad));
                if third.is_none() && n == 1 && from && self.sunk(sys, &start, &bad)? {
                    return Ok((at.nodes, Stop::None));
                }
                let (w, more) = third.ok_or_else(|| {
                    self.lost(
                        sys,
                        &bad,
                        "the body reaches it, and no third sheet is found to",
                    )
                })?;
                if n == 1 && from && w.p.dist(start.p) <= SAME {
                    return Ok((at.nodes, Stop::None));
                }
                // At shallow incidence the first detectable depth can
                // be several samples past the actual crossing. A fixed
                // vertex follows its orbit in time order. Keeping a
                // sample past the solved end would retrace the arc.
                if let Sys::On(s, Con::Par(_)) = sys
                    && self.edge_of(s).is_some()
                    && matches!(self.carve.motion, crate::sweep::Motion::Turn { .. })
                {
                    let t = w.q[0].x;
                    let dir = (bad.q[0].x - good.q[0].x).signum();
                    if (t - start.q[0].x) * dir > 0. {
                        while at.nodes.len() > 1
                            && (at.nodes.last().unwrap().q[0].x - t) * dir >= 0.
                        {
                            at.nodes.pop();
                        }
                    }
                }
                at.nodes.push(w);
                let mut cs =
                    (self.contacts(sys, &w)).ok_or_else(|| self.lost(sys, &w, "no contact"))?;
                cs.push(more);
                return Ok((at.nodes, Stop::At(w, cs)));
            }
            at.pending.clear();
            match step? {
                Step::On => {}
                Step::None => return Ok((at.nodes, Stop::None)),
                Step::Pinched(w, keep) => {
                    // Only after checking every exposure bracket can we
                    // leave the arrival probes out of a regular step.
                    at.nodes.truncate(keep);
                    // In one step from a corner, it is told by a place between them whether the
                    // sheets bound the solid: at the pinch every chart of their set does.
                    let off = |m| self.flanks(sys, &m).is_none();
                    if from && at.nodes.len() == 1 && self.halfway(sys, &start, &w).is_some_and(off)
                    {
                        return Ok((at.nodes, Stop::None));
                    }
                    return self.end_pinched(sys, at.nodes, w);
                }
                Step::Border(w, k) => return self.end_at_border(at, w, k),
                Step::Closed(w) => {
                    at.nodes.push(w);
                    return Ok((at.nodes, Stop::Closed));
                }
            }
        }
        Err(self.lost(sys, &at.z, "it takes more steps than allowed"))
    }

    /// Where a curve ends that comes to `w` on its border `k`.
    fn end_at_border(&self, mut at: Walked, w: Node, k: usize) -> Result<(Vec<Node>, Stop)> {
        let sys = at.sys;
        // A grazing sheet folds there. Where it does at an end of the motion the curve
        // goes on as another; elsewhere the sheet's fold itself would bound it.
        // Along the edge itself it is a corner ([`Pinch::Rim`]): past it the face hides its
        // grazing points, and the crossing of the two sheets goes on from there.
        let rim = |f: usize| {
            matches!(sys, Sys::On(s, Con::Rate(g) | Con::Part(g, _))
            if self.edge_of(s).is_some_and(|e| match self.edges[e].side {
                None => g == f,
                Some(_) => self.eased(e).is_none() && self.edges[e].faces.contains(&f),
            }))
        };
        if let Con::Bend(f) = at.borders[k].1
            && !rim(f)
            && !self.one_contact(sys, &w)
            && !matches!(sys, Sys::On(s, Con::Tau(_) | Con::CapBranch(..)) if self.face_of(s).is_some())
        {
            let (w, more) = self
                .before_fold(sys, at.borders[k].0, f, &w)?
                .ok_or_else(|| {
                    self.lost(
                        sys,
                        &w,
                        &format!("it runs into a fold of a grazing sheet, at {:?}", w.q),
                    )
                })?;
            at.nodes.push(w);
            let mut cs = self
                .contacts(sys, &w)
                .ok_or_else(|| self.lost(sys, &w, "no contact"))?;
            cs.push(more);
            return Ok((at.nodes, Stop::At(w, cs)));
        }
        at.nodes.push(w);
        let mut cs = self
            .contacts(sys, &w)
            .ok_or_else(|| self.lost(sys, &w, "no contact"))?;
        if let Some((index, contact)) = at.ledge
            && k == index
            && self.carve.pose(contact.tau).point(contact.y).dist(w.p)
                <= crate::sweep::solid::grazing::FIT
        {
            // The held chart uses a fixed time to parameterize the
            // entire plane. Its point at that time need not be on
            // the finite face. Only the reflected trim touches here.
            cs[1 - at.borders[k].0] = contact;
        }
        Ok((at.nodes, Stop::At(w, cs)))
    }

    /// The next step of a curve, by its sheets alone; the places on it that the body may hold are
    /// left in `at`.
    fn step(&self, at: &mut Walked) -> Result<Step> {
        let refine = true;
        'advance: loop {
            let (sys, start, from, sense) = (at.sys, at.start, at.from, at.sense);
            let (z, mut h) = (at.z, at.h);
            let (vals, borders) = (&at.vals, &at.borders);
            self.run.poll()?;
            let first = at.nodes.len() == 1;
            let own_sheets = self.sheets_of(sys);
            let parted = own_sheets.iter().any(|&s| self.is_part(s));
            let (r, x) = self
            .heading(sys, &z, sense)
            .ok_or_else(|| {
                self.lost(
                sys,
                    &z,
                    &format!(
                        "its sheets are tangent there, at {:?}, {} steps from {:?} at {:?}, a corner {from}",
                        z.q,
                        at.nodes.len() - 1,
                        start.p,
                        start.q
                    ),
                )
            })?;
            // The step: no longer than the stated resolution, under which nothing is promised to
            // be told apart, and halved until it follows the curve ([`Net::strays`]).
            let touch = self.touch_ahead(sys, &z, x);
            let mut next =
                touch.and_then(|w| Some((w, self.values(sys, borders, &w)?, 0.0, Some(w))));
            for _ in 0..HALVINGS {
                if h < tol::LINEAR || next.is_some() {
                    break;
                }
                let to = [z.q[0] + r[0] * h, z.q[1] + r[1] * h];
                let n = self.onto(sys, to, &[]).filter(|n| n.p.dist(z.p) > 0.0);
                if let Some((n, v)) = n.and_then(|n| Some((n, self.values(sys, borders, &n)?))) {
                    // Its contacts change sides where they have run through each other.
                    if let Some(Pinch::Fold(end, _, i)) = self.pinch(sys)
                        && let Some((t, _)) = self.sheets[self.sheets_of(sys)[i]].instant(n.q[i])
                        && (t - end) * (0.5 - end) <= 0.
                        && let Some(w) = self.runs_into(sys, &z, x)
                        && w.p.dist(z.p) <= h
                    {
                        next = Some((
                            w,
                            self.values(sys, borders, &w)
                                .ok_or_else(|| self.lost(sys, &w, "no fold values"))?,
                            0.,
                            Some(w),
                        ));
                        break;
                    }
                    if self.swapped(sys, &z, &n)
                        && let Some(w) = self.runs_into(sys, &z, x)
                    {
                        // Where charts part the set, their sides are looked for on the way there, not past it,
                        // where each contact is the other's.
                        let at_pinch = parted.then(|| self.values(sys, borders, &w)).flatten();
                        let (n, v) = at_pinch.map_or((n, v), |v| (w, v));
                        next = Some((n, v, 0.0, Some(w)));
                        break;
                    }
                    if let Some(off) = self.strays(sys, &z, &n, sense)
                        && off <= tol::LINEAR
                    {
                        next = Some((n, v, off, None));
                        break;
                    }
                }
                // Near a pinch the curve slows and turns back on itself: no step passes it.
                if let Some(w) = self.runs_into(sys, &z, x).filter(|w| w.p.dist(z.p) <= h) {
                    // A side of a chart may lie on the way to it.
                    match parted.then(|| self.values(sys, borders, &w)).flatten() {
                        Some(v) => {
                            next = Some((w, v, 0.0, Some(w)));
                            break;
                        }
                        None => return Ok(Step::Pinched(w, at.nodes.len())),
                    }
                }
                h *= 0.5;
            }
            let Some((n, v, off, mut into)) = next else {
                // Where not even a step of the tolerance holds, a sheet of the curve is folded nearer than
                // that and the curve has a cusp: it is not followed out of one, as [`Net::tangent`] says.
                if first {
                    return Ok(Step::None);
                }
                return Err(self.lost(
                    sys,
                    &z,
                    &format!(
                        "no step holds after {} from a corner {from}, at {:?}",
                        at.nodes.len(),
                        z.q
                    ),
                ));
            };
            // Where the two contacts run into one, borders of both sheets are crossed at once,
            // and the crossing alone does not tell where.
            let turned = |k: usize| (vals[k] > 0.0) != (v[k] > 0.0);
            if into.is_none() && (0..vals.len()).any(turned) {
                into = self.runs_into(sys, &z, x).filter(|w| w.p.dist(z.p) <= h);
            }
            let mut approach = Vec::new();
            let mut joining = false;
            let mut regular = false;
            if into.is_none()
                && (0..vals.len()).any(turned)
                && let Some((w, path)) = self.arrive_join(sys, &z, x, at.h)
                && !path.is_empty()
            {
                regular = !first && self.crosses_join(at, n, &v, w);
                approach = path;
                joining = true;
                into = Some(w);
            }
            let (n, v) = if joining && let Some(w) = into {
                (
                    w,
                    self.values(sys, borders, &w)
                        .ok_or_else(|| self.lost(sys, &w, "no join values"))?,
                )
            } else {
                (n, v)
            };
            let turned = |k: usize| (vals[k] > 0.0) != (v[k] > 0.0);
            // The nearest border crossed within the step.
            let mut hit: Option<(f64, Node, usize)> = None;
            for (k, &(i, c, want)) in borders.iter().enumerate() {
                let wrong = want != 0.0 && v[k] * want < 0.0;
                if !turned(k) {
                    if first && wrong {
                        // Wrong from the start on: no sheet of the wall that way.
                        return Ok(Step::None);
                    }
                    continue;
                }
                if let Con::Side(e) = c
                    && self.misses_crossing(sys, i, e, z.p, n.p)
                {
                    continue;
                }
                let w = match self.crossed(sys, (z, vals[k]), (n, v[k]), (i, c)) {
                    Crossed::At(w) => Some(w),
                    Crossed::Jumped => continue,
                    Crossed::Lost => None,
                };
                let Some(w) = w else {
                    if into.is_some() {
                        continue;
                    }
                    if first && from && self.near_zero(vals, &v, k, z.p.dist(n.p)) {
                        if wrong {
                            return Ok(Step::None);
                        }
                        continue;
                    }
                    // A trial step can cross several borders, including one
                    // beyond the portion where the crossing is regular.
                    // Return to the last accepted point and shorten the trial.
                    if refine
                        && !first
                        && touch.is_none()
                        && 0.5 * h >= tol::LINEAR
                        && 0.5 * h < at.h
                    {
                        at.h = 0.5 * h;
                        continue 'advance;
                    }
                    if let Some(f) = self.whole_rulings(sys, &z, &n) {
                        return Err(self.lost(
 sys,
                        &z,
                        &format!(
                            "whole rulings of f{f} and a circle of it graze at one instant there, which its sheet has no single place for"
                        ),
                    ));
                    }
                    return Err(self.lost(
 sys,
                    &z,
                    &format!(
                        "its border {c:?} of sheet {i} is not solved, {:e} to {:e} over a step of {:e}, first {first} from a corner {from}, at {:?} to {:?}",
                        vals[k],
                        v[k],
                        z.p.dist(n.p),
                        z.q,
                        n.q
                    ),
                ));
                };
                // The line a side runs on goes on past it.
                if let Con::Cut(of, by, _) = c
                    && let Some(x) = self.contacts(sys, &w).map(|c| c[i])
                    && self.past(of, x.tau, x.y, Some(by)) > tol::ANGULAR
                {
                    continue;
                }
                if let Con::Side(e) = c {
                    // The face across may run on past the edge: only the edge itself is a side.
                    let y = self.contacts(sys, &w).map(|c| c[i].y);
                    if y.is_none_or(|y| !self.on_edge(e, y)) {
                        continue;
                    }
                }
                let w = if let Con::Side(e) = c {
                    self.vertex_arrival(sys, &z, &w, i, e).unwrap_or(w)
                } else {
                    w
                };
                let at = w.p.dist(z.p);
                // Past the pinch, or a point the two sheets share as one contact, which is on
                // their crossing only at the pinch.
                if into
                    .as_ref()
                    .is_some_and(|m| m.p.dist(z.p) <= at + SAME || self.one_contact(sys, &w))
                {
                    continue;
                }
                if first && from && at <= SAME {
                    // It starts on this border: the way to go is the one into the sheet.
                    if wrong {
                        return Ok(Step::None);
                    }
                    continue;
                }
                // Come in over it from where its sheet bounds nothing.
                if first && want * vals[k] < 0.0 {
                    return Ok(Step::None);
                }
                // A face tangent to a held one along an edge has its bend come to nothing there too: it is
                // the edge the curve ends at, not a fold.
                let fold = |k: usize| matches!(borders[k].1, Con::Bend(_));
                let nearer = |b: &(f64, Node, usize)| match (fold(k), fold(b.2)) {
                    (false, true) => at <= b.0 + SAME,
                    (true, false) => at + SAME < b.0,
                    _ => at < b.0,
                };
                if hit.as_ref().is_none_or(nearer) {
                    hit = Some((at, w, k));
                }
            }
            if let (Some(w), None) = (into, &hit) {
                if joining && first && from {
                    let mut m = approach[0];
                    let mut back = Vec::new();
                    for _ in 0..HALVINGS {
                        if m.p.dist(z.p) <= tol::LINEAR {
                            break;
                        }
                        let q = std::array::from_fn(|i| z.q[i].lerp(m.q[i], 0.5));
                        let Some(mid) = self
                            .onto(sys, q, &[])
                            .filter(|v| v.p.dist(z.p) < m.p.dist(z.p))
                        else {
                            break;
                        };
                        m = mid;
                        back.push(m);
                    }
                    at.pending
                        .extend(back.into_iter().rev().map(|m| (z, m, at.nodes.len())));
                }
                // The time bisections certify arrival; near tangency their
                // transverse coordinates lose precision and need not be
                // interpolation knots when the step already reaches the join.
                let before = at.nodes.len();
                for m in approach {
                    let prev = *at.nodes.last().unwrap();
                    at.pending.push((prev, m, at.nodes.len()));
                    at.nodes.push(m);
                }
                if joining {
                    at.pending
                        .push((*at.nodes.last().unwrap(), w, at.nodes.len()));
                }
                if touch.is_some() {
                    // The body may hold the way there: at a pinch it is the pinch that tells.
                    at.pending.push((z, w, at.nodes.len()));
                }
                let keep = if regular { before } else { at.nodes.len() };
                return Ok(Step::Pinched(w, keep));
            }
            // Before any border on the first step, the sheets must bound the solid by their own
            // contacts; later no border has been crossed since.
            let probe = match &hit {
                Some((_, w, _)) => self
                    .onto(
                        sys,
                        [z.q[0].lerp(w.q[0], 0.5), z.q[1].lerp(w.q[1], 0.5)],
                        &[],
                    )
                    .ok_or_else(|| self.lost(sys, &z, "no middle"))?,
                None => n,
            };
            if first && self.flanks(sys, &probe).is_none() {
                return Ok(Step::None);
            }
            let end = hit.as_ref().map_or(n, |x| x.1);
            if first && from {
                // Out of a corner the body may hold the curve at once and leave it again within the
                // step: halfway back to the corner again and again, the nearest place it does. The
                // places are read from the corner out, so that the first held is the nearest.
                let mut back = Vec::new();
                let mut m = end;
                for _ in 0..HALVINGS {
                    if m.p.dist(z.p) <= tol::LINEAR {
                        break;
                    }
                    let to = [z.q[0].lerp(m.q[0], 0.5), z.q[1].lerp(m.q[1], 0.5)];
                    match self
                        .onto(sys, to, &[])
                        .filter(|w| w.p.dist(z.p) < m.p.dist(z.p))
                    {
                        Some(w) => m = w,
                        None => break,
                    }
                    back.push(m);
                }
                (at.pending).extend(back.into_iter().rev().map(|m| (z, m, at.nodes.len())));
            }
            at.pending.push((z, end, at.nodes.len()));
            if let Some((_, w, k)) = hit {
                return Ok(Step::Border(w, k));
            }
            // Back at a start that is no corner: closed.
            if !from && let Some(w) = self.returns(sys, &z, &n, &start) {
                return Ok(Step::Closed(w));
            }
            // Past a place where its sheets are tangent, short of any border, the determinants'
            // sense has turned about: the curve would be followed back the way it came.
            let step = n.p - z.p;
            let back = |w: &Node| {
                let way = self.heading(sys, w, sense);
                way.is_some_and(|(_, x)| x.dot(step) < 0.0)
            };
            if back(&z) || back(&n) {
                let near = |p: &Point3| p.dist(n.p) <= self.side;
                let twice = (self.sheets_of(sys).iter())
                    .filter_map(|&s| self.face_of(s))
                    .any(|f| self.ends_touch(f).is_some_and(|p| p.iter().any(near)));
                return Err(self.lost(
 sys,
                &n,
                if twice {
                    "the places its face stands at at the motion's two ends are tangent on the way there"
                } else {
                    "its sheets are tangent on the way there"
                },
            ));
            }
            at.nodes.push(n);
            (at.z, at.vals) = (n, v);
            // The strays of a cubic grow with the fourth power of its length.
            at.h = self.side.min(h * (tol::LINEAR / off).sqrt().sqrt());
            return Ok(Step::On);
        }
    }
}
