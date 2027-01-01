//! Classify the sides of each contact and the finite borders it can meet.

use super::*;

impl Net<'_> {
    pub(super) fn orbit_strip(&self, s: usize) -> bool {
        self.extra.get(&s).is_some_and(|p| p.y == 0.)
    }
    /// Of a grazing sheet of a face whose rate is a product ([`FaceRec::apart`]) on both sides of where its
    /// curves cross, which factor is zero on it, as [`Con::Part`] says.
    pub(super) fn factor(&self, s: usize) -> Option<bool> {
        let SheetMap::Graze { form, .. } = &self.sheets[s].map else {
            return None;
        };
        self.face_of(s)
            .filter(|&f| self.faces[f].apart && self.faces[f].beside.is_none())?;
        match form {
            ClosedForm::Circle | ClosedForm::Parallel { .. } => Some(false),
            ClosedForm::Ruling { .. } | ClosedForm::Meridian { .. } => Some(true),
            _ => None,
        }
    }

    /// The borders of sheet `s` that a curve on it may run into: each with the sign its value
    /// has where the sheet may bound the swept solid, zero where the two sides are told by what
    /// the other rates are there.
    pub(super) fn borders(&self, s: usize) -> Vec<(Con, f64)> {
        let sh = &self.sheets[s];
        let ends = [(Con::Tau(0.0), 1.0), (Con::Tau(1.0), -1.0)];
        let mut out = Vec::new();
        match &sh.map {
            // What a held face covers ends where its edges' own curves run.
            SheetMap::Cap { .. } if self.held_face(s).is_some() => {}
            SheetMap::Cap { tau, .. } => {
                let f = self.face_of(s).unwrap();
                if self.faces[f].apart {
                    out.extend(self.grazing(f).into_iter().map(|c| (c, 0.0)));
                } else {
                    out.push((Con::Rate(f), self.leaves(f, *tau)));
                }
                out.extend(self.faces[f].edges.iter().map(|&e| (Con::Side(e), 0.0)));
            }
            SheetMap::Graze { .. } => {
                let f = self.face_of(s).unwrap();
                out.extend(ends);
                if let Some(v) = self.ridge(s) {
                    out.push((Con::Par(v), (sh.lo.y + sh.hi.y - 2.0 * v).signum()));
                }
                out.push((Con::Bend(f), 1.0));
                if let Some(rulings) = self.factor(s) {
                    // What [`Con::Bend`] reads is a product too, of the other factor and of how the
                    // sheet's own changes: each is zero by itself, where they are soon after each other.
                    out.extend([(Con::Part(f, !rulings), 0.0), (Con::Way(f, rulings), 0.0)]);
                }
                out.extend(self.cuts(s));
                out.extend(self.faces[f].still.map(|t| (Con::Tau(t), 0.0)));
                out.extend(self.faces[f].edges.iter().map(|&e| (Con::Side(e), 0.0)));
            }
            SheetMap::Edge { .. } => {
                let k = self.edge_of(s).unwrap();
                let e = &self.edges[k];
                out.extend(ends);
                if !e.closed {
                    out.extend([(Con::Par(e.range.0), 1.0), (Con::Par(e.range.1), -1.0)]);
                }
                // Along a smooth edge its faces' rates are one, but beside a held face.
                let one = (e.side.is_some() || self.shared_latitude(k))
                    && !e.faces.iter().any(|&f| self.faces[f].held);
                let n = if one { 1 } else { 2 };
                let moved = e.faces[..n].iter().filter(|&&f| !self.faces[f].held);
                out.extend(moved.flat_map(|&f| self.trim_rates(k, f)).map(|c| (c, 0.0)));
                let stills = e.faces.iter().filter_map(|&f| self.faces[f].still);
                out.extend(stills.map(|t| (Con::Tau(t), 0.0)));
            }
        }
        out
    }

    /// Bounds of each member in the common phase and axial parameter.
    pub(super) fn domain_of_strip(&self, s: usize) -> (Vec2, Vec2) {
        let sh = &self.sheets[s];
        let [a, b] = [sh.lo, sh.hi].map(|q| self.in_home(s, q));
        (Vec2::new(a.x, a.y.min(b.y)), Vec2::new(b.x, a.y.max(b.y)))
    }

    pub(super) fn mates(&self, s: usize) -> impl Iterator<Item = usize> + '_ {
        let h = self.home(s);
        self.members
            .get(&h)
            .into_iter()
            .flatten()
            .copied()
            .filter(move |&m| m != s)
    }

    // Relative to s, the same finite neighbour may overlap a
    // second time, one full turn away and one pitch lower.
    pub(super) fn copies(&self, s: usize) -> impl Iterator<Item = (usize, Vec2)> + '_ {
        self.mates(s).flat_map(move |b| {
            // Start phases in a common chart differ by at most one
            // period. For a partial turn either neighbour can meet
            // this strip; the next copies are a full turn away.
            let extra = self.extra.get(&s).copied();
            std::iter::once((b, Vec2::ZERO))
                .chain(extra.map(|d| (b, d)))
                .chain(extra.filter(|d| d.x.abs() > 1.).map(|d| (b, -d)))
        })
    }

    /// A sweep of a vertex is named by any one of its incident edges.
    /// Return the phase and label of each mate along this rim.
    pub(super) fn rims(&self, s: usize, on: Con) -> Vec<(usize, usize, f64, Vec2)> {
        if self.members.is_empty() {
            return Vec::new();
        }
        let Some(v) = self.corner_at(s, on) else {
            return Vec::new();
        };
        let mut rims = Vec::new();
        for &e in &self.verts[v].edges {
            let Some(a) = self.edge_sheet(e) else {
                continue;
            };
            let edge = &self.edges[e];
            let t = if edge.verts[0] == v {
                edge.range.0
            } else {
                edge.range.1
            };
            let y = self.in_home(a, Vec2::new(0.0, t)).y;
            for (b, d) in self.copies(a) {
                let (lo, hi) = self.domain_of_strip(b);
                if self.full_cycle() && self.orbit_strip(a) || lo.y + d.y <= y && y <= hi.y + d.y {
                    rims.push((a, b, y, d));
                }
            }
        }
        rims
    }

    /// The borders a curve may run into, each with the index of its sheet.
    pub(super) fn borders_of(&self, sys: Sys) -> Vec<(usize, Con, f64)> {
        if let Sys::Cross(a, b) = sys
            && let Some((cap, f, _)) = self.plane_pair(a, b)
        {
            return [a, b]
                .into_iter()
                .enumerate()
                .flat_map(|(i, s)| {
                    self.borders(s).into_iter().filter_map(move |(c, w)| {
                        // The cap parallel is an equation of this branch, and
                        // the plane's axial velocity is identically zero.
                        if i == cap && c == Con::Part(f, false)
                            || i != cap && c == Con::Way(f, false)
                        {
                            None
                        } else {
                            Some((i, c, w))
                        }
                    })
                })
                .collect();
        }

        match sys {
            Sys::Cross(a, b) => [a, b]
                .into_iter()
                .enumerate()
                .flat_map(|(i, s)| self.borders(s).into_iter().map(move |(c, w)| (i, c, w)))
                .collect(),
            Sys::On(s, on) => {
                let mut out: Vec<_> = self
                    .borders(s)
                    .into_iter()
                    // Neither another instant nor another place along the edge.
                    .filter(|(c, _)| match on {
                        Con::Tau(_) | Con::CapBranch(..) => !matches!(c, Con::Tau(_)),
                        // On a sharp tip's trajectory under a steady
                        // twist the body point and twist are constant.
                        // Neither factor can change there; at the tip
                        // the ruling's longitude is undefined.
                        Con::Par(v)
                            if self.ridge(s) == Some(v) && self.carve.motion.steady().is_some() =>
                        {
                            !matches!(c, Con::Par(_) | Con::Way(..) | Con::Part(..))
                        }
                        // A fixed material endpoint under a steady
                        // twist cannot cross a normal-rate zero.
                        Con::Par(_)
                            if self.edge_of(s).is_some()
                                && self.carve.motion.steady().is_some() =>
                        {
                            !matches!(c, Con::Par(_) | Con::Rate(_))
                        }
                        Con::Par(_) => !matches!(c, Con::Par(_)),
                        // In a steady twist the adjacent rates and
                        // their factors depend only on the edge
                        // parameter. Following a root in time cannot
                        // cross another such root.
                        Con::Rate(_) | Con::Part(..)
                            if self.zone_axis(s).is_some()
                                || self.edge_of(s).is_some()
                                    && self.carve.motion.steady().is_some() =>
                        {
                            !matches!(c, Con::Rate(_) | Con::Part(..))
                        }
                        _ => *c != on,
                    })
                    .map(|(c, w)| (0, c, w))
                    .collect();
                match on {
                    Con::CapBranch(end, circle) => out.push((0, Con::CapBranch(end, !circle), 0.)),
                    Con::Tau(_) if self.edge_of(s).is_some() || self.mates(s).next().is_some() => {
                        let (_, shift, scale) = self.charts[s].unwrap_or((s, Vec2::ZERO, 1.0));
                        for (b, d) in self.copies(s) {
                            let (lo, hi) = self.domain_of_strip(b);
                            for y in [lo.y, hi.y] {
                                let v = (y + d.y - shift.y) / scale;
                                if v > self.sheets[s].lo.y && v < self.sheets[s].hi.y {
                                    out.push((0, Con::Par(v), 0.0));
                                }
                            }
                        }
                    }
                    Con::Rate(f) | Con::Part(f, _) if self.edge_of(s).is_some() => {
                        let k = self.edge_of(s).unwrap();
                        let e = &self.edges[k];
                        for &g in e.faces.iter().filter(|_| !self.members.is_empty()) {
                            for a in self.grazes(g) {
                                for (b, d) in self.copies(a) {
                                    let start = self.domain_of_strip(a).0.x;
                                    let (lo, hi) = self.domain_of_strip(b);
                                    for t in [lo.x + d.x - start, hi.x + d.x - start] {
                                        if t > 0. && t < 1. {
                                            out.push((0, Con::Tau(t), 0.));
                                        }
                                    }
                                }
                            }
                        }
                        // Another of a face's grazing sheets goes on from each side of one's part.
                        let shared = self.shared_latitude(k);
                        for f in e
                            .faces
                            .into_iter()
                            .filter(|&g| g == f || e.side.is_some() || shared)
                        {
                            let cuts = self.at.face_sheets[f]
                                .iter()
                                .flat_map(|&s| self.own_cuts(s));
                            out.extend(cuts.map(|c| (0, c, 0.0)));
                        }
                        if shared || (e.side.is_some() && self.eased(k).is_none()) {
                            // Both faces' grazing sheets run from it.
                            out.extend(e.faces.map(|f| (0, Con::Bend(f), 1.0)));
                        } else {
                            out.push((0, Con::Bend(f), 1.0));
                        }
                    }
                    // From where the motion takes the edge's one end from to where it takes the other.
                    Con::Side(e) => {
                        if let Some((lo, hi, along_u)) = self.slides(s, e) {
                            let at = |x| if along_u { Con::Tau(x) } else { Con::Par(x) };
                            out.extend([(0, at(lo), 1.0), (0, at(hi), -1.0)]);
                        }
                    }
                    Con::Par(_) if self.edge_of(s).is_some() => {
                        for (a, b, _, d) in self.rims(s, on) {
                            if self.full_cycle() && self.orbit_strip(a) {
                                continue;
                            }
                            let start = self.domain_of_strip(a).0.x;
                            let (lo, hi) = self.domain_of_strip(b);
                            for t in [lo.x + d.x - start, hi.x + d.x - start] {
                                if t > 0.0 && t < 1.0 {
                                    out.push((0, Con::Tau(t), 0.0));
                                }
                            }
                        }
                        for e in &self.verts[self.corner_at(s, on).unwrap()].edges {
                            for f in self.edges[*e].faces {
                                for c in self.trim_rates(*e, f) {
                                    if !self.faces[f].held && !out.iter().any(|o| o.1 == c) {
                                        out.push((0, c, 0.0));
                                    }
                                }
                                if let Some(t) = self.faces[f].still
                                    && !out.iter().any(|o| o.1 == Con::Tau(t))
                                {
                                    out.push((0, Con::Tau(t), 0.0));
                                }
                            }
                        }
                    }
                    _ => {}
                }
                out
            }
        }
    }

    /// Over which parameters of the sheet `s` of a continued face its edge `e` slides along itself,
    /// from least to greatest, and whether those are along u.
    fn slides(&self, s: usize, e: usize) -> Option<(f64, f64, bool)> {
        let flow = self.faces[self.held_face(s)?].flow?;
        let ends = (self.slid_with(e)?.iter()).flat_map(|&e| self.edges[e].verts);
        let ends: Option<Vec<f64>> = ends.map(|v| self.along_flow(s, self.verts[v].p)).collect();
        let ends = ends?.into_iter();
        let lo = ends.clone().fold(f64::INFINITY, f64::min);
        let hi = ends.fold(f64::NEG_INFINITY, f64::max);
        let ahead = flow.ahead;
        if matches!(self.faces[self.held_face(s)?].surface, Surface::Sphere(_)) {
            // The complement is already covered by the sphere.
            // Only longitudes in every placement remain a trim.
            return Some((lo + ahead.max(0.), hi + ahead.min(0.), flow.along_u));
        }
        Some((lo + ahead.min(0.0), hi + ahead.max(0.0), flow.along_u))
    }

    /// The edges that slide along themselves with `e`, `e` among them ([`Net::slid`]).
    pub(super) fn slid_with(&self, e: usize) -> Option<&[usize]> {
        (self.slid.iter())
            .find(|own| own.contains(&e))
            .map(|own| &own[..])
    }

    /// The body point `y`'s parameter along the flow on the sheet `s` of a continued face.
    fn along_flow(&self, s: usize, y: Point3) -> Option<f64> {
        let flow = self.faces[self.held_face(s)?].flow?;
        let q = self.inverse(s, 0.0, y, None)?;
        Some(if flow.along_u { q.x } else { q.y })
    }

    /// The edge that slides along itself on the curve of `sys`, and the body's contact with the
    /// curve's point `y`, given as the body stands at the start: at an end of the motion, or as an
    /// end of the edge passes.
    pub(super) fn slid_contact(&self, sys: Sys, y: Point3) -> Option<Contact> {
        let Sys::On(s, Con::Side(e)) = sys else {
            return None;
        };
        let own = self.slid_with(e)?;
        let p = self.carve.pose(0.0).point(y);
        let on = |tau: f64| {
            let y = self.carve.pose(tau).inverse().point(p);
            (own.iter().any(|&e| self.on_edge(e, y))).then_some(Contact { tau, y })
        };
        if let crate::sweep::Motion::Turn { axis, from, to, .. } = *self.carve.motion
            && let Curve::Circle(c) = &self.edges[e].curve
        {
            // Test the first passage of each finite endpoint in
            // the direction of travel, including a wrap at zero.
            let k = axis.unit()? * (to - from).signum();
            let b = y - c.frame.origin;
            return on(0.).or_else(|| on(1.)).or_else(|| {
                own.iter().flat_map(|&e| self.edges[e].verts).find_map(|v| {
                    let a = self.verts[v].p - c.frame.origin;
                    let t = k
                        .dot(a.cross(b))
                        .atan2(a.dot(b))
                        .rem_euclid(std::f64::consts::TAU)
                        / (to - from).abs();
                    if t <= 1. { on(t) } else { None }
                })
            });
        }
        let ahead = self.faces[self.held_face(s)?].flow?.ahead;
        let at = self.along_flow(s, y)?;
        let passed = own.iter().flat_map(|&e| self.edges[e].verts).map(|v| {
            let end = self.along_flow(s, self.verts[v].p);
            end.map_or(0.0, |end| ((at - end) / ahead).clamp(0.0, 1.0))
        });
        [0.0, 1.0].into_iter().chain(passed).find_map(on)
    }

    /// The body's corner at which the edge sheet `s` meets `con`.
    pub(in super::super) fn corner_at(&self, s: usize, con: Con) -> Option<usize> {
        let e = &self.edges[self.edge_of(s)?];
        match con {
            Con::Par(t) => Some(e.verts[usize::from(t == e.range.1)]),
            _ => None,
        }
    }

    /// Whether the sheet `s` may bound the swept solid about `q` by its own contact alone, for
    /// `q` clear of its borders: an edge's sheet where its faces' rates differ in sign, a cap
    /// where the motion leaves the face, a grazing sheet where the path bends out, each on its
    /// own face or edge.
    pub(in super::super) fn local(&self, s: usize, q: Vec2) -> bool {
        let sh = &self.sheets[s];
        let Some((tau, y)) = sh.generator(q) else {
            return false;
        };
        match &sh.map {
            // The face passes the place at some instant: whether it does is told by the reach.
            SheetMap::Cap { .. } if self.held_face(s).is_some() => true,
            SheetMap::Cap { tau, .. } if self.cycles_at(y) && (*tau == 0. || *tau == 1.) => false,
            SheetMap::Cap { tau: end, .. } => {
                let Some(f) = self.face_of(s) else {
                    return false;
                };
                let r = match self.faces[f].still {
                    Some(_) => self.con(s, q, Con::Rate(f)).map_or(0.0, |r| r.0),
                    None => self.rate(f, *end, y),
                };
                r * self.leaves(f, *end) > 0.0 && self.on_face(f, y)
            }
            SheetMap::Graze { .. } => {
                let f = self.face_of(s).unwrap();
                (0.0..=1.0).contains(&tau)
                    && self.on_face(f, y)
                    && self.past(s, tau, y, None) == 0.0
                    && self.con(s, q, Con::Bend(f)).is_some_and(|b| b.0 > 0.0)
            }
            SheetMap::Edge { .. } => {
                let k = self.edge_of(s).unwrap();
                let e = &self.edges[k];
                let [a, b] = e.faces.map(|f| self.rate(f, tau, y));
                self.sweeps(k)
                    && (0.0..=1.0).contains(&tau)
                    && (e.closed || (q.y >= e.range.0 && q.y <= e.range.1))
                    && a * b < 0.0
                    && self.zone_axis(s).is_none_or(|axis| {
                        e.curve.d1(q.y).1.dot(axis) > 0.
                            || self.partial_zone(s).is_some_and(|zone| {
                                let other = zone.reflect(q);
                                other.x < 0. || !e.closed && !self.on_edge(k, e.curve.eval(other.y))
                            })
                    })
            }
        }
    }

    #[cfg(test)]
    /// A region is drawn in the home chart, whose finite strip need
    /// not cover it all. A mate must own the place in its own finite
    /// parameters and carry it to the same point on the wall.
    pub(in super::super) fn region_point(&self, home: usize, q: Vec2) -> Option<Point3> {
        let p = self.sheets[home].point(q)?;
        if let Some(h) = self.angular_strip(home) {
            // At this longitude consecutive lifts differ by one pitch.
            // Each finite strip is shorter, so only the lift nearest
            // its mid-height can own the point. Verify it in space.
            let sh = &self.sheets[h];
            use crate::sweep::Motion;
            let (axis, origin, rise, angle) = match sh.motion {
                Motion::Screw { screw, from, to } => (
                    screw.axis.unit()?,
                    screw.origin,
                    screw.rise * (to - from),
                    screw.sign * (to - from),
                ),
                Motion::Turn {
                    origin,
                    axis,
                    from,
                    to,
                } => (axis.unit()?, origin, 0., to - from),
                _ => return None,
            };
            let (_, _, line) = Self::axial(sh)?;
            let t = q.x / angle;
            let v = (q.y - (line.origin - origin).dot(axis) - rise * t) / line.dir.dot(axis);
            let period = *self.extra.get(&h)?;
            return self.members.get(&h)?.iter().find_map(|&m| {
                let (lo, hi) = self.domain_of_strip(m);
                // A partial turn has at most one lift in the member's
                // unit time interval. For longer screws use the height
                // interval, which must then be shorter than one pitch.
                let turns = if period.y == 0. || period.x.abs() > 1. {
                    (((lo.x + hi.x) * 0.5 - t) / period.x).round()
                } else {
                    (((lo.y + hi.y) * 0.5 - v) / period.y).round()
                };
                let (_, shift, scale) = self.charts[m].unwrap_or((m, Vec2::ZERO, 1.));
                let at = Vec2::new(t, v) + period * turns - shift;
                let at = Vec2::new(at.x, at.y / scale);
                (self.local(m, at) && self.sheets[m].point(at)?.dist(p) <= tol::LINEAR).then_some(p)
            });
        }
        if self.local(home, q) {
            return Some(p);
        }
        // The increasing half's longitude may precede its first
        // instant. Recover the actual contact on the reflected half.
        if q.x < 0.
            && let Some(zone) = self.partial_zone(home)
        {
            let reflected = zone.reflect(q);
            return (self.local(home, reflected)
                && self.sheets[home].point(reflected)?.dist(p) <= tol::LINEAR)
                .then_some(p);
        }
        self.mates(home).find_map(|m| {
            let (_, shift, scale) = self.charts[m]?;
            let at = Vec2::new(q.x - shift.x, (q.y - shift.y) / scale);
            (self.local(m, at) && self.sheets[m].point(at)?.dist(p) <= tol::LINEAR).then_some(p)
        })
    }

    // On a cylinder parallel to a turn axis k, the normal rate
    // per radian is n · (k × arm), arm from the axis to the
    // cylinder centre. On a radial plane through the turn axis
    // it vanishes along the whole ruling. Read its inward derivative
    // there when the plane and barrel supply opposite cap ends.
    pub(super) fn trim_ruling(&self, f: usize, e: usize) -> Option<f64> {
        let edge = &self.edges[e];
        let (
            Curve::Line(l),
            Surface::Cylinder(c),
            crate::sweep::Motion::Turn {
                axis,
                origin,
                from,
                to,
            },
        ) = (&edge.curve, &self.faces[f].surface, self.carve.motion)
        else {
            return None;
        };
        let g = self.other(e, f);
        let Surface::Plane(p) = &self.faces[g].surface else {
            return None;
        };
        let arm = c.frame.origin - *origin;
        let across = axis.cross(arm);
        let n = p.frame.z;
        let in_plane = |v: Vec3| zero_products(&[(n.x, v.x), (n.y, v.y), (n.z, v.z)]);
        if !edge.convex
            || edge.side.is_some()
            || axis.cross(c.frame.z) != Vec3::ZERO
            || axis.cross(l.dir) != Vec3::ZERO
            || ![*axis, arm, p.frame.origin - *origin]
                .into_iter()
                .all(in_plane)
        {
            return None;
        }
        // The plane contains both axes, so it cuts the cylinder
        // in two grazing rulings. A line through a rim endpoint
        // can inherit the rounding of sin(π). Its separation from
        // the nearer ruling is constant over the entire trim.
        let y = if in_plane(l.origin - *origin) {
            l.origin
        } else {
            let radial = n.cross(c.frame.z).unit()?;
            let v = l.origin - c.frame.origin;
            let side = v.dot(radial).signum();
            let y = c.frame.origin + c.frame.z * v.dot(c.frame.z) + radial * (side * c.radius);
            if l.origin.dist(y) > crate::sweep::solid::grazing::FIT {
                return None;
            }
            y
        };
        let d = self.into(f, e, y).dot(across) * self.faces[f].out * (to - from);
        (d * self.rate(g, 0., y) < 0.).then_some(d)
    }

    /// A plane's normal rate is affine. If it vanishes on a straight
    /// trim, its inward derivative gives the sign just inside the face.
    fn trim_rate(&self, f: usize, e: usize, y: Point3) -> Option<f64> {
        if let Some(d) = self.trim_ruling(f, e) {
            return Some(d);
        }
        let edge = &self.edges[e];
        if !edge.convex
            || edge.side.is_some()
            || !matches!(self.faces[f].surface, Surface::Plane(_))
        {
            return None;
        }
        let Curve::Line(line) = &edge.curve else {
            return None;
        };
        let twist = self.carve.motion.steady()?;
        let n = self.normal(f, y);
        if n.dot(twist.omega.cross(line.dir)) != 0. || n.dot(twist.at(line.origin)) != 0. {
            return None;
        }
        let d = n.dot(twist.omega.cross(self.into(f, e, y)));
        (d != 0.).then_some(d)
    }

    // In a transverse slide of a whole ring, each section normal to
    // its axis is an annulus. At a meridian contact the squared radial
    // distance is minimal along the slide. At a distinct cap time it
    // is strictly larger. If both contacts lie on the annulus boundary,
    // the intermediate radii are strictly inside. Equal times already
    // have their own border on the grazing sheet.
    fn buried_meridian(&self, a: usize, b: usize) -> bool {
        let crate::sweep::Motion::Slide(d) = self.carve.motion else {
            return false;
        };
        let [face] = self.faces.as_slice() else {
            return false;
        };
        let Surface::Torus(t) = &face.surface else {
            return false;
        };
        face.edges.is_empty()
            && face.out > 0.
            && t.major > t.minor
            && d.norm() > tol::LINEAR
            && zero_products(&[(t.frame.z.x, d.x), (t.frame.z.y, d.y), (t.frame.z.z, d.z)])
            && [(a, b), (b, a)].into_iter().any(|(cap, graze)| {
                matches!(
                    self.sheets[cap].map,
                    SheetMap::Cap {
                        surface: Surface::Torus(_),
                        ..
                    }
                ) && matches!(
                    self.sheets[graze].map,
                    SheetMap::Graze {
                        form: ClosedForm::Meridian { .. },
                        ..
                    }
                )
            })
    }

    /// The sheets either side of a curve that runs along a border, at one of its points, by the
    /// body's rates there: two, or it bounds nothing.
    pub(in super::super) fn flanks(&self, sys: Sys, z: &Node) -> Option<Vec<usize>> {
        let (s, on) = match sys {
            Sys::Cross(a, b) => {
                if self.buried_meridian(a, b) {
                    return None;
                }
                return (self.local(a, z.q[0]) && self.local(b, z.q[1])).then(|| vec![a, b]);
            }
            Sys::On(s, on) => (s, on),
        };
        let (tau, y) = self.sheets[s].generator(z.q[0])?;
        let mut out = Vec::new();
        if let Con::Side(e) = on {
            // An edge that slides along itself, between the two faces that do.
            if matches!(self.faces[self.held_face(s)?].surface, Surface::Sphere(_))
                && ![0., 1.]
                    .into_iter()
                    .all(|t| self.on_edge(e, self.carve.pose(t).inverse().point(z.p)))
            {
                return None;
            }
            self.slid_contact(sys, y)?;
            let g = self.other(e, self.held_face(s)?);
            return Some(vec![s, self.cap_sheet(g, 0.0)?]);
        }
        let covered = |a: usize, q: Vec2| {
            let at = self.in_home(a, q);
            self.copies(a).any(|(b, d)| {
                let at = at - d;
                let (lo, hi) = self.domain_of_strip(b);
                lo.x < at.x && at.x < hi.x && lo.y < at.y && at.y < hi.y
            })
        };
        match on {
            Con::Tau(_) | Con::CapBranch(..) if covered(s, z.q[0]) => return None,
            Con::Tau(end) | Con::CapBranch(end, _) => match (self.edge_of(s), self.face_of(s)) {
                (Some(e), _) => {
                    let ed = &self.edges[e];
                    if !ed.closed && (z.q[0].y < ed.range.0 || z.q[0].y > ed.range.1) {
                        return None;
                    }
                    if self.cycles_at(y) && (end == 0. || end == 1.) {
                        // Only the two time strips meet at a closed seam.
                        if end != 0. || !self.local(s, z.q[0]) {
                            return None;
                        }
                        let mate = self.cycle_strip(e, end, z.p)?;
                        let q = self.across_cycle(mate, z.p, end, None)?;
                        return self.local(mate, q).then_some(vec![s, mate]);
                    }
                    if (end == 0. || end == 1.) && self.stood(e, end).is_some() {
                        // On the one available side of the cap, the sign
                        // of a vanishing rate is the sign of the divided
                        // rate times the inward direction of time.
                        let mut signs = [0.; 2];
                        for (i, f) in ed.faces.into_iter().enumerate() {
                            if self.faces[f].held {
                                out.push(self.cap_sheet(f, end)?);
                                continue;
                            }
                            signs[i] = if self.faces[f].still == Some(end) {
                                self.con(s, z.q[0], Con::Rate(f))?.0 * (1. - 2. * end)
                            } else {
                                self.rate(f, end, y)
                            };
                            if (1. - 2. * end) * signs[i] < 0. {
                                out.push(self.cap_sheet(f, end)?)
                            }
                        }
                        if ed.convex && signs[0] * signs[1] < 0. {
                            out.push(s)
                        }
                        return (out.len() == 2).then_some(out);
                    }
                    if let Some(f) = self.stood(e, end) {
                        // The rate over `f` changes sign there, so the edge sweeps on one side.
                        let g = self.other(e, f);
                        let left = self.con(s, z.q[0], Con::Rate(f))?.0 * self.leaves(f, end) > 0.0;
                        let beside = if self.faces[g].held {
                            self.cap_sheet(g, end)?
                        } else {
                            s
                        };
                        return (left && ed.convex && self.rate(g, end, y) != 0.0
                            || left && self.faces[g].held)
                            .then_some(vec![self.cap_sheet(f, end)?, beside]);
                    }
                    if let Some(h) = self.held_by(e) {
                        let g = self.other(e, h);
                        let r = match self.eased(e) {
                            Some(_) => self.con(s, z.q[0], Con::Rate(g))?.0,
                            None => self.rate(g, end, y),
                        };
                        if !self.faces[g].held && r != 0.0 && (end == 0.0) == (r < 0.0) {
                            out.extend([self.cap_sheet(g, end)?, self.cap_sheet(h, end)?]);
                        }
                        return (out.len() == 2).then_some(out);
                    }
                    if ed.faces.iter().any(|&f| self.trim_ruling(f, e).is_some()) {
                        return None;
                    }
                    let r = ed.faces.map(|f| self.rate(f, end, y));
                    if let Some(zone) = self.partial_zone(s)
                        && zone.forward(z.q[0]) != (end == 1.)
                        && (0.0..=1.0).contains(&zone.reflect(z.q[0]).x)
                        && (ed.closed || self.on_edge(e, ed.curve.eval(zone.reflect(z.q[0]).y)))
                    {
                        return None;
                    }
                    for (f, r) in ed.faces.into_iter().zip(r) {
                        let r = if r == 0. {
                            self.trim_rate(f, e, y).unwrap_or(r)
                        } else {
                            r
                        };
                        if (end == 0.0) == (r < 0.0) {
                            out.push(self.cap_sheet(f, end)?);
                        }
                    }
                    if ed.convex && r[0] * r[1] < 0.0 && !self.shared_latitude(e) {
                        out.push(s);
                    }
                }
                (_, Some(f))
                    if self.on_face(f, y)
                        && self.faces[f].still != Some(end)
                        && self.past(s, tau, y, None) == 0.0
                        && self.con(s, z.q[0], Con::Bend(f))?.0 > 0.0 =>
                {
                    if let Some(map) = &self.cycle
                        && self.cycles_at(y)
                        && map[f] != usize::MAX
                        && (end == 0. || end == 1.)
                    {
                        let g = if end == 0. {
                            map[f]
                        } else {
                            map.iter().position(|&j| j == f)?
                        };
                        let x = self.carve.pose(1. - end).inverse().point(z.p);
                        let partner = self.graze_at(g, 1. - end, x, tol::LINEAR, None)?;
                        if partner == s && end != 0. {
                            return None;
                        }
                        return Some(vec![partner, s]);
                    }
                    // If this face leaves the cap immediately inside the
                    // trim, the other face must supply the cap there.
                    let mut owner = f;
                    for &e in &self.faces[f].edges {
                        if let Some(d) = self.trim_rate(f, e, y)
                            && self.on_edge(e, y)
                            && (1. - 2. * end) * d > 0.
                        {
                            let g = self.other(e, f);
                            if (1. - 2. * end) * self.rate(g, end, y) >= 0. {
                                return None;
                            }
                            owner = g;
                            break;
                        }
                    }
                    out.extend([self.cap_sheet(owner, end)?, s]);
                }
                _ => {}
            },
            Con::Rate(f) | Con::Part(f, _) => {
                let ed = &self.edges[self.edge_of(s)?];
                let held = ed.closed || (z.q[0].y >= ed.range.0 && z.q[0].y <= ed.range.1);
                if let Some((plane, wall)) = self.zone_border(s)
                    && !self.shared_latitude(self.edge_of(s)?)
                {
                    // The two normal rates vanish on the same latitude.
                    // Trace that border once, using the curved face's rate.
                    if !held || !(0.0..=1.0).contains(&tau) || f != wall {
                        return None;
                    }
                    // At the extremum both rates vanish. On either
                    // side they change in opposite senses iff the
                    // inverse orbit bends out of one face and into
                    // the other. Only then does the rim supply a
                    // flank. Taper can reverse which face is left.
                    let p = self.con(s, z.q[0], Con::Bend(plane))?.0;
                    let w = self.con(s, z.q[0], Con::Bend(wall))?.0;
                    let graze = |g| self.graze_at(g, tau, y, tol::LINEAR, None);
                    let pair = if p > 0. && w > 0. {
                        vec![graze(plane)?, graze(wall)?]
                    } else if p < 0. && w > 0. {
                        vec![s, graze(wall)?]
                    } else if p > 0. && w < 0. {
                        vec![s, graze(plane)?]
                    } else {
                        return None;
                    };
                    return Some(pair);
                }
                if self.shared_latitude(self.edge_of(s)?)
                    || (ed.side.is_some() && self.eased(self.edge_of(s)?).is_none())
                {
                    // The point's path touches the one face on its way in and the other on its way
                    // out, and must bend away from both.
                    for g in ed.faces {
                        if held
                            && (0.0..=1.0).contains(&tau)
                            && self.con(s, z.q[0], Con::Bend(g))?.0 > 0.0
                        {
                            let a = self.graze_at(g, tau, y, tol::LINEAR, None)?;
                            if self.mates(a).next().is_some()
                                && covered(a, self.inverse(a, tau, y, None)?)
                            {
                                return None;
                            }
                            out.push(a);
                        }
                    }
                } else if (ed.convex || self.held_by(self.edge_of(s)?).is_some())
                    && held
                    && (0.0..=1.0).contains(&tau)
                    && self.con(s, z.q[0], Con::Bend(f))?.0 > 0.0
                {
                    // On a circular rim ending on a grazing ruling,
                    // Par owns the ruling's orbit. The rate root can
                    // round just inside the rim. Bound the entire
                    // intervening arc and require the same generator.
                    if let Curve::Circle(c) = &ed.curve
                        && !ed.closed
                        && self.held_by(self.edge_of(s)?).is_some()
                    {
                        for (v, t) in ed.verts.into_iter().zip([ed.range.0, ed.range.1]) {
                            if (z.q[0].y - t).abs() * c.radius <= crate::sweep::solid::grazing::FIT
                                && self.verts[v].edges.iter().any(|&e| {
                                    self.edges[e].faces.contains(&f)
                                        && self.trim_ruling(f, e).is_some()
                                })
                                && let Some(g) = self.graze_at(f, tau, y, tol::LINEAR, None)
                                && self.graze_at(f, tau, self.verts[v].p, tol::LINEAR, None)
                                    == Some(g)
                            {
                                return None;
                            }
                        }
                    }
                    let s = match self.held_by(self.edge_of(s)?) {
                        Some(h) => self.cap_sheet(h, 0.0)?,
                        None => s,
                    };
                    let a = self.graze_at(f, tau, y, tol::LINEAR, None)?;
                    // Equal finite grazing lines have coincident end
                    // orbits. The earlier strip owns their overlap,
                    // including across the angular seam.
                    if self.orbit_strip(a) {
                        let start = self.domain_of_strip(a).0.x;
                        for (b, d) in self.copies(a) {
                            let (lo, hi) = self.domain_of_strip(b);
                            if lo.x + d.x < start + tau
                                && start + tau < hi.x + d.x
                                && (lo.x + d.x, b) < (start, a)
                            {
                                return None;
                            }
                        }
                    }
                    out.extend([s, a]);
                }
            }
            // Between two charts of one grazing set.
            Con::Cut(of, by, _) => {
                let f = self.face_of(s)?;
                if of != s
                    || !(0.0..=1.0).contains(&tau)
                    || !self.on_face(f, y)
                    || self.past(s, tau, y, Some(by)) > tol::ANGULAR
                    || self.con(s, z.q[0], Con::Bend(f))?.0 <= 0.0
                {
                    return None;
                }
                let other = if self.meets_itself(sys) {
                    s
                } else {
                    self.graze_at(f, tau, y, tol::LINEAR, Some(s))?
                };
                out.extend([s, other]);
            }
            Con::Par(v) if self.ridge(s) == Some(v) => {
                let f = self.face_of(s)?;
                if !(0.0..=1.0).contains(&tau) {
                    return None;
                }
                out.extend(self.grazes(f).filter(|&g| self.ridge(g) == Some(v)));
            }
            Con::Par(_) => {
                if !(0.0..=1.0).contains(&tau) {
                    return None;
                }
                for (a, b, y, d) in self.rims(s, on) {
                    if self.full_cycle() && self.orbit_strip(a) {
                        if self.home(a) != a {
                            return None;
                        }
                        continue;
                    }
                    let (own, _) = self.domain_of_strip(a);
                    let (lo, hi) = self.domain_of_strip(b);
                    let (lo, hi) = (lo + d, hi + d);
                    // A second parallel generator can arrive at this
                    // point strictly inside its strip. On a slide the
                    // incident edge can still bound that strip from
                    // the outside. Let exposure decide the open path;
                    // only coincident borders need a single owner.
                    if matches!(self.carve.motion, crate::sweep::Motion::Slide(_))
                        && lo.y < y
                        && y < hi.y
                    {
                        continue;
                    }
                    if lo.x < own.x + tau
                        && own.x + tau < hi.x
                        && ((y == own.y) != (y == lo.y)
                            || (lo.y < y && y < hi.y)
                            || (lo.x, b) < (own.x, a))
                    {
                        return None;
                    }
                }
                for &e in &self.verts[self.corner_at(s, on)?].edges {
                    let ed = &self.edges[e];
                    let [a, b] = ed.faces.map(|f| self.rate(f, tau, y));
                    if self.sweeps(e) && a * b < 0.0 {
                        out.push(self.edge_sheet(e)?);
                    }
                    // A radial trim is itself a grazing ruling.
                    // At the corner its endpoint runs between the
                    // held plane and the barrel's grazing sheet.
                    for f in ed.faces {
                        if self.trim_ruling(f, e).is_some()
                            && self.verts[self.corner_at(s, on)?]
                                .edges
                                .iter()
                                .any(|&i| self.held_by(i).is_some())
                            && self.con(s, z.q[0], Con::Bend(f))?.0 > 0.
                        {
                            out.push(self.graze_at(f, tau, y, tol::LINEAR, None)?);
                        }
                    }
                }
                if out.is_empty()
                    && let Some(g) = self.pole_graze(self.corner_at(s, on)?, tau, y)
                {
                    out.push(g);
                }
                // A corner of a held face bounds what the face covers on its path.
                if out.len() == 1 {
                    let mut at = self.verts[self.corner_at(s, on)?].edges.iter();
                    if let Some(h) = at.find_map(|&e| self.held_by(e)) {
                        out.push(self.cap_sheet(h, 0.0)?);
                    }
                }
            }
            _ => return None,
        }
        (out.len() == 2).then_some(out)
    }

    // The grazing great circle has a tangent perpendicular to
    // the sphere normal and centre velocity. It enters a convex
    // spherical corner iff one direction lies inside its tangent cone.
    fn pole_graze(&self, v: usize, tau: f64, y: Point3) -> Option<usize> {
        let edges = &self.verts[v].edges;
        let h = edges.iter().find_map(|&e| self.held_by(e))?;
        if !matches!(self.faces[h].surface, Surface::Plane(_))
            || !edges.iter().all(|&e| self.edges[e].side.is_some())
        {
            return None;
        }
        let tw = self.carve.motion.steady()?;
        for f in edges.iter().flat_map(|&e| self.edges[e].faces) {
            let Surface::Sphere(ball) = &self.faces[f].surface else {
                continue;
            };
            let n = self.normal(f, y);
            if self.faces[f].out < 0.
                || n.dot(self.normal(h, y)) <= 0.
                || n.cross(self.normal(h, y)).norm() > tol::ANGULAR
            {
                continue;
            }
            let d = n.cross(tw.at(ball.frame.origin)).unit()?;
            let sides: Vec<_> = edges
                .iter()
                .filter(|&&e| self.edges[e].faces.contains(&f))
                .map(|&e| self.into(f, e, y).unit().map(|a| a.dot(d)))
                .collect::<Option<Vec<_>>>()?;
            if sides.len() != 2
                || sides[0] * sides[1] <= 0.
                || sides.iter().any(|x| x.abs() <= tol::ANGULAR)
            {
                continue;
            }
            let g = self.graze_at(f, tau, y, crate::sweep::solid::grazing::FIT, None)?;
            return Some(g);
        }
        None
    }

    /// The grazing sheet of face `f` whose curve at `tau` passes within `within` of the body
    /// point `y`, the nearest.
    pub(super) fn graze_at(
        &self,
        f: usize,
        tau: f64,
        y: Point3,
        within: f64,
        but: Option<usize>,
    ) -> Option<usize> {
        self.grazes(f)
            .filter(|&s| Some(s) != but && self.past(s, tau, y, None) <= tol::ANGULAR)
            .filter_map(|s| {
                let q = self.inverse(s, tau, y, None)?;
                Some((self.sheets[s].generator(q)?.1.dist(y), s))
            })
            .filter(|x| x.0 <= within)
            .min_by(|a, b| a.0.total_cmp(&b.0))
            .map(|x| x.1)
    }

    /// The smooth edges between the faces `f` and `g`.
    pub(super) fn smooth_between(&self, f: usize, g: usize) -> impl Iterator<Item = usize> + '_ {
        (self.faces[f].edges.iter().copied())
            .filter(move |&e| self.edges[e].side.is_some() && self.other(e, f) == g)
    }

    pub(super) fn ridge(&self, s: usize) -> Option<f64> {
        match self.sheets[s].map {
            SheetMap::Graze {
                form: ClosedForm::Across { .. } | ClosedForm::Ruling { .. },
                ..
            } => self.faces[self.face_of(s)?].ridge,
            _ => None,
        }
    }

    pub(super) fn grazes(&self, f: usize) -> impl Iterator<Item = usize> + '_ {
        (self.at.face_sheets[f].iter().copied()).filter(move |&s| match self.sheets[s].map {
            SheetMap::Graze {
                form: ClosedForm::Circle,
                ..
            } => self.faces[f].beside.is_none(),
            SheetMap::Graze { .. } => {
                self.faces[f].trim_sign.is_none() && !self.plane_ruling(f, s) && !self.fixed_line(s)
            }
            _ => false,
        })
    }

    // Under a steady twist the ruling is fixed in body coordinates.
    // Its generator is affine in the axial parameter. If both ends
    // lie on a single straight smooth trim of a held plane, convexity
    // of the segment bounds the entire generator's distance to it.
    // The trim's own sweep then already belongs to the plane.
    pub(super) fn plane_ruling(&self, f: usize, s: usize) -> bool {
        let sh = &self.sheets[s];
        if !matches!(
            sh.map,
            SheetMap::Graze {
                form: ClosedForm::Ruling { .. },
                surface: Surface::Cylinder(_),
                ..
            }
        ) || self.carve.motion.steady().is_none()
        {
            return false;
        }
        self.faces[f].edges.iter().any(|&e| {
            let edge = &self.edges[e];
            self.eased(e) == Some(f)
                && matches!(edge.curve, Curve::Line(_))
                && matches!(self.faces[self.other(e, f)].surface, Surface::Plane(_))
                && [sh.lo.y, sh.hi.y].into_iter().all(|v| {
                    sh.generator(Vec2::new(0., v)).is_some_and(|(_, y)| {
                        let t = edge.curve.project(y, edge.range.0, edge.range.1);
                        edge.curve.eval(t.clamp(edge.range.0, edge.range.1)).dist(y)
                            <= crate::sweep::solid::grazing::FIT
                    })
                })
        })
    }
    // Along a smooth trim the two normal rates are the same.
    // At a join to a held face one factor vanishes identically;
    // Rate reads the first inward derivative there (eased_con).
    // Keep the product factors separate on the cap itself.
    pub(super) fn trim_rates(&self, e: usize, f: usize) -> Vec<Con> {
        if self.edges[e].side.is_some() || self.shared_latitude(e) {
            vec![Con::Rate(f)]
        } else {
            self.grazing(f)
        }
    }

    // The reach.
}
