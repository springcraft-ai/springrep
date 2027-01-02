//! Finite axial contacts when the outermost rulings tile a turn.
//! The top and bottom of a ruling can differ from its neighbours.
//! Trace them separately; only their common height is an internal cut.

use super::*;
use crate::sweep::{Motion, solid::grazing::FIT};

pub(super) struct Outer {
    axis: Vec3,
    strips: Vec<usize>,
}

impl Net<'_> {
    // A gap in a rim leaves a time cut from which the ordinary
    // walk starts. Only add a seed when the finite strips at this
    // height cover the whole period. Test in the home chart, where
    // the representative strip already spans time zero to one.
    pub(super) fn wrapped_rim(&self, edge: usize, vertex: usize) -> bool {
        let Some(s) = self.edge_sheet(edge) else {
            return false;
        };
        if !self.orbit_strip(s) || self.home(s) != s {
            return false;
        }
        if self.full_cycle() {
            return true;
        }
        let ed = &self.edges[edge];
        let Curve::Line(line) = &ed.curve else {
            return false;
        };
        let y = if ed.verts[0] == vertex {
            ed.range.0
        } else {
            ed.range.1
        };
        let period = self.extra[&s].x.abs();
        let mut starts = vec![0.];
        for b in self.mates(s) {
            let (lo, hi) = self.domain_of_strip(b);
            // Use the same physical endpoint agreement as common_charts.
            // In an inclined frame equal heights can project a few ulps
            // apart. Distinct ends were required to be over SAME apart.
            if (lo.y - y).max(y - hi.y) * line.dir.norm() <= FIT {
                starts.push(lo.x.rem_euclid(period));
            }
        }
        starts.sort_by(f64::total_cmp);
        starts.push(period);
        starts.windows(2).all(|w| w[1] - w[0] <= 1.)
    }

    // A contact may have two names: the two trims at a split rim, or
    // two generators of one cylinder crossing a cap at different times.
    // Compare only traces between the same corners on the same sheets.
    pub(super) fn merge_repeated_turns(&mut self) {
        let Motion::Turn { axis, .. } = *self.carve.motion else {
            return;
        };
        let Some(k) = axis.unit() else { return };
        let mut seen = HashMap::<_, Vec<usize>>::default();
        let mut keep = Vec::with_capacity(self.curves.len());
        for (i, cv) in self.curves.iter().enumerate() {
            let mut ends = cv.ends;
            ends.sort_unstable();
            let &[a, b] = cv.beside.as_slice() else {
                keep.push(true);
                continue;
            };
            let mut sides = [self.home(a), self.home(b)];
            sides.sort_unstable();
            if ends[0] == ends[1] || sides[0] == sides[1] {
                keep.push(true);
                continue;
            }
            let group = seen.entry((ends, sides)).or_default();
            let repeated = group.iter().any(|&j| {
                let other = &self.curves[j];
                match (cv.sys, other.sys) {
                    (Sys::Cross(a, b), Sys::Cross(c, d)) => {
                        // A plane parallel to the axis cuts a coaxial
                        // cylinder in straight generators. Matching ends
                        // select one generator and its finite interval.
                        let pair = |a, b| {
                            if self.edge_of(a).is_some() {
                                (a, b)
                            } else {
                                (b, a)
                            }
                        };
                        let (s, f) = pair(a, b);
                        let (t, g) = pair(c, d);
                        f == g
                            && s != t
                            && self.home(s) == self.home(t)
                            && matches!(self.sheets[f].map, SheetMap::Cap { .. })
                            && self.axial_segment(cv, k)
                            && self.axial_segment(other, k)
                    }
                    (Sys::On(s, Con::Rate(f)), Sys::On(t, Con::Rate(g))) if f == g && s != t => {
                        // Both arcs rotate around the motion axis.
                        // The separation of their starts is preserved
                        // by rotation; charge any extra travel as well.
                        let orbit = |c: &WallCurve| {
                            let points = c.ends.map(|i| self.corners[i].p);
                            let (arc, _, span) = self.orbit_arc(c.sys, &c.nodes, points)?;
                            let Curve::Circle(circle) = &arc else {
                                return None;
                            };
                            let sign = circle.frame.z.dot(k).signum();
                            if c.ends == ends {
                                Some((arc.eval(0.), span * sign, circle.radius))
                            } else {
                                Some((arc.eval(span), -span * sign, circle.radius))
                            }
                        };
                        let Some(((p, a, r), (q, b, u))) = orbit(cv).zip(orbit(other)) else {
                            return false;
                        };
                        p.dist(q) + (a - b).abs() * r.max(u) <= FIT
                    }
                    _ => false,
                }
            });
            keep.push(!repeated);
            if !repeated {
                group.push(i);
            }
        }
        let mut keep = keep.into_iter();
        self.curves.retain(|_| keep.next().unwrap());
    }

    // On a planar boundary the greatest radius occurs at a vertex.
    // Require a closed sequence of equally spaced outer generators,
    // allowing several disjoint intervals on one generator. Check the
    // ends of every interval: the transverse displacement is affine.
    pub(super) fn outer_strips(&self) -> Option<Outer> {
        let Motion::Turn {
            origin,
            axis,
            from,
            to,
        } = *self.carve.motion
        else {
            return None;
        };
        let k = axis.unit()?;
        let travel = (to - from).abs();
        if self.cycle.is_some()
            || travel >= std::f64::consts::PI
            || !self
                .edges
                .iter()
                .any(|e| !e.convex && e.faces.iter().any(|&f| self.faces[f].held))
            || self.faces.iter().any(|f| f.turn_plane == TurnPlane::Other)
        {
            return None;
        }
        let arm = |p: Point3| (p - origin).cross(k);
        let radius = self
            .verts
            .iter()
            .map(|v| arm(v.p).norm())
            .fold(0., f64::max);
        if radius <= SAME
            || self.carve.size * ROUNDED > FIT
            || self.verts.iter().any(|v| arm_rounding(v.p, origin) > FIT)
        {
            return None;
        }
        let mut strips = Vec::new();
        let mut starts = Vec::<Vec3>::new();
        for (i, e) in self.edges.iter().enumerate() {
            let Curve::Line(l) = &e.curve else {
                return None;
            };
            if l.dir.cross(k).norm() > ROUNDED * l.dir.norm() {
                if l.dir.dot(k).abs() > ROUNDED * l.dir.norm() {
                    return None;
                }
                continue;
            }
            let [a, b] = e.verts.map(|v| arm(self.verts[v].p));
            if a.dist(b) > FIT {
                return None;
            }
            if radius - a.norm() > FIT {
                continue;
            }
            if !e.convex || radius - b.norm() > FIT {
                return None;
            }
            let s = self.edge_sheet(i)?;
            strips.push(s);
            let sh = &self.sheets[s];
            let start = arm(sh.point(sh.lo)?);
            if !starts.iter().any(|p| p.dist(start) <= FIT) {
                starts.push(start)
            }
        }
        if strips.is_empty()
            || (starts.len() as f64 * travel - std::f64::consts::TAU).abs() * radius > FIT
        {
            return None;
        }
        // A cut across the middle can leave two intervals on one
        // ruling in an existing chart. Repartition only whole groups;
        // no strip outside the cycle may depend on a changed lift.
        for (s, chart) in self.charts.iter().enumerate() {
            if let Some((h, _, _)) = chart
                && strips.contains(&s) != strips.contains(h)
            {
                return None;
            }
        }
        // Verify one cycle, including both ends of split generators.
        // A mere count of longitudes would also admit two almost
        // coincident starts pointing to the same successor.
        let sense = (to - from).signum();
        let first = starts[0];
        let phase = |p: Vec3| {
            (sense * k.dot(first.cross(p)))
                .atan2(first.dot(p))
                .rem_euclid(std::f64::consts::TAU)
        };
        starts.sort_by(|&a, &b| phase(a).total_cmp(&phase(b)));
        for &s in &strips {
            let sh = &self.sheets[s];
            let start = arm(sh.point(sh.lo)?);
            let i = starts.iter().position(|p| p.dist(start) <= FIT)?;
            let next = starts[(i + 1) % starts.len()];
            if arm(sh.point(Vec2::new(sh.lo.x, sh.hi.y))?).dist(starts[i]) > FIT
                || arm(sh.point(Vec2::new(sh.hi.x, sh.lo.y))?).dist(next) > FIT
                || arm(sh.point(sh.hi)?).dist(next) > FIT
            {
                return None;
            }
        }
        Some(Outer { axis: k, strips })
    }

    // If distance along the departure is u and time advances into the
    // interval by lambda*u, the body derivative is w-lambda*v. Strict
    // inward derivatives give an open initial interval. On the held
    // plane this enters the face, or passes under a reentrant lip.
    pub(super) fn enters_rim(&self, sys: Sys, p: Point3, way: Vec3) -> bool {
        if self.outer.is_none() {
            return false;
        }
        let (h, t, cross) = match sys {
            Sys::On(s, Con::Tau(t)) if matches!(t, 0. | 1.) => {
                let Some(e) = self.edge_of(s) else {
                    return false;
                };
                let Some(f) = self.edges[e]
                    .faces
                    .into_iter()
                    .find(|&f| self.faces[f].held)
                else {
                    return false;
                };
                (f, 1. - t, false)
            }
            Sys::Cross(a, b) => {
                let (h, s) = if let Some(h) = self.held_face(a) {
                    (h, b)
                } else if let Some(h) = self.held_face(b) {
                    (h, a)
                } else {
                    return false;
                };
                let SheetMap::Cap { tau, .. } = self.sheets[s].map else {
                    return false;
                };
                if self.held_face(s).is_some() || !matches!(tau, 0. | 1.) {
                    return false;
                }
                (h, 1. - tau, true)
            }
            _ => return false,
        };
        if self.faces[h].turn_plane != TurnPlane::Transverse {
            return false;
        }
        let pose = self.carve.pose(t);
        let y = pose.inverse().point(p);
        let (fs, es) = self.parts(y, SAME);
        let common = match es.as_slice() {
            [e] if fs.len() == 2 => self.on_edge(*e, y),
            [a, b, c] if fs.len() == 3 => self.edges[*a].verts.iter().any(|i| {
                self.edges[*b].verts.contains(i)
                    && self.edges[*c].verts.contains(i)
                    && self.verts[*i].p.dist(y) <= FIT
                    && self.verts[*i].edges.len() == 3
            }),
            _ => false,
        };
        if !common || cross && !fs.contains(&h) {
            return false;
        }
        let mut reflex = false;
        for e in es {
            let edge = &self.edges[e];
            if edge.side.is_some() {
                return false;
            }
            if !edge.convex {
                if reflex || !edge.faces.contains(&h) {
                    return false;
                }
                reflex = true;
            }
        }
        if cross && !reflex {
            return false;
        }
        let v = self.carve.motion.body_twist(t).at(y) * (1. - 2. * t);
        let w = pose.inverse().vector(way);
        let mut low = 0_f64;
        let mut high = f64::INFINITY;
        for g in fs {
            let Surface::Plane(plane) = &self.faces[g].surface else {
                return false;
            };
            let n = self.normal(g, y);
            if (y - plane.frame.origin).dot(n).abs() > FIT {
                return false;
            }
            if g == h {
                continue;
            }
            let d = n.dot(w) + tol::TANGENT * w.norm();
            let r = n.dot(v) - tol::TANGENT * v.norm();
            if r > 0. {
                low = low.max(d / r)
            } else if r < 0. {
                high = high.min(d / r)
            } else if d >= 0. {
                return false;
            }
        }
        high > low
    }

    fn axial_support(&self, s: usize, k: Vec3) -> bool {
        match &self.sheets[s].map {
            SheetMap::Cap {
                surface: Surface::Plane(_),
                ..
            } => self
                .face_of(s)
                .is_some_and(|f| self.faces[f].turn_plane == TurnPlane::Axial),
            SheetMap::Edge {
                curve: Curve::Line(l),
            } => l.dir.cross(k).norm() <= ROUNDED * l.dir.norm(),
            _ => false,
        }
    }

    // Along an axial intersection the time and transverse coordinates
    // are constant. Only height limits can end the open generator.
    pub(super) fn axial_borders(&self, sys: Sys, way: Vec3, borders: &mut Vec<(usize, Con, f64)>) {
        let (Some(outer), Sys::Cross(a, b)) = (&self.outer, sys) else {
            return;
        };
        let k = outer.axis;
        if way.cross(k).norm() <= tol::ANGULAR
            && self.axial_support(a, k)
            && self.axial_support(b, k)
        {
            borders.retain(|&(_,c,_)|match c{
                Con::Tau(_)=>false,
                Con::Side(e)=>!matches!(&self.edges[e].curve,Curve::Line(l) if l.dir.cross(k).norm()<=ROUNDED*l.dir.norm()),
                _=>true,
            });
        }
    }

    // At a reentrant corner the cap can continue past its shared
    // edge with a ledge. The same or another ledge can reach it
    // from the other side of the perpendicular to the cap. Start
    // that crossing in the direction away from the shared edge.
    pub(super) fn reflected_ledge(
        &self,
        c: &Contact,
        e: usize,
        es: &[usize],
    ) -> Option<(Sys, Node, Vec3)> {
        let Motion::Turn {
            origin,
            axis,
            from,
            to,
        } = *self.carve.motion
        else {
            return None;
        };
        let edge = &self.edges[e];
        if !matches!(c.tau, 0. | 1.) || !edge.convex || !matches!(edge.curve, Curve::Line(_)) {
            return None;
        }
        let h = self.held_by(e)?;
        let g = self.other(e, h);
        if self.faces[h].turn_plane != TurnPlane::Transverse
            || self.faces[g].turn_plane != TurnPlane::Axial
            || !es
                .iter()
                .any(|&j| !self.edges[j].convex && self.edges[j].faces.contains(&h))
        {
            return None;
        }
        let k = axis.unit()?;
        let dir = k.cross(self.normal(g, c.y)).unit()?;
        let x = dir.dot(c.y - origin);
        let r = dir.cross(k).dot(c.y - origin);
        // The reflected point differs in azimuth by twice the
        // angle from the perpendicular. Check the finite trim and
        // the actual two placements before proposing the walk.
        if r <= SAME || x * (1. - 2. * c.tau) * (to - from) <= 0. {
            return None;
        }
        let t = c.tau + 2. * x.atan2(r) / (to - from);
        let y = c.y - dir * (2. * x);
        let pose = self.carve.pose(c.tau);
        let p = pose.point(c.y);
        if !(0. < t && t < 1.)
            || self.carve.pose(t).point(y).dist(p) > FIT
            || !self.faces[g].edges.iter().any(|&j| {
                self.held_by(j)
                    .is_some_and(|f| self.faces[f].home == self.faces[h].home)
                    && self.on_edge(j, y)
            })
        {
            return None;
        }
        let a = self.cap_sheet(h, 0.)?;
        let b = self.cap_sheet(g, c.tau)?;
        // Use the same sheet order as a crossing found from its
        // other end, so both walks claim the same slot.
        let sys = Sys::Cross(a.min(b), a.max(b));
        let mut q = [
            self.inverse(a, t, y, None)?,
            self.inverse(b, c.tau, c.y, None)?,
        ];
        if a > b {
            q.swap(0, 1);
        }
        let z = self.onto(sys, q, &[])?;
        let [u, v] = edge.verts.map(|i| self.verts[i].p);
        if z.p.dist(p) > FIT || u.dist(c.y).min(v.dist(c.y)) > FIT || u.dist(v) <= SAME {
            return None;
        }
        let (_, tangent) = self.tangent(sys, &z)?;
        let away = pose.vector(c.y - u.lerp(v, 0.5));
        Some((sys, z, tangent * tangent.dot(away).signum()))
    }

    // A transverse face cuts an axial strip on a circle. The strip's
    // time interval can extend past the last point the finite face
    // reaches. In the body frame let y be the generator and n the
    // outward normal of a supporting plane containing it. The open
    // arc from y to its reflection across n is outside that plane.
    // If the entire polygon is also strictly on the reflection side
    // of the ray through y, the opposite arc cannot reach it either
    // in less than half a turn. The reflected trim is then the first
    // possible contact, giving a time cut on the strip.
    pub(super) fn ledge_limit(&self, sys: Sys, z: &Node) -> Option<(usize, f64, f64, Contact)> {
        let Motion::Turn {
            origin,
            axis,
            from,
            to,
        } = *self.carve.motion
        else {
            return None;
        };
        let travel = to - from;
        let Sys::Cross(a, b) = sys else { return None };
        let (h, s, i) = if let Some(h) = self.held_face(a) {
            (h, b, 1)
        } else {
            (self.held_face(b)?, a, 0)
        };
        if travel == 0.
            || travel.abs() >= std::f64::consts::PI
            || self.faces[h].turn_plane != TurnPlane::Transverse
        {
            return None;
        }
        let edge = &self.edges[self.edge_of(s)?];
        let Curve::Line(l) = &edge.curve else {
            return None;
        };
        let k = axis.unit()?;
        let drift = l.dir.cross(k).norm();
        if drift > ROUNDED * l.dir.norm() || drift * (edge.range.1 - edge.range.0).abs() > FIT {
            return None;
        }
        let y = l.origin + l.dir * z.q[i].y;
        if arm_rounding(y, origin) > FIT {
            return None;
        }
        let ray = k.cross(y - origin).unit()?;
        for g in edge.faces {
            if self.faces[g].turn_plane != TurnPlane::Axial {
                continue;
            }
            let d = k.cross(self.normal(g, y)).unit()?;
            let n = d.cross(k);
            let x = d.dot(y - origin);
            let r = n.dot(y - origin);
            if r <= SAME || x.abs() <= SAME {
                continue;
            }
            let reflected = y - d * (2. * x);
            let same = |f: usize| self.faces[f].held && self.faces[f].home == self.faces[h].home;
            if !self.faces[g].edges.iter().any(|&j| {
                let trim = &self.edges[j];
                let t = trim.curve.project(reflected, trim.range.0, trim.range.1);
                self.held_by(j).is_some_and(same) && trim.curve.eval(t).dist(reflected) <= FIT
            }) {
                continue;
            }
            let fits = self
                .faces
                .iter()
                .enumerate()
                .filter(|(f, _)| same(*f))
                .all(|(_, f)| {
                    f.edges.iter().all(|&j| {
                        let e = &self.edges[j];
                        matches!(e.curve, Curve::Line(_))
                            && [e.range.0, e.range.1].into_iter().all(|t| {
                                let v = e.curve.eval(t);
                                (v - y).dot(n) <= arm_rounding(v, y).min(FIT)
                                    && (v - origin).dot(ray) * x.signum() < -SAME
                            })
                    })
                });
            if !fits {
                continue;
            }
            let delay = 2. * x.atan2(r) / travel;
            let tau = if delay > 0. { 1. } else { 0. };
            let at = tau - delay;
            if at > 0.
                && at < 1.
                && self
                    .carve
                    .pose(at)
                    .point(y)
                    .dist(self.carve.pose(tau).point(reflected))
                    <= FIT
            {
                return Some((i, at, -delay.signum(), Contact { tau, y: reflected }));
            }
        }
        None
    }

    // A plane-plane step is straight. It can either miss the finite
    // segment or follow its line without an isolated crossing.
    pub(super) fn misses_crossing(
        &self,
        sys: Sys,
        i: usize,
        e: usize,
        p: Point3,
        q: Point3,
    ) -> bool {
        let Sys::Cross(a, b) = sys else { return false };
        if ![a, b].into_iter().all(|s| {
            matches!(
                self.sheets[s].map,
                SheetMap::Cap {
                    surface: Surface::Plane(_),
                    ..
                }
            )
        }) {
            return false;
        }
        let SheetMap::Cap { tau, .. } = self.sheets[[a, b][i]].map else {
            return false;
        };
        let ed = &self.edges[e];
        let Curve::Line(l) = &ed.curve else {
            return false;
        };
        let Some(d) = l.dir.unit() else { return false };
        let pose = self.carve.pose(tau).inverse();
        if self.held_face([b, a][i]).is_some_and(|h| {
            self.held_by(e)
                .is_some_and(|f| self.faces[f].home == self.faces[h].home)
        }) && [p, q]
            .into_iter()
            .all(|p| (pose.point(p) - l.origin).cross(d).norm() <= FIT)
        {
            return true;
        }
        let [x, y] = [p, q].map(|p| (pose.point(p) - l.origin).dot(d));
        x.max(y) < ed.range.0 * l.dir.norm() - SAME || x.min(y) > ed.range.1 * l.dir.norm() + SAME
    }

    // A straight crossing can enter the stock exactly at a vertex
    // of the held polygon, without a regular third sheet to solve.
    pub(super) fn rim_vertex(&self, sys: Sys, good: Node, bad: Node) -> Option<(Node, Contact)> {
        self.outer.as_ref()?;
        let Sys::Cross(a, b) = sys else { return None };
        let h = self.held_face(a).or_else(|| self.held_face(b))?;
        if ![a, b].into_iter().all(|s| {
            matches!(
                self.sheets[s].map,
                SheetMap::Cap {
                    surface: Surface::Plane(_),
                    ..
                }
            )
        }) {
            return None;
        }
        let d = bad.p - good.p;
        let mut hit = None;
        for tau in [0., 1.] {
            for vertex in &self.verts {
                if !vertex
                    .edges
                    .iter()
                    .any(|&e| self.edges[e].faces.contains(&h))
                {
                    continue;
                }
                let p = self.carve.pose(tau).point(vertex.p);
                let u = (p - good.p).dot(d) / d.norm2();
                if !(0. ..=1.).contains(&u) || (good.p + d * u).dist(p) > FIT {
                    continue;
                }
                let q = std::array::from_fn(|i| good.q[i].lerp(bad.q[i], u));
                let w = self.onto(sys, q, &[])?;
                if w.p.dist(p) > FIT || hit.is_some() {
                    return None;
                }
                hit = Some((w, Contact { tau, y: vertex.p }))
            }
        }
        hit
    }

    // A finite time cut can land inside the opposite cap. If that
    // cap continues one incident plane, the other flank lies behind
    // it and the strip moves out across it. Check both endpoints and
    // exclude every trim from the open interval before using the cap.
    fn continues_in(&self, s: usize, end: f64, cap: usize, points: [Point3; 2], k: Vec3) -> bool {
        let Some(e) = self.edge_of(s) else {
            return false;
        };
        let ed = &self.edges[e];
        let SheetMap::Cap {
            tau,
            surface: Surface::Plane(plane),
            ..
        } = &self.sheets[cap].map
        else {
            return false;
        };
        let Some(f) = self.face_of(cap) else {
            return false;
        };
        if !ed.convex
            || !self.axial_support(s, k)
            || *tau != 1. - end
            || !self.axial_support(cap, k)
        {
            return false;
        }
        let pose = self.carve.pose(end);
        let other = self.carve.pose(*tau);
        let [a, b] = points.map(|p| other.inverse().point(p));
        let mid = (a + b) * 0.5;
        let n = other.vector(self.normal(f, mid));
        if !self.on_face(f, mid)
            || !points.iter().all(|&p| {
                let y = pose.inverse().point(p);
                let u = ed.curve.project(y, ed.range.0, ed.range.1);
                ed.curve.eval(u).dist(y) <= FIT
                    && (other.inverse().point(p) - plane.frame.origin)
                        .dot(plane.frame.z)
                        .abs()
                        <= FIT
            })
        {
            return false;
        }
        let z = (b - a).dot(k);
        for &j in &self.faces[f].edges {
            let edge = &self.edges[j];
            let [u, v] = [edge.range.0, edge.range.1].map(|t| edge.curve.eval(t));
            let [x, y] = [u, v].map(|p| (p - a).dot(k) * z.signum());
            if x.max(y) <= FIT || x.min(y) >= z.abs() - FIT {
                continue;
            }
            if (v - u).cross(k).norm() > FIT || (u - a).cross(k).norm() <= SAME {
                return false;
            }
        }
        let y = pose.inverse().point(other.point(mid));
        let v = pose.vector(self.carve.motion.body_twist(end).at(y)) * (1. - 2. * end);
        let ns = ed.faces.map(|g| pose.vector(self.normal(g, y)));
        ns.into_iter().any(|m| m.dist(n) <= tol::ANGULAR)
            && n.dot(v) > tol::TANGENT * v.norm()
            && ns.into_iter().any(|m| m.dot(v) < -tol::TANGENT * v.norm())
    }

    // Group only straight segments on axial supports. A strip has
    // constant radius and an axial plane cuts it in generators.
    fn axial_segment(&self, cv: &WallCurve, k: Vec3) -> bool {
        let [a, b] = cv.ends.map(|i| self.corners[i].p);
        if a.dist(b) <= SAME
            || (b - a).cross(k).norm() > FIT
            || !cv.nodes.iter().all(|z| (z.p - a).cross(k).norm() <= FIT)
        {
            return false;
        }
        match cv.sys {
            Sys::On(s, Con::Tau(0. | 1.)) => self.axial_support(s, k),
            Sys::Cross(i, j) => self.axial_support(i, k) && self.axial_support(j, k),
            _ => false,
        }
    }

    // Two tips on the same cylinder may reach the cap at different
    // times. One ends there, while the other crosses in the interior
    // of its strip. The latter trace already has both parameter lifts.
    // Check the finite end of its mate at both heights: the difference
    // along the common generator is affine between them.
    fn crosses_mate(
        &self,
        cv: &WallCurve,
        side: usize,
        s: usize,
        cap: usize,
        points: [Point3; 2],
        k: Vec3,
    ) -> bool {
        let SheetMap::Cap { tau, .. } = self.sheets[cap].map else {
            return false;
        };
        if self.edge_of(s).is_none() || !matches!(tau, 0. | 1.) {
            return false;
        }
        self.mates(s).any(|m| {
            if !self.continues_in(m, 1. - tau, cap, points, k) {
                return false;
            }
            let sh = &self.sheets[m];
            let (shift, scale) = self.charts[m].map_or((0., 1.), |(_, d, r)| (d.y, r));
            [&cv.nodes[0], &cv.nodes[cv.nodes.len() - 1]]
                .into_iter()
                .all(|z| {
                    let q = z.q[side];
                    let y = ((self.in_home(s, q).y - shift) / scale).clamp(sh.lo.y, sh.hi.y);
                    q.x > 0.
                        && q.x < 1.
                        && sh
                            .point(Vec2::new(1. - tau, y))
                            .is_some_and(|p| p.dist(z.p) <= FIT)
                })
        })
    }

    pub(super) fn join_outer_strips(&mut self) -> Result<()> {
        let Some(Outer { axis: k, strips }) = self.outer.take() else {
            return Ok(());
        };
        // Tracing used the finite intervals. Choose the periodic
        // chart afresh, with a generator spanning every member.
        for &s in &strips {
            self.charts[s] = None;
            self.members.remove(&s);
        }
        self.common_charts(Some(&strips));
        let home = self.home(strips[0]);
        if !strips.iter().all(|&s| self.home(s) == home) {
            return Err(unsupported("outer strips lack a common finite generator"));
        }
        let mut groups = HashMap::<[usize; 2], Vec<usize>>::default();
        for (i, cv) in self.curves.iter().enumerate() {
            if self.axial_segment(cv, k) {
                let mut ends = cv.ends;
                ends.sort_unstable();
                groups.entry(ends).or_default().push(i);
            }
        }
        let mut remove = vec![false; self.curves.len()];
        for (ends, ids) in groups {
            self.run.poll()?;
            let points = ends.map(|i| self.corners[i].p);
            // Both ends of the segment must be on one finite
            // generator at each time. The interval between them
            // then has the outer cylinder on both sides of the cut.
            let covered = |t| {
                strips.iter().any(|&s| {
                    let Some(e) = self.edge_of(s) else {
                        return false;
                    };
                    let ed = &self.edges[e];
                    points.into_iter().all(|p| {
                        let y = self.carve.pose(t).inverse().point(p);
                        let u = ed.curve.project(y, ed.range.0, ed.range.1);
                        ed.curve.eval(u).dist(y) <= FIT
                    })
                })
            };
            match (covered(0.), covered(1.)) {
                (true, true) => {
                    for i in ids {
                        remove[i] = true
                    }
                    continue;
                }
                (true, false) | (false, true) => continue,
                _ => {}
            }
            let mut pair = None;
            for &i in &ids {
                let Sys::On(s, Con::Tau(t)) = self.curves[i].sys else {
                    continue;
                };
                for &j in &ids {
                    let Sys::Cross(a, b) = self.curves[j].sys else {
                        continue;
                    };
                    for cap in [a, b] {
                        if self.continues_in(s, t, cap, points, k) {
                            if pair.is_some_and(|old| old != (i, s, cap)) {
                                return Err(unsupported("ambiguous axial cap continuation"));
                            }
                            pair = Some((i, s, cap));
                        }
                    }
                }
            }
            if pair.is_none() {
                for &i in &ids {
                    let cv = &self.curves[i];
                    let Sys::Cross(a, b) = cv.sys else { continue };
                    for (side, (s, cap)) in [(a, b), (b, a)].into_iter().enumerate() {
                        if self.crosses_mate(cv, side, s, cap, points, k) {
                            if pair.is_some_and(|(_, g, f)| (g, f) != (s, cap)) {
                                return Err(unsupported("ambiguous shared axial crossing"));
                            }
                            pair = Some((i, s, cap));
                        }
                    }
                }
            }
            let Some((cut, s, cap)) = pair else { continue };
            // The same crossing may have been followed from either
            // end. Keep its two original parameter lifts if available.
            let traced = ids.iter().copied().find(|&i| {
                matches!(self.curves[i].sys,
                Sys::Cross(a,b) if [a,b].contains(&s)&&[a,b].contains(&cap))
            });
            let keep = if matches!(self.curves[cut].sys, Sys::Cross(..)) {
                cut
            } else {
                traced.unwrap_or(cut)
            };
            for i in ids {
                remove[i] = i != keep
            }
            let cv = &mut self.curves[keep];
            if let Sys::Cross(a, b) = cv.sys {
                cv.beside = vec![a, b];
            } else {
                let SheetMap::Cap { tau, surface, .. } = &self.sheets[cap].map else {
                    unreachable!()
                };
                cv.sys = Sys::Cross(cap, s);
                cv.beside = vec![cap, s];
                for z in &mut cv.nodes {
                    z.q = [
                        surface.project(self.carve.pose(*tau).inverse().point(z.p)),
                        z.q[0],
                    ];
                }
            }
        }
        let mut skip = remove.into_iter();
        self.curves.retain(|_| !skip.next().unwrap());
        Ok(())
    }
}
