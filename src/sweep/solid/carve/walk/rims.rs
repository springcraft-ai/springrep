//! Ownership and intersections of circular rims under a turn.

use super::*;
use crate::sweep::{Motion, solid::grazing::FIT};

struct End {
    cap: usize,
    sheet: usize,
    center: Point3,
    arm: f64,
}

impl Net<'_> {
    // Intersect a circle with the plane through o normal to the unit
    // vector n. The projected height is x cos u + y sin u - z.
    pub(in super::super) fn section_angles(
        c: &crate::geom::Circle,
        o: Point3,
        n: Vec3,
        margin: f64,
    ) -> Option<[f64; 2]> {
        let x = c.frame.x.dot(n) * c.radius;
        let y = c.frame.y.dot(n) * c.radius;
        let z = (o - c.frame.origin).dot(n);
        let r = x.hypot(y);
        if r <= z.abs() + margin {
            return None;
        }
        let angle = (z / r).acos();
        let base = y.atan2(x);
        Some([base - angle, base + angle])
    }

    // A notch can lie mostly on the hidden hemisphere. Its mean
    // direction then puts the opposite pole on the exposed cap.
    // Propose a pole from just the arcs on the exposed side, weighting
    // their midpoints by length. The caller checks face membership.
    pub(super) fn clipped_pole(&self, f: usize, o: Point3, w: Vec3) -> Option<Vec3> {
        let mut sum = Vec3::ZERO;
        for &e in &self.faces[f].edges {
            let ed = &self.edges[e];
            let Curve::Circle(c) = &ed.curve else {
                return None;
            };
            let (a, b) = ed.range;
            let mut cuts = vec![a, b];
            if let Some(angles) = Self::section_angles(c, o, w, 0.) {
                for angle in angles {
                    let t = a + (angle - a).rem_euclid(std::f64::consts::TAU);
                    if a < t && t < b {
                        cuts.push(t);
                    }
                }
            }
            cuts.sort_by(f64::total_cmp);
            for pair in cuts.windows(2) {
                let v = ed.curve.eval((pair[0] + pair[1]) * 0.5) - o;
                if v.dot(w) > 0. {
                    sum += v * ((pair[1] - pair[0]) * c.radius);
                }
            }
        }
        sum.unit()
    }

    // Radius is invariant under the turn. A complete cylindrical
    // wall lies in the convex hull of its end circles. Bound all
    // such walls by one coaxial cylinder and require every straight
    // trim to stay outside it. Only held planes can span both sets.
    pub(super) fn inner_rims(&self) -> Option<(Point3, Vec3, f64)> {
        let Motion::Turn { origin, axis, .. } = *self.carve.motion else {
            return None;
        };
        let k = axis.unit()?;
        let mut radius = 0_f64;
        for e in &self.edges {
            match &e.curve {
                Curve::Line(_) if !e.closed => {}
                Curve::Circle(c) if e.closed && c.frame.z.cross(k).norm() <= tol::ANGULAR => {
                    radius = radius.max((c.frame.origin - origin).cross(k).norm() + c.radius);
                }
                _ => return None,
            }
        }
        if radius == 0. {
            return None;
        }
        radius += SAME;
        for f in &self.faces {
            match &f.surface {
                Surface::Plane(_) if f.held => {}
                Surface::Plane(plane) => {
                    let n = plane.frame.z;
                    let radial = (n - k * n.dot(k)).unit()?;
                    let side = (plane.frame.origin - origin).dot(n).signum();
                    for &i in &f.edges {
                        let edge = &self.edges[i];
                        if edge.closed
                            || edge.verts.iter().any(|&v| {
                                (self.verts[v].p - origin).dot(radial) * side <= radius + SAME
                            })
                        {
                            return None;
                        }
                    }
                }
                Surface::Cylinder(c)
                    if f.out < 0.
                        && f.edges.len() == 2
                        && c.frame.z.cross(k).norm() <= tol::ANGULAR
                        && f.edges.iter().all(|&i| self.edges[i].closed) => {}
                _ => return None,
            }
        }
        for edge in self.edges.iter().filter(|e| !e.closed) {
            let [a, b] = edge.verts.map(|v| (self.verts[v].p - origin).cross(k));
            let d = b - a;
            let t = if d.norm2() == 0. {
                0.
            } else {
                (-a.dot(d) / d.norm2()).clamp(0., 1.)
            };
            if (a + d * t).norm() <= radius + SAME {
                return None;
            }
        }
        Some((origin, k, radius))
    }

    // The two end positions of a bore rim can enclose a lens too
    // narrow for the chart transversals. Its corners lie on the
    // perpendicular bisector of the two centers. Verify each lift
    // on the finite trim before offering it to the tracer.
    pub(super) fn bore_crossings(&mut self, todo: &mut Vec<usize>) -> Result<()> {
        let Motion::Turn { axis, from, to, .. } = *self.carve.motion else {
            return Ok(());
        };
        if (to - from).abs() >= std::f64::consts::PI {
            return Ok(());
        }
        let Some(k) = axis.unit() else { return Ok(()) };
        let (a, b) = (self.carve.pose(0.), self.carve.pose(1.));
        for e in 0..self.edges.len() {
            let ed = &self.edges[e];
            let Curve::Circle(c) = &ed.curve else {
                continue;
            };
            if !ed.closed
                || c.frame.z.cross(k).norm() > tol::ANGULAR
                || !ed.faces.iter().any(|&g| {
                    self.faces[g].out < 0. && matches!(self.faces[g].surface, Surface::Cylinder(_))
                })
            {
                continue;
            }
            let (u, v) = (a.point(c.frame.origin), b.point(c.frame.origin));
            let d = u.dist(v) * 0.5;
            if d <= tol::LINEAR || d >= c.radius - tol::LINEAR {
                continue;
            }
            let Some(side) = k.cross(v - u).unit() else {
                continue;
            };
            let w = side * ((c.radius - d) * (c.radius + d)).sqrt();
            let mid = u + (v - u) * 0.5;
            for p in [mid + w, mid - w] {
                let y = a.inverse().point(p);
                let x = b.inverse().point(p);
                let edge = &self.edges[e];
                let on = |q| {
                    let t = edge.curve.project(q, edge.range.0, edge.range.1);
                    edge.curve.eval(t).dist(q) <= FIT
                };
                if on(y) && on(x) && self.event_exposed(p, y)? {
                    self.corner(
                        p,
                        vec![Contact { tau: 0., y }, Contact { tau: 1., y: x }],
                        todo,
                    );
                }
            }
        }
        Ok(())
    }

    pub(super) fn ring_diameter(&self) -> Option<(Point3, Vec3, f64, f64)> {
        let [f] = &self.faces[..] else { return None };
        let Surface::Torus(r) = &f.surface else {
            return None;
        };
        if f.out <= 0. || !f.edges.is_empty() {
            return None;
        }
        let k = diameter_turn(r, self.carve.motion)?;
        Some((r.frame.origin, k, r.major + r.minor, r.major - r.minor))
    }

    // At a pole the projected longitude is arbitrary and can
    // miss the trim. A collapsed edge records the pole directly,
    // even though it is omitted from the net's feature edges.
    pub(super) fn on_sphere(&self, body: &Brep, f: usize, q: Point3) -> bool {
        self.on_face(f, q)
            || body.face(self.faces[f].id).loops.iter().any(|&lp| {
                body.lp(lp).coedges.iter().any(|&co| {
                    let e = body.edge(body.coedge(co).edge);
                    e.curve.is_none() && body.vertex(e.start).point.dist(q) <= tol::LINEAR
                })
            })
    }

    // A cut in a held sphere leaves a latitude arc on the plane
    // of the cut. Require the rest of that latitude to be inside
    // the sphere face. The part still cut away after the turn is
    // then the intersection of the successive arcs.
    pub(super) fn latitude_charts(&mut self, body: &Brep) -> Result<()> {
        let Motion::Turn {
            origin,
            axis,
            from,
            to,
        } = *self.carve.motion
        else {
            return Ok(());
        };
        let Some(k) = axis.unit() else { return Ok(()) };
        let lost = || unsupported("unresolved extent of a held spherical rim");
        for own in &self.slid {
            let e = own[0];
            let ed = &self.edges[e];
            let Some(f) = ed
                .faces
                .into_iter()
                .find(|&f| matches!(self.faces[f].surface, Surface::Sphere(_)))
            else {
                continue;
            };
            if self.whole_caps {
                continue;
            }
            let Surface::Sphere(ball) = &self.faces[f].surface else {
                continue;
            };
            let Curve::Circle(c) = &ed.curve else {
                return Err(lost());
            };
            let o = ball.frame.origin;
            let travel = to - from;
            let width = ed.range.1 - ed.range.0;
            if own.len() != 1
                || ed.closed
                || self.faces[f].flow.is_some()
                || self.faces[f].out < 0.
                || width + travel.abs() >= std::f64::consts::TAU
                || (width - travel.abs()) * c.radius <= tol::LINEAR
                || 2. * (o - origin).cross(k).norm() > FIT
            {
                return Err(lost());
            }
            // Between successive extrema a circular trim's height
            // is monotone. Only the shared endpoints may reach the
            // latitude. Reject an unresolved tangent or another cut.
            for &j in &self.faces[f].edges {
                if j == e {
                    continue;
                }
                let other = &self.edges[j];
                if !matches!(other.curve, Curve::Circle(_)) {
                    return Err(lost());
                }
                let (a, b) = other.range;
                let height = |u| (other.curve.eval(u) - c.frame.origin).dot(k);
                let sign = height((a + b) * 0.5).signum();
                for (v, t) in other.verts.into_iter().zip([a, b]) {
                    if ed.verts.contains(&v) {
                        let inward = other.curve.d1(t).1 * if t == a { 1. } else { -1. };
                        if height(t).abs() > FIT
                            || inward.dot(k) * sign <= tol::ANGULAR * inward.norm()
                        {
                            return Err(lost());
                        }
                    } else if height(t) * sign <= tol::LINEAR {
                        return Err(lost());
                    }
                }
                if other
                    .curve
                    .extremes(k, a, b)
                    .into_iter()
                    .any(|t| height(t) * sign <= tol::LINEAR)
                {
                    return Err(lost());
                }
            }
            let mid = ed.curve.eval((ed.range.0 + ed.range.1) * 0.5);
            if !self.on_face(f, c.frame.origin * 2. - mid)
                || !self.on_sphere(body, f, o + k * ball.radius)
                || !self.on_sphere(body, f, o - k * ball.radius)
            {
                return Err(lost());
            }
            // Place the chart seam opposite the middle of the
            // swept interval so neither end needs a period shift.
            let middle = self
                .carve
                .pose(0.)
                .inverse()
                .point(self.carve.pose(0.5).point(mid));
            let frame = Frame::new(o, k, o - middle)?;
            let s = self.cap_sheet(f, 0.).ok_or_else(lost)?;
            let SheetMap::Cap {
                surface: Surface::Sphere(b),
                ..
            } = &mut Arc::make_mut(&mut self.sheets)[s].map
            else {
                return Err(lost());
            };
            b.frame = frame;
            self.faces[f].flow = Some(slid::Flow {
                along_u: true,
                ahead: travel,
            });
        }
        Ok(())
    }

    // Require two complete end discs. A hole or a cut in the side
    // can expose a part of the shorter arm through the longer one.
    fn opposite_rims(&self, g: usize) -> Option<[End; 2]> {
        let Motion::Turn { origin, axis, .. } = *self.carve.motion else {
            return None;
        };
        let Surface::Cylinder(c) = &self.faces[g].surface else {
            return None;
        };
        let [a, b] = self.faces[g].edges[..] else {
            return None;
        };
        let k = axis.unit()?;
        let n = c.frame.z;
        if k.dot(n).abs() > ROUNDED {
            return None;
        }
        let rim = |e: usize| {
            let edge = &self.edges[e];
            let Curve::Circle(r) = &edge.curve else {
                return None;
            };
            let sheet = self.edge_sheet(e)?;
            let (cap, wall) = self.zone_border(sheet)?;
            let center = r.frame.origin;
            let radial = center - origin - k * k.dot(center - origin);
            let arm = radial.dot(n);
            (wall == g
                && edge.closed
                && self.faces[cap].edges.as_slice() == [e]
                && r.radius == c.radius
                && arm * self.normal(cap, center).dot(n) > tol::LINEAR
                && (center - c.frame.origin).cross(n).norm() <= FIT
                && (radial - n * arm).norm() + c.radius * k.dot(n).abs() <= FIT)
                .then_some(End {
                    cap,
                    sheet,
                    center,
                    arm,
                })
        };
        let (a, b) = (rim(a)?, rim(b)?);
        (a.arm * b.arm < 0.).then_some([a, b])
    }

    // A half turn exchanges the two end planes. The displacement
    // of a disc is bounded by that of its centre plus the chord
    // of its normal times its radius. The side interpolates the rims.
    pub(super) fn returning_rims(&self) -> Option<Vec<usize>> {
        let Motion::Turn { from, to, .. } = *self.carve.motion else {
            return None;
        };
        if (to - from).abs() != std::f64::consts::PI {
            return None;
        }
        self.exchanged_rims(1.)
    }

    pub(in super::super) fn exchanged_rims(&self, tau: f64) -> Option<Vec<usize>> {
        if self.edges.is_empty() {
            return None;
        }
        let mut map = vec![usize::MAX; self.faces.len()];
        for (g, face) in self.faces.iter().enumerate() {
            let Surface::Cylinder(c) = &face.surface else {
                continue;
            };
            let [a, b] = self.opposite_rims(g)?;
            let (u, v) = (a.center, b.center);
            let (start, end) = (self.carve.pose(0.), self.carve.pose(tau));
            let chord = start.vector(c.frame.z).dist(-end.vector(c.frame.z));
            if start
                .point(u)
                .dist(end.point(v))
                .max(start.point(v).dist(end.point(u)))
                + c.radius * chord
                > FIT
            {
                return None;
            }
            map[a.cap] = b.cap;
            map[b.cap] = a.cap;
            map[g] = g;
        }
        map.iter().all(|&s| s != usize::MAX).then_some(map)
    }

    // A folded ruling needs no partition when the tracer can
    // resolve both arms on one chart, either over a complete
    // turn or with the exposed gap between opposite rim arcs.
    pub(in super::super) fn owns_fold(&self, face: FaceId) -> bool {
        self.faces.iter().enumerate().any(|(g, f)| {
            f.id == face
                && (self.ruling_fold(g).is_some()
                    || self.opposite_rims(g).is_some_and(|[a, _]| {
                        self.full_cycle() || self.paired_zone(a.sheet).is_some()
                    }))
        })
    }

    // Opposite equal arms trace one sphere. At a fixed height the
    // two points of either rim are separated by 2 atan(w / arm),
    // where w is the half chord at that height. Require their own
    // arcs to overlap. Across the remaining gap to the opposite
    // arm they meet at w = arm tan((pi - travel) / 2).
    pub(in super::super) fn paired_zone(
        &self,
        s: usize,
    ) -> Option<([usize; 2], usize, RimLift, f64)> {
        use std::f64::consts::PI;
        if self.faces.len() != 3 || self.edge_of(s).is_none() {
            return None;
        }
        let zone = self.partial_zone(s)?;
        if zone.travel >= PI || zone.travel <= 2. * zone.radius.atan2(zone.distance) {
            return None;
        }
        let d = zone.distance * ((PI - zone.travel) * 0.5).tan();
        if d <= tol::LINEAR || zone.radius - d <= tol::LINEAR {
            return None;
        }
        let (_, g) = self.zone_border(s)?;
        let [a, b] = self.opposite_rims(g)?;
        self.exchanged_rims(PI / zone.travel)?;
        Some(([a.sheet, b.sheet], g, zone, d))
    }

    // Coincident rim spheres have no transverse crossing. The
    // cylinder at either time limit reaches the sphere only at its
    // own two rims, already traced as time cuts.
    pub(super) fn shared_zone_crossing(&self, sys: Sys) -> bool {
        let Sys::Cross(a, b) = sys else { return false };
        [(a, b), (b, a)].into_iter().any(|(s, t)| {
            self.paired_zone(s).is_some_and(|(pair, g, _, _)| {
                pair.contains(&t)
                    || (self.face_of(t) == Some(g)
                        && matches!(self.sheets[t].map, SheetMap::Cap { .. }))
            })
        })
    }

    // After splitting at the cap crossings only the portions
    // between the chords are inside the opposite spherical strip.
    // Bound the whole arc in a single angular interval.
    pub(super) fn covered_zone_cut(&self, cv: &WallCurve) -> bool {
        use std::f64::consts::PI;
        let Sys::On(s, Con::Tau(_)) = cv.sys else {
            return false;
        };
        let Some((_, _, zone, d)) = self.paired_zone(s) else {
            return false;
        };
        let Some((_, mid)) = self.middle(cv.sys, &cv.nodes) else {
            return false;
        };
        let center = zone.base + PI * ((mid.q[0].y - zone.base) / PI).round();
        let width = (d / zone.radius).acos();
        cv.nodes
            .iter()
            .all(|n| ((n.q[0].y - center).abs() - width) * zone.radius <= FIT)
    }

    // At each height along the axis, a complete turn of either
    // arm fills a disk. Its squared radius is arm² + r² − height².
    // Only the longer arm owns the outer sphere and the radial
    // seams on the two end disks. Break ties by source order.
    fn inner_rim(&self, g: usize) -> Option<End> {
        let [a, b] = self.opposite_rims(g)?;
        Some(if a.arm.abs() < b.arm.abs() { a } else { b })
    }

    // The time cut on the inner rim touches the end disks at
    // its poles but never bounds an exposed spherical patch.
    // Decide this before trying to walk away from either pole.
    pub(super) fn inner_time_cut(&self, sys: Sys) -> bool {
        let Sys::On(s, Con::Tau(_)) = sys else {
            return false;
        };
        self.full_cycle()
            && self.edge_of(s).is_some()
            && self
                .zone_border(s)
                .and_then(|(_, g)| self.inner_rim(g))
                .is_some_and(|inner| inner.sheet == s)
    }

    pub(super) fn overlapping_rims(&mut self) {
        if !self.full_cycle() {
            return;
        }
        for g in 0..self.faces.len() {
            let Some(inner) = self.inner_rim(g) else {
                continue;
            };
            let mut kept = Vec::new();
            for cv in std::mem::take(&mut self.curves) {
                if cv.beside.contains(&inner.sheet) {
                    continue;
                }
                // On a ruling at fixed time the axial coordinate is
                // affine. Its extrema are at the two trim endpoints.
                if let Sys::On(s, Con::Tau(0.)) = cv.sys
                    && cv.beside == [s, s]
                    && self.face_of(s) == Some(g)
                    && self.factor(s) == Some(true)
                    && let Surface::Cylinder(c) = &self.faces[g].surface
                    && let Motion::Turn { origin, axis, .. } = *self.carve.motion
                    && let Some(k) = axis.unit()
                    && cv.ends.iter().all(|&i| {
                        let d = self.carve.pose(0.).inverse().point(self.corners[i].p) - origin;
                        (d - k * d.dot(k)).dot(c.frame.z) * inner.arm.signum() >= -FIT
                    })
                {
                    continue;
                }
                kept.push(cv);
            }
            self.curves = kept;
        }
    }
}
