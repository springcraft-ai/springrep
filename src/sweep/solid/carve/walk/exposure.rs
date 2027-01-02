//! Bound the depth of a contact at other instants of the motion.

use super::*;

impl Net<'_> {
    // At a point on the axis a plane through it can touch the
    // point throughout the turn. Until the first other support,
    // the body fills one half of a ball about the point. Two
    // placements pi apart fill complementary halves. Bound the
    // offset and tilt over the entire ball before using this depth.
    pub(in super::super) fn axis_depth(&self, p: Point3, radius: f64) -> Option<f64> {
        use crate::sweep::solid::{Motion, grazing::FIT};
        let Motion::Turn {
            origin,
            axis,
            from,
            to,
        } = *self.carve.motion
        else {
            return None;
        };
        if (to - from).abs() < std::f64::consts::PI {
            return None;
        }
        let k = axis.unit()?;
        let center = origin + k * (p - origin).dot(k);
        let off = p.dist(center);
        if off > tol::LINEAR {
            return None;
        }
        let mut plane = None;
        let mut room = radius;
        for (i, face) in self.faces.iter().enumerate() {
            let gap = match &face.surface {
                Surface::Plane(f) => {
                    let n = f.frame.z;
                    let h = (center - f.frame.origin).dot(n);
                    let scale = center.norm() + origin.norm() + f.frame.origin.norm();
                    if h.abs() <= FIT.min(ROUNDED * scale)
                        && face.turn_plane == TurnPlane::Axial
                        && self.on_face(i, center)
                    {
                        if plane.is_some() {
                            return None;
                        }
                        plane = Some((h.abs(), n.dot(k).abs()));
                        continue;
                    }
                    h.abs()
                }
                Surface::Cylinder(c) => {
                    ((center - c.frame.origin).cross(c.frame.z).norm() - c.radius).abs()
                }
                Surface::Sphere(b) => (center.dist(b.frame.origin) - b.radius).abs(),
                _ => return None,
            };
            room = room.min(gap);
        }
        let (height, tilt) = plane?;
        let depth = room - off - tol::LINEAR;
        (depth > SAME && height + room * tilt <= FIT).then_some(depth)
    }

    // Opposite rotations translate every point along congruent arcs.
    // A nonconstant plane offset returning to its initial value in
    // less than one turn attains that value only at the two ends.
    // Trace both finite caps, then give them a common chart.
    pub(super) fn merge_coplanar_caps(&mut self) {
        use crate::sweep::solid::{Motion, grazing::FIT};
        let Motion::Then(a, b) = self.carve.motion else {
            return;
        };
        let turn = |m: &Motion| match *m {
            Motion::Turn { axis, from, to, .. } => Some((axis, from, to)),
            _ => None,
        };
        let Some(((k, u, v), (l, x, y))) = turn(a).zip(turn(b)) else {
            return;
        };
        if k != l || u != -x || v != -y || (v - u).abs() >= std::f64::consts::TAU {
            return;
        }
        let back = self.carve.pose(0.).inverse();
        let shift = |t| back.point(self.carve.pose(t).point(Vec3::ZERO));
        let d = shift(1.);
        for (f, face) in self.faces.iter().enumerate() {
            let Surface::Plane(p) = &face.surface else {
                continue;
            };
            let frame = &p.frame;
            if face.held
                || frame.z.dot(d) != 0.
                || frame.z.dot(shift(0.5)) * face.out >= -tol::LINEAR
                || !face
                    .edges
                    .iter()
                    .all(|&e| matches!(self.edges[e].curve, Curve::Line(_)))
            {
                continue;
            }
            let Some((a, b)) = self.cap_sheet(f, 0.).zip(self.cap_sheet(f, 1.)) else {
                continue;
            };
            if self.charts[a].is_some() || self.charts[b].is_some() {
                continue;
            }
            self.charts[b] = Some((a, Vec2::new(d.dot(frame.x), d.dot(frame.y)), 1.));
            let mut seen = std::collections::BTreeSet::new();
            let mut kept = Vec::new();
            for c in std::mem::take(&mut self.curves) {
                // A crossing of the cap with a strip from one of
                // its own straight trims also has constant time,
                // by the same offset argument.
                let strip = match c.sys {
                    Sys::On(s, Con::Tau(0. | 1.)) => Some(s),
                    Sys::Cross(s, t) if s == a || s == b => Some(t),
                    Sys::Cross(s, t) if t == a || t == b => Some(s),
                    _ => None,
                };
                if (c.beside.contains(&a) || c.beside.contains(&b))
                    && strip
                        .and_then(|s| self.edge_of(s))
                        .is_some_and(|e| face.edges.contains(&e))
                    && c.ends[0] != c.ends[1]
                {
                    let mut sides: Vec<_> = c.beside.iter().map(|&s| self.home(s)).collect();
                    sides.sort_unstable();
                    let mut ends = c.ends;
                    ends.sort_unstable();
                    if !seen.insert((sides, ends)) {
                        continue;
                    }
                    // The open segment cannot leave the midpoint's
                    // region if it stays on one side of every trim
                    // line. Allow either end to meet such a line.
                    if [0., 1.].into_iter().any(|t| {
                        let pose = self.carve.pose(t).inverse();
                        let [p, q] = c.ends.map(|i| pose.point(self.corners[i].p));
                        let mid = p.lerp(q, 0.5);
                        self.on_face(f, mid)
                            && face.edges.iter().all(|&e| {
                                let ed = &self.edges[e];
                                let (o, dir) = ed.curve.d1(ed.range.0);
                                let Some(n) = dir.cross(frame.z).unit() else {
                                    return false;
                                };
                                let h = (mid - o).dot(n);
                                h.abs() > tol::LINEAR
                                    && [p, q]
                                        .into_iter()
                                        .all(|r| (r - o).dot(n) * h.signum() >= -FIT)
                            })
                    }) {
                        continue;
                    }
                }
                kept.push(c);
            }
            self.curves = kept;
        }
    }

    // Pull a point of the end cap back through the turn. In the
    // transverse plane its coordinates start at x<0, z>0 and obey
    // dx/da=z, dz/da=-x. In less than pi the point can enter x>0
    // only once. There its least z is at the opposite end. If even
    // that is above the held polygon, the point cannot reach it.
    pub(super) fn beyond_cap(&self, c: &WallCurve) -> bool {
        use crate::sweep::solid::grazing::FIT;
        let Sys::Cross(a, b) = c.sys else {
            return false;
        };
        let (h, s) = if let Some(h) = self.held_face(a) {
            (h, b)
        } else if let Some(h) = self.held_face(b) {
            (h, a)
        } else {
            return false;
        };
        let SheetMap::Cap {
            surface: Surface::Plane(p),
            tau,
            ..
        } = &self.sheets[s].map
        else {
            return false;
        };
        let crate::sweep::Motion::Turn {
            origin,
            axis,
            from,
            to,
        } = *self.carve.motion
        else {
            return false;
        };
        let Some(k) = axis.unit() else { return false };
        let travel = (to - from).abs();
        if !matches!(*tau, 0. | 1.)
            || self.held_face(s).is_some()
            || travel >= std::f64::consts::PI
            || self.faces[h].turn_plane != TurnPlane::Transverse
        {
            return false;
        }
        let Some(tangent) = k.cross(p.frame.z).unit() else {
            return false;
        };
        let z = tangent.cross(k) * (p.frame.origin - origin).dot(p.frame.z).signum();
        let x = k.cross(z) * ((to - from).signum() * (2. * tau - 1.));
        let end = self.carve.pose(*tau).inverse();
        let other = self.carve.pose(1. - tau).inverse();
        // Both endpoint tests are affine along the intersection
        // line. Inset each end by FIT so a genuine endpoint contact
        // is allowed without discarding a resolved interval.
        let [a, b] = c.ends.map(|i| self.corners[i].p);
        let length = a.dist(b);
        if length <= 2. * FIT {
            return false;
        }
        // Separate each finite polygon independently. A face on one
        // side of a gap may be too near the axis, while the other
        // lies beyond the angular reach of this segment. Over less
        // than pi a ray stays in a half-plane through the axis if
        // both end rays are strictly in it. The segment is straight,
        // so testing its two ends suffices at each pose.
        let arm = |q: Point3| (q - origin).cross(k);
        let ends = [a.lerp(b, FIT / length), b.lerp(a, FIT / length)];
        let [u, v] = ends.map(arm);
        let delta = v - u;
        let round = ROUNDED * (a.norm() + b.norm() + origin.norm() + self.carve.size);
        // A supporting direction gives a lower bound even if the
        // projection onto this short segment is poorly conditioned.
        let Some(n) = (u + delta * (-u.dot(delta) / delta.norm2()).clamp(0., 1.)).unit() else {
            return false;
        };
        let radius = n.dot(u).min(n.dot(v));
        // Try separators halfway through each endpoint allowance.
        let poses = |q: Point3| [end.point(q), other.point(q)];
        let cuts: Vec<_> = [a, b]
            .into_iter()
            .zip(ends)
            .flat_map(|(p, q)| poses(p.lerp(q, 0.5)))
            .filter_map(|p| arm(p).unit())
            .flat_map(|n| [n, -n])
            .filter(|&n| {
                ends.into_iter()
                    .flat_map(poses)
                    .all(|q| (q - origin).dot(n) > round)
            })
            .collect();
        let polygons = || {
            self.faces
                .iter()
                .filter(|f| f.held && f.home == self.faces[h].home)
        };
        if polygons().all(|face| {
            let all = |test: &dyn Fn(Point3) -> bool| {
                !face.edges.is_empty()
                    && face.edges.iter().all(|&i| {
                        let e = &self.edges[i];
                        matches!(e.curve, Curve::Line(_))
                            && [e.range.0, e.range.1]
                                .into_iter()
                                .all(|t| test(e.curve.eval(t)))
                    })
            };
            all(&|q| arm(q).norm() + round < radius)
                || cuts.iter().any(|&n| all(&|q| (q - origin).dot(n) < -round))
        }) {
            return true;
        }
        if ![a, b].into_iter().all(|q| {
            let v = end.point(q) - origin;
            v.dot(x) < -tol::LINEAR && v.dot(z) > tol::LINEAR
        }) {
            return false;
        }
        let top = |a: Point3, b| (other.point(a.lerp(b, FIT / length)) - origin).dot(z);
        let limit = top(a, b).min(top(b, a))
            - ROUNDED * (a.norm() + b.norm() + origin.norm() + self.carve.size);
        polygons().all(|f| {
            !f.edges.is_empty()
                && f.edges.iter().all(|&j| {
                    let ed = &self.edges[j];
                    matches!(ed.curve, Curve::Line(_))
                        && [ed.range.0, ed.range.1].into_iter().all(|t| {
                            let v = ed.curve.eval(t) - origin;
                            v.dot(x) > tol::LINEAR && v.dot(z) < limit
                        })
                })
        })
    }

    // Distance to any point of the axis is invariant under a turn.
    // If the entire generating edge lies outside the open ball
    // containing a held polygon, only its farthest vertices can
    // meet the edge. Their paths already have their own Par curves.
    pub(super) fn beyond_polygon(&self, sys: Sys) -> bool {
        use crate::sweep::solid::grazing::FIT;
        let Sys::Cross(a, b) = sys else { return false };
        let Some(h) = self.held_face(a).or_else(|| self.held_face(b)) else {
            return false;
        };
        let Some(e) = self.edge_of(a).or_else(|| self.edge_of(b)) else {
            return false;
        };
        let crate::sweep::Motion::Turn { origin, axis, .. } = *self.carve.motion else {
            return false;
        };
        let Some(k) = axis.unit() else { return false };
        let Surface::Plane(p) = &self.faces[h].surface else {
            return false;
        };
        let project = |q: Point3| origin + k * k.dot(q - origin);
        let edge = &self.edges[e];
        let (center, radius) = match &edge.curve {
            Curve::Line(_) => {
                let center = project(p.frame.origin);
                let t = edge.curve.project(center, edge.range.0, edge.range.1);
                (center, center.dist(edge.curve.eval(t)))
            }
            Curve::Circle(c) => {
                let center = project(c.frame.origin);
                let d = center - c.frame.origin;
                (
                    center,
                    d.dot(c.frame.z).hypot(d.cross(c.frame.z).norm() - c.radius),
                )
            }
            _ => return false,
        };
        // Rounding can put a vertex just outside the ball. Check
        // both ends of each side after removing FIT/2 at each end.
        // By convexity the rest of that side is strictly inside.
        // A point outside in the face is at most another FIT/2 from
        // the boundary along a radial ray in the plane when the
        // centre lies in it. For an offset centre use the radius of
        // the ball's section by the plane instead.
        let d = (center - p.frame.origin).dot(p.frame.z);
        let foot = center - p.frame.z * d;
        // Near tangency a small error in either length can change
        // the section radius by much more. Shrink the ball and
        // increase the plane offset before taking the square root.
        let round = ROUNDED
            * (origin.norm() + center.norm() + p.frame.origin.norm() + radius + self.carve.size);
        let radius = radius - round;
        let offset = d.abs() + round;
        if radius <= offset {
            return false;
        }
        let limit = ((radius - offset) * (radius + offset)).sqrt();
        let within = |v: Point3| v.dist(foot) + round < limit;
        self.faces
            .iter()
            .filter(|f| f.held && f.home == self.faces[h].home)
            .all(|f| {
                !f.edges.is_empty()
                    && f.edges.iter().all(|&j| {
                        let ed = &self.edges[j];
                        if !matches!(ed.curve, Curve::Line(_)) {
                            return false;
                        }
                        let [x, y] = [ed.range.0, ed.range.1].map(|t| ed.curve.eval(t));
                        let length = x.dist(y);
                        let inset = |a: Point3, b: Point3| {
                            within(a)
                                || (length > FIT
                                    && a.dist(foot) + round <= limit + FIT / 2.
                                    && within(a.lerp(b, FIT / (2. * length))))
                        };
                        inset(x, y) && inset(y, x)
                    })
            })
    }

    /// Whether the body holds `p` deeper than `tol::LINEAR` at some instant, and the instant it is
    /// found to, by the method of Piyavskii and Shubert (see [`Carve::settle`]): a depth over it is
    /// found, or the bound between two instants read is brought under [`SAME`] everywhere. Between
    /// the two either answer may come: a bound asked under the very depth told apart would never
    /// be reached at a point just that deep, as a search for where a curve goes under ends on.
    pub(in super::super) fn buried(&self, p: Point3) -> Result<Option<(f64, f64)>> {
        let next = if self.fixed_support(p) || self.slide_clear(p) || self.clear_disk(p) {
            None
        } else {
            self.pruned_buried(p)?
        };

        Ok(next)
    }

    // Inside a coaxial open cylinder missed by every non-horizontal
    // plane, each horizontal face covers a whole section or none of
    // it: its trims also lie on the other planes. A section outside
    // the body at the axis is therefore outside throughout. A nearby
    // horizontal boundary at the axis bounds depth across the disk.
    fn clear_disk(&self, p: Point3) -> bool {
        let crate::sweep::Motion::Turn { origin, axis, .. } = *self.carve.motion else {
            return false;
        };
        let Some(k) = axis.unit() else { return false };
        let center = origin + k * (p - origin).dot(k);
        let r = p.dist(center);
        if r <= SAME
            || !self.faces.iter().all(|f| {
                let Surface::Plane(pl) = &f.surface else {
                    return false;
                };
                let n = pl.frame.z;
                f.turn_plane == TurnPlane::Transverse
                    || f.turn_plane == TurnPlane::Axial
                        && n.dot(center - pl.frame.origin).abs()
                            >= r - crate::sweep::solid::grazing::FIT
            })
        {
            return false;
        }
        self.carve.exact(center, 0., tol::LINEAR).0 <= crate::sweep::solid::grazing::FIT
    }
    // Every turn about a line parallel to n preserves n·p, whatever the
    // line's offset. So does their composition. The maximum over the
    // vertices bounds the entire polyhedron, including concave faces.
    fn fixed_support(&self, p: Point3) -> bool {
        fn fixed(m: &crate::sweep::Motion, n: Vec3) -> bool {
            use crate::sweep::Motion;
            match m {
                Motion::Turn { axis, .. } => *axis == n || *axis == -n,
                Motion::Then(a, b) => fixed(a, n) && fixed(b, n),
                _ => false,
            }
        }
        self.supports
            .iter()
            .any(|&(n, top)| fixed(self.carve.motion, n) && n.dot(p) >= top)
    }
    fn support_clear(&self, p: Point3, start: f64, end: f64) -> bool {
        let Some(bounds) = self.carve.bounds.as_ref() else {
            return false;
        };
        if self.supports.is_empty() {
            return false;
        }
        let accel = bounds.of(2, p.norm());
        let at = |t| self.carve.pose(t).inverse().point(p);
        let mut todo = vec![(start, end, at(start), at(end))];
        'span: while let Some((a, b, u, v)) = todo.pop() {
            let error = accel * (b - a).powi(2) / 8.;
            let (mut lo, mut hi) = (0f64, 1f64);
            for &(n, top) in &self.supports {
                let limit = top + error - tol::LINEAR;
                let x = n.dot(u) - limit;
                let y = n.dot(v) - limit;
                if x > 0. && y > 0. {
                    continue 'span;
                }
                if x > 0. {
                    lo = lo.max(x / (x - y))
                }
                if y > 0. {
                    hi = hi.min(x / (x - y))
                }
                if lo > hi {
                    continue 'span;
                }
            }
            let m = (a + b) * 0.5;
            // Stop refining a chord at the clearance being tested.
            if error <= tol::LINEAR || !(a < m && m < b) {
                return false;
            }
            let w = at(m);
            if self
                .supports
                .iter()
                .all(|&(n, top)| n.dot(w) < top - tol::LINEAR)
            {
                return false;
            }
            if hi >= 0.5 {
                todo.push((m, b, w, v))
            }
            if lo <= 0.5 {
                todo.push((a, m, u, w))
            }
        }
        true
    }
    fn pruned_buried(&self, p: Point3) -> Result<Option<(f64, f64)>> {
        self.reaches.set(self.reaches.get() + 1);
        let (a, b) = self.carve.span;
        let (fa, fb) = (self.carve.depth(p, a), self.carve.depth(p, b));
        for (t, f) in [(a, fa), (b, fb)] {
            if f > tol::LINEAR {
                return Ok(Some((t, f)));
            }
        }
        let mut gaps = vec![(a, fa, b, fb)];
        let mut reads = 0;
        while let Some((x, fx, y, fy)) = gaps.pop() {
            let s = self.carve.speed_over(p, (x, y));
            if 0.5 * (fx + fy + s * (y - x)) <= SAME || self.rides(p, (x, y)) {
                continue;
            }
            if self.support_clear(p, x, y) {
                continue;
            }
            // What is left of the span on either side of what the faces clear. A point that moves less
            // than the tolerance in that is read instead.
            if let Some(Cleared { half, ends }) = self.cleared(p, (x, y), fx.max(fy), s) {
                let m = 0.5 * (x + y);
                let (a, b) = (m - half, m + half);
                if a > x {
                    gaps.push((x, fx, a, ends[0]));
                }
                if b < y {
                    gaps.push((b, ends[1], y, fy));
                }
                continue;
            }
            let m = (0.5 * (x + y) + (fy - fx) / (2.0 * s)).clamp(x, y);
            if !(m > x && m < y) {
                continue;
            }
            reads += 1;
            if reads > READS {
                return Err(unsupported("a reach not settled in the reads allowed"));
            }
            let fm = self.carve.depth(p, m);
            if fm > tol::LINEAR {
                return Ok(Some((m, fm)));
            }
            gaps.push((x, fx, m, fm));
            gaps.push((m, fm, y, fy));
        }
        Ok(None)
    }
    pub(in super::super) fn prior_buried(&self, p: Point3) -> Result<Option<(f64, f64)>> {
        self.reaches.set(self.reaches.get() + 1);
        let (a, b) = self.carve.span;
        let (fa, fb) = (self.carve.depth(p, a), self.carve.depth(p, b));
        for (t, f) in [(a, fa), (b, fb)] {
            if f > tol::LINEAR {
                return Ok(Some((t, f)));
            }
        }
        let mut gaps = vec![(a, fa, b, fb)];
        let mut reads = 0;
        while let Some((x, fx, y, fy)) = gaps.pop() {
            let s = self.carve.speed_over(p, (x, y));
            if 0.5 * (fx + fy + s * (y - x)) <= SAME || self.rides(p, (x, y)) {
                continue;
            }
            // What is left of the span on either side of what the faces clear. A point that moves less
            // than the tolerance in that is read instead.
            if let Some(Cleared { half, ends }) = self.cleared(p, (x, y), fx.max(fy), s) {
                let m = 0.5 * (x + y);
                let (a, b) = (m - half, m + half);
                if a > x {
                    gaps.push((x, fx, a, ends[0]));
                }
                if b < y {
                    gaps.push((b, ends[1], y, fy));
                }
                continue;
            }
            let m = (0.5 * (x + y) + (fy - fx) / (2.0 * s)).clamp(x, y);
            if !(m > x && m < y) {
                continue;
            }
            reads += 1;
            if reads > READS {
                return Err(unsupported("a reach not settled in the reads allowed"));
            }
            let fm = self.carve.depth(p, m);
            if fm > tol::LINEAR {
                return Ok(Some((m, fm)));
            }
            gaps.push((x, fx, m, fm));
            gaps.push((m, fm, y, fy));
        }
        Ok(None)
    }

    /// Whether the edges that slide along themselves along one line pass `p` all the while from `x`
    /// to `y`: the body then holds it no deeper than [`SAME`]. What stands at `p` runs along the
    /// line as the motion does, less than once round ([`slid::continued`]) and never turning back,
    /// so where it lies on them at both it does between them.
    fn rides(&self, p: Point3, (x, y): (f64, f64)) -> bool {
        self.slid.iter().any(|own| {
            // Two endpoints on a circular trim may straddle its
            // missing arc. Bound the unwrapped interval instead.
            if let crate::sweep::Motion::Turn {
                origin,
                axis,
                from,
                to,
            } = *self.carve.motion
                && own
                    .iter()
                    .any(|&e| matches!(self.edges[e].curve, Curve::Circle(_)))
            {
                let Some(k) = axis.unit() else { return false };
                let q = self.carve.pose((x + y) * 0.5).inverse().point(p);
                let half = (y - x).abs() * (to - from).abs() / 2.;
                return own.iter().any(|&e| {
                    let ed = &self.edges[e];
                    let Curve::Circle(c) = &ed.curve else {
                        return false;
                    };
                    let (lo, hi) = ed.range;
                    let t = ed.curve.project(q, lo, hi);
                    // Transport the midpoint error rigidly. Charge
                    // this trim's own drift, even in a chain of
                    // several trims between the same held faces.
                    let gap = if t - half >= lo && t + half <= hi {
                        0.
                    } else if ed.closed {
                        (std::f64::consts::TAU - (hi - lo)).max(0.) * c.radius
                    } else {
                        return false;
                    };
                    let miss = ed.curve.eval(t).dist(q);
                    miss <= tol::LINEAR && miss + rim_drift(c, origin, k) + gap <= SAME
                });
            }
            [x, y].into_iter().all(|t| {
                let b = self.carve.pose(t).inverse().point(p);
                own.iter().any(|&e| {
                    let ed = &self.edges[e];
                    let foot = ed.curve.project(b, ed.range.0, ed.range.1);
                    ed.curve.eval(foot).dist(b) <= SAME
                })
            })
        })
    }

    /// Whether the plane faces held in the surface of `h` are proved to cover the point `p` of it no
    /// farther in than [`SAME`] at any instant from `x` to `y`; `s` is the most its place `c` in the
    /// body's frame moves by there.
    ///
    /// As [`Net::clear`], by Taylor's formula to the second order: over half the span `ρ = s·h` the
    /// place stays in the ball of radius `ρ` about its middle, `d` from the nearest edge the faces
    /// end at. Where the ball of radius `t = d + 2ρ` holds that edge alone, a line or a circle of
    /// curvature `κ`, `κt ≤ ½`, how far in the point is is its distance to the edge's curve,
    /// signed, whose second derivative along its path is no more than `|c″| + s²·κ/(1 − κt)`.
    fn outside(&self, h: usize, p: Point3, (x, y): (f64, f64), s: f64) -> bool {
        let (m, half) = (0.5 * (x + y), 0.5 * (y - x));
        let rho = s * half;
        let (Some(second), Surface::Plane(_)) =
            (self.carve.bend_over(p, (x, y)), &self.faces[h].surface)
        else {
            return false;
        };
        if rho > self.side {
            return false;
        }
        let c = self.carve.pose(m).inverse().point(p);
        let home = self.faces[h].home;
        let rims = (self.faces.iter().enumerate())
            .filter(|(_, f)| f.held && f.home == home)
            .flat_map(|(k, f)| f.edges.iter().map(move |&e| (k, e)));
        let far = |(k, e): (usize, usize)| {
            let ed = &self.edges[e];
            let foot = ed.curve.project(c, ed.range.0, ed.range.1);
            (ed.curve.eval(foot).dist(c), k, e, foot)
        };
        let mut near: Vec<_> = rims.map(far).collect();
        near.sort_by(|a, b| a.0.total_cmp(&b.0));
        let Some(&(d, f, e, foot)) = near.first() else {
            return false;
        };
        let t = ball_of(d, rho);
        let ed = &self.edges[e];
        let k = match &ed.curve {
            Curve::Line(_) => 0.0,
            Curve::Circle(c) => 1.0 / c.radius,
            _ => return false,
        };
        if near.get(1).is_some_and(|n| n.0 <= t) || k * t > BENT {
            return false;
        }
        let at = ed.curve.eval(foot);
        let Some(way) = self.into(f, e, at).unit() else {
            return false;
        };
        let slope = way.dot(self.carve.motion.body_twist(m).at(c));
        let most = second + s * s * k / (1.0 - k * t);
        (c - at).dot(way) + slope.abs() * half + 0.5 * most * half * half <= SAME
    }

    /// The held face whose edge, or a corner of it, the curves of `sys` are of, where the body is
    /// convex there: what they bound beside it then lies behind its surface.
    pub(super) fn on_held(&self, sys: Sys) -> Option<usize> {
        let Sys::On(s, con) = sys else { return None };
        let e = self.edge_of(s)?;
        let here = [e];
        let edges = match self.corner_at(s, con) {
            Some(v) => &self.verts[v].edges[..],
            None => &here[..],
        };
        let mut own = edges.iter().filter(|&&e| self.held_by(e).is_some());
        let first = own.clone().next()?;
        own.all(|&e| self.edges[e].convex || self.lies_behind(e))
            .then(|| self.held_by(*first))?
    }

    /// Whether the smooth edge `e`'s other face bends back behind its held one's surface there.
    fn lies_behind(&self, e: usize) -> bool {
        self.eased(e).is_some() && self.edges[e].behind
    }

    /// How far inside what the faces held in the surface of `h` cover at `t` the point `p` of that
    /// surface stands, from the nearest of the edges they end at; outside, less than zero.
    pub(in super::super) fn within(&self, h: usize, p: Point3, t: f64) -> f64 {
        let y = self.carve.pose(t).inverse().point(p);
        let home = |f: &&FaceRec| f.held && f.home == self.faces[h].home;
        let mut far = f64::INFINITY;
        let mut inside = false;
        for f in self.faces.iter().filter(home) {
            let uv = f.surface.project(y);
            inside |= self.carve.parts.within(f.id, uv);
            for &e in &f.edges {
                let ed = &self.edges[e];
                let foot = ed.curve.project(y, ed.range.0, ed.range.1);
                far = far.min(ed.curve.eval(foot).dist(y));
            }
        }
        if inside { far } else { -far }
    }

    /// Whether the solid hides the point `p` of a curve of `sys`: the body holds it at some instant
    /// ([`Net::buried`]), or, where the curve runs in the surface of a face held in it and what it
    /// bounds lies behind that ([`Net::on_held`]), the face covers the point and all about it. The
    /// body holds no point there deeper than nothing, but all behind the surface about it.
    pub(in super::super) fn hidden(&self, sys: Sys, p: Point3) -> Result<Option<(f64, f64)>> {
        let found = self.buried(p)?;
        let Some(h) = self.on_held(sys).filter(|_| found.is_none()) else {
            return Ok(found);
        };
        self.held_cover(h, p)
    }
    pub(super) fn held_cover(&self, h: usize, p: Point3) -> Result<Option<(f64, f64)>> {
        // As the depth is settled: how far inside a point is changes no faster than it moves.
        let (a, b) = self.carve.span;
        let (fa, fb) = (self.within(h, p, a), self.within(h, p, b));
        if let Some(&x) = [(a, fa), (b, fb)].iter().find(|x| x.1 > tol::LINEAR) {
            return Ok(Some(x));
        }
        // Signed distance to the nearest trim is 1-Lipschitz in
        // this plane. Bound the entire orbit from its fixed centre.
        if let crate::sweep::Motion::Turn { origin, axis, .. } = *self.carve.motion
            && let Surface::Plane(pl) = &self.faces[h].surface
            && let Some(k) = axis.unit()
            && self.faces[h].turn_plane == TurnPlane::Transverse
        {
            let center = origin + k * (p - origin).dot(k);
            if (center - pl.frame.origin).dot(pl.frame.z).abs()
                + p.dist(center) * pl.frame.z.cross(k).norm()
                <= crate::sweep::solid::grazing::FIT
                && self.within(h, center, a) + p.dist(center) <= crate::sweep::solid::grazing::FIT
            {
                return Ok(None);
            }
        }
        let mut gaps = vec![(a, fa, b, fb)];
        let mut reads = 0;
        while let Some((x, fx, y, fy)) = gaps.pop() {
            let s = self.carve.speed_over(p, (x, y));
            if 0.5 * (fx + fy + s * (y - x)) <= SAME
                || self.beside_held(h, p, (x, y), s)
                || self.outside(h, p, (x, y), s)
            {
                continue;
            }
            let m = (0.5 * (x + y) + (fy - fx) / (2.0 * s)).clamp(x, y);
            if !(m > x && m < y) {
                continue;
            }
            reads += 1;
            if reads > READS {
                return Err(unsupported("a reach not settled in the reads allowed"));
            }
            let fm = self.within(h, p, m);
            if fm > tol::LINEAR {
                return Ok(Some((m, fm)));
            }
            gaps.push((x, fx, m, fm));
            gaps.push((m, fm, y, fy));
        }
        Ok(None)
    }

    /// [`bend::greatest`] of face `f`.
    pub(super) fn bend(&self, f: usize, c: Point3, r: f64) -> f64 {
        bend::greatest(&self.faces[f].surface, &self.faces[f].bend, c, r)
    }

    /// Whether the body's faces prove that it holds `p` no deeper than [`SAME`] at any instant from
    /// `x` to `y`: see [`Net::cleared`].
    #[cfg(test)]
    pub(in super::super) fn clear(&self, p: Point3, (x, y): (f64, f64), top: f64, s: f64) -> bool {
        (self.cleared(p, (x, y), top, s)).is_some_and(|c| c.half >= 0.5 * (y - x))
    }

    /// How far either side of the middle of the instants from `x` to `y` the body's faces prove that it
    /// holds `p` no deeper than [`SAME`]; `None` where they prove no way that `p` moves the
    /// tolerance in. `top` is the greater of the depths there and `s` that of [`Carve::speed_over`].
    ///
    /// Over the span `p`'s place `b` in the body's frame stays within half its way `ρ` of its place
    /// `c` in the middle, so the faces' nearest point to it stays in the ball of radius `d + 2ρ`
    /// about `c`, `d` the distance there. Where that ball holds faces that join smoothly alone, the
    /// depth is the height `−L` over them, twice differentiable but where one goes on into another,
    /// and there its slope does not jump: so by Taylor's formula it is no more than
    /// `−L(m) + |L′(m)|·h + K·h²/2` over half the span `h`. `|L″|` is no more than
    /// `K = |b″| + s²·κ/(1 − κt)`, `κ` a bound on the faces' curvature and `t` the ball's radius,
    /// as the level of a surface at a distance of `t` bends by that much (do Carmo, "Differential
    /// Geometry of Curves and Surfaces", 1976, section 3.5).
    ///
    /// Where the ball holds one edge the body is convex along, and its two faces, the body in the
    /// ball lies behind each of them, and a point it holds `δ` deep is `δ` or more behind both. So
    /// either face's height bounds the depth, and at each instant the lesser of the two does. A face leaves the other's surface along their edge at
    /// the slope `sin φ`, `φ` the turn of the normals, and bends back by no more than the two's
    /// curvatures `κ` together: a point of it `a` from the edge is behind while `a·κ/2` is less than
    /// the slope at its nearest place on the edge. Both stay in a ball five times as wide, which
    /// must hold no other edge, and there `6·t·κ ≤ sin φ` at the edge's point nearest `c` is enough:
    /// `a` is no more than `2.1·t`, and that place no farther than `4.3·t` along the edge.
    ///
    /// Where the body is concave along that edge instead, a point over both faces is out of it: of
    /// a point inside whose nearest place is on a face the height over that face is less than zero,
    /// and of one whose nearest is on the edge the height over the one whose normal is nearer the
    /// way there, within `φ/2` of it, as `t·κ/2 < cos(φ/2)` by the same test. So a point no deeper
    /// than [`SAME`] behind the one face and as far over the other leaves the body within
    /// [`SAME`], along the first's normal.
    ///
    /// About a corner of three faces the body is convex at, the lesser of all three heights does so
    /// ([`Net::room`]).
    ///
    /// Over a face the motion holds in its own surface the height is the same at every instant.
    ///
    /// A face that all but slides along itself, as a thread turned about its axis, has a point's place go
    /// far along it and its height hardly change: the two terms of `K` are each large, and the second
    /// derivative itself, `n·b″ + H(b′, b′)` for `H` that of the height over the face, next to nothing.
    /// So where the bound `K` does not do, the height is no less than
    /// `L(m) + L′(m)·x + L″(m)·x²/2 − T·|x|³/6`, `T = |b‴| + 3|b″|·s·κ/(1 − κt) + s³·θ` and `θ`
    /// that of [`bend::third`]. That holds of the height over one face's own surface alone.
    ///
    /// A bound that fails over the whole span may hold about its middle, and a ball with too many edges
    /// in it for the whole span have few enough for less of it.
    pub(super) fn cleared(
        &self,
        p: Point3,
        (x, y): (f64, f64),
        top: f64,
        s: f64,
    ) -> Option<Cleared> {
        let (m, h) = (0.5 * (x + y), 0.5 * (y - x));
        let rho = s * h;
        // Wider than the cells the faces are not asked: it is a matter of cost alone.
        if top < -self.side || rho > self.side {
            return None;
        }
        let c = self.carve.motion.rate(m).0.inverse().point(p);
        for (v, at) in self.verts.iter().enumerate() {
            // The balls of radius `SAME` about the places the point runs through.
            let t = at.p.dist(c) + rho + SAME;
            if t > self.side || t > self.room(v) {
                continue;
            }
            let own: Option<Vec<Height>> = (self.around(v).into_iter())
                .map(|f| self.height(f, None, (c, p), self.bend(f, c, t), t, (m, h), s))
                .collect();
            if let Some(own) = own
                && let Some(done) = self.widest(Bounded::of(own, false), (c, p), (m, h), (t, s))
            {
                return Some(done);
            }
        }
        let coarse = self.carve.parts.coarse(c);
        // Less of the span where a ball holds too much for all of it, but not so little that `p`'s own
        // depth at the middle clears as much, which is told for less.
        let (mut rho, mut h) = (rho, h);
        loop {
            match self.beside_faces((c, p), coarse, (m, h), s) {
                Ok(done) => return done,
                Err(less) if less > coarse => {
                    rho = less.min(0.5 * rho);
                    h = rho / s;
                }
                Err(_) => return None,
            }
        }
    }

    /// What the faces near the point `c` prove of a span `h` either way of its middle `m`, in which the
    /// place of `p` there, `c`, moves no faster than `s`: see [`Net::cleared`]. `coarse` is the distance
    /// of `c` from the body's mesh. Where the ball about `c` holds more than one edge the body turns at,
    /// or one it turns at too little for how the faces bend, the most `s·h` that would be short enough.
    fn beside_faces(
        &self,
        (c, p): (Point3, Point3),
        coarse: f64,
        (m, h): (f64, f64),
        s: f64,
    ) -> std::result::Result<Option<Cleared>, f64> {
        let (parts, rho) = (&self.carve.parts, s * h);
        let (first, far) = self.lone(c, coarse, rho)?;
        let known = |e: EdgeId| self.at.edge_index.get(&e).copied();
        let sharp = |k: usize| self.edges[k].side.is_none();
        let ball = |d: f64| ball_of(d, rho);
        let wide = |d: f64| WIDER * ball(d);
        let (d, mut near, mut aside) = parts.around_from(c, first, &ball);
        let t = ball(d);
        // Only beside an edge the body turns at is more asked of than the ball itself.
        let turned = |x: &(Part, f64, Vec2)| match x.0 {
            Part::Edge(e) if x.1 <= t => known(e),
            _ => None,
        };
        let within: Vec<usize> = near.iter().filter_map(turned).collect();
        if within.iter().any(|&k| sharp(k)) {
            if within.len() > 1 {
                return Ok(None);
            }
            let far = far.unwrap_or_else(|| parts.meshed_near(c, coarse, &wide));
            (_, near, aside) = parts.around_from(c, far, &wide);
        }
        let (mut faces, mut edges): (Vec<usize>, Vec<(usize, f64)>) = (Vec::new(), Vec::new());
        let mut nearest = (f64::INFINITY, 0);
        for &(part, far, _) in &near {
            let own: Vec<usize> = match part {
                Part::Face(f) => vec![self.at.face_index[&f]],
                Part::Edge(e) => match self.at.edge_index.get(&e) {
                    Some(&k) => {
                        edges.push((k, far));
                        self.edges[k].faces.to_vec()
                    }
                    // A seam or a pole: no edge of the shape.
                    None => continue,
                },
            };
            if far <= t {
                if far < nearest.0 {
                    nearest = (far, own[0]);
                }
                for f in own {
                    if !faces.contains(&f) {
                        faces.push(f);
                    }
                }
            }
        }
        // Where a face's surface bends little in the ball it has one foot there: one outside the
        // face leaves the face its edges alone.
        let one_foot = |f: usize| self.bend(f, c, t) * t <= BENT;
        if !(aside.iter()).all(|(f, far, _)| *far > t || one_foot(self.at.face_index[f])) {
            return Ok(None);
        }
        let span = (m, h);
        let foot = |f: usize| {
            let id = self.faces[f].id;
            let inside = near.iter().find(|x| x.0 == Part::Face(id)).map(|x| x.2);
            inside.or_else(|| aside.iter().find(|x| x.0 == id).map(|x| x.2))
        };
        let height = |f: usize, k: f64| {
            let foot = foot(f);
            let own = self.height(f, foot, (c, p), k, t, span, s)?;
            Some(if self.faces[f].held { own.held() } else { own })
        };
        let home = |f: usize| self.faces[f].home;
        if !edges.iter().any(|&(k, far)| far <= t && sharp(k)) {
            if nearest.0.is_infinite() {
                return Ok(None);
            }
            // The faces must hang together in the ball: past a gap another may hold the point.
            let mut joined = vec![nearest.1];
            let mut done = 0;
            while done < joined.len() {
                for &(k, _) in edges.iter().filter(|x| x.1 <= t) {
                    let fs = self.edges[k].faces;
                    if fs.contains(&joined[done]) {
                        joined.extend(
                            fs.iter()
                                .filter(|f| !joined.contains(f))
                                .copied()
                                .collect::<Vec<_>>(),
                        );
                    }
                }
                done += 1;
            }
            let k = faces
                .iter()
                .map(|&f| self.bend(f, c, t))
                .fold(0.0, f64::max);
            // Two faces held in one surface are as one.
            let hangs = |f: &usize| joined.iter().any(|&g| home(g) == home(*f));
            let held = (faces.iter()).all(|&f| self.faces[f].held && home(f) == home(nearest.1));
            if !faces.iter().all(hangs) {
                return Ok(None);
            }
            let Some(own) = height(nearest.1, k) else {
                return Ok(None);
            };
            let own = if held { own.held() } else { own };
            // Its second derivative jumps where one face goes on into another.
            let own = Bounded::of(vec![own], false);
            return Ok(match faces[..] {
                [_] => self.widest(own, (c, p), span, (t, s)),
                _ => own.widest(h, s),
            });
        }
        let [(e, _)] = edges[..] else { return Ok(None) };
        let ed = &self.edges[e];
        if faces.iter().any(|f| !ed.faces.contains(f)) {
            return Ok(None);
        }
        let Some(own) = near.iter().find(|x| x.0 == Part::Edge(ed.id)) else {
            return Ok(None);
        };
        let at = ed.curve.eval(own.2.x);
        let [f, g] = ed.faces;
        let (kf, kg) = (self.bend(f, c, WIDER * t), self.bend(g, c, WIDER * t));
        let turn = self.turn(e, at, [foot(f), foot(g)]);
        let most = 6.0 * t * (kf + kg);
        if most > turn || most.is_nan() || turn.is_nan() {
            return Err(0.5 * (turn / (6.0 * (kf + kg)) - d) - SAME);
        }
        let own: Vec<Height> = [(f, kf), (g, kg)]
            .iter()
            .filter_map(|&(f, k)| height(f, k))
            .collect();
        Ok(self.widest(Bounded::of(own, !ed.convex), (c, p), span, (t, s)))
    }

    /// The body's parts near its point `c`, whose distance from its mesh is `coarse`, for a ball in which
    /// a point moves `rho`: those in the ball, and in one five times as wide where just one sharp edge
    /// is in it and no other edge in the wider. Where there are more, the most `rho` that would leave them
    /// out of the balls.
    fn lone(
        &self,
        c: Point3,
        coarse: f64,
        rho: f64,
    ) -> std::result::Result<(Meshed, Option<Meshed>), f64> {
        let parts = &self.carve.parts;
        let ball = |d: f64| ball_of(d, rho);
        let wide = |d: f64| WIDER * ball(d);
        let (least, most) = (
            (coarse - parts.deflection()).max(0.0),
            coarse + parts.deflection(),
        );
        let known = |e: EdgeId| self.at.edge_index.contains_key(&e);
        let sharp =
            |e: EdgeId| (self.at.edge_index.get(&e)).is_some_and(|&k| self.edges[k].side.is_none());
        // The `rho` whose ball is `far` wide at the most.
        let of = |far: f64| 0.5 * (far - most) - SAME;
        let first = parts.meshed_near(c, coarse, &ball);
        let mut turns = parts.edges_from(c, &first, &sharp);
        turns.retain(|x| x.1 <= ball(least));
        turns.sort_by(|x, y| x.1.total_cmp(&y.1));
        let Some(&(_, own)) = turns.first() else {
            return Ok((first, None));
        };
        let far = parts.meshed_near(c, coarse, &wide);
        let mut all = parts.edges_from(c, &far, &known);
        all.sort_by(|x, y| x.1.total_cmp(&y.1));
        match all[..] {
            [_, (_, other)] if other <= wide(least) => Err(of(own).max(of(WIDER.recip() * other))),
            _ => Ok((first, Some(far))),
        }
    }

    /// How far within `h` of the middle `m` the heights `own` of the point `p` keep it out, with `c`,
    /// `t` and `s` as in [`Net::cleared`]: all the way by their bounds to the second order, or as far as
    /// those to the third say, to the tolerance.
    fn widest(
        &self,
        mut all: Bounded,
        (c, p): (Point3, Point3),
        (m, h): (f64, f64),
        (t, s): (f64, f64),
    ) -> Option<Cleared> {
        if !all.hold(h)
            && let Some(way) = self.carve.going(p, m)
            && let Some(most) = self.carve.third_over(p, (m - h, m + h))
            && let Some(second) = self.carve.bend_over(p, (m - h, m + h))
        {
            for a in all
                .own
                .iter_mut()
                .filter(|a| a.slope != 0.0 || a.bend != 0.0)
            {
                a.more = self.finer(a, (c, t), way, [s, second, most]);
            }
        }
        all.widest(h, s)
    }

    /// The sine of the angle the body turns through across edge `e` at its point `at`.
    /// `near` are parameters of its faces' surfaces nearby, where they are known.
    pub(super) fn turn(&self, e: usize, at: Point3, near: [Option<Vec2>; 2]) -> f64 {
        let [m, n] = [0, 1].map(|i| {
            let s = &self.faces[self.edges[e].faces[i]].surface;
            let own = near[i].and_then(|uv| match s {
                Surface::Nurbs(n) => n.foot_from(at, uv),
                _ => None,
            });
            // The point is on the surface, so a foot at it is its own.
            let uv = own
                .filter(|uv| s.eval(uv.x, uv.y).dist(at) <= tol::LINEAR)
                .unwrap_or_else(|| s.project(at));
            s.normal(uv.x, uv.y)
        });
        m.cross(n).norm()
    }

    /// The three faces about the body's corner `v`, or none where there are more.
    fn around(&self, v: usize) -> Vec<usize> {
        let mut out: Vec<usize> = Vec::new();
        for &e in &self.verts[v].edges {
            for f in self.edges[e].faces {
                if !out.contains(&f) {
                    out.push(f);
                }
            }
        }
        out
    }

    /// How far about the body's corner `v`, where three faces meet along three edges the body is
    /// convex along, the body lies behind each of the three's surfaces; else zero.
    ///
    /// Let nothing else of the body lie within `ρ` of `v`, `κ` bound the faces' curvature within `2ρ` and
    /// `D` be the size of the determinant of their normals `n₁, n₂, n₃` at `v`, which is no more than
    /// the sine of the turn between any two. Within `ρ` each normal, read at a point's foot, differs
    /// from that at `v` by less than `ε = 2.2·κρ`: the foot is no farther from the point than `v` is, so
    /// within `2ρ` of `v`, and the way to it over the surface, along which the normal turns by `κ` at the
    /// most, is no longer than that of a circle so bent, `(2/κ)·asin(κρ)` (do Carmo, section 5.7), which
    /// is `2.01·ρ` where `κρ ≤ 1/8.8`, as the next line asks. So where `4ε ≤ D`
    ///
    /// - the height over the first grows along the second's surface at `D − 2ε` or more, nearly one
    ///   way, and is zero there on one curve, which runs through `v` and holds their edge;
    /// - along the second's other edge, whose way is `n₂ × n₃`, the first's height changes by one sign,
    ///   that of `n₁·(n₂ × n₃)`, and is less than zero from `v` on where it is there.
    ///
    /// The curve then goes on past `v` out of the second face, and comes into it over neither edge: so
    /// the first's height has one sign all over the second face, that by its other edge. All of the
    /// body's boundary near `v` thus lies behind the first's surface, and so does the body, as what is
    /// just over the first face is out of it. The curves and slopes that say so of the points within
    /// `r` of `v` run no farther from it than `5r`: the least height over the first a point within `r`
    /// may have, that of `r` at the greatest slope, is spent within `3r` at the least, which is no less
    /// than a third of it.
    pub(super) fn room(&self, v: usize) -> f64 {
        *self.rooms[v].get_or_init(|| {
            let (at, faces) = (self.verts[v].p, self.around(v));
            let edges = &self.verts[v].edges;
            let ([f, g, k], 3) = (&faces[..], edges.len()) else {
                return 0.0;
            };
            let sharp = |&e: &usize| self.edges[e].convex && !self.edges[e].closed;
            if !edges.iter().all(sharp) {
                return 0.0;
            }
            let n = [f, g, k].map(|&f| self.normal(f, at));
            let size = n[0].dot(n[1].cross(n[2])).abs();
            // Each edge runs from `v` behind the face it is not of.
            let behind = edges.iter().all(|&e| {
                let ed = &self.edges[e];
                let from = ed.verts[0] == v;
                let (_, d) = ed.curve.d1(if from { ed.range.0 } else { ed.range.1 });
                let off = (0..3).find(|&i| !ed.faces.contains(&faces[i]));
                off.is_some_and(|i| n[i].dot(d) * if from { 1.0 } else { -1.0 } < 0.0)
            });
            if !behind {
                return 0.0;
            }
            // Halved until it holds: a smaller one is as true.
            let mut r = self.side;
            for _ in 0..HALVINGS {
                // What the doc says holds the curves and slopes, and `4ε` there.
                let wide = 5.0 * r;
                // Where the feet of what is in the ball lie.
                let bend = (faces.iter())
                    .map(|&f| self.bend(f, at, 2.0 * wide))
                    .fold(0.0, f64::max);
                if 8.8 * bend * wide <= size && self.alone(at, wide, &faces, edges) {
                    return r;
                }
                r *= 0.5;
            }
            0.0
        })
    }

    /// Whether nothing of the body lies within `within` of its corner `at` but the faces `faces` and
    /// the edges `edges`.
    fn alone(&self, at: Point3, within: f64, faces: &[usize], edges: &[usize]) -> bool {
        let (_, near, _) = self.carve.parts.around(at, &|_| within);
        near.iter().all(|&(part, far, _)| match part {
            Part::Face(f) => far > within || faces.contains(&self.at.face_index[&f]),
            Part::Edge(e) => {
                let own = self.at.edge_index.get(&e);
                far > within || own.is_some_and(|e| edges.contains(e))
            }
        })
    }

    /// The height over face `f` of the point `p` in the middle `m` of a span of instants, `c` its
    /// place in the body's frame there, and how it changes over the span, `h` either way,
    /// `s` the most the place moves in all: by Taylor's formula, as [`Net::clear`] says. `k` bounds
    /// the face's curvature about `c`, and tells the change where the ball of radius `t` about it
    /// that all this happens in is no wider than half the least radius of curvature; else `None`.
    /// `foot` is the face's parameters nearest `c`, where they are known.
    #[allow(clippy::too_many_arguments)]
    pub(super) fn height(
        &self,
        f: usize,
        foot: Option<Vec2>,
        (c, p): (Point3, Point3),
        k: f64,
        t: f64,
        (m, h): (f64, f64),
        s: f64,
    ) -> Option<Height> {
        let bent = k * t;
        if bent > BENT || bent.is_nan() {
            return None;
        }
        let second = self.carve.bend_over(p, (m - h, m + h))?;
        let rec = &self.faces[f];
        let foot = rec
            .bend
            .is_some()
            .then(|| foot.unwrap_or_else(|| rec.surface.project(c)));
        let (l, n) = foot
            .and_then(|uv| spline::height_at_from(&rec.surface, rec.out, c, uv))
            .unwrap_or_else(|| self.level_at(f, c));
        Some(Height {
            at: l,
            // The place moves against the body.
            slope: -n.dot(self.carve.motion.body_twist(m).at(c)),
            bend: second + s * s * k / (1.0 - k * t),
            more: None,
            face: f,
            normal: n,
            k,
            foot,
        })
    }

    /// The second derivative of the height `a` in the middle of its span, and the most its third comes to
    /// over the span ([`Net::cleared`]), `c` and `t` as there. `way` is how the point's place goes in the
    /// middle, to the second order, and `most` the most each derivative of that comes to over the span, to
    /// the third.
    fn finer(
        &self,
        a: &Height,
        (c, t): (Point3, f64),
        [way, turn]: [Vec3; 2],
        [s, second, third]: [f64; 3],
    ) -> Option<(f64, f64)> {
        let rec = &self.faces[a.face];
        let bent = match a.foot {
            Some(foot) => {
                spline::bent_at_from(&rec.surface, rec.out, c, foot, way)? + a.normal.dot(turn)
            }
            None => {
                let (k, to) = (Jet3::constant, Jet::var(0, 0.0));
                let y = k(c - Point3::ZERO) + k(way).scale(to) + k(turn * 0.5).scale(to * to);
                self.level(a.face, y).0.d([2, 0, 0])
            }
        };
        let own = bend::third(&rec.surface, &rec.bend, c, t, a.k);
        let third = third + 3.0 * second * s * a.k / (1.0 - a.k * t) + s.powi(3) * own;
        (bent.is_finite() && third.is_finite()).then_some((bent, third))
    }

    /// Whether the faces held in the surface of `h` cover the point `p` of it no deeper than
    /// [`SAME`] at any instant from `x` to `y`, proved by the one of their edges near it and the face
    /// `g` across that; `s` is as in [`Net::clear`].
    ///
    /// With `ρ`, `c`, `d` and `t` as there, `d` the distance from the nearest edge: where a ball five
    /// times as wide as `t` holds one edge alone and `12·t·κ ≤ sin φ` at the edge's point nearest
    /// `c`, a point the faces cover, `δ` from the edge, is behind `g` by `δ` times the slope at its
    /// own nearest place on the edge, less `δ²·κ/2`. That place is no farther than `4.3·t` along
    /// the edge, and `δ` no more than `t`, so the point is `δ·sin φ/2` or more behind. So one no more
    /// than `SAME·sin φ/2` behind is covered no deeper than [`SAME`].
    pub(in super::super) fn beside_held(
        &self,
        h: usize,
        p: Point3,
        (x, y): (f64, f64),
        s: f64,
    ) -> bool {
        let (m, half) = (0.5 * (x + y), 0.5 * (y - x));
        let rho = s * half;
        // Wider than the cells the faces are not asked: it is a matter of cost alone.
        if rho > self.side {
            return false;
        }
        let c = self.carve.motion.rate(m).0.inverse().point(p);
        let mut near: Vec<(f64, usize, Point3)> = Vec::new();
        for f in (self.faces.iter()).filter(|f| f.held && f.home == self.faces[h].home) {
            for &e in &f.edges {
                let ed = &self.edges[e];
                let at = ed.curve.eval(ed.curve.project(c, ed.range.0, ed.range.1));
                near.push((at.dist(c), e, at));
            }
        }
        near.sort_by(|a, b| a.0.total_cmp(&b.0));
        let Some(&(d, e, at)) = near.first() else {
            return false;
        };
        let t = ball_of(d, rho);
        if near.iter().any(|n| n.1 != e && n.0 <= WIDER * t) {
            return false;
        }
        let ed = &self.edges[e];
        let [f, g] = if self.faces[ed.faces[0]].held {
            ed.faces
        } else {
            [ed.faces[1], ed.faces[0]]
        };
        let turn = self.turn(e, at, [None; 2]);
        let (kf, kg) = (self.bend(f, c, WIDER * t), self.bend(g, c, WIDER * t));
        ed.convex
            && 12.0 * t * (kf + kg) <= turn
            && self
                .height(g, None, (c, p), kg, t, (m, half), s)
                .is_some_and(|x| -x.at + x.by(half) <= 0.5 * turn * SAME)
    }

    // The walk.
}
