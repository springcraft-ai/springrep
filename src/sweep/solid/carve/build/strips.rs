//! Identify shared charts of finite strips.

use super::*;

impl Net<'_> {
    pub(in super::super) fn home(&self, s: usize) -> usize {
        self.charts[s].map_or(s, |(h, _, _)| h)
    }

    pub(in super::super) fn in_home(&self, s: usize, q: Vec2) -> Vec2 {
        self.charts[s].map_or(q, |(_, shift, scale)| shift + Vec2::new(q.x, q.y * scale))
    }

    pub(in super::super) fn common_charts(&mut self, outer: Option<&[usize]>) {
        let rise = match self.carve.motion {
            Motion::Slide(d) => return self.sliding_strips(*d),
            Motion::Turn { .. } => 0.0,
            Motion::Screw { screw, from, to } => screw.rise * (to - from),
            _ => return,
        };
        // Along a line parallel to the axis the velocity and the two
        // plane normals are constant in body coordinates. One local
        // test therefore covers the entire open strip.
        let strip = |net: &Self, s: usize| {
            if let Some(f) = net.face_of(s) {
                let sh = &net.sheets[s];
                let Surface::Cylinder(c) = &net.faces[f].surface else {
                    return false;
                };
                // A circular end or a parallel straight trim cannot
                // cut the generator in the open axial interval.
                return net.faces[f]
                    .edges
                    .iter()
                    .all(|&e| match &net.edges[e].curve {
                        Curve::Line(l) => l.dir.cross(c.frame.z) == Vec3::ZERO,
                        Curve::Circle(r) => {
                            let y = (r.frame.origin - c.frame.origin).dot(c.frame.z);
                            r.frame.z.cross(c.frame.z) == Vec3::ZERO
                                && ((y - sh.lo.y).abs() <= FIT || (y - sh.hi.y).abs() <= FIT)
                        }
                        _ => false,
                    })
                    && net.local(s, (sh.lo + sh.hi) * 0.5);
            }
            let Some(e) = net.edge_of(s) else {
                return false;
            };
            let sh = &net.sheets[s];
            net.edges[e]
                .faces
                .iter()
                .all(|&f| matches!(net.faces[f].surface, Surface::Plane(_)))
                && net.local(s, (sh.lo + sh.hi) * 0.5)
        };
        let mut homes = std::collections::BTreeMap::<u64, Vec<usize>>::new();
        // A complete turn sweeps every longitude of each axial
        // strip. Visit the longest generators first so a shorter
        // one can use a chart that spans its entire height.
        let mut strips: Vec<_> = self
            .sheets
            .iter()
            .enumerate()
            .filter_map(|(s, sh)| Some((s, sh, Self::axial(sh)?)))
            .collect();
        if self.full_cycle() || outer.is_some() {
            strips.sort_by_cached_key(|(_, sh, (_, _, l))| {
                std::cmp::Reverse(((sh.hi.y - sh.lo.y) * l.dir.norm()).to_bits())
            });
        }
        for (s, sh, (c, angle, l)) in strips {
            if outer.is_some_and(|group| !group.contains(&s)) || !strip(self, s) {
                continue;
            }
            // Equal radii can round apart in an inclined frame. Search
            // positive radii in bit order, allowing for the subtraction,
            // cross product and norm on each of the two arms.
            let round = (16. * f64::EPSILON * (l.origin - c.frame.origin).norm()).min(FIT);
            let lo = (c.radius - round).max(0.).to_bits();
            let hi = (c.radius + round).to_bits();
            for &h in homes.range(lo..=hi).flat_map(|(_, ids)| ids) {
                if rise != 0. && self.extra.contains_key(&h) && angle.abs() >= 2. * PI {
                    continue;
                }
                let other = &self.sheets[h];
                let Some((d, _, m)) = Self::axial(other) else {
                    continue;
                };
                if !Self::compatible_strips(sh, other, &c.frame, l.origin, m.origin) {
                    continue;
                }
                let phase = c.frame.x.dot(d.frame.y).atan2(c.frame.x.dot(d.frame.x)) / angle;
                // For travel shorter than a turn the start phases
                // lie in one period, but a chain of overlapping
                // strips can go all the way round. A strip shorter
                // than one pitch owns at most one lift at a height.
                let cycle = matches!(self.carve.motion, Motion::Turn { .. })
                    && (self.cycle.is_some() || outer.is_some())
                    && angle.abs() <= 2. * PI
                    && self.edge_of(s).is_some()
                    && self.edge_of(h).is_some();
                let periodic = cycle
                    || rise != 0.
                    && angle.abs() < 2. * PI
                    && self.edge_of(s).is_some()
                    && self.edge_of(h).is_some()
                    // Never convert a group containing a longer
                    // member: it may own several lifts at a height.
                    && (self.extra.contains_key(&h)
                        || !self.charts[..s].iter().flatten().any(|x| x.0 == h))
                    && [(sh, l.dir), (other, m.dir)]
                        .into_iter()
                        .all(|(strip, dir)| {
                            (strip.hi.y - strip.lo.y) * dir.norm() + SAME
                                < rise.abs() * 2. * PI / angle.abs()
                        });
                if !periodic && (phase.abs() >= 1.0 || self.extra.contains_key(&h)) {
                    continue;
                }
                // At the same angle the home strip has travelled
                // `phase` further in time. Subtract that extra rise
                // before projecting onto its axial parameter.
                let delta = l.origin - m.origin - c.frame.z * (phase * rise);
                let shift = Vec2::new(phase, delta.dot(m.dir) / m.dir.dot(m.dir));
                let scale = l.dir.dot(m.dir) / m.dir.dot(m.dir);
                // Each rim must coincide with the corresponding rim
                // or lie strictly inside the longer strip. In the
                // latter case keep the two corner neighbourhoods
                // disjoint even after fitting both rims. A partial
                // turn with unequal heights shares only after tracing:
                // the separate strips retain their finite time cuts.
                if cycle {
                    let ends = [sh.lo.y, sh.hi.y].map(|y| shift.y + scale * y);
                    let low = (ends[0].min(ends[1]) - other.lo.y) * m.dir.norm();
                    let high = (other.hi.y - ends[0].max(ends[1])) * m.dir.norm();
                    let fits = |gap: f64| {
                        gap.abs() <= FIT
                            || ((self.full_cycle() || outer.is_some()) && gap > SAME + 2. * FIT)
                    };
                    if !fits(low) || !fits(high) {
                        continue;
                    }
                }
                // At equal heights the two smooth ends can continue on
                // the same grazing surface. Splitting only the cylinder
                // there would start a crossing between tangent neighbours.
                // Keep their own charts unless the end orbits are distinct.
                if self.face_of(s).is_some()
                    && [sh.lo.y, sh.hi.y].into_iter().any(|y| {
                        let at = shift.y + scale * y;
                        [other.lo.y, other.hi.y]
                            .into_iter()
                            .any(|v| (at - v).abs() * m.dir.norm() <= SAME + 2. * round)
                    })
                {
                    continue;
                }
                // At a fixed time the difference of the two maps is
                // affine along the strip. Advancing both times applies
                // the same isometry, so the two ends bound it throughout.
                if (cycle || c.radius != d.radius || self.face_of(s).is_some())
                    && ![sh.lo.y, sh.hi.y].into_iter().all(|y| {
                        let q = Vec2::new(0., y);
                        sh.point(q)
                            .zip(other.point(shift + Vec2::new(0., scale * y)))
                            .is_some_and(|(p, r)| p.dist(r) <= round)
                    })
                {
                    continue;
                }
                let mut extra = None;
                if periodic {
                    let dt = 2. * PI / angle.abs();
                    extra = Some(Vec2::new(
                        dt,
                        -dt * rise * c.frame.z.dot(m.dir) / m.dir.dot(m.dir),
                    ));
                } else if (1.0 + phase.abs()) * angle.abs() >= 2.0 * PI {
                    // In the unrolled chart, one turn shifts the
                    // generator height by minus the pitch. When all
                    // strips together occupy less than one pitch, no
                    // other lift of a point belongs to the chart.
                    if rise == 0. || angle.abs() < 2. * PI {
                        continue;
                    }
                    let (mut lo, mut hi) = (other.lo.y, other.hi.y);
                    for (i, chart) in self.charts[..s].iter().enumerate() {
                        if chart.is_some_and(|(owner, _, _)| owner == h) {
                            let member = &self.sheets[i];
                            for q in [member.lo, member.hi] {
                                let y = self.in_home(i, q).y;
                                lo = lo.min(y);
                                hi = hi.max(y);
                            }
                        }
                    }
                    for y in [sh.lo.y, sh.hi.y] {
                        let at = shift.y + scale * y;
                        lo = lo.min(at);
                        hi = hi.max(at);
                    }
                    if (hi - lo) * m.dir.norm() + SAME >= rise.abs() * (2. * PI / angle.abs()) {
                        // Two strips shorter than a pitch can meet on
                        // at most two adjacent lifts. Require positive
                        // overlap with both and no other members.
                        let dt = -(2. * PI / angle.abs()).copysign(phase);
                        let dy = -dt * rise * c.frame.z.dot(m.dir) / m.dir.dot(m.dir);
                        let y0 = shift.y + scale * sh.lo.y;
                        let y1 = shift.y + scale * sh.hi.y;
                        let overlaps = |d: f64| {
                            other.hi.y.min(y0.max(y1) + d) - other.lo.y.max(y0.min(y1) + d) > SAME
                        };
                        if self.edge_of(s).is_none()
                            || self.charts.iter().flatten().any(|x| x.0 == h)
                            || (phase + dt).abs() >= 1.
                            || (other.hi.y - other.lo.y).max((y1 - y0).abs()) + SAME >= dy.abs()
                            || !overlaps(0.)
                            || !overlaps(dy)
                        {
                            continue;
                        }
                        extra = Some(Vec2::new(dt, dy));
                    }
                }
                let q = (sh.lo + sh.hi) * 0.5;
                let at = (other.lo + other.hi) * 0.5;
                let Some((a, b)) = self.outward(s, q).zip(self.outward(h, at)) else {
                    continue;
                };
                // Compare normal senses in the radial frames. The
                // midpoints can be more than a quarter turn apart.
                let radial =
                    |sh: &ExactSheet, q: Vec2, frame: &Frame| sh.point(q).map(|p| p - frame.origin);
                let Some((u, v)) = radial(sh, q, &c.frame).zip(radial(other, at, &d.frame)) else {
                    continue;
                };
                if a.dot(u) * b.dot(v) <= 0.0 {
                    continue;
                }
                self.charts[s] = Some((h, shift, scale));
                if let Some(delta) = extra {
                    self.extra.insert(h, delta);
                    self.extra.insert(s, -delta);
                }
                break;
            }
            if self.charts[s].is_none() {
                homes.entry(c.radius.to_bits()).or_default().push(s);
            }
        }
    }

    // A straight edge translated across a parallel edge can cover
    // the same plane for a whole interval. In coordinates (time,
    // distance along the edge) their domains are two rectangles.
    // Share the chart so only the outside of their union is traced.
    fn sliding_strips(&mut self, d: Vec3) {
        let strip = |s| {
            let e = &self.edges[self.edge_of(s)?];
            let Curve::Line(line) = &e.curve else {
                return None;
            };
            // Both normals must be constant along the generator.
            if !e.faces.iter().all(|&f| match &self.faces[f].surface {
                Surface::Plane(_) => true,
                Surface::Cylinder(c) => line.dir.cross(c.frame.z) == Vec3::ZERO,
                _ => false,
            }) {
                return None;
            }
            let sh = &self.sheets[s];
            let q = (sh.lo + sh.hi) * 0.5;
            self.local(s, q).then_some((line, self.outward(s, q)?))
        };
        let mut homes = Vec::new();
        let mut charts = Vec::new();
        for (s, sh) in self.sheets.iter().enumerate() {
            let Some((line, out)) = strip(s) else {
                continue;
            };
            let n = d.cross(line.dir);
            if n.norm2() == 0. {
                continue;
            }
            let found = homes.iter().find_map(|&h| {
                let (m, normal) = strip(h)?;
                if (line.dir != m.dir && line.dir != -m.dir) || out.dot(normal) <= 0. {
                    return None;
                }
                let delta = line.origin - m.origin;
                let axis = d.cross(m.dir);
                let dt = delta.cross(m.dir).dot(axis) / axis.norm2();
                let dy = (delta - d * dt).dot(m.dir) / m.dir.norm2();
                let scale = if line.dir == m.dir { 1. } else { -1. };
                let other = &self.sheets[h];
                let [lo, hi] = [sh.lo.y, sh.hi.y].map(|y| dy + scale * y);
                if dt.abs() >= 1. || hi.max(lo).min(other.hi.y) <= hi.min(lo).max(other.lo.y) {
                    return None;
                }
                // The translation is identical and each generator
                // affine. The two endpoint errors bound the gap over
                // the whole strip, including rounded source trims.
                for y in [sh.lo.y, sh.hi.y] {
                    let p = sh.point(Vec2::new(0., y))?;
                    let r = other.point(Vec2::new(dt, dy + scale * y))?;
                    if p.dist(r) > FIT {
                        return None;
                    }
                }
                Some((h, Vec2::new(dt, dy), scale))
            });
            if let Some(chart) = found {
                charts.push((s, chart));
            } else {
                homes.push(s);
            }
        }
        for (s, chart) in charts {
            self.charts[s] = Some(chart);
        }
    }
}
