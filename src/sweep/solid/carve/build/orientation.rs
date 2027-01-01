//! Orient each half of a trace with its exposed side on the left.

use super::*;

impl Net<'_> {
    /// The outward normal of the wall at sheet `s`'s point `q`: square to the sheet, to the side
    /// the body's own normals there point.
    pub(super) fn outward(&self, s: usize, q: Vec2) -> Option<Vec3> {
        let sh = &self.sheets[s];
        let (tau, y) = sh.generator(q)?;
        if let SheetMap::Cap {
            surface: Surface::Cylinder(c),
            out,
            ..
        } = &sh.map
            && self.face_of(s).is_none()
        {
            let r = y - c.frame.origin;
            return Some(
                sh.motion
                    .rate(tau)
                    .0
                    .vector((r - c.frame.z * r.dot(c.frame.z)).unit()? * *out),
            );
        }
        if (self.plane_owner(s) || self.angular_strip(s).is_some())
            && let SheetMap::Cap {
                surface: Surface::Sphere(ball),
                out,
                ..
            } = &sh.map
        {
            return Some(
                sh.motion
                    .rate(tau)
                    .0
                    .vector((y - ball.frame.origin).unit()? * *out),
            );
        }
        if self.plane_owner(s)
            && let SheetMap::Cap {
                surface: Surface::Plane(p),
                out,
                ..
            } = &sh.map
        {
            return Some(sh.motion.rate(tau).0.vector(p.frame.z * *out));
        }
        let n = match (self.face_of(s), self.edge_of(s)) {
            (Some(f), _) => self.normal(f, y),
            (_, Some(e)) => {
                // Square to the edge and to the point's velocity through the body's frame, on
                // the side the two faces' normals span.
                let ed = &self.edges[e];
                let (_, t) = ed.curve.d1(q.y);
                let n = t.cross(sh.motion.body_twist(tau).at(y));
                let out = self.normal(ed.faces[0], y) + self.normal(ed.faces[1], y);
                if n.dot(out) < 0.0 { -n } else { n }
            }
            _ => return None,
        };
        Some(sh.motion.rate(tau).0.vector(n))
    }

    /// The parameters of `z` on one side of the curve, sought from `near`.
    /// At a cycle seam the sheet identifies the opposite end unless both
    /// sides use the same sheet. Only then does the second use decide.
    pub(in super::super) fn on_side(
        &self,
        curve: &WallCurve,
        side: usize,
        sheet: usize,
        z: &Node,
        near: Option<Vec2>,
    ) -> Option<Vec2> {
        let sys = curve.sys;
        if (self.plane_owner(sheet) || self.angular_strip(sheet).is_some())
            && let SheetMap::Cap { surface, tau, .. } = &self.sheets[sheet].map
        {
            let q = surface.project(self.carve.pose(*tau).inverse().point(z.p));
            return Some(self.beside(sheet, q, near.unwrap_or(Vec2::ZERO)));
        }
        match sys {
            Sys::Cross(..) => Some(z.q[side]),
            // For edge strips `flanks` puts the opposite time second.
            // Closing a narrow tip replaces a neighbour but preserves
            // the surviving half's side. Keep its original time lift.
            // Distinct grazing strips put the partner first instead.
            Sys::On(s, Con::Tau(end))
                if self.cycles_at(z.p)
                    && (s != sheet
                        || (side == 1
                            && (self.edge_of(s).is_some()
                                || curve.beside.as_slice() == [s, s])))
                    && matches!(
                        (&self.sheets[s].map, &self.sheets[sheet].map),
                        (SheetMap::Graze { .. }, SheetMap::Graze { .. })
                            | (SheetMap::Edge { .. }, SheetMap::Edge { .. })
                    ) =>
            {
                self.across_cycle(sheet, z.p, end, near)
            }
            Sys::On(s, _) if s == sheet => {
                let far = self.far_side(sys, z.q[0]).filter(|_| side == 1);
                // Its angle about the pole is told but for whole turns.
                let far = far.map(|q| near.map_or(q, |near| self.beside(s, q, near)));
                Some(far.unwrap_or(z.q[0]))
            }
            Sys::On(s, Con::Tau(_))
                if self
                    .face_of(s)
                    .is_some_and(|f| self.faces[f].ridge.is_some())
                    && matches!(self.sheets[sheet].map, SheetMap::Cap { .. }) =>
            {
                // At the tip the point has no longitude. The incident
                // grazing chart retains the limiting longitude.
                let q = self.sheets[s].face_uv(z.q[0])?;
                Some(near.map_or(q, |n| self.beside(sheet, q, n)))
            }
            Sys::On(s, _) => {
                let (tau, y) = self.sheets[s].generator(z.q[0])?;
                self.inverse(sheet, tau, y, near)
            }
        }
    }

    /// The parameters on `sheet` of curve `c`'s points, one of its two sides.
    pub(super) fn along(&self, c: usize, side: usize, sheet: usize) -> Option<Vec<Vec2>> {
        let cv = &self.curves[c];
        let mut out: Vec<Vec2> = Vec::new();
        for z in &cv.nodes {
            out.push(self.on_side(cv, side, sheet, z, out.last().copied())?);
        }
        Some(out)
    }

    // At a radial extremum of a circular core the parallel and the
    // meridian both use the direction from the core centre to the
    // extremum. At the near extremum this points *through* the turn
    // axis when the axis lies inside the core circle. The annulus
    // then extends away from the core centre, and the exposed half
    // of the meridian faces back towards it. Reverse both sides.
    fn reversed_fold(&self, s: usize, y: Point3) -> bool {
        let SheetMap::Graze {
            surface: Surface::Torus(t),
            form: ClosedForm::Meridian { .. },
            ..
        } = &self.sheets[s].map
        else {
            return false;
        };
        let Motion::Turn { origin, .. } = *self.carve.motion else {
            return false;
        };
        let Some(k) = moving::level_turn(t, self.carve.motion) else {
            return false;
        };
        let arm = (t.frame.origin - origin).cross(k);
        self.full_cycle() && arm.norm() < t.major && arm.dot((y - t.frame.origin).cross(k)) < 0.
    }

    /// Whether the wall on the sheet at `side` of curve `c`, of the two in `flanks`, lies on the left of
    /// the curve as its points run, at the middle of its step `k`.
    fn wall_left(&self, c: usize, flanks: &[usize], side: usize, k: usize) -> Option<bool> {
        let (sheet, other) = (flanks[side], flanks[1 - side]);
        let sys = self.curves[c].sys;
        let (a, b) = (&self.curves[c].nodes[k], &self.curves[c].nodes[k + 1]);
        let z = self.onto(
            sys,
            [a.q[0].lerp(b.q[0], 0.5), a.q[1].lerp(b.q[1], 0.5)],
            &[],
        )?;
        let (mut r, x) = self.tangent(sys, &z)?;
        if x.dot(b.p - a.p) < 0.0 {
            r = r.map(|r| -r);
        }
        // A folded ruling uses one plane on both sides of the
        // stationary circle. Its inner arc faces out radially,
        // the rims face in, and the time cuts face into the turn.
        if self.plane_owner(sheet)
            && let Sys::On(_, on) = sys
            && matches!(
                self.faces[self.face_of(sheet)?].surface,
                Surface::Cylinder(_)
            )
            && let Motion::Turn {
                axis,
                origin,
                from,
                to,
            } = *self.carve.motion
        {
            let k = axis.unit()?;
            let radial = z.p - origin - k * (z.p - origin).dot(k);
            let inward = match on {
                Con::Tau(t) => k.cross(radial) * ((0.5 - t) * (to - from)),
                Con::Par(_) => radial,
                _ => -radial,
            };
            let dot = k.cross(b.p - a.p).dot(inward);
            return (dot != 0.).then_some(dot > 0.);
        }
        if self.plane_owner(other)
            && let Sys::On(s, Con::Par(_)) = sys
            && matches!(
                self.sheets[s].map,
                SheetMap::Graze {
                    form: ClosedForm::Circle,
                    ..
                }
            )
            && let Motion::Turn { axis, origin, .. } = *self.carve.motion
        {
            let (_, _, v) = self.sheets[s].d1(z.q[0])?;
            let k = axis.unit()?;
            let dot = (z.p - origin).cross(k).dot(v.cross(k)) * r[0].x;
            return (dot != 0.).then_some(dot < 0.);
        }
        if self.plane_owner(sheet)
            && let Sys::On(s, _) = sys
        {
            let Surface::Torus(t) = &self.faces[self.face_of(s)?].surface else {
                return None;
            };
            let (tau, y) = self.sheets[s].generator(z.q[0])?;
            let center = t.frame.origin;
            let u = y - center;
            let mut inward = self
                .carve
                .pose(tau)
                .vector(t.frame.z * u.dot(t.frame.z) - u);
            if self.reversed_fold(s, y) {
                inward = -inward;
            }
            if let Sys::On(_, Con::Tau(end)) = sys
                && u.dot(self.carve.motion.steady()?.at(center)) * (2. * end - 1.) < 0.
            {
                inward = -inward
            }
            let q = self.sheets[sheet].map.clone();
            let SheetMap::Cap { surface, tau, .. } = q else {
                return None;
            };
            let (_, a, b) =
                self.sheets[sheet].d1(surface.project(self.carve.pose(tau).inverse().point(z.p)))?;
            let forward = if x.dot(self.curves[c].nodes[k + 1].p - self.curves[c].nodes[k].p) > 0. {
                x
            } else {
                -x
            };
            let dot = a.cross(b).cross(forward).dot(inward);
            return (dot != 0.).then_some(dot > 0.);
        }
        if let Sys::On(s, Con::Par(_)) = sys
            && matches!(
                self.sheets[s].map,
                SheetMap::Graze {
                    form: ClosedForm::Meridian { .. },
                    ..
                }
            )
            && matches!(
                self.sheets[other].map,
                SheetMap::Graze {
                    form: ClosedForm::Meridian { .. },
                    ..
                }
            )
        {
            let (t, y) = self.sheets[s].generator(z.q[0])?;
            return self.crease_left(sheet, other, y, t, r[0].x);
        }
        if self.plane_owner(other)
            && let Sys::On(s, Con::Par(v)) = sys
        {
            let (_, y) = self.sheets[s].generator(z.q[0])?;
            return Some((-v.sin() * r[0].x > 0.) != self.reversed_fold(s, y));
        }
        if let (Some(f), Sys::On(..)) = (self.held_face(sheet), sys) {
            // What the held face covers lies to the side its own border's inside does.
            let c = self.contacts(sys, &z)?[0];
            let (tau, y) = (c.tau, c.y);
            let sh = &self.sheets[sheet];
            let (_, u, v) = sh.d1(self.inverse(sheet, tau, y, None)?)?;
            let x = if x.dot(b.p - a.p) < 0.0 { -x } else { x };
            // Left of `x` as the sheet's parameters run.
            let left = u.cross(v).cross(x);
            // At a vertex the held face can extend on both sides of
            // the path. Orient its trim by the adjoining swept edge.
            // If the edge leaves towards the outside of the plane,
            // the join is reentrant and the plane extends out of the
            // edge sheet. Otherwise it extends into that sheet.
            if let Sys::On(_, Con::Par(_)) = sys
                && matches!(sh.motion, Motion::Slide(_) | Motion::Turn { .. })
                && matches!(self.faces[f].surface, Surface::Plane(_))
                && let Some(e) = self.edge_of(other)
                && let Some(q) = self.inverse(other, tau, y, None)
            {
                let ed = &self.edges[e];
                let t = q.y;
                let (_, tangent) = ed.curve.d1(t);
                let slope = tangent.dot(self.normal(f, y));
                // A transverse circular trim has the same local side
                // as its tangent. Require a unique end on the finite
                // arc: the other lift can have the opposite departure.
                let transverse = match &ed.curve {
                    Curve::Line(_) => true,
                    Curve::Circle(c) => {
                        let at = |v: f64| {
                            (t - v).abs() * c.radius <= FIT && ed.curve.eval(v).dist(y) <= FIT
                        };
                        at(ed.range.0) != at(ed.range.1)
                            && slope.abs() > tol::TANGENT * tangent.norm()
                    }
                    _ => false,
                };
                if transverse {
                    let leaves = slope * (ed.range.0 + ed.range.1 - 2. * t);
                    let d = left.dot(self.outward(other, q)?) * leaves;
                    if d != 0. {
                        return Some(d > 0.);
                    }
                }
            }
            let f = self.covers(f, y).unwrap_or(f);
            let d = left.dot(sh.motion.rate(tau).0.vector(self.inward(f, y)));
            return (d != 0.0).then_some(d > 0.0);
        }
        if self.cycles_at(z.p)
            && let Sys::On(s, Con::Tau(end)) = sys
            && (sheet != s || (side == 1 && other == s))
            && matches!(
                (&self.sheets[s].map, &self.sheets[sheet].map),
                (SheetMap::Graze { .. }, SheetMap::Graze { .. })
                    | (SheetMap::Edge { .. }, SheetMap::Edge { .. })
            )
        {
            let q = self.across_cycle(sheet, z.p, end, None)?;
            let (_, _, v) = self.sheets[sheet].d1(q)?;
            let dot = v.dot(b.p - a.p) * (0.5 - end);
            return (dot != 0.).then_some(dot > 0.);
        }
        // The curve's way, and the way to its left, in the sheet's parameters.
        let (q, way) = match sys {
            Sys::Cross(..) => (z.q[side], r[side]),
            Sys::On(s, _) => {
                let (tau, y) = self.sheets[s].generator(z.q[0])?;
                let far = self.far_side(sys, z.q[0]).filter(|_| side == 1);
                let own = s == sheet && far.is_none();
                let q = match far {
                    Some(q) => q,
                    None if own => z.q[0],
                    None => self.inverse(sheet, tau, y, None)?,
                };
                let (g, h) = (self.sheets[s].generator_jet(z.q[0])?, r[0]);
                if own {
                    (q, h)
                } else {
                    // The body point's and the instant's way along the curve, read on the sheet.
                    let dy = g.1.d1(0) * h.x + g.1.d1(1) * h.y;
                    let dt = g.0.grad()[0] * h.x + g.0.grad()[1] * h.y;
                    let (t2, y2) = self.sheets[sheet].generator_jet(q)?;
                    let (u, v) = (y2.d1(0), y2.d1(1));
                    let (tu, tv) = (t2.grad()[0], t2.grad()[1]);
                    // Least squares over the instant and the body point together.
                    let (uu, uv, vv) = (u.dot(u) + tu * tu, u.dot(v) + tu * tv, v.dot(v) + tv * tv);
                    let (du, dv) = (u.dot(dy) + tu * dt, v.dot(dy) + tv * dt);
                    let det = uu * vv - uv * uv;
                    (
                        q,
                        Vec2::new((vv * du - uv * dv) / det, (uu * dv - uv * du) / det),
                    )
                }
            }
        };
        let left = Vec2::new(-way.y, way.x);
        let sh = &self.sheets[sheet];
        let (_, y) = sh.generator(q)?;
        let g = sh.generator_jet(q)?.1;
        let dy = g.d1(0) * left.x + g.d1(1) * left.y;
        let v = match sys {
            // Out of the other sheet's solid.
            Sys::Cross(..) => {
                let (_, u, v) = sh.d1(q)?;
                (u * left.x + v * left.y).dot(self.outward(other, z.q[1 - side])?)
            }
            Sys::On(s, on) => match (&sh.map, on) {
                // On the side of the instant a face beside it is held where the rates differ in sign.
                (SheetMap::Edge { .. }, Con::Tau(at))
                    if at > 0. && at < 1. && self.stood(self.edge_of(sheet)?, at).is_some() =>
                {
                    let e = self.edge_of(sheet)?;
                    let f = self.stood(e, at)?;
                    let rate = |f: usize| Some(self.con(sheet, q, Con::Rate(f))?.0);
                    let g = self.other(e, f);
                    -sh.instant(q)?.1.dot(left) * rate(f)? * rate(g)? * self.sense(g, at)
                }
                // Into the motion from its end.
                (
                    SheetMap::Edge { .. } | SheetMap::Graze { .. },
                    Con::Tau(end) | Con::CapBranch(end, _),
                ) => sh.instant(q)?.1.dot(left) * (0.5 - end),
                // Into what the sheet is the chart of from a side of it, the one beyond's too.
                (SheetMap::Graze { .. }, Con::Cut(_, _, more)) => {
                    let first = sheet == s && !(side == 1 && self.meets_itself(sys));
                    let into = if first == more { -1.0 } else { 1.0 };
                    self.con(sheet, q, on)?.1.dot(left) * into
                }
                // Along the edge from its corner.
                // Par belongs to the source edge, not to this grazing
                // circle. The left displacement in body space enters
                // the spherical corner iff it enters both trims.
                (
                    SheetMap::Graze {
                        surface: Surface::Sphere(_),
                        ..
                    },
                    Con::Par(_),
                ) if self.edge_of(s).is_some() && self.held_face(other).is_some() => {
                    let f = self.face_of(sheet)?;
                    let vertex = self.corner_at(s, on)?;
                    let mut sides = self.verts[vertex]
                        .edges
                        .iter()
                        .copied()
                        .filter(|&e| self.edges[e].faces.contains(&f))
                        .map(|e| self.into(f, e, y).dot(dy));
                    let (a, b) = (sides.next()?, sides.next()?);
                    let same_side = a * b > 0.;
                    if sides.next().is_some() || !same_side {
                        return None;
                    }
                    a
                }
                // At the end of a grazing ruling, Par is the angle
                // of the rim. The barrel's coordinate is height.
                (
                    SheetMap::Graze {
                        surface: Surface::Cylinder(_),
                        ..
                    },
                    Con::Par(_),
                ) if self.edge_of(s).is_some() && self.held_face(other).is_some() => {
                    left.y * (sh.lo.y + sh.hi.y - 2.0 * q.y)
                }
                (SheetMap::Graze { .. }, Con::Par(v)) => left.y * (sh.lo.y + sh.hi.y - 2.0 * v),
                (_, Con::Par(_)) => {
                    let e = &self.edges[self.edge_of(sheet)?];
                    left.y * (0.5 * (e.range.0 + e.range.1) - q.y)
                }
                // Where the edge's two faces' rates differ in sign.
                (
                    SheetMap::Edge {
                        curve: Curve::Circle(c),
                    },
                    Con::Rate(_) | Con::Part(..),
                ) if self.zone_axis(sheet).is_some() => {
                    // At an extremum of height its second derivative
                    // determines the side on which height increases.
                    (c.frame.origin - y).dot(self.zone_axis(sheet)?) * left.y
                }
                (SheetMap::Edge { .. }, Con::Rate(f) | Con::Part(f, _)) => {
                    let e = self.edge_of(sheet)?;
                    let (_, slope) = self.con(sheet, q, Con::Rate(f))?;
                    let g = self.other(e, f);
                    let (other, second) = self.con(sheet, q, Con::Rate(g))?;
                    // A partition can end a straight edge at its
                    // radial minimum. Both plane rates then vanish.
                    // They are affine along the edge, so opposite
                    // slopes give a flank on its finite side alone.
                    let (a, b) = self.edges[e].range;
                    if other == 0.
                        && (q.y == a || q.y == b)
                        && matches!(sh.motion, Motion::Turn { .. })
                        && matches!(
                            sh.map,
                            SheetMap::Edge {
                                curve: Curve::Line(_)
                            }
                        )
                        && [f, g]
                            .into_iter()
                            .all(|i| matches!(self.faces[i].surface, Surface::Plane(_)))
                        && slope.y * second.y < 0.
                    {
                        left.y * (0.5 * (a + b) - q.y)
                    } else {
                        -slope.dot(left) * other * self.sense(f, q.x) * self.sense(g, q.x)
                    }
                }
                // Into the face from its edge.
                (SheetMap::Cap { .. }, Con::Tau(_)) if self.edge_of(s).is_some() => {
                    dy.dot(self.into(self.face_of(sheet)?, self.edge_of(s)?, y))
                }
                // A grazing line on a trim can leave the adjacent
                // face as the cap. Its interior is across the trim,
                // independent of the slope of its own normal rate.
                (SheetMap::Cap { .. }, Con::Tau(_)) if self.face_of(s) != self.face_of(sheet) => {
                    let f = self.face_of(sheet)?;
                    let g = self.face_of(s)?;
                    let mut edges = self.faces[f]
                        .edges
                        .iter()
                        .copied()
                        .filter(|&e| self.other(e, f) == g && self.on_edge(e, y));
                    let e = edges.next()?;
                    if edges.next().is_some() {
                        return None;
                    }
                    dy.dot(self.into(f, e, y))
                }
                (SheetMap::Graze { .. }, Con::Rate(_) | Con::Part(..)) => {
                    dy.dot(self.into(self.face_of(sheet)?, self.edge_of(s)?, y))
                }
                // Where the motion leaves the face behind.
                (SheetMap::Cap { tau, .. }, Con::Tau(_) | Con::CapBranch(..)) => {
                    let f = self.face_of(sheet)?;
                    let (_, slope) = self.con(sheet, q, Con::Rate(f))?;
                    slope.dot(left) * self.leaves(f, *tau)
                }
                _ => return None,
            },
        };
        (v != 0.0 && v.is_finite()).then_some(v > 0.0)
    }

    /// Every curve's two halves, each on one of the sheets beside it with the wall on its left.
    pub(super) fn halves(&self) -> Result<Vec<Half>> {
        let mut out = Vec::new();
        for (c, cv) in self.curves.iter().enumerate() {
            let lost = |why: &str| unsupported(&format!("the curve {}: {why}", self.title(cv.sys)));
            let (k, _) = self
                .middle(cv.sys, &cv.nodes)
                .ok_or_else(|| lost("no middle"))?;
            let flanks = &cv.beside;
            if flanks.len() != 2 {
                return Err(lost("it does not part two sheets"));
            }
            for side in 0..2 {
                let s = flanks[side];
                let left = self
                    .wall_left(c, flanks, side, k)
                    .ok_or_else(|| lost("no side of it is the wall's"))?;
                let mut pts = self
                    .along(c, side, s)
                    .ok_or_else(|| lost("not on its own sheet"))?;
                let left = if let Some(zone) = self.partial_zone(s) {
                    let forward = zone.forward(pts[k].lerp(pts[k + 1], 0.5));
                    for q in &mut pts {
                        *q = zone.lift(*q);
                    }
                    left == (forward || matches!(cv.sys, Sys::On(_, Con::Part(..) | Con::Rate(_))))
                } else if let Some((_, _, scale)) = self.charts[s] {
                    for q in &mut pts {
                        *q = self.in_home(s, *q);
                    }
                    left == (scale > 0.0)
                } else {
                    left
                };
                if !left {
                    pts.reverse();
                }
                out.push(Half {
                    curve: c,
                    sheet: self.home(s),
                    side: Some(side),
                    forward: left,
                    pts,
                });
            }
        }
        Ok(out)
    }

    // The two rims have opposite zero longitudes. Use the turn
    // direction as north, so that time increases longitude on
    // both. Only the traced arcs become trims: the gap near each
    // pole remains open until the actual half turn.
    pub(super) fn spherical_strips(&mut self, halves: &mut [Half]) -> Result<()> {
        let Motion::Turn {
            origin,
            axis,
            from,
            to,
        } = *self.carve.motion
        else {
            return Ok(());
        };
        let Some(([a, b], _, _, _)) = (0..self.sheets.len()).find_map(|s| self.paired_zone(s))
        else {
            return Ok(());
        };
        let lost = || unsupported("unresolved opposite spherical strips");
        let k = axis.unit().ok_or_else(lost)? * (to - from).signum();
        let mut sh = self.sheets[a].clone();
        let SheetMap::Edge {
            curve: Curve::Circle(c),
        } = &sh.map
        else {
            return Err(lost());
        };
        let hub = origin + k * (c.frame.origin - origin).dot(k);
        let arm = c.frame.origin - hub;
        let frame = Frame::new(hub, k, arm)?;
        let radius = arm.norm().hypot(c.radius);
        let sphere = Surface::Sphere(crate::geom::Sphere { frame, radius });
        let mut bounds: Option<(Vec2, Vec2)> = None;
        for half in halves.iter_mut().filter(|h| [a, b].contains(&h.sheet)) {
            let source = &self.sheets[half.sheet];
            let SheetMap::Edge {
                curve: Curve::Circle(r),
            } = &source.map
            else {
                return Err(lost());
            };
            let radial = (r.frame.origin - hub).unit().ok_or_else(lost)?;
            let offset = if half.sheet == a { 0. } else { PI };
            for q in &mut half.pts {
                let v = r.frame.x * (r.radius * q.y.cos()) + r.frame.y * (r.radius * q.y.sin());
                let angle = v.dot(k.cross(radial)).atan2(arm.norm()) + offset;
                let uv = Vec2::new((to - from).abs() * q.x + angle, (v.dot(k) / radius).asin());
                let p = self.carve.pose(0.).point(sphere.eval(uv.x, uv.y));
                if source.point(*q).is_none_or(|x| x.dist(p) > FIT) {
                    return Err(lost());
                }
                *q = uv;
                let (lo, hi) = bounds.get_or_insert((*q, *q));
                *lo = Vec2::new(lo.x.min(q.x), lo.y.min(q.y));
                *hi = Vec2::new(hi.x.max(q.x), hi.y.max(q.y));
            }
            if r.frame.z.dot(radial) < 0. {
                half.pts.reverse();
                half.forward = !half.forward;
            }
            half.sheet = self.sheets.len();
        }
        (sh.lo, sh.hi) = bounds.ok_or_else(lost)?;
        sh.map = SheetMap::Cap {
            surface: sphere,
            tau: 0.,
            out: 1.,
        };
        self.assembly_sheet(a, sh);
        Ok(())
    }

    // Two overlapping lifts cover a whole longitude. Change from
    // (time, generator parameter) to (angle, height) after tracing,
    // so that the shared cylinder has its ordinary angular period.
    pub(in super::super) fn periodic_strips(&mut self, halves: &mut [Half]) -> Result<()> {
        if self.extra.is_empty() {
            return Ok(());
        }
        for h in 0..self.sheets.len() {
            if !self.extra.contains_key(&h) || self.home(h) != h {
                continue;
            }
            let mut sh = self.sheets[h].clone();
            let Some((c, angle, line)) = Self::axial(&sh) else {
                return Err(unsupported("missing axial strip"));
            };
            let rise = match sh.motion {
                Motion::Screw { screw, from, to } => screw.rise * (to - from),
                Motion::Turn { .. } => 0.,
                _ => return Err(unsupported("missing strip pitch")),
            };
            let height = (line.origin - c.frame.origin).dot(c.frame.z);
            let scale = line.dir.dot(c.frame.z);
            let q = (sh.lo + sh.hi) * 0.5;
            let pose = sh.motion.rate(q.x).0;
            let arm = pose.vector(line.origin - c.frame.origin);
            let out = self
                .outward(h, q)
                .ok_or_else(|| unsupported("no strip normal"))?
                .dot(arm)
                .signum();
            let uv = |q: Vec2| Vec2::new(angle * q.x, height + rise * q.x + scale * q.y);
            let mut bounds: Option<(Vec2, Vec2)> = None;
            for half in halves.iter_mut().filter(|a| a.sheet == h) {
                for q in &mut half.pts {
                    *q = uv(*q);
                    let (lo, hi) = bounds.get_or_insert((*q, *q));
                    *lo = Vec2::new(lo.x.min(q.x), lo.y.min(q.y));
                    *hi = Vec2::new(hi.x.max(q.x), hi.y.max(q.y));
                }
                if angle * scale < 0. {
                    half.pts.reverse();
                    half.forward = !half.forward;
                }
                half.sheet = self.sheets.len();
            }
            let Some(span) = bounds else { continue };
            (sh.lo, sh.hi) = span;
            sh.map = SheetMap::Cap {
                surface: Surface::Cylinder(c),
                tau: 0.,
                out,
            };
            self.assembly_sheet(h, sh);
        }
        Ok(())
    }

    /// Whether curve `c` is a seam, which parts a region from itself ([`Net::joined`]).
    pub(in super::super) fn is_seam(&self, c: usize) -> bool {
        let curve = &self.curves[c];
        matches!(curve.sys, Sys::On(_, Con::Line { .. }))
            || (self.cycle.is_some()
                && self.full_cycle()
                && matches!(curve.sys, Sys::On(s,Con::Tau(0.)) if curve.beside.as_slice()==[s,s]))
    }

    /// The corners a half starts and ends at.
    pub(in super::super) fn ends(&self, h: &Half) -> [usize; 2] {
        let e = self.curves[h.curve].ends;
        if h.forward { e } else { [e[1], e[0]] }
    }
}
