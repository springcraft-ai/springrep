//! Separate branches at tangencies, folds and pinches.

use super::*;

impl Net<'_> {
    /// The two points where the places face `f`, a cylinder's, stands at at the motion's two ends touch,
    /// where they do: two cylinders of one radius whose axes meet do so at the two points square to
    /// both axes. Any curve that both places take part in has more branches than two there.
    pub(super) fn ends_touch(&self, f: usize) -> Option<[Point3; 2]> {
        let Surface::Cylinder(c) = &self.faces[f].surface else {
            return None;
        };
        let [(p, a), (q, b)] = [self.carve.span.0, self.carve.span.1].map(|t| {
            let at = self.carve.pose(t);
            (at.point(c.frame.origin), at.vector(c.frame.z))
        });
        let n = a.cross(b);
        let sine = n.norm();
        if sine <= tol::ANGULAR || (q - p).dot(n / sine).abs() > tol::LINEAR {
            return None;
        }
        let met = p + a * ((q - p).cross(b).dot(n) / (sine * sine));
        let out = n * (c.radius / sine);
        Some([met + out, met - out])
    }

    /// The points where the two places that a face stands at at the motion's ends touch, on
    /// their crossing `sys`, each with the ways its two branches run through it.
    ///
    /// Two cylinders of one radius whose axes meet, along `a` and `b`, hold one another's points in
    /// the two planes that bisect them, across `a − b` and `a + b`: they cross in two ellipses, which
    /// meet where the cylinders touch, square to both axes, and at right angles, as those planes do.
    pub(super) fn touches(&self, sys: Sys) -> Vec<(Node, [Vec3; 2])> {
        let Sys::Cross(i, j) = sys else {
            return Vec::new();
        };
        let end = |s: usize| match (&self.sheets[s].map, self.face_of(s)) {
            (SheetMap::Cap { tau, .. }, Some(f)) if !self.faces[f].held => Some((f, *tau)),
            _ => None,
        };
        let Some(((f, s), (g, t))) = end(i).zip(end(j)) else {
            return Vec::new();
        };
        let (from, to) = self.carve.span;
        if f != g || s.min(t) != from || s.max(t) != to {
            return Vec::new();
        }
        if let Surface::Torus(ring) = &self.faces[f].surface
            && self.faces[f].edges.is_empty()
            && self.faces[f].out > 0.
            && let crate::sweep::Motion::Slide(d) = self.carve.motion
            && (from, to) == (0., 1.)
        {
            use crate::sweep::solid::grazing::FIT;
            // In the bisecting plane let h measure distance along the
            // common axis and y along its perpendicular. At the inner
            // equator the crossing obeys y²=(R−sqrt(r²−h²))²−(R−r)².
            // The two null lines of its quadratic part have slopes
            // ±sqrt((R−r)/r). Near misses have different topology.
            let a = ring.major - ring.minor;
            let k = ring.frame.z;
            if a > 0.
                && inner_touch(*d, k, ring.major, ring.minor)
                && let Some(l) = k.cross(*d).unit()
            {
                let p = ring.frame.origin + *d * 0.5;
                let q = |i, t: f64| self.inverse(i, t, p - *d * t, None);
                let v = l * a.sqrt();
                let h = k * ring.minor.sqrt();
                if let (Some(x), Some(y), Some(one), Some(two)) =
                    (q(i, s), q(j, t), (h + v).unit(), (h - v).unit())
                    && self.sheets[i].point(x).is_some_and(|a| a.dist(p) <= FIT)
                    && self.sheets[j].point(y).is_some_and(|a| a.dist(p) <= FIT)
                {
                    return vec![(Node { p, q: [x, y] }, [one, two])];
                }
            }
        }
        let (Some(at), Surface::Cylinder(c)) = (self.ends_touch(f), &self.faces[f].surface) else {
            return Vec::new();
        };
        let [a, b] = [s, t].map(|t| self.carve.pose(t).vector(c.frame.z));
        let n = a.cross(b);
        let ways = [(a - b).cross(n).unit(), (a + b).cross(n).unit()];
        let [Some(u), Some(v)] = ways else {
            return Vec::new();
        };
        at.into_iter()
            .filter_map(|p| {
                let q = |k: usize, t: f64| {
                    self.inverse(k, t, self.carve.pose(t).inverse().point(p), None)
                };
                let mut w = self.node(sys, [q(i, s)?, q(j, t)?])?;
                w.p = p;
                Some((w, [u, v]))
            })
            .collect()
    }

    /// The ways of the branches of `sys` through `p`, where `p` is one of [`Net::touches`].
    pub(in super::super) fn touching(&self, sys: Sys, p: Point3) -> Option<[Vec3; 2]> {
        let of = self.touches(sys).into_iter();
        of.filter(|(w, _)| w.p.dist(p) <= SAME).map(|x| x.1).next()
    }

    /// Joining two cap regions through a point needs exact incidence.
    /// `touches` proves this for inner equators, whereas `ends_touch`
    /// accepts cylinder axes that miss by up to the linear tolerance.
    pub(in super::super) fn exact_saddle(&self, sys: Sys, p: Point3) -> bool {
        let Sys::Cross(i, _) = sys else {
            return false;
        };
        self.face_of(i)
            .is_some_and(|f| matches!(self.faces[f].surface, Surface::Torus(_)))
            && self.touching(sys, p).is_some()
    }

    /// The place among [`Net::touches`] that the curve comes to from `z` the way `way` within a step of
    /// the stated resolution, by the parameters nearest those of `z`.
    pub(super) fn touch_ahead(&self, sys: Sys, z: &Node, way: Vec3) -> Option<Node> {
        let (mut w, _) = self.touches(sys).into_iter().find(|(w, _)| {
            let d = w.p - z.p;
            d.norm() <= self.side && d.dot(way) > std::f64::consts::FRAC_1_SQRT_2 * d.norm()
        })?;
        for (k, s) in self.sheets_of(sys).into_iter().enumerate() {
            let c = self.contacts(sys, &w)?[k];
            w.q[k] = self.inverse(s, c.tau, c.y, Some(z.q[k]))?;
        }
        (w.p.dist(z.p) > SAME).then_some(w)
    }

    /// Where the curve crosses the border `c` of its sheet `i` between `z` and `n`, the border's
    /// values at which differ in sign. Newton's method may find the border's zero in another place:
    /// then the step is halved, the half kept on whose ends the signs differ, until it finds one
    /// between the two. The height over a face changes no faster than its point moves, so one that
    /// does has jumped, from one of the face's nearest places to another, and is not crossed.
    pub(super) fn crossed(
        &self,
        sys: Sys,
        (mut z, mut a): (Node, f64),
        (mut n, mut b): (Node, f64),
        (i, c): (usize, Con),
    ) -> Crossed {
        let s = self.sheets_of(sys)[i];
        for _ in 0..HALVINGS {
            let share = a / (a - b);
            let guess = [z.q[0].lerp(n.q[0], share), z.q[1].lerp(n.q[1], share)];
            let l = z.p.dist(n.p) + SAME;
            // No farther from either than they are from each other.
            if let Some(w) = self
                .onto(sys, guess, &[(i, c)])
                .filter(|w| w.p.dist(z.p) <= l && w.p.dist(n.p) <= l)
                // Beside a pinch a side of a chart may be found where the two contacts are one.
                .filter(|w| !matches!(c, Con::Cut(..)) || !self.one_contact(sys, w))
            {
                return Crossed::At(w);
            }
            if let (Con::Side(_), Some(y), Some(x)) =
                (c, self.contacts(sys, &z), self.contacts(sys, &n))
                && (a - b).abs() > y[i].y.dist(x[i].y) + tol::LINEAR
            {
                return Crossed::Jumped;
            }
            // A place round a face jumps by a period of it where its nearest one changes.
            if let Con::Cut(of, 1, _) = c
                && let Some(p) = self.over(of).and_then(|o| o.own()?.period)
                && (a - b).abs() > 0.5 * p
            {
                return Crossed::Jumped;
            }
            let middle = self.halfway(sys, &z, &n).filter(|m| {
                // At a fold two distinct contacts can be within SAME
                // in space. Keep halving while the chart bracket shrinks.
                if l > 2. * SAME {
                    return true;
                }
                let width = (n.q[i] - z.q[i]).norm();
                matches!(c, Con::Bend(_))
                    && (m.q[i] - z.q[i]).norm().max((m.q[i] - n.q[i]).norm()) < width
            });
            let read = middle.and_then(|m| Some((m, self.con(s, m.q[i], c)?.0)));
            let Some((m, v)) = read else {
                // Across a knot where its face's second derivatives jump, the rate's slopes do: of a
                // part that ends there the side is none.
                let off = |w: &Node| {
                    let x = self.contacts(sys, w)?[i];
                    let of = match c {
                        Con::Cut(of, 0 | 1, _) => self.sided(of).zip(self.face_of(of)),
                        _ => None,
                    };
                    let ((boxes, _), f) = of?;
                    let uv = self.faces[f].surface.project(x.y);
                    Some(boxes.past_knots([uv.x, uv.y, x.tau], None) > 0.0)
                };
                if off(&z) == Some(true) || off(&n) == Some(true) {
                    return Crossed::Jumped;
                }
                break;
            };
            let short = (v > 0.0) == (a > 0.0);
            let (end, value) = if short {
                (&mut z, &mut a)
            } else {
                (&mut n, &mut b)
            };
            (*end, *value) = (m, v);
        }
        Crossed::Lost
    }

    pub(super) fn inward_fold(&self, sys: Sys, w: &Node, end: f64, f: usize) -> Option<f64> {
        if !(end == 0. || end == 1.) {
            return None;
        }
        // A conical ruling in the plane of the turn and cone axes
        // is fixed by reflection in that plane. Its inverse orbit
        // at opposite increments has the same cone level. All odd
        // derivatives vanish, so a rounded third derivative cannot
        // establish an inward fold. Exposure still has to be checked.
        if let crate::sweep::Motion::Turn { axis, origin, .. } = *self.carve.motion
            && let Surface::Cone(c) = &self.faces[f].surface
            && self.sheets_of(sys).iter().any(|&s| {
                matches!(
                    self.sheets[s].map,
                    SheetMap::Graze {
                        form: ClosedForm::Ruling { .. },
                        ..
                    }
                )
            })
        {
            let n = c.frame.z;
            let d = axis.cross(n);
            if d != Vec3::ZERO && rounded_pivot(c.frame.origin - origin, axis.unit()?, n) {
                return None;
            }
            if d != Vec3::ZERO
                && [axis, n]
                    .into_iter()
                    .all(|v| zero_products(&[(d.x, v.x), (d.y, v.y), (d.z, v.z)]))
                && zero_products(&[
                    (d.x, c.frame.origin.x),
                    (d.y, c.frame.origin.y),
                    (d.z, c.frame.origin.z),
                    (-d.x, origin.x),
                    (-d.y, origin.y),
                    (-d.z, origin.z),
                ])
            {
                return None;
            }
        }
        let pose = self.carve.motion.pose_jet(Jet::var(2, end))?;
        let point = pose.back_vector(Jet3::constant(w.p - Point3::ZERO) - pose.t);
        let level = self.level(f, point).0;
        (level.d([0, 0, 3]) * (1. - 2. * end) < 0.).then_some(())?;
        let t = self.deepest_about(sys, w.p, end);
        let far = w.p.norm() + self.carve.pose(t).inverse().t.norm() + self.carve.size;
        let depth = self.carve.exact(w.p, t, SAME).0;
        (depth > level.value().abs() + ROUNDED * far).then_some(t)
    }

    // On the return to an inward cap fold the cap rate changes sign before
    // the two contacts coincide. Space can turn back before they meet.
    // Bracket the rate in the time of the grazing contact instead.
    fn cap_before_pinch(
        &self,
        sys: Sys,
        nodes: &[Node],
        w: Node,
        end: f64,
        f: usize,
        i: usize,
    ) -> Option<(usize, Node)> {
        let sheets = self.sheets_of(sys);
        let j = 1 - i;
        let time = |n: &Node| Some(self.sheets[sheets[i]].instant(n.q[i])?.0);
        let rate =
            |n: &Node| Some(self.leaves(f, end) * self.con(sheets[j], n.q[j], Con::Rate(f))?.0);
        let mut b = w;
        for (k, &a) in nodes.iter().enumerate().rev() {
            if rate(&a)? <= 0. {
                b = a;
                continue;
            }
            let mut l = a;
            for _ in 0..HALVINGS {
                let (u, v) = (time(&l)?, time(&b)?);
                let t = (u + v) * 0.5;
                if t == u || t == v {
                    break;
                }
                let q = std::array::from_fn(|n| l.q[n].lerp(b.q[n], 0.5));
                let z = self.onto(sys, q, &[(i, Con::Tau(t))])?;
                if !self.charted(sys, &z) || self.one_contact(sys, &z) {
                    break;
                }
                if rate(&z)? <= 0. {
                    b = z
                } else {
                    l = z
                }
                if rate(&b)? < 0. {
                    let share = rate(&l)? / (rate(&l)? - rate(&b)?);
                    let q = std::array::from_fn(|n| l.q[n].lerp(b.q[n], share));
                    if let Some(hit) = self.onto(sys, q, &[(j, Con::Rate(f))])
                        && (time(&hit)? - time(&l)?) * (time(&hit)? - time(&b)?) <= 0.
                        && self.charted(sys, &hit)
                        && !self.one_contact(sys, &hit)
                        && self.con(sheets[i], hit.q[i], Con::Bend(f))?.0 > 0.
                    {
                        return Some((k, hit));
                    }
                }
            }
            break;
        }
        None
    }

    pub(super) fn end_pinched(
        &self,
        sys: Sys,
        mut nodes: Vec<Node>,
        w: Node,
    ) -> Result<(Vec<Node>, Stop)> {
        if let Some(Pinch::Fold(end, f, i)) = self.pinch(sys)
            && self.inward_fold(sys, &w, end, f).is_some()
        {
            let hit = self.cap_before_pinch(sys, &nodes, w, end, f, i);

            let (k, z) =
                hit.ok_or_else(|| self.lost(sys, &w, "no rate crossing before an inward fold"))?;
            let cs = self
                .contacts(sys, &z)
                .ok_or_else(|| self.lost(sys, &z, "missing return contacts"))?;
            if self.buried(z.p)?.is_some() {
                return Err(self.lost(sys, &z, "buried return"));
            }
            nodes.truncate(k + 1);
            nodes.push(z);
            return Ok((nodes, Stop::At(z, cs)));
        }
        if self.buried(w.p)?.is_some() {
            // A pinch can end a step before its endpoint enters the
            // exposure queue. If the contacts coalesce under a third
            // sheet, the wall ends at that crossing, not at the pinch.
            if let Some(&last) = nodes.last()
                && let Some((hit, more)) = self.triple(sys, last, w)?
                && self.charted(sys, &hit)
                && !self.one_contact(sys, &hit)
                && self.flanks(sys, &hit).is_some()
                && let Some(mut contacts) = self.contacts(sys, &hit)
            {
                contacts.push(more);
                nodes.push(hit);
                return Ok((nodes, Stop::At(hit, contacts)));
            }
            return Err(unsupported(&format!(
                "the two contacts of {} run into one inside the solid at {:?}",
                self.title(sys),
                w.p
            )));
        }
        let c = self
            .contacts(sys, &w)
            .ok_or_else(|| unsupported("a pinch off its sheet"))?;
        nodes.push(w);
        // At a pinch they are one.
        let many = if self.touching(sys, w.p).is_some() {
            2
        } else {
            1
        };
        Ok((nodes, Stop::At(w, c[..many].to_vec())))
    }

    /// Whether `a` and `b` are charts of one grazing set, or one chart of it: a place of the one that
    /// lies on the other too, near the side between them, has parameters on both.
    pub(in super::super) fn one_set(&self, a: usize, b: usize) -> bool {
        a == b || self.is_part(a) && self.is_part(b) && self.face_of(a) == self.face_of(b)
    }

    /// The parameters of both places of the curve's point `z` on the first of its sheets, where both
    /// sheets are charts of one set and the second place has any there.
    pub(super) fn on_first(&self, sys: Sys, z: &Node) -> Option<[Vec2; 2]> {
        let Sys::Cross(a, b) = sys else { return None };
        let other = if a == b {
            self.rolled(a, z.q[1], z.q[0])
        } else {
            let (tau, y) = self.sheets[b].generator(z.q[1])?;
            // Past a knot the first ends at, its own polynomials do not pass there: the place is told by
            // the coordinates the two share.
            if let Some((boxes, _)) = self.sided(a)
                && let Some(at) = self.sheets[b].solved_jet(z.q[1])
            {
                let [u, v, _] = at.map(|x| x.value());
                if boxes.past_knots([u, v, tau], None) > tol::ANGULAR {
                    return Some([z.q[0], boxes.place(Vec2::new(u, v), tau)]);
                }
            }
            let q = self.inverse(a, tau, y, Some(z.q[0]))?;
            // Its place there is that of the other branch where the two are not one set there.
            (self.sheets[a].generator(q)?.1.dist(y) <= SAME).then_some(q)?
        };
        Some([z.q[0], other])
    }

    /// How the two contacts of `sys` may run into one, where they may.
    pub(in super::super) fn pinch(&self, sys: Sys) -> Option<Pinch> {
        let Sys::Cross(a, b) = sys else { return None };
        if self.one_set(a, b) && matches!(self.sheets[a].map, SheetMap::Graze { .. }) {
            return self.face_of(a).map(Pinch::Swallowtail);
        }
        for (cap, edge, i) in [(a, b, 1), (b, a, 0)] {
            if let SheetMap::Cap { tau, .. } = &self.sheets[cap].map {
                let f = self.face_of(cap)?;
                if self.faces[f].held {
                    return None;
                }
                if matches!(self.sheets[edge].map, SheetMap::Graze { .. }) {
                    let g = self.face_of(edge)?;
                    if g == f {
                        return Some(Pinch::Fold(*tau, f, i));
                    }
                    let across = !self.faces[g].held && self.smooth_between(f, g).next().is_some();
                    return across.then_some(Pinch::Across(*tau, f, i));
                }
                let e = self.edge_of(edge)?;
                // A reflected latitude reaches the cap again along
                // the very same trim. The opposite cylinder section
                // cannot coalesce with it at a nonzero axis distance.
                if self.partial_zone(edge).is_some() {
                    return None;
                }
                return self.faces[f]
                    .edges
                    .contains(&e)
                    .then_some(Pinch::End(*tau, f, i));
            }
        }
        for (graze, edge, i) in [(a, b, 1), (b, a, 0)] {
            if let (Some(f), Some(e)) = (self.face_of(graze), self.edge_of(edge)) {
                return (self.edges[e].faces.contains(&f) && !self.faces[f].folds)
                    .then_some(Pinch::Rim(f, i));
            }
        }
        let (ea, eb) = (self.edge_of(a)?, self.edge_of(b)?);
        let (ra, rb) = (&self.edges[ea], &self.edges[eb]);
        if ea == eb {
            if self.zone_axis(a).is_some() {
                return None;
            }
            return Some(Pinch::Along(ra.faces[0], ra.faces[1]));
        }
        if ra.closed || rb.closed {
            return None;
        }
        let f = *ra.faces.iter().find(|f| rb.faces.contains(f))?;
        let v = *ra.verts.iter().find(|v| rb.verts.contains(v))?;
        let at = |r: &EdgeRec| {
            if r.verts[0] == v {
                r.range.0
            } else {
                r.range.1
            }
        };
        Some(Pinch::Corner(at(ra), at(rb), f))
    }

    /// The pinch Newton's method reaches from `q`, the curve's parameters near it.
    ///
    /// Its place is read off the curve's first sheet, as every place of the curve is ([`Net::node`]):
    /// the body's edge may stand off its face by as much as it was made to within, and a curve that ran
    /// on the face to a place on the edge would have a kink there as high as that, which no points put
    /// in fit.
    pub(in super::super) fn pinched(&self, sys: Sys, m: Pinch, q: [Vec2; 2]) -> Option<Node> {
        let Sys::Cross(a, b) = sys else { return None };
        // One edge's two places may stand a period apart: the pinch is one place, and each sheet's
        // own is brought back beside where its contact came from.
        let near = match m {
            Pinch::Swallowtail(_) if a != b => self.on_first(sys, &Node { q, p: Point3::ZERO })?[1],
            _ if a == b => self.rolled(b, q[1], q[0]),
            _ => q[1],
        };
        let mid = q[0].lerp(near, 0.5);
        match m {
            Pinch::Join(e, i) => self.joined_fold(sys, e, i, q),
            Pinch::End(end, f, i) | Pinch::Fold(end, f, i) => {
                let (cap, edge) = if i == 1 { (a, b) } else { (b, a) };
                let from = self.sheets[edge].at_instant(end, q[i]);
                let more = match m {
                    Pinch::Fold(..) if self.faces[f].still == Some(end) => Con::Drift(f),
                    Pinch::Fold(..) => Con::Bend(f),
                    _ => Con::Rate(f),
                };
                let place = self.sheets[edge].point(q[i])?;
                let w = self
                    .end_curves(edge, end)
                    .into_iter()
                    .filter_map(|on| {
                        let at = match on {
                            Sys::On(_, Con::CapBranch(_, true)) => Vec2::new(0., q[i].y),
                            _ => from,
                        };
                        self.onto(on, [at; 2], &[(0, more)])
                    })
                    .min_by(|u, v| u.p.dist(place).total_cmp(&v.p.dist(place)))?;
                let y = self.sheets[edge].generator(w.q[0])?.1;
                let c = self.inverse(cap, end, y, Some(q[1 - i]))?;
                self.node(sys, if i == 1 { [c, w.q[0]] } else { [w.q[0], c] })
            }
            Pinch::Across(end, f, i) => {
                let (cap, graze) = if i == 1 { (a, b) } else { (b, a) };
                let from = self.sheets[graze].at_instant(end, q[i]);
                let on = Sys::On(graze, Con::Tau(end));
                let far = |w: &Node| (w.q[0] - from).norm();
                let w = (self.smooth_between(f, self.face_of(graze)?))
                    .filter_map(|e| Some((e, self.onto(on, [from, from], &[(0, Con::Side(e))])?)))
                    // The side of an edge runs on past its ends.
                    .filter(|(e, w)| {
                        let own = self.sheets[graze].generator(w.q[0]);
                        own.is_some_and(|(_, y)| self.on_edge(*e, y))
                    })
                    .map(|(_, w)| w)
                    .min_by(|x, y| far(x).total_cmp(&far(y)))?;
                let y = self.sheets[graze].generator(w.q[0])?.1;
                let c = self.inverse(cap, end, y, Some(q[1 - i]))?;
                self.node(sys, if i == 1 { [c, w.q[0]] } else { [w.q[0], c] })
            }
            Pinch::Corner(ta, tb, f) => {
                let from = Vec2::new(mid.x, ta);
                let w = self.onto(Sys::On(a, Con::Par(ta)), [from, from], &[(0, Con::Rate(f))])?;
                Some(Node {
                    q: [w.q[0], Vec2::new(w.q[0].x, tb)],
                    p: w.p,
                })
            }
            Pinch::Rim(f, i) => {
                let (graze, edge) = if i == 1 { (a, b) } else { (b, a) };
                let size = |c: &Con| {
                    self.con(edge, q[i], *c)
                        .map_or(f64::INFINITY, |v| v.0.abs())
                };
                let own =
                    (self.grazing(f).into_iter()).min_by(|a, b| size(a).total_cmp(&size(b)))?;
                let w = self.onto(Sys::On(edge, own), [q[i]; 2], &[(0, Con::Bend(f))])?;
                let (tau, y) = self.sheets[edge].generator(w.q[0])?;
                let g = self.inverse(graze, tau, y, Some(q[1 - i]))?;
                // Another of the face's grazing sheets may be the one that passes there.
                let (_, own) = self.sheets[graze].generator(g)?;
                if own.dist(y) > SAME {
                    return None;
                }
                self.node(sys, if i == 1 { [g, w.q[0]] } else { [w.q[0], g] })
            }
            Pinch::Along(..) | Pinch::Swallowtail(_) => {
                let (one, two) = match m {
                    Pinch::Along(f, g) => (Con::Rate(f), Con::Rate(g)),
                    Pinch::Swallowtail(f) => (Con::Bend(f), Con::Turn(f)),
                    _ => return None,
                };
                let mut w = self.onto(Sys::On(a, one), [mid, mid], &[(0, two)]);
                if let Pinch::Swallowtail(f) = m {
                    let far = |w: &Node| (w.q[0] - mid).norm();
                    let knots = self.swallowtails_on_knots(a, f, mid);
                    w = (w.into_iter().chain(knots)).min_by(|a, b| far(a).total_cmp(&far(b)));
                }
                // The two also run into one where the face is held in its own surface for an
                // instant and its rate past that does not change.
                if let Pinch::Swallowtail(f) = m
                    && let Some(at) = self.faces[f].still
                {
                    let from = Vec2::new(at, mid.y);
                    let held =
                        self.onto(Sys::On(a, Con::Tau(at)), [from; 2], &[(0, Con::Drift(f))]);
                    let far = |w: &Node| (w.q[0].x - mid.x).abs();
                    w = (w.into_iter().chain(held)).min_by(|a, b| far(a).total_cmp(&far(b)));
                }
                let mut w = w?;
                w.q[1] = if a == b {
                    self.rolled(b, w.q[0], q[1])
                } else {
                    let (tau, y) = self.sheets[a].generator(w.q[0])?;
                    self.inverse(b, tau, y, Some(q[1]))?
                };
                Some(w)
            }
        }
    }

    /// The swallowtails of the grazing sheet `s` of the spline face `f` that lie on a knot next to its place
    /// at `q`: there the fold's turn ([`Con::Turn`]), which goes with a third derivative of the face, jumps
    /// past zero from one of its polynomial pieces to the next, and is zero nowhere near.
    fn swallowtails_on_knots(&self, s: usize, f: usize, q: Vec2) -> Vec<Node> {
        let sh = &self.sheets[s];
        let Some((u, v)) = sh.face_uv_jet(q) else {
            return Vec::new();
        };
        let mut found = Vec::new();
        for ((along_v, at), knots) in ([(false, u.value()), (true, v.value())].into_iter())
            .zip(spline::knots(&self.faces[f].surface))
        {
            let k = knots.partition_point(|&t| t <= at);
            let next = [k.checked_sub(1), Some(k)].into_iter().flatten();
            for &t in next.filter_map(|k| knots.get(k)) {
                // Not the ends, past which there is no other piece.
                if t <= knots[0] || t >= knots[knots.len() - 1] {
                    continue;
                }
                let knot = Con::Knot(along_v, t);
                let Some(w) = self.onto(Sys::On(s, Con::Bend(f)), [q, q], &[(0, knot)]) else {
                    continue;
                };
                // As far to either side as the turn's own differences are read over, and as much
                // again, so that none of them is taken across the knot.
                let turn = |side: f64| {
                    let (_, g) = self.con(s, w.q[0], knot)?;
                    let step = (sh.hi - sh.lo) * f64::EPSILON.cbrt();
                    let way = g * (1.0 / g.norm());
                    let d = way * (2.0 * side * step.x.max(step.y));
                    Some(self.con(s, w.q[0] + d, Con::Turn(f))?.0)
                };
                if (turn(-1.0).zip(turn(1.0))).is_some_and(|(a, b)| a * b < 0.0) {
                    found.push(w);
                }
            }
        }
        found
    }
}
