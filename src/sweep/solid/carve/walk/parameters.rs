//! Locate contacts and their periodic images on the moving sheets.

use super::*;

impl Net<'_> {
    /// The face of edge `e` the motion holds in its own surface, if one is: the edge moves in that
    /// surface, so its path is no sheet of its own, but it bounds what the face covers.
    pub(in super::super) fn held_by(&self, e: usize) -> Option<usize> {
        let mut beside = self.edges[e].faces.iter().copied();
        beside.find(|&f| self.faces[f].held)
    }

    /// The moving face of the smooth edge `e` whose other face the motion holds in its own surface:
    /// it moves along its normal nowhere on the edge, as the held face it is tangent to there.
    pub(super) fn eased(&self, e: usize) -> Option<usize> {
        let held = self.held_by(e).filter(|_| self.edges[e].side.is_some())?;
        Some(self.other(e, held)).filter(|&g| !self.faces[g].held)
    }

    /// What [`Con::Rate`] and [`Con::Bend`] read of face `f` on the sheet of an edge at `q` that `f`
    /// is [`Net::eased`] along: both are zero all along it, and it is how they change on the way
    /// into the face that tells where the face starts to graze beside it, and its side.
    pub(super) fn eased_con(
        &self,
        s: usize,
        q: Vec2,
        f: usize,
        e: usize,
        bend: bool,
    ) -> Option<Jet> {
        let sh = &self.sheets[s];
        let (tau, b) = sh.generator_jet(q)?;
        let dir = self.edges[e].dir[usize::from(self.edges[e].faces[0] != f)];
        let way = self.level(f, b).1.cross(b.diff(1)).times(dir);
        let way = way.scale(way.dot(way).sqrt().recip());
        if !bend {
            let y = b + way.scale(Jet::var(2, 0.0));
            let (w, v) = sh.motion.body_twist_jet(tau)?;
            return Some(self.level(f, y).1.dot(w.cross(y) + v).diff(2));
        }
        // The jets' third variable is the time already: a central difference, the cube root of
        // rounding of the body's size apart, as [`Con::Turn`]'s.
        let h = self.carve.rho * f64::EPSILON.cbrt();
        let at = |h: f64| {
            let p = sh.motion.pose_jet(tau)?.point(b + way.times(h));
            let pose = sh.motion.pose_jet(tau + Jet::var(2, 0.0))?;
            let l = self.level(f, pose.back_vector(p - pose.t)).0;
            Some(l.diff(2).diff(2))
        };
        Some((at(h)? - at(-h)?) * (0.5 / h))
    }

    // On a circular latitude of two coaxial faces each normal is a
    // constant combination of the radial and axial directions. Neither
    // a transverse slide nor a turn about a parallel axis has axial
    // velocity, so positive radial components make the rates positive
    // multiples of one another. The common zero joins the two grazing
    // sheets directly.
    pub(super) fn shared_latitude(&self, e: usize) -> bool {
        let edge = &self.edges[e];
        if let Curve::Line(l) = &edge.curve
            && let crate::sweep::Motion::Turn { axis, .. } = self.carve.motion
            && edge.convex
            && edge.side.is_none()
        {
            // A horizontal line has velocity in the plane normal
            // to the axis. Each plane normal perpendicular to the
            // line reads only the component along axis × line.
            // With equal signs the edge contributes no open strip.
            let n = l.dir;
            let perpendicular = |v: Vec3| zero_products(&[(n.x, v.x), (n.y, v.y), (n.z, v.z)]);
            let component = |f: usize| {
                let face = &self.faces[f];
                let Surface::Plane(p) = &face.surface else {
                    return 0.;
                };
                if face.held || !perpendicular(p.frame.z) {
                    return 0.;
                }
                p.frame.z.dot(axis.cross(n)) * face.out
            };
            let [a, b] = edge.faces.map(component);
            return perpendicular(*axis) && a * b > 0.;
        }
        let Curve::Circle(c) = &edge.curve else {
            return false;
        };
        let axis = match self.carve.motion {
            crate::sweep::Motion::Turn { axis, .. } => axis,
            crate::sweep::Motion::Slide(d) => {
                let k = &c.frame.z;
                if !zero_products(&[(k.x, d.x), (k.y, d.y), (k.z, d.z)]) {
                    return false;
                }
                k
            }
            _ => return false,
        };
        if !edge.convex || edge.side.is_some() {
            return false;
        }
        let y = edge.curve.eval(edge.range.0);
        if c.frame.z.cross(*axis) != Vec3::ZERO {
            let crate::sweep::Motion::Turn { origin, .. } = self.carve.motion else {
                return false;
            };
            // On the inner end of a radial cylinder, write the point
            // as d X + u Y + v Z about the turn axis Z. The end's
            // outward normal is -X, the barrel's (u Y + v Z)/r.
            // Their rates per radian are u and d u/r respectively.
            let n = c.frame.z;
            let arm = c.frame.origin - *origin;
            let [mut f, mut g] = edge.faces;
            if matches!(self.faces[g].surface, Surface::Plane(_)) {
                std::mem::swap(&mut f, &mut g);
            }
            let (Surface::Plane(p), Surface::Cylinder(w)) =
                (&self.faces[f].surface, &self.faces[g].surface)
            else {
                return false;
            };
            let d = axis.cross(n);
            let in_plane = |v: Vec3| zero_products(&[(d.x, v.x), (d.y, v.y), (d.z, v.z)]);
            return edge.closed
                && d != Vec3::ZERO
                && zero_products(&[(n.x, axis.x), (n.y, axis.y), (n.z, axis.z)])
                && [*axis, n, arm, w.frame.origin - *origin]
                    .into_iter()
                    .all(in_plane)
                && p.frame.z.cross(n) == Vec3::ZERO
                && w.frame.z.cross(n) == Vec3::ZERO
                && (w.frame.origin - c.frame.origin).cross(n) == Vec3::ZERO
                && !self.faces[f].held
                && !self.faces[g].held
                && self.normal(f, y).dot(arm) < -tol::LINEAR
                && self.normal(g, y).dot(y - c.frame.origin) > tol::LINEAR;
        }
        edge.faces.iter().all(|&f| {
            let face = &self.faces[f];
            let center = match &face.surface {
                Surface::Cylinder(a) if a.frame.z.cross(*axis) == Vec3::ZERO => a.frame.origin,
                Surface::Cone(a) if a.frame.z.cross(*axis) == Vec3::ZERO => a.frame.origin,
                Surface::Sphere(a) => a.frame.origin,
                _ => return false,
            };
            !face.held
                && (center - c.frame.origin).cross(*axis) == Vec3::ZERO
                && self.normal(f, y).dot(y - c.frame.origin) > tol::LINEAR
        })
    }

    /// Whether edge `e` sweeps a sheet that may bound the solid.
    pub(super) fn sweeps(&self, e: usize) -> bool {
        self.edges[e].convex
            && self.held_by(e).is_none()
            && !self.shared_latitude(e)
            && !self.edges[e]
                .faces
                .iter()
                .any(|&f| self.trim_ruling(f, e).is_some())
    }

    /// The face a sheet of a held face is of: of several held in one surface the first.
    pub(in super::super) fn held_face(&self, s: usize) -> Option<usize> {
        self.face_of(s).filter(|&f| self.faces[f].held)
    }

    /// The face that covers the body point `y` of those held in the surface of `h`, if one does.
    pub(in super::super) fn covers(&self, h: usize, y: Point3) -> Option<usize> {
        (0..self.faces.len()).find(|&f| {
            self.faces[f].held && self.faces[f].home == self.faces[h].home && self.on_face(f, y)
        })
    }

    /// The conditions that face `f` does not move along its normal: one, or one of each factor.
    pub(super) fn grazing(&self, f: usize) -> Vec<Con> {
        if self.faces[f].beside.is_some() {
            vec![Con::Part(f, true)]
        } else if self.faces[f].apart {
            vec![Con::Part(f, false), Con::Part(f, true)]
        } else {
            vec![Con::Rate(f)]
        }
    }

    /// Whether the grazing sheet `s` is the circle of a face whose rate is a product, and the
    /// rulings that cross it at `q`'s instant are folded there.
    ///
    /// Next to where they cross the height of the face over a point held still changes at
    /// `a·ξ(τ)·η(τ)` for the two factors. Where both change in `τ` as the point stands ([`Con::Way`])
    /// each is zero once and the height goes on past both the way it came, as a cubic does: the body
    /// reaches such a point just before or just after, and only at an end of the motion is the
    /// crossing in the wall, where that end's own curves bound it. Where the rulings' factor stands
    /// still, its zeros come in pairs, before and after, or in none: the rulings' sheet is folded on
    /// the crossing, which is in the wall, and bounds the solid twice over. A cylinder whose axis runs
    /// along the way of its own point does so where that way lies in a plane, as a worm's does round
    /// its wheel and a rod's round a circle it touches: each ruling then stays in a plane.
    pub(super) fn folded(&self, s: usize, q: Vec2) -> bool {
        let still = || {
            let SheetMap::Graze {
                form: ClosedForm::Circle,
                ..
            } = &self.sheets[s].map
            else {
                return None;
            };
            let f = self.face_of(s).filter(|&f| self.faces[f].apart)?;
            let most = self.carve.motion.back_bounds()?.omega[0];
            let mut at = [q];
            self.solve(
                &[s],
                &mut at,
                &[],
                &[(0, Con::Tau(q.x)), (0, Con::Part(f, true))],
            )?;
            let way = self.con(s, at[0], Con::Way(f, true))?.0;
            Some(way.abs() <= tol::ANGULAR * most)
        };
        still().unwrap_or(false)
    }

    /// The sign [`Con::Rate`] of face `f` has where the motion leaves the face as it stands at `tau`
    /// behind: at the start where it moves in, at the end where it moves out, and at an instant
    /// between that it is held in its own surface where it has moved out and then moves in. (Where it
    /// has moved in and then moves out, the body holds the place just before and just after.)
    pub(in super::super) fn leaves(&self, f: usize, tau: f64) -> f64 {
        match self.faces[f].still {
            Some(at) if at == tau => -1.0,
            Some(_) => 1.0,
            None if tau == 0.0 => -1.0,
            None => 1.0,
        }
    }

    /// The sign that takes [`Con::Rate`] of face `f` at `tau` to that of the face's own rate.
    pub(in super::super) fn sense(&self, f: usize, tau: f64) -> f64 {
        match self.faces[f].still {
            Some(at) if tau < at => -1.0,
            _ => 1.0,
        }
    }

    /// The face of edge `e` held in its own surface at the instant `tau` alone, if one is.
    pub(in super::super) fn stood(&self, e: usize, tau: f64) -> Option<usize> {
        (self.edges[e].faces.into_iter()).find(|&f| self.faces[f].still == Some(tau))
    }

    /// The way into face `f` from the point `b` of its border, from each edge there.
    pub(in super::super) fn inward(&self, f: usize, b: Point3) -> Vec3 {
        let mut es: Vec<usize> = (self.faces[f].edges.iter().copied())
            .filter(|&e| self.on_edge(e, b))
            .collect();
        es.dedup();
        es.into_iter().fold(Vec3::ZERO, |a, e| {
            a + Net::into(self, f, e, b).unit_or_zero()
        })
    }

    /// Face `f`'s height at the body point `b`, more than zero outside, and its outward normal
    /// there: its signed distance from `b`, and the way that grows.
    pub(super) fn level(&self, f: usize, b: Jet3) -> (Jet, Jet3) {
        let k = Jet3::constant;
        let f = &self.faces[f];
        match &f.surface {
            Surface::Plane(p) => {
                let n = p.frame.z * f.out;
                ((b - k(p.frame.origin)).dot(k(n)), k(n))
            }
            Surface::Cylinder(c) => {
                let (o, z) = (k(c.frame.origin), k(c.frame.z));
                let d = b - o;
                let r = d - z.scale(d.dot(z));
                let rho = r.dot(r).sqrt();
                (
                    (rho - Jet::constant(c.radius)).scale(f.out),
                    r.scale(rho.recip()).times(f.out),
                )
            }
            Surface::Cone(c) => {
                let (o, z) = (k(c.frame.origin), k(c.frame.z));
                let (sin, cos) = c.half_angle.sin_cos();
                let d = b - o;
                let h = d.dot(z);
                let r = d - z.scale(h);
                let rho = r.dot(r).sqrt();
                // Square to the rulings, along them zero.
                (
                    ((rho - Jet::constant(c.radius)) * cos - h * sin) * f.out,
                    (r.scale(rho.recip()).times(cos) - z.times(sin)).times(f.out),
                )
            }
            Surface::Sphere(s) => {
                let d = b - k(s.frame.origin);
                let rho = d.dot(d).sqrt();
                (
                    (rho - Jet::constant(s.radius)) * f.out,
                    d.scale(rho.recip()).times(f.out),
                )
            }
            Surface::Torus(t) => {
                let (o, z) = (k(t.frame.origin), k(t.frame.z));
                let d = b - o;
                let r = d - z.scale(d.dot(z));
                let e = r.scale(r.dot(r).sqrt().recip());
                // From the nearest point of the circle its tube runs round.
                let q = d - e.times(t.major);
                let rho = q.dot(q).sqrt();
                (
                    (rho - Jet::constant(t.minor)) * f.out,
                    q.scale(rho.recip()).times(f.out),
                )
            }
            Surface::Revolution(r) => {
                let none = || {
                    (
                        Jet::constant(f64::NAN),
                        k(Vec3::new(f64::NAN, f64::NAN, f64::NAN)),
                    )
                };
                let Curve::Ellipse(e) = &r.curve else {
                    return none();
                };
                oval_level(b - k(r.origin), r.axis, e.major, e.minor, f.out).unwrap_or_else(none)
            }
            // A foot not found, as at a spline's centers of curvature: no value, which no solve
            // takes for one.
            s => spline::height(s, f.out, b).unwrap_or((
                Jet::constant(f64::NAN),
                Jet3::constant(Vec3::new(f64::NAN, f64::NAN, f64::NAN)),
            )),
        }
    }

    /// [`Net::level`] of a point that stands still, its values alone.
    pub(super) fn level_at(&self, f: usize, b: Point3) -> (f64, Vec3) {
        let rec = &self.faces[f];
        if let Surface::Plane(plane) = &rec.surface {
            let n = plane.frame.z * rec.out;
            return ((b - plane.frame.origin).dot(n), n);
        }
        if matches!(rec.surface, Surface::Extrusion(_) | Surface::Nurbs(_)) {
            let none = Vec3::new(f64::NAN, f64::NAN, f64::NAN);
            return spline::height_at(&rec.surface, rec.out, b).unwrap_or((f64::NAN, none));
        }
        let (l, n) = self.level(f, Jet3::constant(b));
        (l.value(), n.value())
    }

    pub(in super::super) fn normal(&self, f: usize, b: Point3) -> Vec3 {
        self.level_at(f, b).1
    }

    // On a plane under a steady twist the normal rate is affine,
    // with gradient n × ω. Divide by its norm to get signed distance
    // to the grazing line. If the line lies along a convex trim and
    // all other vertices lie strictly to one side, the edge owns
    // that sweep. There is no second sheet from the face interior.
    pub(super) fn plane_trim_sign(&self, f: usize) -> Option<f64> {
        use crate::sweep::solid::grazing::FIT;
        let face = &self.faces[f];
        let Surface::Plane(p) = &face.surface else {
            return None;
        };
        if face.held {
            return None;
        }
        let twist = self.carve.motion.steady()?;
        let n = p.frame.z * face.out;
        let slope = n.cross(twist.omega).norm();
        if slope <= tol::ANGULAR * twist.omega.norm() {
            return None;
        }
        let mut trim = None;
        let mut sign = None;
        for &e in &face.edges {
            let edge = &self.edges[e];
            if !edge.convex || !matches!(edge.curve, Curve::Line(_)) {
                return None;
            }
            let distance = edge.verts.map(|v| n.dot(twist.at(self.verts[v].p)) / slope);
            if distance.iter().all(|x| x.abs() <= FIT) {
                if trim.replace(edge.verts).is_some() {
                    return None;
                }
            } else {
                for d in distance {
                    if d.abs() > FIT && sign.replace(d.signum()).is_some_and(|s| s != d.signum()) {
                        return None;
                    }
                }
            }
        }
        let ends = trim?;
        for &e in &face.edges {
            for v in self.edges[e].verts {
                if !ends.contains(&v) && n.dot(twist.at(self.verts[v].p)).abs() <= slope * FIT {
                    return None;
                }
            }
        }
        sign
    }

    /// How fast face `f` moves along its outward normal at the body point `b` at `tau`; beside
    /// a grazing circle or a grazing trim only the interior sign is needed.
    pub(in super::super) fn rate(&self, f: usize, tau: f64, b: Point3) -> f64 {
        if let Some(sign) = self.faces[f].trim_sign {
            return sign;
        }
        if let Some(side) = self.faces[f].beside
            && let Some(x) = self.part(f, true, Jet::constant(tau), Jet3::constant(b))
        {
            return x.value() * side * self.faces[f].out;
        }
        self.normal(f, b)
            .dot(self.carve.motion.body_twist(tau).at(b))
    }

    /// The way into face `f` from its edge `e` at the body point `b` of the edge.
    pub(in super::super) fn into(&self, f: usize, e: usize, b: Point3) -> Vec3 {
        let ed = &self.edges[e];
        let dir = ed.dir[usize::from(ed.faces[0] != f)];
        let at = ed.curve.project(b, ed.range.0, ed.range.1);
        self.normal(f, b).cross(ed.curve.d1(at).1 * dir)
    }

    pub(in super::super) fn other(&self, e: usize, f: usize) -> usize {
        let [a, b] = self.edges[e].faces;
        if a == f { b } else { a }
    }

    /// The body faces and edges within `within` of the body point `y`'s nearest.
    pub(super) fn parts(&self, y: Point3, within: f64) -> (Vec<usize>, Vec<usize>) {
        let (mut fs, mut es) = (Vec::<usize>::new(), Vec::<usize>::new());
        for (part, _) in self.carve.parts.near_parts(y, within) {
            match part {
                Part::Face(f) => fs.extend(self.at.face_index.get(&f)),
                Part::Edge(e) => es.extend(self.at.edge_index.get(&e)),
            }
        }
        // A face reaches as far as its edges.
        for &e in &es {
            for f in self.edges[e].faces {
                if !fs.contains(&f) {
                    fs.push(f);
                }
            }
        }
        (fs, es)
    }

    /// Whether face `f` holds the body point `y`, or its trims pass within the tolerance of it. A
    /// spline's sheet goes on past its parameters' ends, and the projection of a point there stops
    /// at the end, inside the face but away from the point.
    pub(super) fn on_face(&self, f: usize, y: Point3) -> bool {
        let rec = &self.faces[f];
        let uv = Self::contact_uv(&rec.surface, y);
        let foot = rec.surface.eval(uv.x, uv.y).dist(y) <= tol::LINEAR;
        foot && self.carve.parts.within(rec.id, uv) || rec.edges.iter().any(|&e| self.on_edge(e, y))
    }

    pub(in super::super) fn on_edge(&self, e: usize, y: Point3) -> bool {
        let ed = &self.edges[e];
        ed.curve
            .eval(ed.curve.project(y, ed.range.0, ed.range.1))
            .dist(y)
            <= tol::LINEAR
    }

    // The sheets.

    // A full ellipse sweeps the same surface twice. Use the outward
    // half for both finite membership and the inverse of a contact.
    fn contact_uv(surface: &Surface, y: Point3) -> Vec2 {
        if let Surface::Revolution(r) = surface
            && let Curve::Ellipse(e) = &r.curve
        {
            let p = y - r.origin;
            let x = p.dot(e.frame.x);
            let t = p.dot(r.axis.cross(e.frame.x));
            return Vec2::new(
                t.atan2(x).rem_euclid(std::f64::consts::TAU),
                (p.dot(r.axis) / e.minor).atan2(x.hypot(t) / e.major),
            );
        }
        surface.project(y)
    }

    /// The parameters on sheet `s` of the body point `y` at the instant `tau`, those a period
    /// apart brought nearest `hint`.
    pub(in super::super) fn inverse(
        &self,
        s: usize,
        tau: f64,
        y: Point3,
        hint: Option<Vec2>,
    ) -> Option<Vec2> {
        let sh = &self.sheets[s];
        let project = |surface: &Surface| Self::contact_uv(surface, y);
        let q = match &sh.map {
            // A held face's body point at any instant, where the body holds that place at the start.
            SheetMap::Cap {
                surface, tau: at, ..
            } if self.held_face(s).is_some() => {
                let p = sh.motion.rate(tau).0.point(y);
                surface.project(sh.motion.rate(*at).0.inverse().point(p))
            }
            SheetMap::Cap { surface, .. } => project(surface),
            SheetMap::Edge { curve } => match curve {
                Curve::Line(l) => Vec2::new(tau, (y - l.origin).dot(l.dir) / l.dir.dot(l.dir)),
                c => Vec2::new(tau, c.project(y, sh.lo.y, sh.hi.y)),
            },
            SheetMap::Graze {
                surface, form, out, ..
            } => {
                // A part that ends at a knot has a surface that ends there too.
                let whole = self.sided(s).and(self.face_of(s));
                let uv = project(whole.map_or(surface, |f| &self.faces[f].surface));
                let x = match form {
                    ClosedForm::Great { pole, first } => {
                        let Surface::Sphere(ball) = surface else {
                            return None;
                        };
                        let origin = ball.frame.origin;
                        let n = sh.motion.body_twist(tau).at(origin).unit()?;
                        let d = n + *pole;
                        let e = *first - d * (2. * first.dot(d) / d.dot(d));
                        let r = y - origin;
                        r.dot(n.cross(e)).atan2(r.dot(e))
                    }
                    ClosedForm::Line { .. } => {
                        let a = sh.face_uv(Vec2::new(tau, 0.0))?;
                        let d = sh.face_uv(Vec2::new(tau, 1.0))? - a;
                        (uv - a).dot(d) / d.dot(d)
                    }
                    ClosedForm::Oval
                    | ClosedForm::Linear { .. }
                    | ClosedForm::Harmonic { .. }
                    | ClosedForm::Circle
                    | ClosedForm::Parallel { .. } => uv.x,
                    ClosedForm::Across { .. }
                    | ClosedForm::Ruling { .. }
                    | ClosedForm::Meridian { .. } => uv.y,
                    ClosedForm::Solved(b) => {
                        let q = b.place(uv, tau);
                        return Some(hint.map_or(q, |h| self.beside(s, q, h)));
                    }
                    ClosedForm::Round(pole) => {
                        let mut uv = uv;
                        // As far round the face as the chart runs, or as the place looked from is.
                        if let Some(tile) = self.over(s).and_then(Over::own).filter(|r| r.tile) {
                            uv.x += match (hint, tile.period) {
                                (Some(h), Some(p)) => p * ((sh.spot(h).y - uv.x) / p).round(),
                                _ => tile.beside(uv.x),
                            };
                        }
                        let q = pole.inverse(surface, *out, &sh.motion, tau, uv)?;
                        return Some(hint.map_or(q, |h| self.beside(s, q, h)));
                    }
                };
                Vec2::new(tau, x)
            }
        };
        Some(hint.map_or(q, |h| self.beside(s, q, h)))
    }

    /// `q` brought nearest `to` by whole periods of sheet `s`'s parameters.
    pub(in super::super) fn beside(&self, s: usize, q: Vec2, to: Vec2) -> Vec2 {
        let per = self.periods(s);
        let fix = |x: f64, t: f64, p: Option<f64>| p.map_or(x, |p| x + p * ((t - x) / p).round());
        Vec2::new(fix(q.x, to.x, per[0]), fix(q.y, to.y, per[1]))
    }

    /// `q` brought nearest `to` as [`Net::beside`] does, and, on a sheet about a pole, round the face too.
    pub(super) fn rolled(&self, s: usize, q: Vec2, to: Vec2) -> Vec2 {
        let sh = &self.sheets[s];
        let Some(p) = (self.over(s).and_then(Over::own)).and_then(|r| r.period.filter(|_| r.tile))
        else {
            return self.beside(s, q, to);
        };
        let (at, near) = (sh.spot(q), sh.spot(to));
        let turns = ((near.y - at.y) / p).round();
        let q = if turns == 0.0 {
            q
        } else {
            sh.at_spot(Vec2::new(at.x, at.y + turns * p), q)
        };
        self.beside(s, q, to)
    }

    /// The place of sheet `s` that is also at `q`, round the face, where the sheet meets itself there.
    pub(super) fn around_from(&self, s: usize, q: Vec2) -> Option<Vec2> {
        let tile = self.over(s)?.own().filter(|r| r.wraps())?;
        let sh = &self.sheets[s];
        let at = sh.spot(q);
        let way = if at.y > 0.5 * (tile.lo.y + tile.hi.y) {
            -1.0
        } else {
            1.0
        };
        let to = Vec2::new(at.x, at.y + way * tile.period?);
        Some(sh.at_spot(to, q))
    }

    /// Whether the curve `sys` is where its sheet meets itself round its face.
    pub(in super::super) fn meets_itself(&self, sys: Sys) -> bool {
        matches!(sys, Sys::On(s, Con::Cut(of, 1, true)) if s == of
            && self.over(s).and_then(Over::own).is_some_and(Room::wraps))
    }

    /// The place on its sheet of the point at `q` of such a curve, as the other of the two sides it is of
    /// comes to it.
    pub(in super::super) fn far_side(&self, sys: Sys, q: Vec2) -> Option<Vec2> {
        let Sys::On(s, _) = sys else { return None };
        (self.meets_itself(sys).then(|| self.around_from(s, q))).flatten()
    }

    /// The part of its face's grazing set sheet `s` is the chart of, where it is not all.
    pub(in super::super) fn over(&self, s: usize) -> Option<&Over> {
        match &self.sheets[s].map {
            SheetMap::Graze { over, .. } => over.as_ref(),
            _ => None,
        }
    }

    /// The place along its face of the body point `b`, by the period nearest the middle of the room the
    /// grazing sheet `s` is the chart of ([`Over`]).
    pub(super) fn place_on(&self, s: usize, b: Jet3) -> Option<Jet> {
        let x = place(&self.faces[self.face_of(s)?].surface, b)?;
        Some(x + Jet::constant(self.over(s)?.own()?.beside(x.value())))
    }

    /// How far the body point `y` at the instant `tau` lies outside what the grazing sheet `s` is the
    /// chart of, one of its two coordinates left out of account where `but` names it: zero inside, or
    /// where it is the chart of all.
    pub(super) fn past(&self, s: usize, tau: f64, y: Point3, but: Option<usize>) -> f64 {
        let past = |over: &Over| {
            let surface = &self.faces[self.face_of(s)?].surface;
            let x = place(surface, Jet3::constant(y - Point3::ZERO))?;
            Some(over.past(tau, x.value(), but))
        };
        if let Some((boxes, surface)) = self.sided(s) {
            let read = || {
                let whole = &self.faces[self.face_of(s)?].surface;
                let near = whole.project(y);
                // Beyond its knots the part's surface is no longer the face's.
                let off = boxes.past_knots([near.x, near.y, tau], but);
                if off > tol::ANGULAR {
                    return Some(off);
                }
                let (u, v) = spline::foot_jet(surface, Jet3::constant(y - Point3::ZERO), near)?;
                let at = [u.value(), v.value(), tau];
                boxes.past(surface, self.carve.motion, at, but)
            };
            return read().unwrap_or(f64::INFINITY);
        }
        self.over(s)
            .map_or(0.0, |o| past(o).unwrap_or(f64::INFINITY))
    }

    /// The boxes sheet `s` is solved in, and its surface, where it is a part of its face's grazing set
    /// that has sides of its own ([`spline::Boxes::sides`]).
    pub(super) fn sided(&self, s: usize) -> Option<(&spline::Boxes, &Surface)> {
        self.sheets[s]
            .solved()
            .filter(|x| x.0.sides().next().is_some())
    }

    /// Whether sheet `s` is the chart of a part of its face's grazing set, not of all of it.
    pub(super) fn is_part(&self, s: usize) -> bool {
        self.over(s).is_some() || self.sided(s).is_some()
    }

    /// Whether each contact of `z`, a point of the curve `sys`, is in what its sheet is the chart of.
    /// Two charts of one grazing set go on into each other, so a point of their crossing is found with
    /// its contacts either way about, and a sheet bounds nothing at a contact of the other's.
    pub(super) fn charted(&self, sys: Sys, z: &Node) -> bool {
        let sheets = self.sheets_of(sys);
        let round = (sheets.iter().zip(z.q)).all(|(&s, q)| {
            self.within_turn(s, q)
                .is_none_or(|off| off >= -tol::ANGULAR)
        });
        round
            && self.contacts(sys, z).is_none_or(|cs| {
                (sheets.iter().zip(&cs))
                    .all(|(&s, c)| self.past(s, c.tau, c.y, None) <= tol::ANGULAR)
            })
    }

    /// How far `q`'s place round the face of sheet `s` lies within the turn the sheet runs over, where it
    /// meets itself at both ends of one.
    fn within_turn(&self, s: usize, q: Vec2) -> Option<f64> {
        let tile = self.over(s)?.own().filter(|r| r.wraps())?;
        let x = self.sheets[s].spot(q).y;
        Some((x - tile.lo.y).min(tile.hi.y - x))
    }

    /// Whether the curve `sys` leaves, the way `way` from its point `z`, the turn one of its sheets runs
    /// over: it goes on from the other end of that.
    pub(super) fn turns_out(&self, sys: Sys, z: &Node, way: Vec3) -> bool {
        if self.meets_itself(sys) {
            return false;
        }
        let Some((r, x)) = self.tangent(sys, z) else {
            return false;
        };
        let ahead = SAME.copysign(x.dot(way));
        (self.sheets_of(sys).iter().zip(z.q).zip(r)).any(|((&s, q), r)| {
            self.within_turn(s, q + r * ahead)
                .is_some_and(|off| off < 0.0)
        })
    }

    /// The conditions of the sides of what sheet `s` is the chart of, each with the sign its value has
    /// inside. The line a room's side runs on goes on past the room, so outside it has either.
    pub(super) fn cuts(&self, s: usize) -> impl Iterator<Item = (Con, f64)> + '_ {
        let over = self.over(s);
        let beyond = (over.into_iter().flat_map(Over::without)).filter_map(move |(k, _)| {
            let mut of = self.at.face_sheets[self.face_of(s)?].iter().copied();
            of.find(|&t| self.over(t).is_some_and(|o| o.room == Some(k)))
        });
        let sides = over.and_then(Over::own).into_iter().flat_map(Room::sides);
        (sides.filter(|x| x.2.is_finite()))
            .map(move |(by, more, _)| (Con::Cut(s, by, more), if more { -1.0 } else { 1.0 }))
            .chain(beyond.flat_map(|t| self.own_cuts(t)).map(|c| (c, 0.0)))
            .chain(
                (self.sided(s).into_iter())
                    .flat_map(|(boxes, _)| boxes.sides())
                    .map(move |(by, more)| (Con::Cut(s, by, more), if more { -1.0 } else { 1.0 })),
            )
    }

    /// The sides of what sheet `s` is the chart of that are curves of it.
    pub(super) fn own_cuts(&self, s: usize) -> impl Iterator<Item = Con> + '_ {
        (self.over(s).and_then(Over::own).into_iter())
            .flat_map(Room::own_sides)
            .map(move |(by, more, _)| Con::Cut(s, by, more))
            .chain(
                (self.sided(s).into_iter())
                    .flat_map(|(boxes, _)| boxes.own_sides())
                    .map(move |(by, more)| Con::Cut(s, by, more)),
            )
    }

    /// The periods of sheet `s`'s two parameters.
    pub(in super::super) fn periods(&self, s: usize) -> [Option<f64>; 2] {
        match &self.sheets[s].map {
            SheetMap::Cap {
                surface: Surface::Revolution(_),
                ..
            } => [Some(std::f64::consts::TAU), None],
            SheetMap::Cap { surface, .. } => [surface.u_period(), surface.v_period()],
            SheetMap::Edge { curve } => [None, curve.period()],
            SheetMap::Graze { surface, form, .. } => match form {
                ClosedForm::Great { .. }
                | ClosedForm::Oval
                | ClosedForm::Linear { .. }
                | ClosedForm::Harmonic { .. }
                | ClosedForm::Circle
                | ClosedForm::Parallel { .. } => [None, surface.u_period()],
                ClosedForm::Meridian { .. } | ClosedForm::Across { .. } => {
                    [None, surface.v_period()]
                }
                ClosedForm::Round(pole) => [None, pole.period()],
                ClosedForm::Solved(b) => {
                    let of = [surface.u_period(), surface.v_period(), None];
                    b.others().map(|k| of[k])
                }
                _ => [None, None],
            },
        }
    }
}
