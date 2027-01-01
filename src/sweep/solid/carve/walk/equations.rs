//! Evaluate and solve the contact equations and find their tangents.

use super::*;

impl Net<'_> {
    /// A condition's value on sheet `s` at `q`, and its slope there.
    pub(in super::super) fn con(&self, s: usize, q: Vec2, c: Con) -> Option<(f64, Vec2)> {
        if let Con::Rate(f) = c
            && let Some(sign) = self.faces[f].trim_sign
        {
            return Some((sign, Vec2::ZERO));
        }
        let sh = &self.sheets[s];
        let eased = |f: usize| self.edge_of(s).filter(|&e| self.eased(e) == Some(f));
        let j = match c {
            Con::Rate(f) if let Some(e) = eased(f) => self.eased_con(s, q, f, e, false)?,
            Con::Bend(f) if let Some(e) = eased(f) => self.eased_con(s, q, f, e, true)?,

            Con::Rate(f)
                if self.faces[f].still.is_none()
                    && self.faces[f].beside.is_none()
                    && let Surface::Plane(plane) = &self.faces[f].surface
                    && let SheetMap::Edge { curve } = &sh.map
                    && let crate::sweep::Motion::Then(first, second) = &sh.motion
                    && let (Some(a), Some(b)) = (first.steady(), second.steady()) =>
            {
                let (y, v) = curve.d1(q.y);
                let n = plane.frame.z * self.faces[f].out;
                let pose = first.rate(q.x).0;
                let inv = pose.inverse();
                let by = inv.vector(b.at(pose.point(y)));
                let omega = inv.vector(b.omega);
                let ay = a.at(y);
                let dt = omega.cross(ay) - a.omega.cross(by);
                let du = (omega + a.omega).cross(v);
                return Some((n.dot(ay + by), Vec2::new(n.dot(dt), n.dot(du))));
            }
            // Of a face as it stands, which has one instant, its first parameter.
            Con::Tau(t) if matches!(sh.map, SheetMap::Cap { .. }) => {
                return Some((q.x - t, Vec2::new(1.0, 0.0)));
            }
            Con::CapBranch(_, circle) => {
                // strip(r,phi).time = pole.time + r * L(phi).
                // The derivative in r gives L even on the circle.
                if circle {
                    Jet::var(0, q.x)
                } else {
                    sh.strip(q)?.0.diff(0)
                }
            }
            Con::Tau(t) => {
                let (tau, way) = sh.instant(q)?;
                return Some((tau - t, way));
            }
            Con::Par(t) => return Some((q.y - t, Vec2::new(0.0, 1.0))),
            Con::Knot(v, t) => {
                let uv = sh.face_uv_jet(q)?;
                (if v { uv.1 } else { uv.0 }) - Jet::constant(t)
            }
            Con::Line { at, way } => return Some((way.cross(q - at), Vec2::new(-way.y, way.x))),
            Con::Rate(f) => {
                let (tau, b) = sh.generator_jet(q)?;
                if let Some(side) = self.faces[f].beside {
                    self.part(f, true, tau, b)?.scale(side * self.faces[f].out)
                } else {
                    let (w, v) = match self.faces[f].still {
                        Some(at) => sh.motion.body_twist_since(tau, at)?,
                        None => sh.motion.body_twist_jet(tau)?,
                    };
                    self.level(f, b).1.dot(w.cross(b) + v)
                }
            }
            Con::Part(f, rulings) => {
                let (tau, b) = sh.generator_jet(q)?;
                self.part(f, rulings, tau, b)?
            }
            Con::Way(f, rulings) => {
                let (tau, _) = sh.generator_jet(q)?;
                let (p, tau) = (sh.jet(q)?, tau + Jet::var(2, 0.0));
                let pose = sh.motion.pose_jet(tau)?;
                self.part(f, rulings, tau, pose.back_vector(p - pose.t))?
                    .diff(2)
            }
            Con::Cut(of, by, more) if let Some((boxes, own)) = self.sided(of) => {
                // The part's own polynomials tell its sides on it alone: far past its knots they are
                // nothing of the face's, whose own steepness goes on over them.
                let f = self.face_of(of)?;
                let surface = if s == of { own } else { &self.faces[f].surface };
                let at = if self.face_of(s) == Some(f) && sh.solved().is_some() {
                    sh.solved_jet(q)?
                } else {
                    let (tau, b) = sh.generator_jet(q)?;
                    let near = surface.project(b.value());
                    let (u, v) = spline::foot_jet(surface, b, near)?;
                    [u, v, tau]
                };
                let now = at.map(|x| x.value());
                let (value, slopes) = boxes.side(surface, &sh.motion, now, (by, more))?;
                let along = |i: usize| (0..3).map(|k| slopes[k] * at[k].grad()[i]).sum();
                return Some((value, Vec2::new(along(0), along(1))));
            }
            Con::Cut(of, by, more) => {
                let room = self.over(of)?.own()?;
                let (_, _, at) = (room.sides().into_iter()).find(|x| (x.0, x.1) == (by, more))?;
                if of == s
                    && let Some((tau, x)) = sh.strip(q)
                {
                    let v = if by == 0 { tau } else { x };
                    let g = v.grad();
                    return Some((v.value() - at, Vec2::new(g[0], g[1])));
                }
                let (tau, b) = sh.generator_jet(q)?;
                match (by, room.period) {
                    (0, _) => tau + -at,
                    // By the period nearest the side itself.
                    (_, Some(p)) if room.tile => {
                        let x = place(&self.faces[self.face_of(of)?].surface, b)? + -at;
                        x + -p * (x.value() / p).round()
                    }
                    _ => self.place_on(of, b)? + -at,
                }
            }
            Con::Side(e) => {
                let b = sh.generator_jet(q)?.1;
                match &self.edges[e].side {
                    Some(side) => self.over_side(e, side, b),
                    None => self.level(self.other(e, self.face_of(s)?), b).0,
                }
            }
            // The point held still, its place in the body's frame an instant `z` later, and that
            // place's height over the face: its second derivative in `z`.
            Con::Bend(f) if self.faces[f].folds => {
                return Some((self.faces[f].out, Vec2::ZERO));
            }
            Con::Bend(f) => {
                let (tau, _) = sh.generator_jet(q)?;
                let p = sh.jet(q)?;
                let pose = sh.motion.pose_jet(tau + Jet::var(2, 0.0))?;
                let y = pose.back_vector(p - pose.t);
                // The radial norm is singular at a tip. On a grazing
                // branch squaring the cone equation scales the second
                // derivative by twice the positive radial term. At the
                // tip the quadratic itself distinguishes a sideways pass.
                let level = if self.faces[f].ridge.is_some()
                    && let Surface::Cone(c) = &self.faces[f].surface
                    && matches!(sh.map, SheetMap::Graze { .. })
                {
                    let (sin, cos) = c.half_angle.sin_cos();
                    let d = y - Jet3::constant(c.frame.origin);
                    let z = Jet3::constant(c.frame.z);
                    let h = d.dot(z);
                    let r = d - z.scale(h);
                    let radius = Jet::constant(c.radius * cos) + h * sin;
                    r.dot(r) * (cos * cos) - radius * radius
                } else {
                    self.level(f, y).0
                };
                level.diff(2).diff(2)
            }
            Con::Drift(f) => {
                let (tau, _) = sh.generator_jet(q)?;
                self.drift(f, sh.jet(q)?, tau + Jet::var(2, 0.0))?
            }
            // The fold runs along the way the sheet's map drops rank: the change of the condition
            // before along that way. Its slope asks a derivative past the jets' order, and is read
            // by central differences, the cube root of rounding apart, which weighs their error of
            // the second order against rounding's; Newton's method finds the same zero by it.
            Con::Turn(f) => {
                let at = |q: Vec2| -> Option<f64> {
                    let (_, u, v) = sh.d1(q)?;
                    let (_, g) = self.con(s, q, Con::Bend(f))?;
                    Some(g.x - g.y * u.dot(v) / v.dot(v))
                };
                let step = (sh.hi - sh.lo) * f64::EPSILON.cbrt();
                let slope = |d: Vec2| Some((at(q + d)? - at(q - d)?) / (2.0 * d.norm()));
                return Some((
                    at(q)?,
                    Vec2::new(
                        slope(Vec2::new(step.x, 0.0))?,
                        slope(Vec2::new(0.0, step.y))?,
                    ),
                ));
            }
        };
        let g = j.grad();
        Some((j.value(), Vec2::new(g[0], g[1])))
    }

    /// What [`Con::Part`] reads of face `f` at the body point `b` at `tau`.
    pub(super) fn part(&self, f: usize, rulings: bool, tau: Jet, b: Jet3) -> Option<Jet> {
        let tw = self.carve.motion.body_twist_jet(tau)?;
        let (circle, across) = ruled::factors(&self.faces[f].surface, tw, b)?;
        Some(if rulings { across } else { circle })
    }

    /// The change with the instant, `at` a jet that turns on variable 2, of what [`Con::Rate`] reads
    /// of face `f`, held in its own surface for an instant, at the point `p` held still.
    fn drift(&self, f: usize, p: Jet3, at: Jet) -> Option<Jet> {
        let motion = self.carve.motion;
        let pose = motion.pose_jet(at)?;
        let y = pose.back_vector(p - pose.t);
        let (w, v) = motion.body_twist_since(at, self.faces[f].still?)?;
        Some(self.level(f, y).1.dot(w.cross(y) + v).diff(2))
    }

    /// How the contacts of the sheets `a` and `b` may run into one, where they are told apart by
    /// [`Net::quotient`]: the two sheets are of one face and its edge, or of two edges of a face, or
    /// of one edge. (Two grazing contacts of one face are by [`Net::twice`].)
    pub(super) fn shared(&self, a: usize, b: usize) -> Option<Shared> {
        let grazes = |s: usize| matches!(self.sheets[s].map, SheetMap::Graze { .. });
        let stands = |s: usize| {
            let still = self.face_of(s).and_then(|f| self.faces[f].still);
            still.is_some()
                && matches!(self.sheets[s].map, SheetMap::Cap { tau, .. } if still == Some(tau))
        };
        let (base, faces): (usize, Vec<(usize, i32)>) = match (self.at.of[a], self.at.of[b]) {
            (Feature::Edge(d), Feature::Edge(e)) => {
                let on = self.edges[e].faces;
                let both = self.edges[d].faces.into_iter().filter(|f| on.contains(f));
                let both: Vec<usize> = both.collect();
                let touches = |e: usize| both.iter().any(|&f| self.ends_on(f, e));
                let base = usize::from(touches(e) && !touches(d));
                let own = [d, e][base];
                let order = |f| 1 + i32::from(self.ends_on(f, own));
                (base, both.into_iter().map(|f| (f, order(f))).collect())
            }
            (Feature::Edge(e), Feature::Face(f)) | (Feature::Face(f), Feature::Edge(e))
                if self.edges[e].faces.contains(&f) =>
            {
                let (face, i) = match self.at.of[a] {
                    Feature::Face(_) => (a, 0),
                    _ => (b, 1),
                };
                if grazes(face) {
                    (i, vec![(f, 2)])
                } else {
                    (1 - i, vec![(f, 1 + i32::from(self.ends_on(f, e)))])
                }
            }
            (Feature::Face(f), Feature::Face(g)) if f == g && grazes(a) != grazes(b) => {
                (usize::from(grazes(b)), vec![(f, 2)])
            }
            _ => return None,
        };
        // What touches a face held for an instant comes to it as it stands then by an order more:
        // one of its edges by the second, and its own grazing curve by the third.
        let more = i32::from(stands(a) || stands(b));
        let some = !faces.is_empty() && faces.iter().all(|f| !self.faces[f.0].held);
        let faces = faces.into_iter().map(|(f, order)| (f, order + more));
        some.then(|| Shared {
            base,
            faces: faces.collect(),
        })
    }

    /// The condition that sheet `s`'s point at `q`, whose contact stands on face `f` or grazes it,
    /// stands on `f` at the instant `at` too, with the contact itself divided out; and its slopes
    /// along `q` and `at`.
    ///
    /// The height `L(θ)` of the point's place in the body's frame over the face is zero at the
    /// contact's own instant `τ`, to the first order or, at a graze, the second. So with
    /// `a = at − τ` the quotient `L(at)/a^k` is zero just where the point stands on the face again,
    /// and goes on smoothly where the two instants run into one: `L(at) = 0` itself loses its slope
    /// there. By Taylor's formula with the rest as an integral the quotient is
    /// `∫₀¹ (1−x)^(k−1)·L⁽ᵏ⁾(τ+a·x) dx`, which divides by nothing, while dividing leaves `ε/aᵏ` of
    /// the height's rounding. So the integral is read ([`Net::rules`]) until the height has changed in
    /// kind between the two instants, and from there on the height itself, divided. Dividing sooner
    /// leaves a curve near where its contacts run into one known no better than to the tolerance.
    ///
    /// An edge's own curve may stand off its face by as much as it was made to within, `L(τ)`, which
    /// the integral does not read and dividing by a small `aᵏ` blows up: it is taken off first, so
    /// that both read one function.
    ///
    /// A point of an edge stands on a face held in its own surface at the instant `at` to the
    /// second order as `τ` comes to it, though `L′(τ)` is not zero but the face's rate there turned
    /// about: `a` times what [`Con::Rate`] reads, which is then added to the integral. And a grazing
    /// point of such a face does to the third: `L′(θ)` is `(at − θ)·F(θ)` for what `Con::Rate` reads
    /// of the face there, `F`, itself zero at `τ`, so by parts the quotient is
    /// `∫₀¹ ½(1−x)²·F′(τ+a·x) dx`.
    pub(in super::super) fn quotient(
        &self,
        s: usize,
        q: Vec2,
        f: usize,
        at: f64,
        order: i32,
    ) -> Option<(f64, Vec2, f64)> {
        let sh = &self.sheets[s];

        if order == 2
            && self.face_of(s) == Some(f)
            && let Surface::Plane(plane) = &self.faces[f].surface
            && let Some(result) = second_contact(sh, q, at, plane.frame.z * self.faces[f].out)
        {
            return Some(result);
        }
        if order == 1
            && let SheetMap::Edge { curve } = &sh.map
            && let Surface::Plane(plane) = &self.faces[f].surface
            && let crate::sweep::Motion::Then(first, last) = &sh.motion
            && let Some(result) =
                plane_contact(first, last, q, at, curve, plane.frame.z * self.faces[f].out)
        {
            return Some(result);
        }
        let p = sh.jet(q)?;
        let height = |t: f64| -> Option<Jet> {
            let pose = sh.motion.pose_jet(Jet::var(2, t))?;
            Some(self.level(f, pose.back_vector(p - pose.t)).0)
        };
        let (tau, way) = sh.instant(q)?;
        let a = at - tau;
        let Some(rules) = self.rules(f, p.value(), (at, a), 10 + order) else {
            let mut l = height(at)?;
            if self.edge_of(s).is_some() {
                l = l - self.level(f, sh.generator_jet(q)?.1).0;
            }
            let (k, d) = (a.powi(order), l.grad());
            let v = l.value() / k;
            let turn = f64::from(order) * v / a;
            return Some((
                v,
                Vec2::new(d[0], d[1]) * (1.0 / k) + way * turn,
                d[2] / k - turn,
            ));
        };
        let (mut v, mut g, mut end) = (0.0, Vec2::ZERO, 0.0);
        for (x, w) in rules {
            let mut w = w;
            if order == 3 {
                let l = self.drift(f, p, Jet::var(2, tau + a * x))?;
                let d = l.grad();
                w *= 0.5 * (1.0 - x) * (1.0 - x);
                v += w * l.value();
                g = g + (Vec2::new(d[0], d[1]) + way * ((1.0 - x) * d[2])) * w;
                end += w * x * d[2];
                continue;
            }
            let mut l = height(tau + a * x)?;
            for _ in 0..order {
                l = l.diff(2);
            }
            if order == 2 {
                w *= 1.0 - x;
            }
            let d = l.grad();
            v += w * l.value();
            g = g + (Vec2::new(d[0], d[1]) + way * ((1.0 - x) * d[2])) * w;
            end += w * x * d[2];
        }
        if order == 2 && self.faces[f].still == Some(at) && self.edge_of(s).is_some() {
            let (c, d) = self.con(s, q, Con::Rate(f))?;
            (v, g) = (v + c, g + d);
        }
        Some((v, g, end))
    }

    /// The conditions that sheet `s`'s point at `q`, a grazing contact of face `f`, grazes `f` at the
    /// instant `at` too, with the contact itself divided out; and their slopes along `q` and `at`.
    ///
    /// The height `L(θ)` over the face ([`Net::quotient`]) and its slope are zero at the contact's own
    /// instant `τ` and asked to be at `at`. With `a = at − τ` the one quotient is `L(at)/a²`, and
    /// the other `(a·L′(at) − 2·L(at))/a³`, which by parts is `∫₀¹ (2x−1)·L″(τ+a·x) dx / a`: they are zero
    /// together where the height and its slope are, and as the two instants run into one they come to
    /// half of `L″(τ)` and a sixth of `L‴(τ)`, the two that a swallowtail is where both are zero. So no
    /// slope is lost there, and the contact itself, which meets the face at `τ` twice over, is no
    /// solution of them. Each is read as `quotient` reads its own: by the integral the second's error
    /// goes with `a⁸`, and by dividing with `ε/a³`.
    pub(super) fn twice(
        &self,
        s: usize,
        q: Vec2,
        f: usize,
        at: f64,
    ) -> Option<[(f64, Vec2, f64); 2]> {
        let one = self.quotient(s, q, f, at, 2)?;
        let sh = &self.sheets[s];
        let p = sh.jet(q)?;
        let height = |t: f64| -> Option<Jet> {
            let pose = sh.motion.pose_jet(Jet::var(2, t))?;
            Some(self.level(f, pose.back_vector(p - pose.t)).0)
        };
        let (tau, way) = sh.instant(q)?;
        let a = at - tau;
        if a == 0.0 {
            return None;
        }
        let (mut v, mut g, mut end) = (0.0, Vec2::ZERO, 0.0);
        if let Some(rules) = self.rules(f, p.value(), (at, a), 11) {
            for (x, w) in rules {
                let l = height(tau + a * x)?.diff(2).diff(2);
                let (d, w) = (l.grad(), w * (2.0 * x - 1.0) / a);
                v += w * l.value();
                g = g + (Vec2::new(d[0], d[1]) + way * ((1.0 - x) * d[2])) * w;
                end += w * x * d[2];
            }
            (g, end) = (g + way * (v / a), end - v / a);
        } else {
            let l = height(at)?;
            let j = l.diff(2) * a.powi(-2) - l * (2.0 * a.powi(-3));
            let d = j.grad();
            let turn = 6.0 * l.value() * a.powi(-4) - 2.0 * l.grad()[2] * a.powi(-3);
            (v, g, end) = (j.value(), Vec2::new(d[0], d[1]) - way * turn, d[2] + turn);
        }
        Some([one, (v, g, end)])
    }

    /// Gauss's rules of five points over the stretch between two instants `a` apart, the one `at`, for what
    /// is made of the height over face `f` of the place of the point `p`: each point's share of the
    /// stretch and its weight. One rule serves a stretch over which its error, that goes with the
    /// stretch to the power `order` against rounding's share, is no more than that, and as many are
    /// taken as the stretch is longer. `None` where the height has changed in kind over it, and is
    /// read by itself.
    ///
    /// Over a face of splines a rule has an error of that order only while the point's foot stays on one
    /// polynomial piece, for the higher derivatives jump at a knot: the stretch is parted at the
    /// instants the foot passes one ([`Net::knots_passed`]).
    fn rules(
        &self,
        f: usize,
        p: Point3,
        (at, a): (f64, f64),
        order: i32,
    ) -> Option<Vec<(f64, f64)>> {
        let quick = self.quick(f, p, at, a);
        let share = a.abs() * quick;
        if share > 1.0 {
            return None;
        }
        // Rounding's share of the height, which is read by places as far off as the point is, by the
        // length the point goes while the height changes in kind.
        let speed = self.carve.speed(p).max(f64::MIN_POSITIVE);
        let far = (p.norm() * quick / speed).max(1.0);
        let one_rule = (f64::EPSILON * far).powf(1.0 / f64::from(order));
        let over = |lo: f64, hi: f64| {
            let n = ((hi - lo) * share / one_rule).ceil().max(1.0);
            (0..n as usize).flat_map(move |k| {
                let (from, long) = (lo + (hi - lo) * k as f64 / n, (hi - lo) / n);
                let rule = gauss5().into_iter();
                rule.map(move |(x, w)| (from + x * long, w * long))
            })
        };
        let whole: Vec<(f64, f64)> = over(0.0, 1.0).collect();
        let passed = self.knots_passed(f, p, (at, a), whole.iter().map(|r| r.0));
        if passed.is_empty() {
            return Some(whole);
        }
        let ends = std::iter::once(0.0).chain(passed.iter().copied());
        let ends = ends.zip(passed.iter().copied().chain([1.0]));
        Some(ends.flat_map(|(lo, hi)| over(lo, hi)).collect())
    }

    /// The shares of the stretch of [`Net::rules`] at which the foot of the point `p` on the spline face `f`
    /// passes a knot, in order: between two of the shares `read`, or an end, that it lies on either side at.
    fn knots_passed(
        &self,
        f: usize,
        p: Point3,
        (at, a): (f64, f64),
        read: impl Iterator<Item = f64>,
    ) -> Vec<f64> {
        let surface = &self.faces[f].surface;
        let knots = spline::knots(surface);
        if knots.iter().all(|k| k.is_empty()) {
            return Vec::new();
        }
        let foot = |x: f64| {
            let y = self.carve.pose(at - a * (1.0 - x)).inverse().point(p);
            let uv = surface.project(y);
            [uv.x, uv.y]
        };
        let mut passed = Vec::new();
        let mut from = (0.0, foot(0.0));
        for x in read.chain([1.0]) {
            let to = (x, foot(x));
            for (k, knots) in knots.iter().enumerate() {
                let (lo, hi) = (from.1[k].min(to.1[k]), from.1[k].max(to.1[k]));
                let first = knots.partition_point(|&t| t <= lo);
                let mut last = lo;
                for &t in knots[first..].iter().take_while(|&&t| t < hi) {
                    if t > last {
                        let ends = ((from.0, from.1[k] - t), (to.0, to.1[k] - t));
                        passed.push(brent::root(&mut |x| foot(x)[k] - t, ends.0, ends.1, 0.0));
                        last = t;
                    }
                }
            }
            from = to;
        }
        passed.sort_by(f64::total_cmp);
        passed
    }

    /// How quickly the height over face `f` of the place of the point `p` in the body's frame changes,
    /// as a rate: its derivatives are no more than its first times this to the power of one less, by
    /// the motion's own ([`Carve::quickness`]) or, a way of `1/κ` at the point's speed at a time, by the
    /// face's curvature `κ` within `a` of the instant `at`. Past a cell's side nothing is told of a face of
    /// splines, whose pieces join with a jump of their higher derivatives.
    fn quick(&self, f: usize, p: Point3, at: f64, a: f64) -> f64 {
        let s = self.carve.speed(p);
        let bend = match &self.faces[f].surface {
            Surface::Extrusion(_) | Surface::Nurbs(_) => f64::INFINITY,
            _ => {
                let y = self.carve.pose(at).inverse().point(p);
                self.bend(f, y, s * a.abs())
            }
        };
        self.carve.quickness(p).max(s * bend.min(self.side.recip()))
    }

    /// The three equations for the points of the sheets `a` and `b` at `qa` and `qb` to meet:
    /// the way between them along the three axes; or, where the two contacts may run into one
    /// ([`Net::shared`]), along the faces they share, and those faces' [`Net::quotient`] for the way
    /// across them, so that no slope is lost where they do. The faces' own normals are taken as
    /// they stand, which leaves the zeros as they are.
    pub(super) fn meeting(
        &self,
        (a, b): (usize, usize),
        (qa, qb): (Vec2, Vec2),
    ) -> Option<Meeting> {
        let d = [self.sheets[a].d1(qa)?, self.sheets[b].d1(qb)?];
        let gap = d[0].0 - d[1].0;
        let along = |e: Vec3| {
            (
                gap.dot(e),
                [d[0].1.dot(e), d[0].2.dot(e), -d[1].1.dot(e), -d[1].2.dot(e)],
            )
        };
        let grazes = |s: usize| matches!(self.sheets[s].map, SheetMap::Graze { .. });
        let own = (self.face_of(a))
            .filter(|&f| self.face_of(b) == Some(f) && grazes(a) && grazes(b))
            .filter(|&f| self.faces[f].still.is_none());
        // At fixed height, each pose occupies an annulus. An exposed
        // meeting of both ends must be on both inner circles: otherwise
        // some intermediate radius lies strictly inside the annulus
        // (the squared radius is strictly convex along the slide).
        // Thus the tube angles agree. Equating heights instead adds
        // the other factor cos((va+vb)/2), zero on the extreme parallels.
        let meridian = |s: usize| {
            matches!(
                self.sheets[s].map,
                SheetMap::Graze {
                    form: ClosedForm::Meridian { .. },
                    ..
                }
            )
        };
        let rows = if a != b
            && let Some(f) = own
            && let Surface::Torus(r) = &self.faces[f].surface
            && meridian(a)
            && meridian(b)
            && self.at.face_sheets[f]
                .iter()
                .copied()
                .filter(|&s| grazes(s))
                .all(meridian)
            && crate::sweep::solid::funnel::level_riding(self.carve.motion, r.frame.z)
        {
            // Whole meridians without a grazing parallel inside the
            // face lie on one monotone branch of height. Equate their
            // tube angles directly, including at the extreme parallel
            // where the derivative of height vanishes.
            let dv = qa.y - qb.y;
            let period = std::f64::consts::TAU;
            let angle = dv - period * (dv / period).round();
            [
                along(r.frame.x),
                along(r.frame.y),
                (r.minor * angle, [0., r.minor, 0., -r.minor]),
            ]
        } else if let (
            SheetMap::Cap {
                surface: Surface::Torus(r),
                tau: t,
                ..
            },
            SheetMap::Cap { tau: u, .. },
        ) = (&self.sheets[a].map, &self.sheets[b].map)
            && t != u
            && self.face_of(a) == self.face_of(b)
            && let Some((_, k, _, _)) = self.ring_diameter()
        {
            // Equal distance to the centre fixes cos(v). Opposite
            // signs of sin(v) put the crossing inside an intermediate
            // pose. On the exposed branch equate v and the two
            // transverse coordinates; the axial sign stays fixed.
            let dv = qa.y - qb.y;
            let period = std::f64::consts::TAU;
            let angle = dv - period * (dv / period).round();
            [
                along(r.frame.z),
                along(k.cross(r.frame.z)),
                (r.minor * angle, [0., r.minor, 0., -r.minor]),
            ]
        } else if let crate::sweep::Motion::Slide(delta) = self.carve.motion
            && let (
                SheetMap::Cap {
                    surface: Surface::Torus(r),
                    tau: t,
                    ..
                },
                SheetMap::Cap { tau: u, .. },
            ) = (&self.sheets[a].map, &self.sheets[b].map)
            && t != u
            && self.face_of(a) == self.face_of(b)
            // Even on a trimmed ring, a mixed inner/outer meeting
            // cannot expose both caps. At an exposed outer contact
            // the radius increases towards the other pose (squared
            // radius is convex), so it cannot reach the inner circle.
            && let Some(f) = self.face_of(a)
            && self.faces[f].out > 0.
            && (self.faces[f].clear_orbits || self.faces.len() == 1 && self.faces[f].edges.is_empty())
            && r.major > r.minor
            && delta.norm() > tol::LINEAR
            && (level_slide(r, *delta)
                || zero_products(&[
                    (r.frame.z.x, delta.x),
                    (r.frame.z.y, delta.y),
                    (r.frame.z.z, delta.z),
                ]))
        {
            let dv = qa.y - qb.y;
            let period = std::f64::consts::TAU;
            let angle = dv - period * (dv / period).round();
            [
                along(r.frame.x),
                along(r.frame.y),
                (r.minor * angle, [0., r.minor, 0., -r.minor]),
            ]
        } else if let Some((i, _, end)) = self.plane_pair(a, b) {
            let qs = [qa, qb];
            let j = 1 - i;
            let r = self.plane_return([a, b][j], qs[j], end)?;
            let mut rate = [0.; 4];
            rate[2 * j..2 * j + 2].copy_from_slice(&r.grad()[..2]);
            let mut axial = [0.; 4];
            axial[2 * i + 1] = -qs[i].y.sin();
            [
                along(d[i].1.unit()?),
                (qs[i].y.cos(), axial),
                (r.value(), rate),
            ]
        } else {
            match self.shared(a, b) {
                // Two grazing contacts of one face: they are told apart by their instants, and the second's
                // place on the curve that grazes at its own by the way along that.
                None if let Some(f) = own => {
                    let (at, way) = self.sheets[b].instant(qb)?;
                    let [one, two] = self.twice(a, qa, f, at)?;
                    let row = |x: (f64, Vec2, f64)| (x.0, [x.1.x, x.1.y, x.2 * way.x, x.2 * way.y]);
                    let e = d[1].1 * -way.y + d[1].2 * way.x;
                    [along(e.unit()?), row(one), row(two)]
                }
                None => [Vec3::X, Vec3::Y, Vec3::Z].map(along),
                Some(sh) => {
                    let ((s, q), (o, qo)) = if sh.base == 0 {
                        ((a, qa), (b, qb))
                    } else {
                        ((b, qb), (a, qa))
                    };
                    let y = self.sheets[o].generator(qo)?.1;
                    let (tau, way) = self.sheets[o].instant(qo)?;
                    let pose = self.sheets[o].motion.rate(tau).0;
                    let across = |(f, order): (usize, i32)| {
                        let (v, g, end) = self.quotient(s, q, f, tau, order)?;
                        let mut row = [0.0; 4];
                        let (i, j) = (2 * sh.base, 2 - 2 * sh.base);
                        (row[i], row[i + 1]) = (g.x, g.y);
                        (row[j], row[j + 1]) = (end * way.x, end * way.y);
                        Some((v, row))
                    };
                    let n = pose.vector(self.normal(sh.faces[0].0, y));
                    match sh.faces[..] {
                        [f] => {
                            let e = n.any_perpendicular();
                            [along(e), along(n.cross(e)), across(f)?]
                        }
                        _ => {
                            let t = n.cross(pose.vector(self.normal(sh.faces[1].0, y)));
                            [along(t.unit()?), across(sh.faces[0])?, across(sh.faces[1])?]
                        }
                    }
                }
            }
        };
        Some((rows.map(|r| r.0), rows.map(|r| r.1), d))
    }

    /// Newton's method, each step the least change that solves the equations linearized, for
    /// `pairs` of points of `sheets` to meet and each of `cons` to hold. It stops where a step no
    /// longer brings the residual down, which is rounding, and is taken as solved where the points
    /// meet and the step still asked for moves each no farther than `tol::LINEAR`.
    pub(in super::super) fn solve(
        &self,
        sheets: &[usize],
        qs: &mut [Vec2],
        pairs: &[(usize, usize)],
        cons: &[(usize, Con)],
    ) -> Option<()> {
        let n = 2 * qs.len();
        type Lin = (Vec<f64>, Vec<Vec<f64>>, Vec<(Point3, Vec3, Vec3)>);
        let eqs = |qs: &[Vec2]| -> Option<Lin> {
            let mut d: Vec<Option<(Point3, Vec3, Vec3)>> = vec![None; qs.len()];
            let (mut f, mut j) = (Vec::new(), Vec::new());
            for &(a, b) in pairs {
                let (v, rows, at) = self.meeting((sheets[a], sheets[b]), (qs[a], qs[b]))?;
                (d[a], d[b]) = (Some(at[0]), Some(at[1]));
                for (v, r) in v.into_iter().zip(rows) {
                    let mut row = vec![0.0; n];
                    (row[2 * a], row[2 * a + 1]) = (r[0], r[1]);
                    (row[2 * b], row[2 * b + 1]) = (r[2], r[3]);
                    f.push(v);
                    j.push(row);
                }
            }
            let d: Vec<_> = (d.into_iter().enumerate())
                .map(|(i, d)| d.or_else(|| self.sheets[sheets[i]].d1(qs[i])))
                .collect::<Option<_>>()?;
            for &(a, c) in cons {
                let (v, g) = self.con(sheets[a], qs[a], c)?;
                let mut row = vec![0.0; n];
                row[2 * a] = g.x;
                row[2 * a + 1] = g.y;
                f.push(v);
                j.push(row);
            }
            f.iter().all(|x| x.is_finite()).then_some((f, j, d))
        };
        let norm = |f: &[f64]| f.iter().fold(0.0, |sum: f64, x| sum + x * x).sqrt();
        let mut now = eqs(qs)?;
        for round in 0..=NEWTON {
            let step = min_norm_step(&now.1, &now.0)?;
            if step.iter().any(|x| !x.is_finite()) {
                return None;
            }
            let next: Vec<Vec2> = (0..qs.len())
                .map(|i| qs[i] - Vec2::new(step[2 * i], step[2 * i + 1]))
                .collect();
            let then = eqs(&next);
            match then {
                Some(t) if round < NEWTON && norm(&t.0) < norm(&now.0) => {
                    qs.copy_from_slice(&next);
                    now = t;
                }
                _ => {
                    let moved = (0..qs.len())
                        .map(|i| (now.2[i].1 * step[2 * i] + now.2[i].2 * step[2 * i + 1]).norm())
                        .fold(0.0, f64::max);
                    let off = |&(a, b): &(usize, usize)| now.2[a].0.dist(now.2[b].0);
                    let apart = pairs.iter().map(off).fold(0.0, f64::max);
                    // Where the conditions are not independent, as two rates that do not change
                    // with the instant under a slide, the elimination divides by rounding, and
                    // its step need not solve them. A condition is met where the step leaves no
                    // more of it than a move of `tol::LINEAR` along one of its sheet's coordinates
                    // makes.
                    let met = |k: usize, i: usize| {
                        let row = now.1[k].iter().zip(&step);
                        let left = (row.map(|(a, b)| a * b).sum::<f64>() - now.0[k]).abs();
                        let makes = |g: f64, way: Vec3| (tol::LINEAR * g / way.norm()).abs();
                        let (_, u, v) = now.2[i];
                        left <= makes(now.1[k][2 * i], u).max(makes(now.1[k][2 * i + 1], v))
                    };
                    let all = (cons.iter().enumerate()).all(|(k, c)| met(3 * pairs.len() + k, c.0));
                    let near = moved <= tol::LINEAR && apart <= tol::LINEAR;
                    // A triple near a fold can have a small initial gap while
                    // the root is still many tolerances along the sheets.
                    // Keep the full correction for the convergence test.
                    if !near
                        && round < NEWTON
                        && sheets.len() == 3
                        && pairs.len() == 2
                        && cons.is_empty()
                    {
                        let mut trial = next;
                        let mut accepted = false;
                        for _ in 0..HALVINGS {
                            for (x, &q) in trial.iter_mut().zip(qs.iter()) {
                                *x = q.lerp(*x, 0.5);
                            }
                            if trial.as_slice() == &*qs {
                                break;
                            }
                            if let Some(t) = eqs(&trial)
                                && norm(&t.0) < norm(&now.0)
                            {
                                qs.copy_from_slice(&trial);
                                now = t;
                                accepted = true;
                                break;
                            }
                        }
                        if accepted {
                            continue;
                        }
                    }
                    return (near && all).then_some(());
                }
            }
        }
        None
    }

    // The curves' systems.

    pub(in super::super) fn sheets_of(&self, sys: Sys) -> Vec<usize> {
        match sys {
            Sys::Cross(a, b) => vec![a, b],
            Sys::On(s, _) => vec![s],
        }
    }

    pub(super) fn eqs_of(sys: Sys) -> Eqs {
        match sys {
            Sys::Cross(..) => (vec![(0, 1)], vec![]),
            Sys::On(_, c) => (vec![], vec![(0, c)]),
        }
    }

    /// The point of `sys`, with `more` conditions, that Newton's method reaches from `q`.
    pub(in super::super) fn onto(
        &self,
        sys: Sys,
        q: [Vec2; 2],
        more: &[(usize, Con)],
    ) -> Option<Node> {
        if more.is_empty()
            && let Sys::On(s, c) = sys
            && matches!(self.sheets[s].map, SheetMap::Edge { .. })
        {
            let at = match c {
                Con::Tau(t) => Some(Vec2::new(t, q[0].y)),
                Con::Par(v) => Some(Vec2::new(q[0].x, v)),
                _ => None,
            };
            if let Some(at) = at {
                return self.node(sys, [at; 2]);
            }
        }
        let sheets = self.sheets_of(sys);
        let (pairs, mut cons) = Self::eqs_of(sys);
        cons.extend_from_slice(more);
        let mut qs = q[..sheets.len()].to_vec();
        self.solve(&sheets, &mut qs, &pairs, &cons)?;
        self.node(sys, [qs[0], *qs.last()?])
    }

    pub(in super::super) fn node(&self, sys: Sys, q: [Vec2; 2]) -> Option<Node> {
        let s = self.sheets_of(sys)[0];
        Some(Node {
            q,
            p: self.sheets[s].point(q[0])?,
        })
    }

    /// The curve's way at `z`, a unit of length in space, as rates of its sheets' parameters and
    /// in space. It has none where its sheets are tangent, nor at a cusp, where its parameters run on
    /// but the point they lead to stands still, as an involute's does on its circle: what each of a
    /// sheet's two parameters makes of the way there takes the other's away, to rounding. A curve is
    /// not followed out of either, but comes to it from its other end.
    pub(in super::super) fn tangent(&self, sys: Sys, z: &Node) -> Option<([Vec2; 2], Vec3)> {
        let (r, x, most) = match sys {
            Sys::Cross(a, b) => {
                let (_, m, [(_, au, av), (_, bu, bv)]) = self.meeting((a, b), (z.q[0], z.q[1]))?;
                let c = |i: usize| Vec3::from_array(m.map(|row| row[i]));
                let det = |i: usize, j: usize, k: usize| c(i).dot(c(j).cross(c(k)));
                let r = [
                    Vec2::new(det(1, 2, 3), -det(0, 2, 3)),
                    Vec2::new(det(0, 1, 3), -det(0, 1, 2)),
                ];
                let (x, y) = (au * r[0].x, av * r[0].y);
                // The point goes the same way on either sheet: on one that is folded there, whose two
                // slopes run one way, by what rounding leaves of steps that undo each other.
                let other = (bu * r[1].x).norm() + (bv * r[1].y).norm();
                (r, x + y, (x.norm() + y.norm()).max(other))
            }
            Sys::On(s, c) => {
                let (_, u, v) = self.sheets[s].d1(z.q[0])?;
                let (_, g) = self.con(s, z.q[0], c)?;
                let r = Vec2::new(-g.y, g.x);
                let (x, y) = (u * r.x, v * r.y);
                ([r, r], x + y, x.norm() + y.norm())
            }
        };
        let l = x.norm();
        (l > tol::ANGULAR * most && l.is_finite()).then(|| (r.map(|r| r * (1.0 / l)), x / l))
    }

    pub(in super::super) fn contacts(&self, sys: Sys, z: &Node) -> Option<Vec<Contact>> {
        self.sheets_of(sys)
            .iter()
            .zip(z.q)
            .map(|(&s, q)| {
                self.sheets[s]
                    .generator(q)
                    .map(|(tau, y)| self.slid_contact(sys, y).unwrap_or(Contact { tau, y }))
            })
            .collect()
    }
}
