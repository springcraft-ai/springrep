//! Fit each shared boundary once for both incident faces.

use super::*;

impl Net<'_> {
    /// The curve's point the middle of the parameters at two of its points leads to.
    pub(in super::super) fn halfway(&self, sys: Sys, a: &Node, b: &Node) -> Option<Node> {
        if let Some(mid) = self.join_mid(sys, a, b) {
            return mid;
        }
        self.onto(
            sys,
            [a.q[0].lerp(b.q[0], 0.5), a.q[1].lerp(b.q[1], 0.5)],
            &[],
        )
    }

    /// The edge of curve `c`: the interpolant through its exact points, with the exact point put
    /// in at the middle of each span whose curve strays from it by more than [`FIT`], until none
    /// does; with the curve's own points, which grow with it, and its length. `ends` are the places
    /// of its two corners. Another curve may have solved a corner, and stand off this one there as
    /// far as the body's own edges stand off its faces: the curve is moved to it by what is missing
    /// at each end, less and less toward the other, as one moved at its end alone has a kink there
    /// that no points put in fit. An end that is eased is moved over its own stretch alone, by the cubic
    /// that is level at both ends of it.
    pub(in super::super) fn edge(
        &self,
        c: &WallCurve,
        ends: [Point3; 2],
    ) -> Result<(Curve, Vec<Node>, f64)> {
        self.edge_with_parameters(c, ends, &mut Vec::new())
    }
    // At fixed time the grazing set on a moving sphere is the great
    // circle normal to the centre velocity. Its second coordinate is
    // already a lifted angle. Keep the lift, including long arcs.
    fn fixed_time_arc(
        &self,
        sys: Sys,
        nodes: &[Node],
        ends: [Point3; 2],
    ) -> Option<(Curve, Vec<f64>, f64)> {
        let Sys::On(s, Con::Tau(t)) = sys else {
            return None;
        };
        let sh = &self.sheets[s];
        // At a fixed instant both the great circle of a sphere and
        // a sliding circular rim retain their material angle.
        let (origin, radius) = match &sh.map {
            SheetMap::Graze {
                surface: Surface::Sphere(ball),
                form: ClosedForm::Great { .. },
                ..
            } => (ball.frame.origin, ball.radius),
            SheetMap::Graze {
                surface: Surface::Torus(r),
                form: ClosedForm::Meridian { .. },
                ..
            } if moving::level_turn(r, &sh.motion).is_some() => {
                // At tube angle zero the generator lies on the
                // outer equator, one tube radius beyond the core.
                let (_, equator) = sh.generator(Vec2::new(t, 0.))?;
                let radial = (equator - r.frame.origin).unit()?;
                (r.frame.origin + radial * r.major, r.minor)
            }
            SheetMap::Graze {
                surface: Surface::Torus(r),
                form: ClosedForm::Parallel { half },
                ..
            } if moving::diameter_turn(r, &sh.motion).is_some() => (
                r.frame.origin,
                r.major + if *half { -r.minor } else { r.minor },
            ),
            SheetMap::Edge {
                curve: Curve::Circle(c),
            } if matches!(sh.motion, Motion::Slide(_) | Motion::Turn { .. }) => {
                (c.frame.origin, c.radius)
            }
            _ => return None,
        };
        let start = nodes.first()?.q[0].y;
        let delta = nodes.last()?.q[0].y - start;
        // Subtracting two lifted angles can round a complete turn
        // past 2π. Only close at the same vertex and within the
        // angular and arc-length budgets.
        let mut span = delta.abs();
        if ends[0] == ends[1] {
            let error = (span - 2. * PI).abs();
            if error > tol::ANGULAR || error * radius > FIT {
                return None;
            }
            span = 2. * PI;
        }
        if span == 0. || span > 2. * PI {
            return None;
        }
        let center = sh.motion.rate(t).0.point(origin);
        let (p, _, v) = sh.d1(Vec2::new(t, start))?;
        let radial = p - center;
        let frame = Frame::new(center, radial.cross(v) * delta.signum(), radial).ok()?;
        let curve = Curve::Circle(crate::geom::Circle { frame, radius });
        let mut angles = Vec::with_capacity(nodes.len());
        for (i, n) in nodes.iter().enumerate() {
            let a = if i + 1 == nodes.len() {
                span
            } else {
                (n.q[0].y - start) * delta.signum()
            };
            if angles.last().is_some_and(|&prev| a <= prev) || curve.eval(a).dist(n.p) > FIT {
                return None;
            }
            angles.push(a);
        }
        if curve.eval(0.).dist(ends[0]) > FIT || curve.eval(span).dist(ends[1]) > FIT {
            return None;
        }
        Some((curve, angles, span))
    }

    // A fixed material point turns at constant angular speed. Read
    // its angle from time so that neither a long arc nor a closing
    // arc loses its lift. On a circular rim the arc length bounds
    // the displacement from the prescribed endpoint at every time.
    pub(in super::super) fn orbit_arc(
        &self,
        sys: Sys,
        nodes: &[Node],
        ends: [Point3; 2],
    ) -> Option<(Curve, Vec<f64>, f64)> {
        let Sys::On(s, on) = sys else {
            return None;
        };
        let sh = &self.sheets[s];
        let curve = match &sh.map {
            SheetMap::Edge { curve } => Some(curve),
            // The twist of a turn is constant in body coordinates.
            // A fixed angle on the grazing meridian therefore names
            // one material point for the entire orbit.
            SheetMap::Graze {
                surface: Surface::Torus(r),
                form: ClosedForm::Meridian { .. },
                ..
            } if moving::level_turn(r, &sh.motion).is_some() => None,
            SheetMap::Graze {
                surface: Surface::Cylinder(_),
                form: ClosedForm::Circle,
                ..
            } => None,
            _ => return None,
        };
        let Motion::Turn {
            origin,
            axis,
            from,
            to,
        } = sh.motion
        else {
            return None;
        };
        let start = nodes.first()?.q[0].x;
        let v = match on {
            Con::Par(v) => v,
            // On a circular section of the cylinder, the ruling
            // factor has two isolated roots fixed in body coordinates.
            // Check the lift along the entire trace below.
            Con::Part(f, true)
                if matches!((curve,&self.faces[f].surface),
                (Some(Curve::Circle(r)),Surface::Cylinder(c)) if r.frame.z.cross(c.frame.z)==Vec3::ZERO
                && axis.cross(c.frame.z).norm()>tol::ANGULAR) =>
            {
                nodes.first()?.q[0].y
            }
            Con::Rate(f) if matches!(curve, Some(Curve::Circle(_))) => {
                // The sphere normal at p is parallel to p - o. Its
                // rate vanishes where (p - o) · (axis × (o - origin))
                // vanishes. Intersect that plane with the trim circle,
                // keeping the isolated root on the trace's angle lift.
                // On a cone parallel to the turn axis the axial
                // component of the normal does no work. Its radial
                // component gives the same plane on each parallel.
                let Curve::Circle(c) = curve? else {
                    return None;
                };
                let o = match &self.faces[f].surface {
                    Surface::Sphere(ball) => ball.frame.origin,
                    Surface::Cone(cone)
                        if cone.frame.z.cross(axis) == Vec3::ZERO
                            && c.frame.z.cross(axis) == Vec3::ZERO =>
                    {
                        cone.frame.origin
                    }
                    _ => return None,
                };
                let n = axis.unit()?.cross(o - origin).unit()?;
                let t = nodes.first()?.q[0].y;
                let period = 2. * PI;
                let root = Self::section_angles(c, o, n, SAME)?
                    .map(|a| a + period * ((t - a) / period).round())
                    .into_iter()
                    .min_by(|a, b| (t - a).abs().total_cmp(&(t - b).abs()))?;
                if !(sh.lo.y..=sh.hi.y).contains(&root) {
                    return None;
                }
                root
            }
            Con::Rate(f) => {
                // A turn has constant velocity in body coordinates.
                // On a straight trim of a plane the normal rate is
                // affine in the line parameter. Its isolated root
                // therefore travels on a single circle.
                let (Curve::Line(l), Surface::Plane(plane)) = (curve?, &self.faces[f].surface)
                else {
                    return None;
                };
                let across = plane.frame.z.cross(axis.unit()?);
                let slope = across.dot(l.dir);
                if slope.abs() <= tol::ANGULAR * l.dir.norm() {
                    return None;
                }
                let root = across.dot(origin - l.origin) / slope;
                if !(sh.lo.y..=sh.hi.y).contains(&root) {
                    return None;
                }
                root
            }
            _ => return None,
        };
        let delta = (nodes.last()?.q[0].x - start) * (to - from);
        let k = axis.unit()? * delta.signum();
        let p = sh.point(Vec2::new(start, v))?;
        let center = origin + k * k.dot(p - origin);
        let radius = p.dist(center);
        let span = delta.abs();
        if span > 2. * PI || radius * span <= tol::LINEAR {
            return None;
        }
        let arc = Curve::Circle(crate::geom::Circle {
            frame: Frame::new(center, k, p - center).ok()?,
            radius,
        });
        let mut angles = Vec::with_capacity(nodes.len());
        for n in nodes {
            let q = n.q[0];
            if q.y != v
                && !matches!(curve, Some(Curve::Circle(c)) if (q.y-v).abs()*c.radius <= FIT)
                && !matches!((on, curve), (Con::Rate(_), Some(Curve::Line(l))) if (q.y-v).abs()*l.dir.norm() <= FIT)
            {
                return None;
            }
            let a = (q.x - start) * (to - from) * delta.signum();
            if angles.last().is_some_and(|&prev| a <= prev) || arc.eval(a).dist(n.p) > FIT {
                return None;
            }
            angles.push(a);
        }
        if arc.eval(0.).dist(ends[0]) > FIT || arc.eval(span).dist(ends[1]) > FIT {
            return None;
        }
        Some((arc, angles, span))
    }

    // During translation the normal rate on an edge depends only
    // on the edge parameter. An isolated zero travels on a line,
    // as does a fixed vertex. Keep the lift: on a circular edge the
    // arc length bounds the displacement from the first generator.
    fn slide_line(
        &self,
        sys: Sys,
        nodes: &[Node],
        ends: [Point3; 2],
    ) -> Option<(Curve, Vec<f64>, f64)> {
        let Sys::On(s, Con::Rate(_) | Con::Par(_)) = sys else {
            return None;
        };
        let sh = &self.sheets[s];
        let (Motion::Slide(d), SheetMap::Edge { curve }) = (&sh.motion, &sh.map) else {
            return None;
        };
        let a = nodes.first()?.q[0];
        let delta = nodes.last()?.q[0].x - a.x;
        let speed = d.norm();
        let span = delta.abs() * speed;
        if span <= tol::LINEAR {
            return None;
        }
        let line = Curve::Line(crate::geom::Line {
            origin: sh.point(a)?,
            dir: d.unit()? * delta.signum(),
        });
        let mut times = Vec::with_capacity(nodes.len());
        for n in nodes {
            let q = n.q[0];
            if q.y != a.y
                && !matches!(curve, Curve::Circle(c) if (q.y - a.y).abs() * c.radius <= FIT)
            {
                return None;
            }
            let t = (q.x - a.x) * delta.signum() * speed;
            if times.last().is_some_and(|&prev| t <= prev) || line.eval(t).dist(n.p) > FIT {
                return None;
            }
            times.push(t);
        }
        if line.eval(0.).dist(ends[0]) > FIT || line.eval(span).dist(ends[1]) > FIT {
            return None;
        }
        Some((line, times, span))
    }

    pub(in super::super) fn edge_with_parameters(
        &self,
        c: &WallCurve,
        ends: [Point3; 2],
        params: &mut Vec<f64>,
    ) -> Result<(Curve, Vec<Node>, f64)> {
        let sys = c.sys;
        let mut nodes = c.nodes.clone();
        if let Sys::On(s, Con::Par(_)) = sys
            && self.edge_of(s).is_some()
        {
            // A vertex trajectory has one free coordinate: time.
            // At a shared end recover it along that trajectory, keeping
            // the source vertex fixed on every incident sheet.
            let sh = &self.sheets[s];
            for (k, p) in [0, nodes.len() - 1].into_iter().zip(ends) {
                let z = nodes[k];
                if !(FIT..=SAME).contains(&z.p.dist(p)) {
                    continue;
                }
                let mut q = z.q[0];
                let Some((x, v, _)) = sh.d1(q) else { continue };
                q.x += (p - x).dot(v) / v.norm2();
                if !(0.0..=1.0).contains(&q.x) {
                    continue;
                }
                if let Some(next) = self.node(sys, [q, q])
                    && next.p.dist(p) <= FIT
                    && let Some(old) = self.contacts(sys, &z)
                    && let Some(new) = self.contacts(sys, &next)
                    && self.at_once(p, &old[0], &new[0])
                {
                    nodes[k] = next;
                }
            }
        }
        // A shared vertex can be more accurate than the last step of a
        // nearly tangent crossing. Keep the vertex fixed and recover its
        // coordinates on both sheets before interpolating the edge.
        if matches!(sys, Sys::Cross(..)) {
            for (k, p) in [0, nodes.len() - 1].into_iter().zip(ends) {
                let z = nodes[k];
                if let Some(next) = self.at_vertex(sys, z, p)? {
                    nodes[k] = next;
                }
            }
        }
        // A step can land exactly on the solved endpoint. There is
        // only one interpolation condition there. Retain coincident
        // positions with different contact parameters or seam lifts.
        nodes.dedup_by(|a, b| a.p == b.p && a.q == b.q);
        if nodes.len() < 2 {
            return Err(unsupported("a curve with no distinct contact samples"));
        }
        let exact = |nodes: &[Node]| {
            self.fixed_time_arc(sys, nodes, ends)
                .or_else(|| self.orbit_arc(sys, nodes, ends))
                .or_else(|| self.slide_line(sys, nodes, ends))
        };
        if let Some((curve, mut values, span)) = exact(&nodes) {
            // Supply the face drawings with at least their usual
            // number of points, without interpolating a spatial spline.
            while nodes.len() <= LEAST {
                let mut more = vec![nodes[0]];
                for (pair, interval) in nodes.windows(2).zip(values.windows(2)) {
                    let q = pair[0].q[0].lerp(pair[1].q[0], 0.5);
                    // A step can stop one representable instant short
                    // of the end. Its rounded midpoint may repeat a
                    // time or an arc length. Keep both contacts and
                    // refine the other intervals instead.
                    let speed = match (&curve, self.carve.motion, sys) {
                        (Curve::Line(_), Motion::Slide(d), _) => Some(d.norm()),
                        (
                            Curve::Circle(_),
                            Motion::Turn { from, to, .. },
                            Sys::On(_, Con::Par(_) | Con::Rate(_)),
                        ) => Some((to - from).abs()),
                        _ => None,
                    };
                    if let Some(speed) = speed {
                        let t = (q.x - nodes[0].q[0].x).abs() * speed;
                        if !(interval[0] < t && t < interval[1]) {
                            more.push(pair[1]);
                            continue;
                        }
                    }
                    more.push(
                        self.node(sys, [q, q])
                            .ok_or_else(|| unsupported("a missing point on an exact edge"))?,
                    );
                    more.push(pair[1]);
                }
                if more.len() == nodes.len() {
                    return Err(unsupported("no distinct midpoint on an exact edge"));
                }
                nodes = more;
                values = exact(&nodes)
                    .ok_or_else(|| unsupported("an exact edge lost its parameter"))?
                    .1;
            }
            *params = values;
            nodes[0].p = ends[0];
            nodes.last_mut().unwrap().p = ends[1];
            return Ok((curve, nodes, span));
        }
        // Where thinning moved the end of a circular rim, the edge
        // must bend to its new corner. Keep the radial error of the
        // fit to the displacement of one angular tolerance at the rim.
        let fit = match sys {
            Sys::On(s, Con::Tau(_)) if c.eased.iter().any(Option::is_some) => {
                match &self.sheets[s].map {
                    SheetMap::Edge {
                        curve: Curve::Circle(r),
                    } if matches!(self.carve.motion, Motion::Slide(_)) => {
                        FIT.min(r.radius * tol::ANGULAR)
                    }
                    _ => FIT,
                }
            }
            _ => FIT,
        };
        let mut steps: Vec<Step> = nodes[1..].iter().map(|_| Step::default()).collect();
        let off = [ends[0] - nodes[0].p, ends[1] - nodes[nodes.len() - 1].p];
        // Each round halves a span at least, and one as short as a corner is wide is not halved: a
        // halved span makes the ones beside it stray, so that the rounds may run along the curve.
        loop {
            self.run.poll()?;
            let ts = lengths(&nodes);
            let whole = ts[ts.len() - 1];
            let share = |k: usize, t: f64| match c.eased[k] {
                Some(over) => {
                    let x = (t / over.min(whole)).min(1.0);
                    (1.0 - x) * (1.0 - x) * (1.0 + 2.0 * x)
                }
                None => 1.0 - t / whole,
            };
            let moved = |p: Point3, t: f64| p + off[0] * share(0, t) + off[1] * share(1, whole - t);
            let mut at: Vec<Point3> = nodes.iter().zip(&ts).map(|(x, &t)| moved(x.p, t)).collect();
            (at[0], at[nodes.len() - 1]) = (ends[0], ends[1]);
            let spline = BSpline::interpolate_at(&at, &ts)?;
            let spline = Curve::BSpline(spline);
            let mut next = vec![nodes[0]];
            let mut after = Vec::with_capacity(steps.len());
            for (k, (step, w)) in steps.into_iter().zip(nodes.windows(2)).enumerate() {
                let (a, b) = (w[0], w[1]);
                let mid = step.middle(|| self.halfway(sys, &a, &b)).ok_or_else(|| {
                    unsupported(&format!(
                        "the middle of step {k} of {} of {} is not solved, {:e} long, from {:?} to {:?}",
                        nodes.len() - 1,
                        self.title(sys),
                        a.p.dist(b.p),
                        a.q,
                        b.q
                    ))
                })?;
                // At the quarters too, as the edge's place in its faces is fitted: where the
                // contacts run into one the curve's points crowd to that end of the step.
                let holds = |p: &Node| {
                    let p = moved(p.p, spline.project(p.p, ts[k], ts[k + 1]));
                    spline.eval(spline.project(p, ts[k], ts[k + 1])).dist(p) <= fit
                };
                let quarter = |k: usize, a: &Node, b: &Node| {
                    (*step.quarters[k].get_or_init(|| self.halfway(sys, a, b)))
                        .is_some_and(|p| holds(&p))
                };
                if holds(&mid) && quarter(0, &a, &mid) && quarter(1, &mid, &b) {
                    after.push(step);
                } else {
                    if a.p.dist(b.p) <= SAME {
                        return Err(Error::Numerical(format!(
                            "the fit of {} did not reach its tolerance at {:?}",
                            self.title(sys),
                            a.p
                        )));
                    }
                    next.push(mid);
                    after.extend(step.halves());
                }
                next.push(b);
            }
            steps = after;
            if next.len() == nodes.len() {
                // Exact points enough that a face's drawing of the edge guesses none between
                // them: near a swallowtail a guess comes down on another of the sheet's folds.
                *params = ts;
                while nodes.len() <= LEAST {
                    let mut times = vec![params[0]];
                    let mut more = vec![nodes[0]];
                    let mut after = Vec::with_capacity(2 * steps.len());
                    for (j, (w, step)) in nodes.windows(2).zip(steps).enumerate() {
                        match step.middle(|| self.halfway(sys, &w[0], &w[1])) {
                            Some(mid) => {
                                let t = spline.project(mid.p, params[j], params[j + 1]);
                                times.push(t);
                                more.push(mid);
                                after.extend(step.halves());
                            }
                            None => after.push(step),
                        }
                        times.push(params[j + 1]);
                        more.push(w[1]);
                    }
                    steps = after;
                    if more.len() == nodes.len() {
                        break;
                    }
                    *params = times;
                    nodes = more;
                }
                nodes[0].p = ends[0];
                nodes.last_mut().unwrap().p = ends[1];
                return Ok((spline, nodes, whole));
            }
            nodes = next;
        }
    }
}
