//! Choose and fit a surface for a traced region.

use super::*;

impl Net<'_> {
    // For a steady twist the normal rate along a torus meridian
    // is a cos(v) + b sin(v). Its sine coefficient is the axial
    // speed of the centre plus the axial speed due to rotation at
    // the major circle. If the former dominates everywhere, neither
    // angular root can meet the other anywhere in a full turn.
    pub(super) fn regular_meridians(sh: &ExactSheet) -> bool {
        // An oval sheet is admitted only for a steady twist with
        // one simple latitude root at every longitude. Uniqueness
        // makes that root periodic, including across a lifted trim.
        if matches!(
            sh.map,
            SheetMap::Graze {
                form: ClosedForm::Oval,
                still: None,
                over: None,
                ..
            }
        ) {
            return true;
        }
        let SheetMap::Graze {
            surface: Surface::Torus(t),
            form: ClosedForm::Harmonic { .. },
            still: None,
            over: None,
            ..
        } = &sh.map
        else {
            return false;
        };
        let Some(tw) = sh.motion.steady() else {
            return false;
        };
        let z = t.frame.z;
        let v = tw.at(t.frame.origin);
        v.dot(z).abs()
            > t.major * tw.omega.cross(z).norm()
                + tol::ANGULAR * (v.norm() + t.major * tw.omega.norm())
    }

    /// The surface fitted to sheet `s` over its parameters from `lo` to `hi`, through its drops in
    /// rank `drops`: a spline edge's keeps the edge's own knots, where the spline's higher
    /// derivatives jump. Its places are read on the threads of `hands` free at each round.
    fn fitted(laid: &Laid, size: f64, drops: &[Vec2], hands: &threads::Budget) -> Result<Surface> {
        let (sh, lean) = (laid.sh, laid.lean);
        let border = FitBorder::new(
            laid.r
                .lines
                .iter()
                .flat_map(|l| ring_sides(l))
                .map(|(a, b)| (lean.to(a), lean.to(b)))
                .collect(),
        );
        let (lo, hi) = laid.leant();
        let drops = &drops.iter().map(|&q| lean.to(q)).collect::<Vec<_>>()[..];
        if let SheetMap::Edge { curve } = &sh.map
            && lean.is_none()
        {
            let pose = |tau: f64| sh.motion.rate(tau).0;
            let made = match (curve.spline(), curve) {
                (Some(c), _) => moving::fit::carried(c, &pose, lo, hi, drops, drops)?,
                (None, Curve::Nurbs(c)) => {
                    moving::fit::carried_rational(c, &pose, lo, hi, drops, drops)?
                }
                _ => None,
            };
            if let Some(surface) = made {
                return Ok(surface);
            }
        }
        // A solved curve's sheet is only its face's as far as the face goes: past it the fit runs
        // through whatever is there, unchecked. The border itself is checked where the curves
        // along it are drawn on the surface.
        // Off the region the sheet may run off, or end: only what comes near it is held to the map.
        let care = |q: Vec2, h: Vec2| border.enters(q, h);
        // An envelope's normal is its face's, so its rank drops where one factor is nothing: along
        // a curve, its fold, which the fit's own is held to at the corners. A moving edge's drops at
        // places alone, which the fit's are held to.
        let (own, folds) = match sh.map {
            SheetMap::Graze { .. } => (&[][..], drops),
            _ => (drops, &[][..]),
        };
        // The map takes most of the time, so many places are read on many threads: those of the
        // operation's that no other face's fit is on.
        let many =
            |qs: &[Vec2]| threads::map_within(hands, qs.len(), |i| laid.point(lean.from(qs[i])));
        let map = |q: Vec2| laid.point(lean.from(q));
        let jumps = sh.jumps();
        let slides = |q: Vec2| sh.slides(lean.from(q), jumps?);
        if let SheetMap::Graze {
            surface: Surface::Sphere(ball),
            form: ClosedForm::Great { .. },
            ..
        } = &sh.map
            && drops.is_empty()
            && laid.whole
        {
            let error = (hi.y - lo.y - std::f64::consts::TAU).abs();
            if error <= tol::ANGULAR && error * ball.radius <= FIT {
                // The shear adds a function of time alone to the
                // angle. At fixed time its angular derivative is one.
                let tangent = |x| sh.d1(lean.from(Vec2::new(x, lo.y))).map(|(_, _, d)| d);
                return moving::fit::with_seam(
                    &map,
                    &many,
                    lo,
                    hi,
                    size,
                    &care,
                    drops,
                    own,
                    folds,
                    &slides,
                    Some(&tangent),
                );
            }
        }
        moving::fit::surface_by(&map, &many, lo, hi, size, &care, drops, own, folds, &slides)
    }

    // For grazing strips we also use radial support to identify
    // contacts on the common border. Certify equal source radii and
    // equal distances of the axes, independently of the fitted frame.
    pub(super) fn compatible_strips(
        a: &ExactSheet,
        b: &ExactSheet,
        frame: &Frame,
        p: Point3,
        q: Point3,
    ) -> bool {
        use crate::mesh::zero_products;
        let cylinder = |s: &ExactSheet| match &s.map {
            SheetMap::Graze {
                surface: Surface::Cylinder(c),
                ..
            } => Some((c.frame.origin, c.radius)),
            _ => None,
        };
        let ((u, r), (v, s)) = match (cylinder(a), cylinder(b)) {
            (None, None) => return true,
            (Some(x), Some(y)) => (x, y),
            _ => return false,
        };
        let o = frame.origin;
        let (x, y, k) = (u - o, v - o, frame.z);
        let exact = |u: Point3, d: Vec3| {
            [(u.x, o.x, d.x), (u.y, o.y, d.y), (u.z, o.z, d.z)]
                .into_iter()
                .all(|(a, b, c)| zero_products(&[(a, 1.), (-b, 1.), (-c, 1.)]))
        };
        r == s
            && exact(u, x)
            && exact(v, y)
            && (p - u).dot(x - k * x.dot(k)) > 0.
            && (q - v).dot(y - k * y.dot(k)) > 0.
            && zero_products(&[
                (x.x, k.x),
                (x.y, k.y),
                (x.z, k.z),
                (-y.x, k.x),
                (-y.y, k.y),
                (-y.z, k.z),
            ])
            && zero_products(&[
                (x.x, x.x),
                (x.y, x.y),
                (x.z, x.z),
                (-y.x, y.x),
                (-y.y, y.y),
                (-y.z, y.z),
            ])
    }

    /// Compare radii and phase differences in the body frame. Applying
    /// the same initial rotation to both can round equal radii apart.
    pub(in super::super) fn axial(&self, s: usize) -> Option<(Cylinder, f64, crate::geom::Line)> {
        let sh = &self.sheets[s];
        let (origin, axis, angle) = match sh.motion {
            Motion::Turn {
                origin,
                axis,
                from,
                to,
            } => (origin, axis, to - from),
            Motion::Screw { screw, from, to } => {
                (screw.origin, screw.axis, screw.sign * (to - from))
            }
            _ => return None,
        };
        let axis = axis.unit()?;
        let mut line = match &sh.map {
            SheetMap::Edge {
                curve: Curve::Line(line),
            } => line.clone(),
            SheetMap::Graze {
                surface: Surface::Plane(_),
                form: ClosedForm::Line { .. },
                still: None,
                over: None,
                ..
            } if self.faces[self.face_of(s)?].turn_plane == TurnPlane::Axial => {
                // The zero of the normal rate is a fixed line parallel
                // to the axis. Read its parameter in the body frame.
                // Differentiate in the body frame. Subtracting two
                // placed points loses the direction at large offsets.
                let line = sh.generator_jet(Vec2::ZERO)?.1;
                crate::geom::Line {
                    origin: line.value(),
                    dir: line.d1(1),
                }
            }
            SheetMap::Graze {
                surface: Surface::Cylinder(c),
                form: ClosedForm::Across { .. },
                still: None,
                over: None,
                ..
            } if c.frame.z.cross(axis) == Vec3::ZERO && angle.abs() < 2. * PI => {
                crate::geom::Line {
                    origin: sh.generator(Vec2::ZERO)?.1,
                    dir: c.frame.z,
                }
            }
            _ => return None,
        };
        if line.dir.cross(axis) != Vec3::ZERO {
            // A rigid placement can round the edge and axis in
            // different directions. The transverse drift is linear
            // in the edge parameter, and the motion preserves it.
            let aligned = axis * line.dir.dot(axis);
            let drift = line.dir.dist(aligned);
            if drift > crate::sweep::solid::motion::ROUNDED * line.dir.norm()
                || drift * sh.lo.y.abs().max(sh.hi.y.abs()) > FIT
            {
                return None;
            }
            line.dir = aligned;
        }
        let d = line.origin - origin;
        let radius = d.cross(axis).norm();
        if radius <= tol::LINEAR {
            return None;
        }
        let frame = Frame::new(origin, axis, d).ok()?;
        Some((Cylinder { frame, radius }, angle, line))
    }

    /// The surface of the face on region `r` of the sheet `sh`, called `title`, and how its parameters lean from the
    /// sheet's: `own` as the region needs, or squared to its border. With `over` it is fitted over those
    /// of its parameters too, which lean as said there. It is fitted on the threads of `hands`.
    pub(super) fn surface(
        (sh, title, partial_zone, plane): (&ExactSheet, &str, bool, TurnPlane),
        r: &Region,
        halves: &[Half],
        size: f64,
        [own, squared]: [Lean; 2],
        over: Option<(Extent, Lean)>,
        hands: &threads::Budget,
    ) -> Result<(Surface, Chart)> {
        if let SheetMap::Graze {
            surface: Surface::Torus(t),
            form: ClosedForm::Parallel { half },
            ..
        } = &sh.map
            && let Motion::Turn { from, to, .. } = sh.motion
            && let Some(k) = moving::diameter_turn(t, &sh.motion)
        {
            // Each half of a material equator goes from pole to
            // pole. Its material angle changes latitude at unit
            // speed. Take longitude zero inside this half, where
            // the radial direction is defined.
            let radius = t.major + if *half { -t.minor } else { t.minor };
            let mut ys = r
                .rings
                .iter()
                .flatten()
                .flat_map(|&h| &halves[h].pts)
                .map(|q| q.y);
            let y = ys
                .next()
                .ok_or_else(|| unsupported("empty equator sector"))?;
            let (lo, hi) = ys.fold((y, y), |(l, h), u| (l.min(u), h.max(u)));
            let mid = (lo + hi) * 0.5;
            let (p, _, dir) = sh
                .d1(Vec2::new(0., mid))
                .ok_or_else(|| unsupported("undefined equator"))?;
            let origin = t.frame.origin;
            let frame = Frame::new(origin, k, p - origin)?;
            let slope = dir.dot(k).signum();
            let lat = (p - origin).dot(k).atan2((p - origin).cross(k).norm());
            if (lat.abs() + (hi - lo) * 0.5 - PI / 2.) * radius > FIT {
                return Err(unsupported("an equator crosses its pole"));
            }
            return Ok((
                Surface::Sphere(crate::geom::Sphere { frame, radius }),
                Chart::Generator {
                    origin: Vec2::new(0., lat - slope * mid),
                    time: Vec2::new(to - from, 0.),
                    across: Vec2::new(0., slope),
                },
            ));
        }
        if let SheetMap::Cap { surface, tau, .. } = &sh.map {
            return Ok((
                surface.transformed(&sh.motion.rate(*tau).0),
                Chart::Fit(squared),
            ));
        }
        if let SheetMap::Graze {
            form: ClosedForm::Meridian { half },
            surface: Surface::Torus(t),
            ..
        } = &sh.map
            && let Some(tw) = sh.motion.steady()
            && tw.omega.norm() > 0.
            && matches!(sh.motion, crate::sweep::Motion::Turn { .. })
        {
            let k = tw.omega.unit().unwrap();
            let v = tw.at(t.frame.origin);
            let arm = v.cross(k) * (1. / tw.omega.norm());
            if arm.cross(t.frame.z) == Vec3::ZERO && arm.dot(t.frame.z) > t.minor {
                let z = k * if *half { -1. } else { 1. };
                let pose = sh.motion.rate(0.).0;
                let origin = t.frame.origin - arm + z * t.major;
                let frame = Frame::new(pose.point(origin), pose.vector(z), pose.vector(arm))?;
                return Ok((
                    Surface::Torus(crate::geom::Torus {
                        frame,
                        major: arm.norm(),
                        minor: t.minor,
                    }),
                    Chart::Generator {
                        origin: Vec2::new(0., PI / 2.),
                        time: Vec2::new(tw.omega.dot(z), 0.),
                        across: Vec2::new(0., -1.),
                    },
                ));
            }
        }
        if let SheetMap::Edge {
            curve: Curve::Circle(c),
        } = &sh.map
            && let Motion::Turn {
                origin,
                axis,
                from,
                to,
            } = sh.motion
            && ((to - from).abs() == std::f64::consts::TAU || partial_zone)
            && let Some(k) = axis.unit()
        {
            let arm = c.frame.origin - origin;
            let radial = arm - k * k.dot(arm);
            // The intersection of the rim and turn axes is at
            // constant distance from the entire rim. Keep longitude
            // single-valued relative to the rotating centre.
            let n = c.frame.z;
            let d = k.cross(n);
            let in_plane =
                |v: Vec3| crate::mesh::zero_products(&[(d.x, v.x), (d.y, v.y), (d.z, v.z)]);
            let exact = [arm, k, n].into_iter().all(in_plane);
            if radial.dot(n) != 0.
                && (exact
                    || (partial_zone || k.dot(n).abs() <= crate::sweep::solid::motion::ROUNDED)
                        && super::super::walk::rounded_pivot(c.frame.origin, origin, k, n))
                && radial.norm() > c.radius * k.dot(n).abs()
            {
                let distance = radial.norm();
                let axial = radial.norm2() / radial.dot(n);
                let hub = if exact {
                    c.frame.origin - n * axial
                } else {
                    // Keep the sphere centred on the turn axis even
                    // when the rim axis misses it by rounding.
                    c.frame.origin - radial - k * (axial * n.dot(k))
                };
                let frame = Frame::new(hub, k, sh.motion.rate(0.).0.vector(radial))?;
                let tangent = k.cross(radial) / distance;
                let project = |a: Vec3| {
                    Vec3::new(a.dot(radial / distance), a.dot(tangent), a.dot(k)) * c.radius
                };
                return Ok((
                    Surface::Sphere(crate::geom::Sphere {
                        frame,
                        radius: axial.hypot(c.radius),
                    }),
                    Chart::Zone {
                        travel: to - from,
                        center: Vec3::new(distance, 0., axial * n.dot(k)),
                        x: project(c.frame.x),
                        y: project(c.frame.y),
                    },
                ));
            }
        }
        // For perpendicular axes k and a, the normal rate per radian
        // factors as (a·(center-origin)+v) n·(k × a). Away from the
        // zero section the two grazing normals are k and -k.
        if let SheetMap::Graze {
            surface: Surface::Cylinder(c),
            form: ClosedForm::Across { .. } | ClosedForm::Ruling { .. },
            still: None,
            ..
        } = &sh.map
            && let Motion::Turn {
                origin,
                axis,
                from,
                to,
            } = sh.motion
            && from != to
            && let Some(k) = axis.unit()
        {
            let axial = (c.frame.origin - origin).dot(c.frame.z);
            let slope = c.frame.z.dot(k).abs();
            // A fixed ruling may end on the turn axis. Rotation
            // preserves height along k, so the height variation
            // over the entire swept line is its span times slope.
            let fixed = matches!(
                sh.map,
                SheetMap::Graze {
                    form: ClosedForm::Ruling { .. },
                    ..
                }
            ) && slope <= crate::sweep::solid::motion::ROUNDED
                && (sh.hi.y - sh.lo.y) * slope <= FIT;
            if fixed
                || slope == 0. && (axial + sh.lo.y > tol::LINEAR || axial + sh.hi.y < -tol::LINEAR)
            {
                let mut q = sh.lo.lerp(sh.hi, 0.5);
                // A ruling spanning the pivot can have zero speed
                // at its midpoint. Use the farther end for the normal.
                if fixed && axial + sh.lo.y < -FIT && axial + sh.hi.y > FIT {
                    q.y = if axial + q.y > 0. { sh.hi.y } else { sh.lo.y };
                }
                let (p, u, v) = sh
                    .d1(q)
                    .ok_or_else(|| unsupported("undefined transverse ruling"))?;
                let n = if u.cross(v).dot(k) > 0. { k } else { -k };
                let frame = Frame::new(p, n, v)?;
                return Ok((
                    Surface::Plane(crate::geom::Plane { frame }),
                    Chart::Fit(squared),
                ));
            }
        }
        if let Some(made) = Chart::sliding_circle(sh) {
            return Ok(made);
        }
        if let Some(made) = Chart::meridian(sh) {
            return Ok(made);
        }
        if let Some(made) = Chart::great_turn(sh) {
            return Ok(made);
        }
        // A line normal to the turn axis stays at one height.
        // At its nearest point to the axis the two derivatives of
        // the revolution are parallel. When that point ends the
        // generator, use the plane's regular chart all the way to
        // the limiting circle. On either side the radius is monotone.
        if let SheetMap::Edge {
            curve: Curve::Line(l),
        } = &sh.map
            && let Motion::Turn { origin, axis, .. } = sh.motion
            && let Some(k) = axis.unit()
            && crate::mesh::zero_products(&[(l.dir.x, k.x), (l.dir.y, k.y), (l.dir.z, k.z)])
        {
            let foot = (origin - l.origin).dot(l.dir) / l.dir.norm2();
            if (foot - sh.lo.y).abs().min((foot - sh.hi.y).abs()) * l.dir.norm() <= FIT
                && let Some((p, u, v)) = sh.d1(sh.lo.lerp(sh.hi, 0.5))
                && u.cross(v).dot(k) != 0.
            {
                let n = if u.cross(v).dot(k) > 0. { k } else { -k };
                let frame = Frame::new(p, n, v)?;
                return Ok((
                    Surface::Plane(crate::geom::Plane { frame }),
                    Chart::Fit(squared),
                ));
            }
        }
        if let Some(made) = Chart::edge(sh) {
            return Ok(made);
        }
        let pts = (r.rings.iter().flatten()).flat_map(|&h| &halves[h].pts);
        let seed = r.lines.first().and_then(|line| line.first());
        let (lo, hi) = span(pts.chain(seed));
        if let Some(made) = Chart::axial_ruling(sh, lo.y, hi.y, plane) {
            return Ok(made);
        }
        if let Some(made) = Chart::screw_line(sh, lo, hi) {
            return Ok(made);
        }
        if let Some(made) = Chart::inclined_plane(sh, lo.y, hi.y) {
            return Ok(made);
        }
        // Where the sheet drops in rank at a corner, a pinch, the fit holds the corner and drops
        // there too. The fit is held to the sheet either way: one named here only makes it finer
        // beside the corner.
        let drops: Vec<Vec2> = r
            .rings
            .iter()
            .flatten()
            .map(|&h| halves[h].pts[0])
            .filter(|&q| {
                sh.d1(q).is_some_and(|(_, u, v)| {
                    u.cross(v).norm() <= tol::ANGULAR * u.norm() * v.norm()
                })
            })
            .collect();
        // A regular meridian sheet repeats after one longitude
        // turn. Keep the trim's lift but fit an entire period without
        // shearing it in time. A spline over the measured seam width
        // would wrap by that width instead of the generator's period.
        let period = std::f64::consts::TAU;
        if drops.is_empty()
            && over.is_none()
            && hi.y - lo.y >= period
            && Self::regular_meridians(sh)
        {
            // Use the same knots for every lift of the boundary.
            let lo = Vec2::new(lo.x, 0.);
            let end = Vec2::new(hi.x, period);
            let laid = Laid::new(sh, r, (lo, end), (Lean::default(), true), None);
            let map = |q| laid.point(q);
            let many = |qs: &[Vec2]| threads::map_within(hands, qs.len(), |i| map(qs[i]));
            let surface = moving::fit::surface_by(
                &map,
                &many,
                lo,
                end,
                size,
                &|_, _| true,
                &[],
                &[],
                &[],
                &|_| None,
            )?;
            if surface.v_period().is_none() {
                return Err(unsupported("a grazing sheet that does not close"));
            }
            return Ok((surface, Chart::Fit(Lean::default())));
        }
        // Off the face the series that go on from different places on its border differ, and where they
        // part by more than the fit is close there no fit is found. The sheet's own points there may
        // leave the face's by another fold, and are taken last.
        let tries = [(squared, false), (own, false), (squared, true), (own, true)];
        let mut made = Err(Error::Canceled);
        for (k, &by) in tries.iter().enumerate() {
            if k % 2 == 1 && squared == own || by.1 && !solved(sh) {
                continue;
            }
            if over.is_some_and(|(_, lean)| lean != by.0) {
                continue;
            }
            let laid = Laid::new(sh, r, (lo, hi), by, over.map(|x| x.0));
            made = Net::fitted(&laid, size, &drops, hands).map(|s| (s, Chart::Fit(by.0)));
            if !matches!(made, Err(Error::Numerical(_))) {
                break;
            }
        }
        made.map_err(|e| match e {
            Error::Canceled => e,
            e => unsupported(&format!(
                "{title} over its region from {lo:?} to {hi:?}: {e}"
            )),
        })
    }

    /// The surface of region `r`, made of its sheet, how it leans, and where on it the curves round the
    /// region run, ring by ring: all of them within its parameters, past which it is no surface.
    ///
    /// The surface is `made` over the box of the points the curves were followed by. A curve that turns back
    /// between two of them runs past the box there. Drawn on the surface, whose polynomials go on past its
    /// side, it tells how far: the surface is then made `again` over the box widened to where the curves
    /// were drawn, and by as much again, as they move with the surface.
    pub(super) fn drawn_in(
        &self,
        r: &Region,
        halves: &[Half],
        pieces: &[PieceGeom],
        made: (Surface, Chart),
        again: impl Fn((Extent, Lean)) -> Result<(Surface, Chart)>,
    ) -> Result<(Surface, Chart, Vec<UvMap>)> {
        let (mut surface, mut lean) = made;
        let mut tries = moving::region::AGAIN;
        loop {
            self.run.poll()?;
            let own = matches!(lean, Chart::Generator { .. } | Chart::Zone { .. })
                || matches!(surface, Surface::Nurbs(_))
                || matches!(self.sheets[r.sheet].map, SheetMap::Cap { .. });
            let drawn = own && !matches!(surface, Surface::Plane(_));
            let within = extent(&surface);
            let mut maps = Vec::new();
            let mut wide = within;
            for &h in r.rings.iter().flatten() {
                let (half, pg) = (&halves[h], &pieces[halves[h].curve]);
                let mut pts: Vec<Vec2> = half.pts.iter().map(|&q| lean.to(q)).collect();
                if !half.forward {
                    pts.reverse();
                }
                let Some(curve) = &pg.curve else {
                    // A pole.
                    maps.push(UvMap::Affine {
                        origin: pts[0],
                        dir: pts[pts.len() - 1] - pts[0],
                    });
                    continue;
                };
                if !drawn {
                    maps.push(UvMap::Projected);
                    continue;
                }
                let inside = within
                    .and_then(|x| fit_spline_within(&surface, curve, pg.range, &pts, ASIDE, x));
                if let Some(sp) = inside {
                    maps.push(UvMap::Spline(Rc::new(sp)));
                    continue;
                }
                let Some(sp) = fit_spline_beside(&surface, curve, pg.range, &pts, ASIDE) else {
                    return Err(unsupported(&format!(
                        "the curve {} is not drawn on {} within the tolerance",
                        self.title(self.curves[half.curve].sys),
                        self.sheet_title(r.sheet)
                    )));
                };
                if let Some(x) = &mut wide {
                    moving::region::widen(x, &sp);
                }
                maps.push(UvMap::Spline(Rc::new(sp)));
            }
            let (Some(from), Some(to)) = (within, wide) else {
                return Ok((surface, lean, maps));
            };
            if from == to {
                return Ok((surface, lean, maps));
            }

            if tries == 0 {
                return Err(unsupported(&format!(
                    "{} has a curve its surface is not fitted to hold",
                    self.sheet_title(r.sheet)
                )));
            }
            tries -= 1;
            let Chart::Fit(by) = lean else {
                return Err(unsupported("a bounded generator surface"));
            };
            (surface, lean) = again((moving::region::past(from, to), by))?;
        }
    }
}
