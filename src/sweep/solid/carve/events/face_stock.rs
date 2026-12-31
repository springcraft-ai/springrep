// The annular stock restricts where the cutter is queried. The
// angles describe the cut; classification against the stationary
// faces remains separate, including on the two sloping boundaries.
struct FaceStock<'a> {
    radii: Iv,
    heights: Iv,
    caps: [[Iv; 2]; 2],
    path: [[f64; 2]; 2],
    shifts: &'a [f64],
    band: Band,
    inner: Band,
    outer: Band,
    lower: LowerEnd,
}

#[test]
fn an_annulus_can_meet_only_the_outer_part_of_a_thread() {
    use crate::{
        math::{Frame, Vec2, Vec3 as V},
        primitive,
        profile::Profile,
        sweep::{Helix, Motion, helix, revolve},
    };
    let axis = V::new(0., 20., 1.);
    let frame = |p| Frame::new(p, V::Z, V::X).unwrap();
    let root = 1.1 + 1.25 * 0.375;
    let tip = 1.1 - 1.25 * 0.375;
    let shape = Profile::polygon(
        &[
            Vec2::new(-root, 3.75),
            Vec2::new(root, 3.75),
            Vec2::new(tip, 6.25),
            Vec2::new(-tip, 6.25),
        ],
        &["base", "right", "tip", "left"],
    );
    let screw = Helix {
        origin: axis,
        axis: V::X,
        rise: 1.,
        sign: 1.,
    };
    let long = helix(&shape, &frame(axis), &screw, 4. * TAU, "strip").unwrap();
    let slab = primitive::block(
        &frame(V::new(2. * TAU - 10., 13., -6.)),
        V::new(20., 14., 14.),
        "ends",
    )
    .unwrap();
    let tool = crate::boolean::intersection(&long, &slab).unwrap();
    let motion = Motion::Then(
        Box::new(Motion::Turn {
            origin: axis,
            axis: V::X,
            from: 0.,
            to: TAU,
        }),
        Box::new(Motion::Turn {
            origin: V::ZERO,
            axis: V::Z,
            from: 0.,
            to: -TAU / 15.,
        }),
    );
    let shifts = (0..15)
        .map(|j| -TAU * f64::from(j) / 15.)
        .collect::<Vec<_>>();
    // At the top, (Y-20)^2 <= 6.25^2-6.249^2, so every possible
    // positive x lies between 7 and 9, clear of both ends.
    let ring = revolve(
        &Profile::polygon(
            &[
                Vec2::new(21.5, -6.),
                Vec2::new(21.75, -6.),
                Vec2::new(21.75, -5.249),
                Vec2::new(21.5, -5.249),
            ],
            &["floor", "rim", "top", "bore"],
        ),
        &Frame::new(V::ZERO, -V::Y, V::X).unwrap(),
        V::ZERO,
        V::Z,
        TAU,
        "ring",
    )
    .unwrap();
    let face = FaceStock::read(&ring, &tool, &motion, &shifts).unwrap();
    // This shallow cut ends at the cap before reaching the switch.
    assert!(face.upper_tip::<9>().is_none());
    assert_eq!(face.lower, LowerEnd::Decreasing);
    let full = Iv::new(0., TAU);
    assert!(face.cut(21.5, -6., full).unwrap().possible.is_empty());
    assert!(!face.cut(21.5, -5.249, full).unwrap().removed.is_empty());
    let (band, _) = Band::away_from_ends(&tool, axis, face.radii, face.heights).unwrap();
    let sep = axis.z + 5.249;
    let t = (6.25_f64.powi(2) - sep * sep).sqrt();
    let (height, contact) = band.face_radial(21.5, t, false, face.path).unwrap();
    assert!(!contact.images.is_empty());
    for image in contact.images {
        let states = face.flank_images(21.5, height, image.angle, false).unwrap();
        assert_eq!(states, vec![Exposure::Exposed; shifts.len()]);
        let row = face
            .image_row(21.5, height, &image, Crossing::Angular { right: false })
            .unwrap();
        assert_eq!(row.len(), shifts.len());
        let mut shifted = shifts.clone();
        shifted.rotate_left(1);
        let rotated = FaceStock::read(&ring, &tool, &motion, &shifted).unwrap();
        let next = rotated
            .image_row(21.5, height, &image, Crossing::Angular { right: false })
            .unwrap();
        for (i, q) in row.iter().enumerate() {
            assert_eq!(*q, next[(i + 1) % next.len()]);
        }
    }
    for right in [false, true] {
        let (height, contact) = band.face_radial(21.5, 0., right, face.path).unwrap();
        assert!(!contact.images.is_empty());
        for image in contact.images {
            face.first_touch(21.5, height, image.angle).unwrap();
            assert!(
                face.image_row(21.5, height, &image, Crossing::FirstTouch)
                    .is_some()
            );
            assert!(
                face.first_touch(21.5, height, image.angle.add(Iv::point(TAU / 30.)))
                    .is_none()
            );
        }
    }
    assert!(face.cut(20., -6., full).is_none());
    let whole = face.radii;
    let bottom = Iv::new(0., 0.5);
    let volume = face.slice_volume(whole, bottom).unwrap();
    let exact = TAU * 0.5 * (21.75 * 21.75 - 21.5 * 21.5) * (6. - 5.249) * 0.5;
    assert!(volume.holds_inside(Iv::point(exact)));
    assert!(face.slice_volume(whole, Iv::new(-1., 1.)).is_none());
    assert!(FaceStock::read(&ring, &tool, &motion, &[]).is_none());
}

#[test]
fn annular_bounds_follow_both_signs_of_a_tilted_top() {
    use crate::{
        math::{Frame, Vec2, Vec3 as V},
        profile::Profile,
        sweep::revolve,
        tol,
    };
    let frame = Frame::new(V::ZERO, -V::Y, V::X).unwrap();
    for (a, b) in [(1., 2.), (2., 1.), (2., 2.)] {
        let shape = Profile::polygon(
            &[
                Vec2::new(2., -1.),
                Vec2::new(8., -1.),
                Vec2::new(8., b),
                Vec2::new(2., a),
            ],
            &["floor", "rim", "top", "bore"],
        );
        let blank = revolve(&shape, &frame, V::ZERO, V::Z, TAU, "ring").unwrap();
        let (stock, z, _) = Annulus::read(&blank, 5.).unwrap();
        assert_eq!(stock.radii, Iv::new(2., 8.));
        assert!(encloses(z, Iv::new(-1., 2.)));
        for (near, exact) in stock.near.into_iter().zip([5. - a, 5. - b]) {
            assert!(near <= exact && exact - near < tol::LINEAR);
        }
        assert!(Annulus::read(&blank, 2.).is_none());
    }
}

impl Annulus {
    fn read(blank: &crate::topo::Brep, h: f64) -> Option<(Self, Iv, [[Iv; 2]; 2])> {
        use crate::{
            geom::Surface,
            math::{Frame, Vec3 as V},
        };
        let frame = Frame::new(V::ZERO, -V::Y, V::X).ok()?;
        let points = super::cutting::meridian(blank, frame)?;
        let [a, b, c, d] = points[..] else {
            return None;
        };
        let radii = Iv::new(a.x, b.x).hull(Iv::new(c.x, d.x));
        if !(0. < radii.lo && radii.lo < radii.hi) {
            return None;
        }
        let mut walls = Vec::new();
        let mut levels = Vec::new();
        let p = Iv::point;
        for f in blank.face_ids() {
            match &blank.face(f).surface {
                Surface::Cylinder(s) => walls.push(s.radius),
                Surface::Plane(s) => levels.push([p(s.frame.origin.z); 2]),
                Surface::Cone(s) => {
                    // Evaluate the carrier at the two actual cylinder
                    // radii. A radial residual alone gives no height
                    // bound on a steep generator.
                    let angle = p(s.half_angle);
                    let dz = angle.cos().scale(s.frame.z.z).div(angle.sin())?;
                    levels.push(
                        [radii.lo, radii.hi]
                            .map(|r| p(s.frame.origin.z).add(p(r).sub(p(s.radius)).mul(dz))),
                    );
                }
                _ => return None,
            }
        }
        let [l, r] = walls[..] else { return None };
        let [first, second] = levels[..] else {
            return None;
        };
        if Iv::new(l, r) != radii || !levels.iter().flatten().copied().all(finite) {
            return None;
        }
        let (mut floor, mut top) = if first[0].hi < second[0].lo {
            (first, second)
        } else {
            (second, first)
        };
        if !(floor[0].hi < top[0].lo && floor[1].hi < top[1].lo) {
            return None;
        }
        let mut heights = floor[0].hull(floor[1]).hull(top[0]).hull(top[1]);
        let mut near = top.map(|z| p(h).sub(z).lo);
        let mut ends = [Vec::new(), Vec::new()];
        for v in points {
            let i = if v.x == radii.lo {
                0
            } else if v.x == radii.hi {
                1
            } else {
                return None;
            };
            heights = heights.hull(p(v.y));
            near[i] = near[i].min(p(h).sub(p(v.y)).lo);
            ends[i].push(v.y);
        }
        for (i, end) in ends.iter().enumerate() {
            let [a, b] = end[..] else { return None };
            floor[i] = floor[i].hull(p(a.min(b)));
            top[i] = top[i].hull(p(a.max(b)));
            if floor[i].hi >= top[i].lo {
                return None;
            }
        }
        let far = p(h).sub(heights).hi;
        (near[0] > 0. && near[1] > 0. && far.is_finite()).then_some((
            Self { radii, near, far },
            heights,
            [floor, top],
        ))
    }
}

impl<'a> FaceStock<'a> {
    // The heights are affine in radius at each fixed fraction of
    // the thickness. Enclose the four corners and integrate the
    // weight rho*(top-floor) exactly as a quadratic in radius.
    fn slice_volume(&self, rho: Iv, fraction: Iv) -> Option<Iv> {
        self.slice(rho, fraction).map(|(_, volume)| volume)
    }

    fn slice(&self, rho: Iv, fraction: Iv) -> Option<(Arcs, Iv)> {
        let p = Iv::point;
        if !finite(rho)
            || !finite(fraction)
            || !encloses(self.radii, rho)
            || !encloses(Iv::new(0., 1.), fraction)
        {
            return None;
        }
        let at = |r: f64| -> Option<(Iv, Iv)> {
            let t = p(r)
                .sub(p(self.radii.lo))
                .div(p(self.radii.hi).sub(p(self.radii.lo)))?;
            let [floor, top] = self.caps.map(|[l, h]| l.add(t.mul(h.sub(l))));
            let depth = top.sub(floor);
            (depth.lo > 0.).then_some((floor.add(depth.mul(fraction)), depth))
        };
        let (a, da) = at(rho.lo)?;
        let (b, db) = at(rho.hi)?;
        let z = a.hull(b).meet(self.heights)?;
        let l = p(rho.lo);
        let h = p(rho.hi);
        let weight = l
            .scale(2.)
            .add(h)
            .mul(da)
            .add(h.scale(2.).add(l).mul(db))
            .mul(h.sub(l))
            .mul(p(fraction.hi).sub(p(fraction.lo)))
            .div(p(6.))?;
        let period = Iv::new(TAU.next_down(), TAU.next_up());
        // The annulus may straddle the shaft's table radius.
        // Here the vertical separation alone bounds the polar
        // denominator over the entire straight displacement.
        let floor = p(self.outer.h).sub(z);
        if floor.lo <= 0. {
            return None;
        }
        let tip = p(self.outer.base)
            .add(self.outer.across)
            .add(self.outer.along.scale(self.outer.taper));
        let arcs = if floor.lo > tip.hi {
            Arcs {
                removed: Vec::new(),
                possible: Vec::new(),
            }
        } else {
            let r = rho.mid();
            let h = z.mid();
            let dx = p(rho.sub(p(r)).mag());
            let reach = dx.sqr().add(z.sub(p(h)).sqr()).sqrt()?;
            let inner = self.inner.cell_bound(dx, reach, floor, false)?;
            let outer = self.outer.cell_bound(dx, reach, floor, true)?;
            Arcs::placed(
                r,
                h,
                Iv::new(0., period.hi),
                [&inner, &outer],
                reach.hi.max(crate::tol::LINEAR / 10.),
                self.path,
                self.shifts,
            )?
        };
        let volume = arcs.retained_angle(period).mul(weight);
        finite(volume).then_some((arcs, volume))
    }

    fn read(
        blank: &crate::topo::Brep,
        tool: &crate::topo::Brep,
        motion: &crate::sweep::Motion,
        shifts: &'a [f64],
    ) -> Option<Self> {
        let (origin, path) = shaft_motion(motion)?;
        let [[a, b], [u, v]] = path;
        if !(a < b && v < u)
            || shifts.is_empty()
            || shifts.len() > super::super::MOST
            || !shifts
                .iter()
                .chain(path.iter().flatten())
                .all(|x| x.is_finite())
            || !crate::check::check(blank).is_empty()
            || !crate::check::check(tool).is_empty()
        {
            return None;
        }
        let p = Iv::point;
        let ratio = p(b).sub(p(a)).div(p(u).sub(p(v)))?;
        let (stock, heights, caps) = Annulus::read(blank, origin.z)?;
        let radii = stock.radii;
        let (band, errors) = Band::away_from_ends(tool, origin, radii, heights)?;
        let inner = band.offset(errors, false)?;
        let outer = band.offset(errors, true)?;
        // Test the entire widest outer reach and demand clearance
        // even of the highest inner radial limit.
        let across = Iv::new(inner.across.lo, outer.across.hi);
        let lower = Band { across, ..band }.face_extrema(stock, ratio)?;
        Some(Self {
            radii,
            heights,
            caps,
            path,
            shifts,
            band,
            inner,
            outer,
            lower,
        })
    }

    // Candidate patches from first touch to the stationary transition.
    // Parameterize by transverse travel to stay regular at first touch.
    // A clipped row, or more than one finite image, needs another chart.
    fn upper_tip<const N: usize>(&self) -> Option<([usize; 2], Vec<crate::geom::NurbsSurface>)> {
        let p = Iv::point;
        let band = &self.band;
        let [[a, b], [u, v]] = self.path;
        // For turns starting at zero the two advances are exact.
        // Avoid widening them before the interval division.
        let ratio = if a == 0. && u == 0. {
            p(b).div(p(-v))?
        } else {
            p(b).sub(p(a)).div(p(u).sub(p(v)))?
        };
        let near = p(band.h).sub(p(self.heights.hi)).lo;
        let site = |s: f64, t: f64| {
            let rho = self.radii.lo + (self.radii.hi - self.radii.lo) * s;
            let (z, contact) = if t == 1. {
                band.face_tip(rho, near, self.path)?
            } else {
                let [stop, _] = band.face_switch(rho, near, ratio)?;
                band.face_radial(rho, stop.mid() * t, true, self.path)?
            };
            let [image] = contact.images.as_slice() else {
                return None;
            };
            let f = p(rho)
                .sub(p(self.radii.lo))
                .div(p(self.radii.hi).sub(p(self.radii.lo)))?;
            let [floor, top] = self.caps.map(|[l, h]| l.add(h.sub(l).mul(f)));
            if z.lo <= floor.hi || z.hi >= top.lo {
                return None;
            }
            let kind = if t == 0. {
                Crossing::FirstTouch
            } else {
                Crossing::Angular { right: true }
            };
            self.image_row(rho, z, image, kind)
        };
        fit_contacts::<N, _>(self.shifts.len(), 1, site)
    }

    // Order by the angle relative to the unwrapped flank, so a
    // change of shaft turn can change which placement owns a slot.
    // Check each actual displacement from the proposed slot. Keep
    // the actual position, never a rotated copy of a fitted tooth.
    fn image_row(
        &self,
        rho: f64,
        height: Iv,
        image: &TipImage,
        crossing: Crossing,
    ) -> Option<Vec<crate::math::Vec3>> {
        let p = Iv::point;
        let [[a, b], [u, v]] = self.path;
        if !image.interior || !Iv::new(a, b).holds_inside(image.spin) {
            return None;
        }
        match crossing {
            Crossing::FirstTouch => self.first_touch(rho, height, image.angle)?,
            Crossing::Angular { right } => {
                if self
                    .flank_images(rho, height, image.angle, right)?
                    .contains(&Exposure::Buried)
                {
                    return None;
                }
            }
        }
        let count = i32::try_from(self.shifts.len()).ok()?;
        let period = Iv::new(TAU.next_down(), TAU.next_up());
        let pitch = period.div(p(f64::from(count)))?;
        let turn = p(v)
            .sub(p(u))
            .div(p(b).sub(p(a)))?
            .mul(period.scale(f64::from(image.turn)));
        let limit = p(crate::tol::LINEAR / 10.);
        let z = height.mid().clamp(self.heights.lo, self.heights.hi);
        let mut row = vec![None; self.shifts.len()];
        for &shift in self.shifts {
            let offset = turn.add(p(shift)).sub(p(self.shifts[0]));
            let index = offset.div(pitch)?;
            let k = index.mid().round();
            if !finite(index)
                || k < i32::MIN as f64
                || k > i32::MAX as f64
                || index.sub(p(k)).mag() >= 0.5
            {
                return None;
            }
            let slot = (k as i32).rem_euclid(count) as usize;
            let world = image.angle.add(p(shift));
            let (s, c) = world.mid().sin_cos();
            let q = crate::math::Vec3::new(rho * c, rho * s, z);
            let dx = world.cos().scale(rho).sub(p(q.x));
            let dy = world.sin().scale(rho).sub(p(q.y));
            let dz = height.sub(p(z));
            let cost = p(dx.sqr().add(dy.sqr()).add(dz.sqr()).hi)
                .sqrt()?
                .add(p(offset.sub(pitch.scale(k)).mag()).scale(rho));
            if !finite(cost) || cost.hi > limit.lo || row[slot].replace(q).is_some() {
                return None;
            }
        }
        row.into_iter().collect()
    }

    // Pay the entire displacement to the chosen section before
    // bracketing a change in cutter occupancy. The caps are separate.
    fn probe_window(&self, rho: f64, height: Iv, angle: Iv) -> Option<(f64, f64, Iv)> {
        let p = Iv::point;
        if !finite(angle) || !finite(height) || !rho.is_finite() || rho <= 0. {
            return None;
        }
        let z = height.mid().clamp(self.heights.lo, self.heights.hi);
        let room = p(crate::tol::LINEAR).sub(p(height.sub(p(z)).mag())).lo;
        if room <= 0. {
            return None;
        }
        let mut bounds = p(*self.shifts.first()?);
        for &shift in self.shifts {
            bounds = bounds.hull(p(shift));
        }
        let delta = p(room).div(p(rho))?.lo;
        let window = angle.add(bounds).spread(delta).spread(delta);
        Some((z, room, window))
    }

    // At coalescing radial roots an angular probe can miss the cut.
    // Test above and below the proposed contact at fixed azimuth.
    fn first_touch(&self, rho: f64, height: Iv, angle: Iv) -> Option<()> {
        let p = Iv::point;
        let (z, room, window) = self.probe_window(rho, height, angle)?;
        let low = p(z).sub(p(room)).hi;
        let high = p(z).add(p(room)).lo;
        if !(low < z && z < high) {
            return None;
        }
        let before = self.cut(rho, low, window)?;
        let after = self.cut(rho, high, window)?;
        self.shifts
            .iter()
            .all(|&shift| {
                let a = angle.add(p(shift));
                window.holds_inside(a)
                    && before.possible.iter().all(|q| q.meet(a).is_none())
                    && after.removed.iter().any(|q| q.holds_inside(a))
            })
            .then_some(())
    }

    // A proposed flank can be buried by another placement. Keep
    // each verdict in placement order, including across the seam.
    fn flank_images(&self, rho: f64, height: Iv, angle: Iv, right: bool) -> Option<Vec<Exposure>> {
        let p = Iv::point;
        let (z, room, window) = self.probe_window(rho, height, angle)?;
        let delta = p(room).div(p(rho))?.lo;
        let arcs = self.cut(rho, z, window)?;
        self.shifts
            .iter()
            .map(|&shift| arcs.flank(window, angle.add(p(shift)), delta, right))
            .collect()
    }

    fn cut(&self, rho: f64, z: f64, window: Iv) -> Option<Arcs> {
        if !encloses(self.radii, Iv::point(rho)) || !encloses(self.heights, Iv::point(z)) {
            return None;
        }
        Arcs::placed(
            rho,
            z,
            window,
            [&self.inner, &self.outer],
            crate::tol::LINEAR / 10.,
            self.path,
            self.shifts,
        )
    }
}
