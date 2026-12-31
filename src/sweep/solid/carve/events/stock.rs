// Inverse occupancy of a disk under explicitly placed finite turns.
// Only the error comparison uses a continuous integral winding.
struct PlacedStock<'a> {
    heights: Iv,
    path: [[f64; 2]; 2],
    shifts: &'a [f64],
    radius: f64,
    band: Band,
    inner: Band,
    outer: Band,
    displacement: [Iv; 2],
    volume_gap: f64,
}

impl Band {
    // The low and high phase errors refer to the measured radial
    // offset. Choose the intercepts on the requested side of each
    // bound, including rounding in their construction.
    fn offset(&self, [dr, dw]: [f64; 2], outside: bool) -> Option<Self> {
        let p = Iv::point;
        let shift = |x: f64, e: f64, lower: bool| {
            let y = p(x).spread(e);
            if lower == outside { y.lo } else { y.hi }
        };
        let across = Iv {
            lo: shift(self.across.lo, dr, true),
            hi: shift(self.across.hi, dr, false),
        };
        let [[a, b], [c, d]] = self.flanks;
        let l = shift(a, dw, true);
        let h = shift(c, dw, false);
        let width = p(h).sub(p(l)).add(p(d).sub(p(b)).mul(across));
        if !(dr >= 0.
            && dw >= 0.
            && finite(across)
            && across.lo < across.hi
            && finite(width)
            && width.lo > 0.
            && width.hi < TAU.next_down())
        {
            return None;
        }
        Some(Self {
            across,
            flanks: [[l, b], [h, d]],
            ..*self
        })
    }
}

fn shaft_motion(motion: &crate::sweep::Motion) -> Option<(crate::math::Vec3, [[f64; 2]; 2])> {
    use crate::{math::Vec3 as V, sweep::Motion};
    let Motion::Then(first, second) = motion else {
        return None;
    };
    let Motion::Turn {
        origin,
        axis,
        from,
        to,
    } = **first
    else {
        return None;
    };
    let Motion::Turn {
        origin: center,
        axis: table,
        from: u,
        to: v,
    } = **second
    else {
        return None;
    };
    (axis == V::X && table == V::Z && center == V::ZERO).then_some((origin, [[from, to], [u, v]]))
}

impl<'a> PlacedStock<'a> {
    fn read(
        blank: &crate::topo::Brep,
        tool: &crate::topo::Brep,
        motion: &crate::sweep::Motion,
        shifts: &'a [f64],
    ) -> Option<Self> {
        use crate::{
            geom::Surface,
            math::{Frame, Vec3 as V},
        };
        let (origin, path) = shaft_motion(motion)?;
        if !crate::check::check(blank).is_empty() || !crate::check::check(tool).is_empty() {
            return None;
        }
        super::cutting::section(blank, Frame::new(V::ZERO, -V::Y, V::X).ok()?)?;
        let mut radius = None;
        let mut levels = Vec::new();
        for f in blank.face_ids() {
            match &blank.face(f).surface {
                Surface::Cylinder(c) if radius.is_none() => radius = Some(c.radius),
                Surface::Plane(p) => levels.push(p.frame.origin.z),
                _ => return None,
            }
        }
        let radius = radius?;
        let [l, h] = levels[..] else { return None };
        let heights = Iv::new(l, h);
        let placed = Placement::compare(radius, path, shifts)?;
        let (band, errors) = Band::away_from_ends(tool, origin, Iv::new(0., radius), heights)?;
        let inner = band.offset(errors, false)?;
        let outer = band.offset(errors, true)?;
        let comparison = Band {
            turns: placed.winding,
            ..band
        };
        let Transfer {
            travel: displacement,
            volume_gap,
        } = placed.displacement(&comparison, heights, errors)?;
        if displacement.iter().any(|d| d.hi > crate::tol::LINEAR) {
            return None;
        }
        Some(Self {
            heights,
            path,
            shifts,
            radius,
            band,
            inner,
            outer,
            displacement,
            volume_gap,
        })
    }

    // A positive result needs one common pose of one placement
    // covering the box. A negative result needs clearance through
    // every finite turn. A contact between the bounds stays open.
    fn removed(&self, rho: Iv, z: Iv, phi: Iv) -> Option<bool> {
        if ![rho, z, phi].into_iter().all(finite)
            || rho.lo < 0.
            || rho.hi > self.radius
            || !encloses(self.heights, z)
        {
            return None;
        }
        let near = Iv::point(self.outer.b).sub(Iv::point(self.outer.base).add(self.outer.across));
        if rho.hi < near.lo {
            return Some(false);
        }
        let mut clear = true;
        for &shift in self.shifts {
            let azimuth = phi.sub(Iv::point(shift));
            let test = |band: &Band| band.during(rho, z, azimuth, self.path, super::super::MOST);
            if test(&self.outer) == Some(false) {
                continue;
            }
            if test(&self.inner) == Some(true) {
                return Some(true);
            }
            clear = false;
        }
        clear.then_some(false)
    }
}

#[test]
fn placed_turns_bound_the_cut_on_both_sides_of_first_touch() {
    use crate::{
        math::{Frame, Vec2, Vec3 as V},
        primitive,
        profile::Profile,
        sweep::{Helix, Motion, helix},
    };
    let axis = V::new(0., 20., 1.);
    let sketch = Frame::new(axis, V::Z, V::X).unwrap();
    let root = 1.1 + 1.25 * 0.375;
    let tip = 1.1 - 1.25 * 0.375;
    let profile = Profile::polygon(
        &[
            Vec2::new(-2. * TAU - root, 3.75),
            Vec2::new(-2. * TAU + root, 3.75),
            Vec2::new(-2. * TAU + tip, 6.25),
            Vec2::new(-2. * TAU - tip, 6.25),
        ],
        &["base", "right", "tip", "left"],
    );
    let screw = Helix {
        origin: axis,
        axis: V::X,
        rise: 1.,
        sign: 1.,
    };
    let long = helix(&profile, &sketch, &screw, 4. * TAU, "strip").unwrap();
    let frame = |p| Frame::new(p, V::Z, V::X).unwrap();
    let slab = primitive::block(
        &frame(V::new(-10., 13., -6.)),
        V::new(20., 14., 14.),
        "limits",
    )
    .unwrap();
    let tool = crate::boolean::intersection(&long, &slab).unwrap();
    let disk = primitive::cylinder(&frame(-V::Z * 1.5), 16., 5., "stock").unwrap();
    let shifts = (0..15)
        .map(|j| -TAU * f64::from(j) / 15.)
        .collect::<Vec<_>>();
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
    let stock = PlacedStock::read(&disk, &tool, &motion, &shifts).unwrap();
    assert!(stock.displacement.iter().all(|d| d.hi < crate::tol::LINEAR));
    assert!(stock.volume_gap < TAU * stock.radius * stock.radius * crate::tol::LINEAR);
    let p = Iv::point;
    let test = |r, phi| stock.removed(p(r), p(1.), p(phi));
    // Half a shaft turn puts the centre of the outermost arc
    // directly below the shaft. No pose reaches a smaller radius.
    let first = 20. - 6.25;
    // Propose the contact on the inferred band; compare the
    // resulting points to the original profile independently.
    let touch = stock.band.b - (stock.band.base + stock.band.across.hi);
    assert!(stock.spacing::<1>().is_none());
    let spacing = stock.spacing::<9>().unwrap();
    assert!(spacing.into_iter().all(usize::is_power_of_two));
    assert!(stock.flanks::<4>([super::super::MOST, 1]).is_none());
    assert!(stock.rim_candidate::<4>([0, 1]).is_none());
    let sectors = stock.flanks::<4>([1, 1]).unwrap();
    assert_eq!(sectors.len(), shifts.len());
    for sector in sectors {
        for pair in sector.as_chunks::<2>().0 {
            for t in [0., 1. / 3., 2. / 3., 1.] {
                let q = pair[0].eval(0., t);
                assert!(
                    ((20. - q.x.hypot(q.y)).hypot(q.z - 1.) - 6.25).abs()
                        < crate::tol::LINEAR / 10.
                );
                assert!(pair[0].eval(1., t).dist(pair[1].eval(0., t)) < crate::tol::LINEAR / 10.);
            }
        }
    }
    assert!(stock.flank_rows(1., true, &[0., 0.5, 0.5, 1.]).is_none());
    for right in [true, false] {
        let [radial, stationary] = stock.flank_rows(1., right, &[0., 0.5, 1.]).unwrap();
        assert_eq!(radial[2], stationary[0]);
        for point in &stationary[2] {
            assert!((point.x.hypot(point.y) - 16.).abs() < crate::tol::LINEAR / 10.);
        }
        let row = stock
            .contact_row(touch, 1., right, Site::Tip(TipEvent::Tangent))
            .unwrap();
        assert_eq!(row.len(), shifts.len());
        let phase = 1.1 - 1.25 * 0.375;
        let centre = TAU / 4. - TAU / 30.;
        for (j, pt) in row.iter().enumerate() {
            let turn =
                centre + TAU * j as f64 / 15. + if right { phase / 15. } else { -phase / 15. };
            assert!(
                pt.dist(V::new(first * turn.cos(), first * turn.sin(), 1.))
                    < crate::tol::LINEAR / 10.
            );
        }
    }
    let seam = TAU / 4. - TAU / 30.;
    let window = Iv::new(seam - TAU, seam);
    let r = first + crate::tol::LINEAR;
    let arcs = stock.arcs(r, 1., window).unwrap();
    assert!(arcs.fronts(r, window).is_none());
    let clear = window.add(p(TAU / 30.));
    let mid = first + 0.5;
    stock
        .exposed(first, 1., p(seam), Crossing::FirstTouch)
        .unwrap();
    assert!(
        stock
            .exposed(first, 1., p(seam + TAU / 30.), Crossing::FirstTouch)
            .is_none()
    );
    assert!(
        stock
            .exposed(mid, 1., p(seam), Crossing::FirstTouch)
            .is_none()
    );
    let mut placed = stock.arcs(mid, 1., clear).unwrap();
    let ends = placed.fronts(mid, clear).unwrap();
    let [left, right] = *ends
        .iter()
        .find(|[l, h]| l.hi < seam && h.lo > seam)
        .unwrap();
    for (angle, right) in [(left, false), (right, true)] {
        stock
            .exposed(mid, 1., angle, Crossing::Angular { right })
            .unwrap();
        assert!(
            stock
                .exposed(mid, 1., angle, Crossing::Angular { right: !right })
                .is_none()
        );
    }
    assert_eq!(ends.len(), shifts.len());
    for [left, right] in ends {
        assert!(left.hi < right.lo);
        assert_eq!(test(mid, 0.5 * (left.hi + right.lo)), Some(true));
    }
    let original = placed.removed[0];
    placed.removed[0].lo = original.mid();
    assert!(placed.fronts(mid, clear).is_none());
    placed.removed.remove(0);
    assert!(placed.fronts(mid, clear).is_none());
    // The first cut crosses the window seam. Its two pieces must
    // each have witnesses, leaving a gap at every half pitch.
    assert_eq!(arcs.removed.len(), shifts.len() + 1);
    assert_eq!(arcs.possible.len(), shifts.len() + 1);
    for bound in [window.lo, window.hi] {
        assert!(arcs.removed.iter().any(|a| encloses(*a, p(bound))));
    }
    for shift in &shifts {
        let at = seam + shift;
        assert!(arcs.removed.iter().any(|a| encloses(*a, p(at))));
        assert!(
            !arcs
                .possible
                .iter()
                .any(|a| encloses(*a, p(at - TAU / 30.)))
        );
    }
    assert!(
        stock
            .arcs(first - crate::tol::LINEAR, 1., window)
            .unwrap()
            .possible
            .is_empty()
    );
    assert!(stock.arcs(0., 1., window).is_none());
    let core = stock
        .retained_volume(Iv::new(0., first - 1.), stock.heights)
        .unwrap();
    let exact = TAU / 2. * (first - 1.).powi(2) * 5.;
    assert!(core.holds_inside(p(exact)));
    let pad = crate::tol::LINEAR.sqrt();
    let height = p(1.).spread(pad);
    let radial = p(first).spread(pad);
    let touch = stock.cell_arcs(radial, height, window).unwrap();
    assert!(touch.removed.is_empty() && !touch.possible.is_empty());
    let radial = p(first + 0.5).spread(pad);
    let cuts = stock.cell_arcs(radial, height, window).unwrap();
    let volume = stock.retained_volume(radial, height).unwrap();
    let probes = SectorCheck::new(&disk, &tool, &motion, &shifts).unwrap();
    let uncut = crate::rays::Rays::new(&disk).unwrap();
    let inside = p(first - 1.).spread(pad);
    assert_eq!(probes.cell(inside, height, &uncut), Some([1, 0]));
    assert!(probes.cell(radial, height, &uncut).is_none());
    let candidate = stock.rim_candidate::<9>(spacing).unwrap();
    // Per sector: two radial and two stationary flanks, the root
    // torus and the remaining rim. The two end planes are shared.
    assert_eq!(candidate.face_ids().count(), 6 * shifts.len() + 2);
    let result = crate::rays::Rays::new(&candidate).unwrap();
    assert_eq!(probes.cell(inside, height, &result), Some([1, 0]));
    let [kept, removed] = probes.cell(radial, height, &result).unwrap();
    assert!(kept >= shifts.len() && removed >= shifts.len());
    assert!(!cuts.removed.is_empty());
    for &span in &cuts.removed {
        assert!(probes.sample(radial, height, span, true).is_some());
        assert!(probes.sample(radial, height, span, false).is_none());
    }
    assert!(volume.lo > 0. && volume.hi < TAU * radial.mid() * 4. * pad * pad);
    for r in [radial.lo, radial.hi] {
        for z in [height.lo, height.hi] {
            for cut in &cuts.removed {
                assert_eq!(stock.removed(p(r), p(z), p(cut.mid())), Some(true));
            }
            for pair in cuts.possible.windows(2) {
                let gap = Iv::new(pair[0].hi, pair[1].lo);
                assert_eq!(stock.removed(p(r), p(z), p(gap.mid())), Some(false));
            }
        }
    }
    for shift in &shifts {
        let phi = TAU / 4. - TAU / 30. + shift;
        assert_eq!(test(first - crate::tol::LINEAR, phi), Some(false));
        assert_eq!(test(first + crate::tol::LINEAR, phi), Some(true));
        assert_eq!(
            test(first + crate::tol::LINEAR, phi + TAU / 30.),
            Some(false)
        );
    }
    assert_eq!(test(0., 0.), Some(false));
    assert_eq!(test(17., 0.), None);
    assert!(PlacedStock::read(&disk, &tool, &motion, &shifts[1..]).is_none());
}
