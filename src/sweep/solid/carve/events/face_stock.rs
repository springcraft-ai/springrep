// The annular stock restricts where the cutter is queried. The
// angles describe the cut; classification against the stationary
// faces remains separate, including on the two sloping boundaries.
struct FaceStock<'a> {
    radii: Iv,
    heights: Iv,
    path: [[f64; 2]; 2],
    shifts: &'a [f64],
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
    assert_eq!(face.lower, LowerEnd::Decreasing);
    let full = Iv::new(0., TAU);
    assert!(face.cut(21.5, -6., full).unwrap().possible.is_empty());
    assert!(!face.cut(21.5, -5.249, full).unwrap().removed.is_empty());
    assert!(face.cut(20., -6., full).is_none());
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
        let (stock, z) = Annulus::read(&blank, 5.).unwrap();
        assert_eq!(stock.radii, Iv::new(2., 8.));
        assert!(encloses(z, Iv::new(-1., 2.)));
        for (near, exact) in stock.near.into_iter().zip([5. - a, 5. - b]) {
            assert!(near <= exact && exact - near < tol::LINEAR);
        }
        assert!(Annulus::read(&blank, 2.).is_none());
    }
}

impl Annulus {
    fn read(blank: &crate::topo::Brep, h: f64) -> Option<(Self, Iv)> {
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
        let (floor, top) = if first[0].hi < second[0].lo {
            (first, second)
        } else {
            (second, first)
        };
        if !(floor[0].hi < top[0].lo && floor[1].hi < top[1].lo) {
            return None;
        }
        let mut heights = floor[0].hull(floor[1]).hull(top[0]).hull(top[1]);
        let mut near = top.map(|z| p(h).sub(z).lo);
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
        }
        let far = p(h).sub(heights).hi;
        (near[0] > 0. && near[1] > 0. && far.is_finite())
            .then_some((Self { radii, near, far }, heights))
    }
}

impl<'a> FaceStock<'a> {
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
        let (stock, heights) = Annulus::read(blank, origin.z)?;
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
            path,
            shifts,
            inner,
            outer,
            lower,
        })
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
