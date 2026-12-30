pub(super) fn check_section(body: &crate::topo::Brep, axis: crate::math::Vec3, x: f64) {
    use crate::{math::Vec3, tol};
    let (band, error, section) = Band::from_tool(body, axis).unwrap();
    let [radial, phase] = section.interior(&band).unwrap();
    let reach = Iv::new(0., axis.y.abs() + band.along.mag() + band.base);
    let center = Iv::point(axis.z);
    assert!(Band::away_from_ends(body, axis, reach, center).is_none());
    let far = center.add(Iv::point(
        band.base + band.across.hi + band.along.mag() + 1.,
    ));
    let (_, margins) = Band::away_from_ends(body, axis, reach, far).unwrap();
    assert_eq!(margins, [radial, phase]);
    assert!(radial <= crate::tol::LINEAR && phase * 1.5 <= crate::tol::LINEAR);
    assert!(error <= tol::LINEAR);
    // The central ruling starts at angle three. A turn of one
    // eighth of a radian is inside the angular half-width 3/8.
    let at = |angle: f64| {
        let query = axis + Vec3::new(x, 1.5 * angle.cos(), 1.5 * angle.sin());
        band.during_ball(
            query,
            error + tol::LINEAR,
            [[0., 0.125], [0., 0.]],
            super::super::MOST,
        )
    };
    assert_eq!(at(3.), Some(Decision::Covered(Iv::new(0., 1.))));
    assert_eq!(at(3. + TAU * 0.5), Some(Decision::Clear));
    let mut narrow = band;
    narrow.flanks = [[0., 0.], [phase, 0.]];
    assert!(section.interior(&narrow).is_none());
    narrow.flanks[1][0] = TAU - phase;
    assert!(section.interior(&narrow).is_none());
    narrow.flanks[1][0] = TAU / 2.;
    narrow.across = Iv::new(0., radial);
    assert!(section.interior(&narrow).is_none());
}

struct Section {
    errors: super::shaft::SectionErrors,
    rounding: f64,
}

impl Section {
    // Only for sections away from both cap collars. Shifting the
    // comparison ruling axially to x changes the radius by at most
    // |taper| times the rail error, and its angle by that error
    // divided by the rise. Integrate the angular gradient along
    // the transverse perturbation, including the common edge.
    fn interior(&self, band: &Band) -> Option<[f64; 2]> {
        let p = Iv::point;
        if band.rise <= 0. || !band.taper.is_finite() {
            return None;
        }
        let e = &self.errors;
        let gap = p(e.rail.max(e.cylinder)).add(p(e.edge));
        let radial = gap.add(p(e.rail).scale(band.taper.abs()));
        let min = p(band.base)
            .add(band.along.scale(band.taper))
            .add(p(band.across.lo))
            .sub(radial);
        if min.lo <= 0. {
            return None;
        }
        let slope = band.flanks[0][1].abs().max(band.flanks[1][1].abs());
        let phase = gap
            .div(min)?
            .add(p(e.rail).div(p(band.rise))?)
            .add(radial.scale(slope))
            .add(p(self.rounding));
        if !finite(radial) || !finite(phase) {
            return None;
        }
        // In the lifted (offset, phase) plane the two flank limits
        // are affine. Include both radial end strips; the high flank
        // must also stay apart from the next lift of the low flank.
        let [[a, b], [c, d]] = band.flanks;
        let width = p(c)
            .sub(p(a))
            .add(p(d).sub(p(b)).mul(band.across.spread(radial.hi)));
        let depth = p(band.across.hi).sub(p(band.across.lo));
        if !finite(width)
            || depth.lo <= radial.scale(2.).hi
            || width.lo <= phase.scale(2.).hi
            || width.add(phase.scale(2.)).hi >= TAU.next_down()
        {
            return None;
        }
        Some([radial.hi, phase.hi])
    }
}

impl Band {
    // The stock stays in these radial and height intervals through
    // every table turn. Require clearance from both finite end collars
    // before applying the fixed-x comparison. Support::gap includes
    // the axial collar and considers both signs of the table ordinate.
    fn away_from_ends(
        body: &crate::topo::Brep,
        axis: crate::math::Vec3,
        radii: Iv,
        heights: Iv,
    ) -> Option<(Self, [f64; 2])> {
        let (band, _, section) = Self::from_tool(body, axis)?;
        let support = super::shaft::Support::of(body, axis, band.taper)?;
        let mut radial = radii.spread(crate::tol::LINEAR);
        radial.lo = radial.lo.max(0.);
        if !finite(radii) || radii.lo < 0. || !finite(heights) {
            return None;
        }
        for x in [band.along.lo, band.along.hi] {
            if support.gap(Iv::point(x), radial, heights.spread(crate::tol::LINEAR))? <= 0. {
                return None;
            }
        }
        let errors = section.interior(&band)?;
        support.clear_joins(body, radial, heights.spread(crate::tol::LINEAR))?;
        Some((band, errors))
    }

    // Use only the two finite rotations. There is no assumed winding
    // and no periodic identification of distinct tool instants.
    fn from_tool(
        body: &crate::topo::Brep,
        axis: crate::math::Vec3,
    ) -> Option<(Self, f64, Section)> {
        let (along, base, taper, rise, corners, errors) = super::shaft::read_band(body, axis)?;
        let [[low, a], [l, b], [high, c], [h, d]] = corners;
        if low != l || high != h || low >= high {
            return None;
        }
        let across = Iv::new(low, high);
        let flank = |p, q| {
            let m = (q - p) / (high - low);
            [p - m * low, m]
        };
        let flanks = [flank(a, d), flank(b, c)];
        let mut rounding = 0_f64;
        for ([u, v], [s, t]) in flanks.into_iter().zip([[a, d], [b, c]]) {
            for (delta, w) in [(low, s), (high, t)] {
                let diff = Iv::point(u)
                    .add(Iv::point(v).scale(delta))
                    .sub(Iv::point(w));
                if !finite(diff) {
                    return None;
                }
                rounding = rounding.max(diff.mag());
            }
        }
        let radius = Iv::point(base).add(along.scale(taper)).add(across);
        let bound =
            Iv::point(errors.boundary.into_iter().fold(0., f64::max)).add(radius.scale(rounding));
        let [[u, v], [s, t]] = flanks;
        let width = Iv::point(s)
            .sub(Iv::point(u))
            .add(across.mul(Iv::point(t).sub(Iv::point(v))));
        if !finite(radius)
            || !finite(width)
            || !finite(bound)
            || bound.hi > crate::tol::LINEAR
            || radius.lo <= bound.hi
            || width.lo <= 0.
            || width.hi >= TAU.next_down()
        {
            return None;
        }
        Some((
            Self {
                turns: 0,
                b: axis.y,
                h: axis.z,
                base,
                taper,
                rise,
                along,
                across,
                flanks,
            },
            bound.hi,
            Section { errors, rounding },
        ))
    }
}
