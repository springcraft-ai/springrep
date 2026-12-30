pub(super) fn check_section(body: &crate::topo::Brep, axis: crate::math::Vec3, x: f64) {
    use crate::{math::Vec3, tol};
    let (band, error, section) = Band::from_tool(body, axis).unwrap();
    let [radial, phase] = section.interior(&band).unwrap();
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
}

struct Section {
    errors: super::shaft::SectionErrors,
    rounding: f64,
}

impl Section {
    // Only for sections away from both cap collars. At fixed x, a
    // cylindrical screw has the same comparison radius as at the
    // matching rail parameter. Correct the ideal angle by at most
    // the axial disagreement divided by the rise. At shared corners
    // include the gap to the common edge in the transverse bound.
    fn interior(&self, band: &Band) -> Option<[f64; 2]> {
        let p = Iv::point;
        if band.taper != 0. || band.rise <= 0. {
            return None;
        }
        let e = &self.errors;
        let radial = p(e.rail.max(e.cylinder)).add(p(e.edge));
        let min = p(band.base).add(p(band.across.lo)).sub(radial);
        if min.lo <= 0. {
            return None;
        }
        let slope = band.flanks[0][1].abs().max(band.flanks[1][1].abs());
        let phase = radial
            .div(min)?
            .add(p(e.rail).div(p(band.rise))?)
            .add(radial.scale(slope))
            .add(p(self.rounding));
        (finite(radial) && finite(phase)).then_some([radial.hi, phase.hi])
    }
}

impl Band {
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
