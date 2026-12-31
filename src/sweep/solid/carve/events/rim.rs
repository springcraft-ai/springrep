impl PlacedStock<'_> {
    // Assemble a candidate for independent inspection. A successful
    // sew does not prove that the fitted flanks bound the swept cut.
    fn rim_candidate<const N: usize>(&self, spans: [usize; 2]) -> Option<crate::topo::Brep> {
        use crate::{
            geom::{Circle, Curve, Cylinder, Surface, Torus},
            math::{Frame, Vec3 as V},
            sew::{Piece, Span, sew},
        };
        fn reverse(mut span: Span) -> Span {
            std::mem::swap(&mut span.t0, &mut span.t1);
            span
        }
        let whole = |surface| {
            let face = Piece::whole(surface, "flank").ok()?;
            (face.loops().len() == 1 && face.loops()[0].len() == 4).then_some(face)
        };
        let mut sectors = Vec::new();
        for [a, b, c, d] in self.flanks::<N>(spans)? {
            sectors.push([whole(a)?, whole(b)?, whole(c)?, whole(d)?]);
        }
        let n = sectors.len();
        let pitch = TAU / n as f64;
        let side = |face: &Piece, i: usize| face.loops()[0][i].clone();
        let arc = |from: &Span, to: &Span, radius: f64, z: f64| {
            let start = from.curve.eval(from.t1);
            let end = to.curve.eval(to.t0);
            let origin = V::Z * z;
            let frame = Frame::new(origin, V::Z, start - origin).ok()?;
            let angle = end.dot(frame.y).atan2(end.dot(frame.x));
            (angle > 0. && angle < pitch)
                .then(|| Span::new(Curve::Circle(Circle { frame, radius }), 0., angle))
        };
        let band = &self.band;
        let tip = band.base + band.across.hi;
        let root = Torus {
            frame: Frame::new(V::Z * band.h, V::Z, V::X).ok()?,
            major: band.b,
            minor: tip,
        };
        let rim = Cylinder {
            frame: Frame::WORLD,
            radius: self.radius,
        };
        let mut pieces = Vec::new();
        let mut caps = [Vec::new(), Vec::new()];
        for k in 0..n {
            let [low, _, high, outer] = &sectors[k];
            let [next, adjacent, ..] = &sectors[(k + 1) % n];
            // Within a sector the two radial starts bound the root.
            // The intervening rim goes to the following sector.
            let mut roots = Vec::new();
            let mut rims = Vec::new();
            for (i, z) in [self.heights.lo, self.heights.hi].into_iter().enumerate() {
                let across = |face| {
                    if i == 0 {
                        side(face, 0)
                    } else {
                        reverse(side(face, 2))
                    }
                };
                let r = band.b - (tip * tip - (z - band.h).powi(2)).sqrt();
                let a = arc(&reverse(across(low)), &across(high), r, z)?;
                let b = arc(&across(outer), &reverse(across(adjacent)), self.radius, z)?;
                caps[i].extend([
                    a.clone(),
                    across(high),
                    across(outer),
                    b.clone(),
                    reverse(across(adjacent)),
                    reverse(across(next)),
                ]);
                roots.push(a);
                rims.push(b);
            }
            let strip = |surface, arcs: Vec<Span>, right, left, name| {
                Piece::bounded(
                    surface,
                    vec![vec![arcs[0].clone(), right, reverse(arcs[1].clone()), left]],
                    name,
                )
            };
            pieces.push(strip(
                Surface::Torus(root.clone()),
                roots,
                reverse(side(high, 3)),
                side(low, 3),
                "root",
            ));
            pieces.push(strip(
                Surface::Cylinder(rim.clone()),
                rims,
                side(adjacent, 1),
                reverse(side(outer, 1)),
                "rim",
            ));
        }
        pieces.extend(sectors.into_iter().flatten());
        for cap in caps {
            pieces.push(Piece::planar(vec![cap], "end").ok()?);
        }
        let part = sew(&pieces, crate::tol::LINEAR, "contact").ok()?;
        crate::check::check(&part).is_empty().then_some(part)
    }
}
