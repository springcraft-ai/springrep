// A proposed contact on a cylindrical tip or one of the two
// adjoining regular branches. The chart angle selects a cluster,
// never a time lift. Keep the full finite interval in the solve.
enum Site {
    Tip(TipEvent),
    Regular { alpha: f64, radial: bool },
}

impl PlacedStock<'_> {
    // Return one point per sector, in increasing table azimuth.
    // A sector index identifies a slot in the grid, not an owner:
    // a different placed turn may supply the next point in it.
    fn contact_row(
        &self,
        rho: f64,
        z: f64,
        right: bool,
        site: Site,
    ) -> Option<Vec<crate::math::Vec3>> {
        let crossing = match site {
            Site::Tip(TipEvent::Tangent) => Crossing::FirstTouch,
            _ => Crossing::Angular { right },
        };
        let (_, angle) = self.band.site(self.path, right, z, rho, site)?;
        self.exposed(rho, z, angle, crossing)?;
        let p = Iv::point;
        let [[a, b], [u, v]] = self.path;
        let period = Iv::new(TAU.next_down(), TAU.next_up());
        let ratio = p(v).sub(p(u)).div(p(b).sub(p(a)))?;
        // Use the tool's half turn as the reference, retaining the
        // given placement of the first turn and the actual ratio.
        let origin = period
            .scale(0.25)
            .add(p(u))
            .add(ratio.mul(period.scale(0.5).sub(p(a))))
            .add(p(self.shifts[0]));
        let count = i32::try_from(self.shifts.len()).ok()?;
        let pitch = period.div(p(f64::from(count)))?;
        let mut row = vec![None; self.shifts.len()];
        for &shift in self.shifts {
            let world = angle.add(p(shift));
            let index = world.sub(origin).div(pitch)?;
            let k = index.mid().round();
            if !finite(index) || k < i32::MIN as f64 || k > i32::MAX as f64 {
                return None;
            }
            let signed = index.sub(p(k)).scale(if right { 1. } else { -1. });
            if !(signed.lo > 0. && signed.hi < 0.5) {
                return None;
            }
            let slot = (k as i32).rem_euclid(count) as usize;
            let (s, c) = (angle.mid() + shift).sin_cos();
            let q = crate::math::Vec3::new(rho * c, rho * s, z);
            let dx = world.cos().scale(rho).sub(p(q.x));
            let dy = world.sin().scale(rho).sub(p(q.y));
            let error = dx.sqr().add(dy.sqr());
            let limit = p(crate::tol::LINEAR / 10.).sqr();
            if !finite(error) || error.hi > limit.lo || row[slot].replace(q).is_some() {
                return None;
            }
        }
        row.into_iter().collect()
    }
}

impl Band {
    // Determine a single interior image before checking exposure
    // against the other placements. Refuse mixed owners, multiple
    // time images and any unbounded position uncertainty.
    fn site(
        &self,
        path: [[f64; 2]; 2],
        right: bool,
        z: f64,
        rho: f64,
        site: Site,
    ) -> Option<(Iv, Iv)> {
        let p = Iv::point;
        let limit = crate::tol::LINEAR / 10.;
        if !(self.taper == 0.
            && rho > 0.
            && rho.is_finite()
            && z.is_finite()
            && path[0][0] < path[0][1]
            && path[1][0] > path[1][1])
        {
            return None;
        }
        let (radius, spin, angle) = match site {
            Site::Tip(event) => {
                let contact = self.tip_contact(p(z), path, right, event)?;
                let [image] = contact.images.as_slice() else {
                    return None;
                };
                if !image.interior || !encloses(contact.radius, p(rho)) {
                    return None;
                }
                (contact.radius, image.spin, image.angle)
            }
            Site::Regular { alpha, radial } => {
                let projected = self.projected(rho, z, path, limit, super::super::MOST)?;
                let mut candidates = projected
                    .ends
                    .iter()
                    .filter(|end| end.right == right && encloses(end.alpha, p(alpha)))
                    .collect::<Vec<_>>();
                // A radial limit can also be cut by a motion end
                // at this same chart angle. Enclose the uncut flank
                // over the entire cluster before choosing its lift.
                // Keep the clipped images in the exposure search.
                let domain = candidates.iter().fold(p(alpha), |a, e| a.hull(e.alpha));
                let x = domain.cos().scale(rho);
                let y = domain.sin().scale(rho).sub(p(self.b));
                let h = p(z).sub(p(self.h));
                let d = y.sqr().add(h.sqr()).sqrt()?.sub(p(self.base));
                let [c, m] = self.flanks[usize::from(!right)];
                let base = angle(y, h)?
                    .sub(x.div(p(self.rise))?)
                    .add(p(c))
                    .add(d.scale(m));
                let period = Iv::new(TAU.next_down(), TAU.next_up());
                let time = Iv::new(path[0][0], path[0][1]);
                let lifts = time.sub(base).div(period)?;
                let k = lifts.lo.ceil();
                if !finite(lifts)
                    || k != lifts.hi.floor()
                    || k.abs() >= 2_f64.powi(f64::MANTISSA_DIGITS as i32)
                {
                    return None;
                }
                let active = base.add(period.scale(k));
                if !time.holds_inside(active) {
                    return None;
                }
                candidates.retain(|e| e.shaft.meet(active).is_some());
                let (_, spin, world, on_radius) = self.contact_root(rho, z, path, &candidates)?;
                if radial != on_radius || spin.meet(active).is_none() {
                    return None;
                }
                (p(rho), spin, world)
            }
        };
        // Move first radially to rho, then along the circle at rho.
        let cost = radius.sub(p(rho)).mag();
        let travel = p(cost).add(p(angle.sub(p(angle.mid())).mag()).scale(rho));
        (finite(travel) && travel.hi <= limit).then_some((spin, angle))
    }
}
