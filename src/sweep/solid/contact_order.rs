// A point fixed in space has body velocity -(ω×p+v).
// Differentiate that identity twice, then differentiate the distance
// from the axis and the distance from the spine in its meridian.
// At grazing the first derivative is zero. A visible interior fold
// requires the second and third to vanish too: an odd leading term
// puts the point inside the source on one side of the instant.
fn contact_box(
    surface: &Surface,
    motion: &Motion,
    [x, h, t]: Domain3,
) -> Option<(Domain3, Jacobian3)> {
    let (om, v) = twist2(motion, D2::var(t.lo, t.hi))?;
    let col = |axis: usize| -> Option<[D; 3]> {
        let time = axis == 2;
        let h = D {
            v: h,
            d: Iv::point(if axis == 1 { 1. } else { 0. }),
        };
        let x = D {
            v: x,
            d: Iv::point(if axis == 0 { 1. } else { 0. }),
        };
        let read = |w: [D2; 3], k: usize| {
            D3(w.map(|a| {
                let b = [a.v, a.d, a.dd, a.ddd];
                D {
                    v: b[k],
                    d: if time { b[k + 1] } else { Iv::ZERO },
                }
            }))
        };
        let [w, dw, ddw] = [0, 1, 2].map(|k| read(om, k));
        let [v, dv, ddv] = [0, 1, 2].map(|k| read(v, k));
        let constant = D::constant;
        if let Surface::Sphere(r) = surface {
            // Centre derivatives in the moving frame. To differentiate a
            // spatial vector expressed in that frame, add omega cross it.
            let f = &r.frame;
            let o = D3::constant(f.origin);
            let u = w.cross(o).add(v);
            let du = dw.cross(o).add(dv);
            let a = du.add(w.cross(u));
            let j = ddw
                .cross(o)
                .add(ddv)
                .add(dw.cross(u))
                .add(w.cross(du))
                .add(w.cross(a));
            let e = D3::along(f.x, h.cos()).add(D3::along(f.y, h.sin()));
            let radial = e
                .scale(x.cos())
                .add(D3::along(f.z, x.sin()))
                .scale(constant(r.radius));
            // First three derivatives of half the squared distance from
            // a fixed point to the centre, up to an overall sign.
            return Some([
                radial.dot(u),
                radial.dot(a).sub(u.dot(u)),
                radial.dot(j).sub(u.dot(a).scale(3.)),
            ]);
        }
        let (p, e, z, rho, c, s, inv) = match surface {
            Surface::Torus(r) => {
                let f = &r.frame;
                let z = D3::constant(f.z);
                let e = D3::along(f.x, x.cos()).add(D3::along(f.y, x.sin()));
                let o = D3::constant(f.origin);
                let (c, s) = (h.cos(), h.sin());
                let rho = c.scale(r.minor).plus(r.major);
                (
                    o.add(e.scale(rho)).add(z.scale(s.scale(r.minor))),
                    e,
                    z,
                    rho,
                    c,
                    s,
                    constant(r.minor).recip()?,
                )
            }
            Surface::Cylinder(r) => {
                let f = &r.frame;
                let z = D3::constant(f.z);
                let o = D3::constant(f.origin).add(z.scale(x));
                let (a, b) = (h.cos(), h.sin());
                let e = D3::along(f.x, a).add(D3::along(f.y, b));
                let rho = constant(r.radius);
                (
                    o.add(e.scale(rho)),
                    e,
                    z,
                    rho,
                    constant(1.),
                    constant(0.),
                    constant(0.),
                )
            }
            _ => return None,
        };
        let neg = |a: D3| D3(a.0.map(D::neg));
        let u = neg(w.cross(p).add(v));
        let a = neg(dw.cross(p).add(dv).add(w.cross(u)));
        let j = neg(ddw
            .cross(p)
            .add(ddv)
            .add(dw.cross(u).scale(constant(2.)))
            .add(w.cross(a)));
        let along = z.cross(e);
        let spin = along.dot(u).mul(rho.recip()?);
        let dr = e.dot(u);
        let ddr = e.dot(a).add(spin.mul(along.dot(u)));
        let dddr = e
            .dot(j)
            .add(spin.mul(along.dot(a).sub(dr.mul(spin))).scale(3.));
        let tangent = c.mul(z.dot(u)).sub(s.mul(dr));
        let accel = c.mul(z.dot(a)).sub(s.mul(ddr));
        let bend = c
            .mul(ddr)
            .add(s.mul(z.dot(a)))
            .add(tangent.mul(tangent).mul(inv));
        let turn = c
            .mul(dddr)
            .add(s.mul(z.dot(j)))
            .add(tangent.mul(accel).mul(inv).scale(3.));
        let first = c.mul(dr).add(s.mul(z.dot(u)));
        let third = turn.sub(first.mul(tangent.mul(inv)).mul(tangent.mul(inv)).scale(3.));
        Some([first, bend, third])
    };
    let a = col(0)?;
    let b = col(1)?;
    let c = col(2)?;
    Some((
        a.map(|q| q.v),
        std::array::from_fn(|i| [a[i].d, b[i].d, c[i].d]),
    ))
}

include!("order_box.rs");
#[cfg(any())]
pub(super) fn interior_contacts(
    run: &Run,
    surface: &Surface,
    motion: &Motion,
    range: (f64, f64),
) -> Result<Vec<(f64, Vec2)>> {
    let mut roots = vec![];
    let (mut visits, mut open) = (0, 0);
    let length = range.1 - range.0;
    if length <= 0. || twist2(motion, D2::var(0., 1.)).is_none() {
        return Ok(roots);
    }
    for branch in [1., -1.] {
        let mut pending = vec![[Iv::new(range.0, range.1), Iv::new(0., 1.)]];
        while let Some(mut bx) = pending.pop() {
            run.poll()?;
            visits += 1;
            let eval = |x, t| contact_order(surface, motion, x, t, branch);
            if let Some(bounds) = eval(bx[0], bx[1]) {
                if bounds.0.iter().any(|v| !v.holds_zero()) {
                    continue;
                }
                let contract = |box_at: [Iv; 2]| {
                    let failed = std::cell::Cell::new(false);
                    let equation = |x: Iv, t: Iv| {
                        if [x, t] == bx {
                            bounds
                        } else {
                            eval(x, t).unwrap_or_else(|| {
                                failed.set(true);
                                ([Iv::ZERO; 2], [[Iv::ZERO; 2]; 2])
                            })
                        }
                    };
                    let result = krawczyk(&equation, box_at);
                    if failed.get() {
                        Krawczyk::Unknown(box_at)
                    } else {
                        result
                    }
                };
                match contract(bx) {
                    Krawczyk::None => continue,
                    Krawczyk::Unknown(next) => bx = next,
                    Krawczyk::One(mut next) => {
                        // Contract the isolated root before lifting it to the
                        // two face coordinates. Retain a separate unresolved count.
                        while next[0].rad().max(next[1].rad()) > tol::ANGULAR {
                            let (Krawczyk::One(y) | Krawczyk::Unknown(y)) = contract(next) else {
                                break;
                            };
                            if y[0].rad() + y[1].rad() >= next[0].rad() + next[1].rad() {
                                break;
                            }
                            next = y;
                        }
                        if next[0].rad().max(next[1].rad()) > tol::ANGULAR {
                            open += 1;
                            continue;
                        }
                        let [x, t] = next.map(Iv::mid);
                        let uv = |angle| {
                            if matches!(surface, Surface::Torus(_)) {
                                Vec2::new(x, angle)
                            } else {
                                Vec2::new(angle, x)
                            }
                        };
                        let speed = |a| {
                            let y = uv(a);
                            rate(surface, motion, y.x, y.y, t)
                        };
                        let a = speed(0.);
                        let b = speed(std::f64::consts::FRAC_PI_2);
                        roots.push((t, uv((-branch * a).atan2(branch * b))));
                        continue;
                    }
                }
            }
            let k = usize::from(bx[1].rad() * length > bx[0].rad());
            let m = bx[k].mid();
            if bx[k].rad() <= tol::ANGULAR || !(bx[k].lo < m && m < bx[k].hi) {
                open += 1;
                continue;
            }
            let mut right = bx;
            right[k].lo = m;
            bx[k].hi = m;
            pending.extend([right, bx]);
        }
    }

    Ok(roots)
}

#[test]
fn contact_orders_bound_the_derivatives_of_inverse_pose_distance() {
    use crate::numeric::jet::{Jet, Jet3};
    let frame = Frame::WORLD.translated(Vec3::new(3., 0., 1.5));
    let motion = Motion::Then(
        Box::new(Motion::Turn {
            origin: Point3::ZERO,
            axis: Vec3::Z,
            from: -0.6,
            to: 1.,
        }),
        Box::new(Motion::Turn {
            origin: Vec3::Z,
            axis: Vec3::X,
            from: 0.,
            to: 0.7,
        }),
    );
    for surface in [
        Surface::Torus(crate::geom::Torus {
            frame,
            major: 1.,
            minor: 0.22,
        }),
        Surface::Cylinder(crate::geom::Cylinder { frame, radius: 0.5 }),
    ] {
        let torus = matches!(surface, Surface::Torus(_));
        for x in [-0.4, 0.1, 0.6] {
            for t in [0.1, 0.4, 0.9] {
                for sign in [-1., 1.] {
                    let at = |a| if torus { (x, a) } else { (a, x) };
                    let speed = |a| {
                        let (u, v) = at(a);
                        rate(&surface, &motion, u, v, t)
                    };
                    let uv =
                        at((-speed(0.) * sign).atan2(speed(std::f64::consts::FRAC_PI_2) * sign));
                    let p = motion.rate(t).0.point(surface.eval(uv.0, uv.1));
                    let pose = motion.pose_jet(Jet::var(0, t)).unwrap();
                    let y =
                        pose.back_vector(Jet3::constant(p) - pose.t) - Jet3::constant(frame.origin);
                    let rho = (y.x * y.x + y.y * y.y).sqrt();
                    let distance = if torus {
                        let dr = rho - Jet::constant(1.);
                        (dr * dr + y.z * y.z).sqrt()
                    } else {
                        rho
                    };
                    let (bound, _) = contact_box(
                        &surface,
                        &motion,
                        [x, if torus { uv.1 } else { uv.0 }, t].map(Iv::point),
                    )
                    .unwrap();
                    for (r, n) in bound.into_iter().zip([1, 2, 3]) {
                        let d = distance.d([n, 0, 0]);
                        assert!(r.lo <= d && d <= r.hi, "{d} outside {r:?}");
                    }
                }
            }
        }
    }
}
