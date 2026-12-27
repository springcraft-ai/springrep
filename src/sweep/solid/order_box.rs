// Keep the free angle as a third variable. This avoids dividing by
// the rate amplitude at a whole grazing meridian.
type Domain3 = [Iv; 3];
type Jacobian3 = [Domain3; 3];

fn contract_order(x: Domain3, f: Domain3, j: Jacobian3, fj: Jacobian3) -> Option<(Domain3, bool)> {
    let m = x.map(|a| Iv::point(a.mid()));
    let d: [Iv; 3] = std::array::from_fn(|i| x[i].sub(m[i]));
    for i in 0..3 {
        let residual = (0..3).fold(f[i], |v, k| v.add(j[i][k].mul(d[k])));
        if !residual.holds_zero() {
            return None;
        }
    }
    let [a, b, c] = fj.map(|r| Vec3::new(r[0].mid(), r[1].mid(), r[2].mid()));
    let det = a.dot(b.cross(c));
    if det == 0. || !det.is_finite() {
        return Some((x, false));
    }
    let inv = [b.cross(c), c.cross(a), a.cross(b)].map(|v| v / det);
    let mut y = x;
    let mut inside = true;
    for i in 0..3 {
        let dot = |v: Domain3| (0..3).fold(Iv::ZERO, |r, k| r.add(v[k].scale(inv[k][i])));
        let mut q = m[i].sub(dot(f));
        for k in 0..3 {
            let e = Iv::point(if i == k { 1. } else { 0. }).sub(dot(j.map(|r| r[k])));
            q = q.add(e.mul(d[k]));
        }
        inside &= q.lo > x[i].lo && q.hi < x[i].hi;
        y[i] = x[i].meet(q)?;
    }
    Some((y, inside))
}

pub(super) fn interior_contacts(
    run: &Run,
    surface: &Surface,
    motion: &Motion,
    range: (f64, f64),
) -> Result<Vec<(f64, Vec2)>> {
    use std::f64::consts::TAU;
    let mut roots = vec![];
    // Under constant body twist the inverse path at a fixed source
    // point depends only on elapsed time. Every zero of the three
    // derivatives persists in time, so none is isolated.
    if motion.steady().is_some() {
        return Ok(roots);
    }
    let mut open = 0;
    let mut visits = 0;
    let span = [range.1 - range.0, TAU, 1.];
    if span[0] <= 0. || twist2(motion, D2::var(0., 1.)).is_none() {
        return Ok(roots);
    }
    let mut pending = vec![(
        [Iv::new(range.0, range.1), Iv::new(0., TAU), Iv::new(0., 1.)],
        false,
    )];
    while let Some((mut bx, mut proved)) = pending.pop() {
        run.poll()?;
        visits += 1;
        let [x, h, t] = bx;
        let harmonic = |[a, b]: [Iv; 2]| a.mul(h.cos()).add(b.mul(h.sin()));
        let first = match surface {
            Surface::Torus(r) => harmonic(coefficients(r, motion, x, t).0),
            Surface::Cylinder(r) => harmonic(cylinder_coefficients(r, motion, x, t).0),
            Surface::Sphere(r) => {
                let f = &r.frame;
                let Some((w, v)) = twist(motion, D::var(t.lo, t.hi)) else {
                    return Ok(roots);
                };
                let velocity = w.cross(D3::constant(f.origin)).add(v).value();
                let dot = |e| Iv3::point(e).dot(velocity);
                harmonic([dot(f.x), dot(f.y)])
                    .mul(x.cos())
                    .add(dot(f.z).mul(x.sin()))
            }
            _ => return Ok(roots),
        };
        if !first.holds_zero() {
            continue;
        }
        let size = |v: Domain3| std::array::from_fn::<_, 3, _>(|i| v[i].rad() / span[i]);
        let old = size(bx);
        if let Some((v, j)) = contact_box(surface, motion, bx) {
            if v.iter().any(|f| !f.holds_zero()) {
                continue;
            }
            if let Some((f, jm)) = contact_box(surface, motion, bx.map(|z| Iv::point(z.mid()))) {
                let Some((next, inside)) = contract_order(bx, f, j, jm) else {
                    continue;
                };
                proved |= inside;
                bx = next;
                if proved && bx.iter().all(|v| v.rad() <= tol::ANGULAR) {
                    let [x, h, t] = bx.map(Iv::mid);
                    let uv = if matches!(surface, Surface::Torus(_)) {
                        Vec2::new(x, h)
                    } else {
                        Vec2::new(h, x)
                    };
                    roots.push((t, uv));
                    continue;
                }
                if proved {
                    if size(bx).iter().sum::<f64>() < old.iter().sum() {
                        pending.push((bx, true))
                    } else {
                        open += 1
                    }
                    continue;
                }
            }
        }
        let w = size(bx);
        let k = (0..3).max_by(|&i, &j| w[i].total_cmp(&w[j])).unwrap();
        let m = bx[k].mid();
        if bx[k].rad() <= tol::ANGULAR || !(bx[k].lo < m && m < bx[k].hi) {
            // A root on a bisection plane cannot be strictly inside
            // either child. Test a box centred on the surviving enclosure.
            let wide = bx.map(|v| {
                let r = v.rad().max(tol::ANGULAR);
                Iv::new(v.lo - r, v.hi + r)
            });
            if let Some((_, j)) = contact_box(surface, motion, wide)
                && let Some((f, jm)) =
                    contact_box(surface, motion, wide.map(|v| Iv::point(v.mid())))
                && let Some((unique, true)) = contract_order(wide, f, j, jm)
            {
                let [Some(x), Some(h), Some(t)] = std::array::from_fn(|i| bx[i].meet(unique[i]))
                else {
                    continue;
                };

                if unique.iter().all(|v| v.rad() <= tol::ANGULAR) {
                    // The enclosure can touch the original domain without
                    // proving membership. Keep endpoint cases separate.
                    if unique[2].lo <= 0. || unique[2].hi >= 1. {
                        open += 1;
                        continue;
                    }
                    let [x, h, t] = [x, h, t].map(Iv::mid);
                    let uv = if matches!(surface, Surface::Torus(_)) {
                        Vec2::new(x, h)
                    } else {
                        Vec2::new(h, x)
                    };
                    roots.push((t, uv));
                    continue;
                }
            }

            open += 1;
            continue;
        }
        let mut right = bx;
        right[k].lo = m;
        bx[k].hi = m;
        pending.extend([(right, false), (bx, false)]);
    }

    Ok(roots)
}
