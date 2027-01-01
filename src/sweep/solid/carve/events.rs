//! Event discovery for the shared wall tracer and solid builder.
use super::build::{Report, moved};
use crate::sweep::solid::funnel::iv::{Iv as I, Iv3 as W};
use crate::{ctx::Ctx, geom::Surface, math::Vec3 as V, sweep::Motion, tol, topo::Brep};
use std::array::from_fn;
#[derive(Clone, Copy)]
struct Turn {
    o: V,
    k: V,
    start: f64,
    travel: f64,
}
#[cfg(test)]
impl Turn {
    fn new(o: V, k: V, a: f64, b: f64) -> Self {
        Self {
            o,
            k: k.unit().unwrap(),
            start: a,
            travel: b - a,
        }
    }
}
// Express the second twist at the first rotation's center.
// In body coordinates its angular and linear parts rotate together;
// every fixed vertex rate is thus one harmonic plus a constant.
#[derive(Clone, Copy)]
struct Harmonic {
    c: I,
    x: I,
    y: I,
}
impl Harmonic {
    fn at(self, t: I, a: Turn) -> (I, I) {
        let arg = t.scale(-a.travel).sub(I::point(a.start));
        let (s, c) = (arg.sin(), arg.cos());
        (
            self.c.add(self.x.mul(c)).add(self.y.mul(s)),
            self.y.mul(c).sub(self.x.mul(s)).scale(-a.travel),
        )
    }
}
fn rates([a, b]: [Turn; 2], p: W) -> [Harmonic; 3] {
    let axis = |r: Turn| {
        let k = W::point(r.k);
        k.scale(k.dot(k).sqrt().unwrap().recip().unwrap())
    };
    let k = axis(a);
    let o = W::point(a.o);
    let w = axis(b).scale(I::point(-b.travel));
    let v = w.cross(o.sub(W::point(b.o)));
    let components = |z: W| {
        let fixed = k.scale(k.dot(z));
        [fixed, z.sub(fixed), k.cross(z)]
    };
    let u = components(w);
    let l = components(v);
    let arm = p.sub(o);
    let mut terms: [W; 3] = from_fn(|i| l[i].add(u[i].cross(arm)));
    terms[0] = terms[0].add(k.cross(arm).scale(I::point(-a.travel)));
    from_fn(|i| Harmonic {
        c: terms[0].0[i],
        x: terms[1].0[i],
        y: terms[2].0[i],
    })
}
fn isolate(run: &Ctx, r: Harmonic, a: Turn, speed: f64) -> crate::Result<Vec<I>> {
    let mut proven = vec![];
    let unresolved = || crate::Error::Unsupported("unresolved vertex rates".into());
    let mut todo = vec![I::new(0., 1.)];
    while let Some(mut t) = todo.pop() {
        run.poll()?;
        let (value, deriv) = r.at(t, a);
        if !value.holds_zero() {
            continue;
        }
        let at = |x| r.at(I::point(x), a).0;
        let spread = |t: I| I::point(t.hi).sub(I::point(t.lo)).scale(speed).hi;
        if !deriv.holds_zero() {
            let sign = at(t.lo).mul(at(t.hi));
            if sign.lo > 0. {
                continue;
            }
            let mut exists = sign.hi < 0.;
            loop {
                run.poll()?;
                let mid = I::point(t.mid());
                let dt = r.at(t, a).1.meet(deriv).ok_or_else(unresolved)?;
                let next = mid.sub(at(mid.lo).div(dt).unwrap());
                exists |= next.lo > t.lo && next.hi < t.hi;
                let Some(hit) = t.meet(next) else {
                    if exists {
                        return Err(unresolved());
                    }
                    break;
                };
                if exists && spread(hit) <= tol::LINEAR {
                    proven.push(hit);
                    break;
                }
                if hit == t {
                    // A cap vertex is already seeded. All possible times
                    // in this monotone interval map inside its FIT ball.
                    if (hit.lo == 0. || hit.hi == 1.)
                        && spread(hit) <= crate::sweep::solid::grazing::FIT
                    {
                        break;
                    }

                    // The bisection cut may coincide with a simple root.
                    // Require a strict Newton inclusion across the cut,
                    // entirely inside the motion interval.
                    // The unclipped image encloses any root on either side.
                    let wide = next.spread(next.rad().max(f64::EPSILON));
                    let slope = r.at(wide, a).1;
                    if !slope.holds_zero()
                        && spread(wide) <= tol::LINEAR
                        && wide.lo > 0.
                        && wide.hi < 1.
                    {
                        let m = I::point(wide.mid());
                        let step = m.sub(at(m.lo).div(slope).unwrap());
                        if step.lo > wide.lo && step.hi < wide.hi {
                            proven.push(step);
                            break;
                        }
                    }
                    return Err(unresolved());
                }
                t = hit;
            }
        } else if spread(t) <= tol::LINEAR
            || t.mid() <= t.lo
            || t.mid() >= t.hi
            || r.c.holds_zero() && r.x.holds_zero() && r.y.holds_zero()
            || a.travel == 0.
        {
            return Err(unresolved());
        } else {
            todo.extend([I::new(t.lo, t.mid()), I::new(t.mid(), t.hi)]);
        }
    }
    proven.sort_by(|a, b| a.lo.total_cmp(&b.lo));
    let mut unique: Vec<I> = vec![];
    for t in proven {
        if let Some(last) = unique.last_mut()
            && t.lo <= last.hi
            && !r.at(I::new(last.lo, t.hi.max(last.hi)), a).1.holds_zero()
        {
            *last = last.meet(t).unwrap();
        } else {
            unique.push(t);
        }
    }
    Ok(unique)
}

fn remote(run: &Ctx, body: &Brep, [a, b]: [Turn; 2]) -> crate::Result<Vec<[(f64, V); 2]>> {
    let unresolved = || crate::Error::Unsupported("unresolved remote contacts".into());
    let unit = |axis: V| {
        let w = W::point(axis);
        w.scale(w.dot(w).sqrt().unwrap().recip().unwrap())
    };
    let (ka, kb) = (unit(a.k), unit(b.k));
    let rotate = |k: W, z: I, v: W| {
        let c = z.cos();
        v.scale(c)
            .add(k.cross(v).scale(z.sin()))
            .add(k.scale(k.dot(v).mul(I::point(1.).sub(c))))
    };
    let origin = W::point(a.o);
    let offset = origin.sub(W::point(b.o));
    let wa = ka.scale(I::point(a.travel));
    let wb = kb.scale(I::point(b.travel));
    let angle = |t: I| I::point(a.start).add(t.scale(a.travel));
    let mut roots = vec![];
    let mut open = 0;
    let planes: Vec<_> = body
        .face_ids()
        .map(|f| {
            let face = body.face(f);
            let Surface::Plane(p) = &face.surface else {
                return Err(unresolved());
            };
            let n = if face.reversed { -p.frame.z } else { p.frame.z };
            Ok((W::point(n), W::point(p.frame.origin)))
        })
        .collect::<crate::Result<_>>()?;
    for id in body.vertex_ids() {
        let y = body.vertex(id).point;
        let arm = W::point(y).sub(origin);
        let rate = I::point(a.travel.abs()).add(I::point(b.travel.abs()));
        let radius = I::point(arm.mag()).add(I::point(offset.mag()));
        let speed = radius.mul(rate);
        // A second derivative differentiates each rotation twice in
        // total. The fixed -offset term only sees the last rotation.
        let acc = radius
            .mul(rate.sqr())
            .add(I::point(offset.mag()).scale(a.travel).scale(a.travel));
        let value = |t: I, s: I| {
            let v = rotate(ka, angle(t), arm);
            let z = t.sub(s).scale(b.travel);
            let p = rotate(kb, z, v.add(offset));
            let back = |x| rotate(ka, angle(s).neg(), x);
            let q = back(p.sub(offset));
            let dt = back(wb.cross(p).add(rotate(kb, z, wa.cross(v))));
            let ds = back(wb.cross(p)).add(wa.cross(q)).scale(I::point(-1.));
            let ts = wa
                .cross(dt)
                .add(back(wb.cross(wb.cross(p).add(rotate(kb, z, wa.cross(v))))))
                .scale(I::point(-1.));
            let ss = back(wb.cross(wb.cross(p)))
                .add(wa.cross(back(wb.cross(p))).scale(I::point(2.)))
                .add(wa.cross(wa.cross(q)));
            (origin.add(q), dt, ds, ts, ss)
        };
        // At a cap, solve one height equation in vertex time. The
        // other half spaces clip the root to the finite convex face.
        for s in [I::point(0.), I::point(1.)] {
            let mut todo = vec![(I::new(0., 1.), (0..planes.len()).collect::<Vec<_>>(), false)];
            while let Some((t, ids, exists)) = todo.pop() {
                run.poll()?;
                let m = I::point(t.mid());
                let h = t.sub(m);
                let (q, dt, ..) = value(m, s);
                let diff = acc.mul(I::point(h.mag()));
                let rem = diff.mul(I::point(h.mag())).scale(0.5);
                let mut split = vec![];
                let mut outside = false;
                for &(n, p) in &planes {
                    let z = n
                        .dot(q.sub(p))
                        .add(n.dot(dt).mul(h))
                        .spread(rem.scale(n.mag()).hi);
                    if z.lo > 0. {
                        outside = true;
                        break;
                    }
                }
                if outside {
                    continue;
                }
                for i in ids {
                    let (n, p) = planes[i];
                    let f = n.dot(q.sub(p));
                    let g = n.dot(dt);
                    if !f.add(g.mul(h)).spread(rem.scale(n.mag()).hi).holds_zero() {
                        continue;
                    }
                    let slope = g.spread(diff.scale(n.mag()).hi);
                    if !slope.holds_zero() {
                        let next = m.sub(f.div(slope).unwrap());
                        let Some(root) = t.meet(next) else { continue };
                        // Any root this close to its own endpoint lies
                        // within the spatial fitting budget of that seed.
                        if I::point(root.sub(s).mag()).mul(speed).hi
                            <= crate::sweep::solid::grazing::FIT
                        {
                            continue;
                        }
                        let unique = exists || next.lo > t.lo && next.hi < t.hi;
                        if unique && root.meet(s).is_none() {
                            let point = value(root, s).0;
                            let x = V::from_array(point.0.map(I::mid));
                            let fit = crate::sweep::solid::grazing::FIT;
                            if point.sub(W::point(x)).mag() <= fit
                                && I::point(root.hi).sub(I::point(root.lo)).mul(speed).hi <= fit
                            {
                                if planes
                                    .iter()
                                    .enumerate()
                                    .all(|(j, &(a, b))| i == j || a.dot(point.sub(b)).hi < 0.)
                                {
                                    roots.push([(root.mid(), y), (s.lo, x)]);
                                    continue;
                                }
                                if planes.iter().any(|&(a, b)| a.dot(point.sub(b)).lo > 0.) {
                                    continue;
                                }
                            }
                        }
                        if root.rad() < t.rad() * 0.5 {
                            todo.push((root, vec![i], unique));
                            continue;
                        }
                    }
                    split.push(i);
                }
                if split.is_empty() {
                    continue;
                }
                if m.lo <= t.lo
                    || m.lo >= t.hi
                    || I::point(t.hi).sub(I::point(t.lo)).mul(speed).hi <= tol::LINEAR
                {
                    open += split.len();
                    continue;
                }
                todo.push((I::new(t.lo, m.lo), split.clone(), false));
                todo.push((I::new(m.lo, t.hi), split, false));
            }
        }

        // At an interior pose s, tangency to a moving plane requires
        // both height and its s derivative to vanish. Work in the
        // source frame; all mixed third derivatives of q are bounded
        // by differentiating the rotation product three times.
        let jerk = radius.mul(rate.sqr()).mul(rate).add(
            I::point(offset.mag())
                .mul(I::point(a.travel.abs()).sqr())
                .scale(a.travel.abs()),
        );
        let incident_faces: Vec<_> = body
            .face_ids()
            .map(|f| {
                body.face(f).loops.iter().any(|&lp| {
                    body.lp(lp).coedges.iter().any(|&c| {
                        let e = body.edge(body.coedge(c).edge);
                        e.start == id || e.end == id
                    })
                })
            })
            .collect();
        let anchored: Vec<_> = planes
            .iter()
            .enumerate()
            .map(|(i, &(axis, p))| {
                if incident_faces[i] {
                    if axis.dot(W::point(y).sub(p)).mag() > crate::sweep::solid::grazing::FIT {
                        return Err(unresolved());
                    }
                    Ok((axis, W::point(y)))
                } else {
                    Ok((axis, p))
                }
            })
            .collect::<crate::Result<_>>()?;
        let mut todo = vec![(
            [I::new(0., 1.); 2],
            (0..planes.len()).collect::<Vec<_>>(),
            false,
        )];
        while let Some(([t, s], ids, exists)) = todo.pop() {
            run.poll()?;
            let (m, n) = (I::point(t.mid()), I::point(s.mid()));
            let (q, dt, ds, ts, ss) = value(m, n);
            let (h, g) = (t.sub(m), s.sub(n));
            let w = I::point(h.mag()).add(I::point(g.mag()));
            let half = w.scale(0.5);
            let err = w.mul(acc);
            let der = w.mul(jerk);
            let range = q.add(dt.scale(h)).add(ds.scale(g));
            let range = W(range.0.map(|x| x.spread(err.mul(half).hi)));
            if anchored
                .iter()
                .any(|&(axis, p)| axis.dot(range.sub(p)).lo > 0.)
            {
                continue;
            }
            let mut split = vec![];
            for i in ids {
                let (axis, origin) = anchored[i];
                let size = axis.mag();
                // On an incident plane take the vertex itself as its
                // origin. Bound the offset from the stored plane by FIT.
                let incident = incident_faces[i];
                let f = axis.dot(q.sub(origin));
                let a = axis.dot(dt);
                let b = axis.dot(ds);
                let c = axis.dot(ts);
                let d = axis.dot(ss);
                if !f
                    .add(a.mul(h))
                    .add(b.mul(g))
                    .spread(err.mul(half).scale(size).hi)
                    .holds_zero()
                    || !b
                        .add(c.mul(h))
                        .add(d.mul(g))
                        .spread(der.mul(half).scale(size).hi)
                        .holds_zero()
                {
                    continue;
                }
                if incident {
                    // f(t,t)=0. At a second root with f_s=0, Rolle's
                    // theorem twice gives a zero of f_ss between them.
                    let span = I::point(h.mag()).add(I::point(g.mag().max(t.sub(n).mag())));
                    if !d.spread(jerk.mul(span).scale(size).hi).holds_zero() {
                        continue;
                    }
                }
                let [a, b] = [a, b].map(|v| v.spread(err.scale(size).hi));
                let [c, d] = [c, d].map(|v| v.spread(der.scale(size).hi));
                let det = a.mul(d).sub(b.mul(c));
                if !det.holds_zero() && (!incident || t.meet(s).is_none()) {
                    let l = axis.dot(ds);
                    let nt = m.sub(f.mul(d).sub(l.mul(b)).div(det).unwrap());
                    let ns = n.sub(l.mul(a).sub(f.mul(c)).div(det).unwrap());
                    let (Some(u), Some(v)) = (t.meet(nt), s.meet(ns)) else {
                        if exists {
                            return Err(unresolved());
                        }
                        continue;
                    };
                    let proven =
                        exists || nt.lo > t.lo && nt.hi < t.hi && ns.lo > s.lo && ns.hi < s.hi;
                    let fit = crate::sweep::solid::grazing::FIT;
                    if !proven && nt.rad().max(ns.rad()) < t.rad().max(s.rad()) * 0.5 {
                        let wide = [nt, ns].map(|x| x.spread(x.rad().max(f64::EPSILON)));
                        if wide.iter().all(|x| x.lo > 0. && x.hi < 1.)
                            && wide[0].meet(wide[1]).is_none()
                            && wide[0].rad().max(wide[1].rad()) < t.rad().max(s.rad()) * 0.5
                        {
                            // Every root of the original box lies in the
                            // Newton image. Reprove inclusion on its hull.
                            todo.push((wide, vec![i], false));
                            continue;
                        }
                    }
                    if proven && I::point(u.hi).sub(I::point(u.lo)).mul(speed).hi <= fit {
                        let point = value(u, v).0;
                        let x = V::from_array(point.0.map(I::mid));
                        if anchored
                            .iter()
                            .any(|&(axis, p)| axis.dot(point.sub(p)).lo > 0.)
                        {
                            continue;
                        }
                        if point.sub(W::point(x)).mag() <= fit
                            && anchored
                                .iter()
                                .enumerate()
                                .all(|(j, &(axis, p))| i == j || axis.dot(point.sub(p)).hi < 0.)
                        {
                            roots.push([(u.mid(), y), (v.mid(), x)]);
                            continue;
                        }
                    }
                    if u.rad().max(v.rad()) < 0.5 * t.rad().max(s.rad()) {
                        todo.push(([u, v], vec![i], proven));
                        continue;
                    }
                }
                split.push(i);
            }
            if split.is_empty() {
                continue;
            }
            let mut left = [t, s];
            let mut right = left;
            let k = usize::from(g.mag() > h.mag());
            let mid = left[k].mid();
            if w.mul(speed).hi <= tol::LINEAR || mid <= left[k].lo || mid >= left[k].hi {
                open += split.len();

                continue;
            }
            left[k].hi = mid;
            right[k].lo = mid;
            todo.push((left, split.clone(), false));
            todo.push((right, split, false));
        }

        let mut edge_ends = vec![];
        let mut edges = vec![];
        for e in body.edge_ids() {
            let edge = body.edge(e);
            let incident = edge.start == id || edge.end == id;
            if !matches!(edge.curve, Some(crate::geom::Curve::Line(_))) {
                return Err(unresolved());
            }
            let x = W::point(body.vertex(edge.start).point);
            let d = W::point(body.vertex(edge.end).point).sub(x);
            let k = (0..3)
                .max_by(|&i, &j| d.0[i].mig().total_cmp(&d.0[j].mig()))
                .unwrap();
            if d.0[k].mig() == 0. {
                return Err(unresolved());
            }
            edge_ends.push(body.vertex(edge.end).point);
            edges.push((x, d, k, incident));
        }
        let whole = I::new(0., 1.);
        let mut todo = vec![([whole; 2], (0..edges.len()).collect::<Vec<_>>(), false)];
        while let Some(([t, s], ids, exists)) = todo.pop() {
            run.poll()?;
            let [m, n] = [t, s].map(|r| I::point(r.mid()));
            let (q, dt, ds, ..) = value(m, n);
            let (h, g) = (t.sub(m), s.sub(n));
            let width = I::point(h.mag()).add(I::point(g.mag()));
            let slope = width.mul(acc);
            let error = slope.mul(width).scale(0.5).hi;
            let range = q.add(dt.scale(h)).add(ds.scale(g));
            let range = W(range.0.map(|v| v.spread(error)));
            let mut split = vec![];
            for id in ids {
                let (x, d, k, incident) = edges[id];
                if incident {
                    // q(s,s)=y. A nontrivial contact requires the average
                    // of q_t(u,s) from u=s to u=t to be parallel to d.
                    // Bound that derivative over the entire joining strip.
                    let reach = I::point(h.mag().max(s.sub(m).mag())).add(I::point(g.mag()));
                    let avg = W(dt.0.map(|v| v.spread(acc.mul(reach).hi)));
                    if avg.cross(d).0.iter().any(|v| !v.holds_zero()) {
                        continue;
                    }
                }
                let rel = range.sub(x);
                let Some(u) = rel.0[k].div(d.0[k]).unwrap().meet(whole) else {
                    continue;
                };
                let (i, j) = ((k + 1) % 3, (k + 2) % 3);
                if [i, j]
                    .iter()
                    .any(|&i| rel.0[i].meet(u.mul(d.0[i])).is_none())
                {
                    continue;
                }
                let [f, l] = [i, j].map(|i| q.sub(x).cross(d).0[i]);
                let jac = |v: W| W(v.0.map(|x| x.spread(slope.hi))).cross(d).0;
                let (r, w) = (jac(dt), jac(ds));
                let det = r[i].mul(w[j]).sub(r[j].mul(w[i]));
                if !det.holds_zero() && (!incident || t.meet(s).is_none()) {
                    let nt = m.sub(f.mul(w[j]).sub(l.mul(w[i])).div(det).unwrap());
                    let ns = n.sub(l.mul(r[i]).sub(f.mul(r[j])).div(det).unwrap());
                    let (Some(t1), Some(s1)) = (nt.meet(t), ns.meet(s)) else {
                        if exists {
                            return Err(unresolved());
                        }
                        continue;
                    };
                    let proven =
                        exists || nt.lo > t.lo && nt.hi < t.hi && ns.lo > s.lo && ns.hi < s.hi;
                    if proven
                        && I::point(t1.hi).sub(I::point(t1.lo)).mul(speed).hi
                            <= crate::sweep::solid::grazing::FIT
                    {
                        let y1 = value(t1, s1).0;
                        let along = y1.sub(x).0[k].div(d.0[k]).unwrap();
                        if along.meet(whole).is_none() {
                            continue;
                        }
                        if along.lo < 0. || along.hi > 1. {
                            // A certified infinite-line crossing could be
                            // just outside the closed segment. Seed the
                            // actual vertex only if the whole enclosure
                            // is within FIT of it in source coordinates.
                            let endpoint = if along.lo < 0. {
                                V::from_array(x.0.map(I::mid))
                            } else {
                                edge_ends[id]
                            };
                            let dist = y1.sub(W::point(endpoint)).mag();

                            if dist <= crate::sweep::solid::grazing::FIT {
                                roots.push([(t1.mid(), y), (s1.mid(), endpoint)]);
                                continue;
                            }
                        }
                        if along.lo >= 0.
                            && along.hi <= 1.
                            && y1.sub(W::point(V::from_array(y1.0.map(I::mid)))).mag()
                                <= crate::sweep::solid::grazing::FIT
                        {
                            let p = x.add(d.scale(I::point(along.mid())));
                            roots.push([(t1.mid(), y), (s1.mid(), V::from_array(p.0.map(I::mid)))]);
                            continue;
                        }
                    }
                    if t1.rad().max(s1.rad()) < t.rad().max(s.rad()) * 0.5 {
                        todo.push(([t1, s1], vec![id], proven));
                        continue;
                    }
                }
                split.push(id);
            }
            if split.is_empty() {
                continue;
            }
            let mut left = [t, s];
            let mut right = left;
            let axis = usize::from(g.mag() > h.mag());
            let mid = left[axis].mid();
            if width.mul(speed).hi <= tol::LINEAR || mid <= left[axis].lo || mid >= left[axis].hi {
                open += split.len();
                continue;
            }
            left[axis].hi = mid;
            right[axis].lo = mid;
            todo.push((left, split.clone(), false));
            todo.push((right, split, false));
        }
    }

    if open > 0 {
        return Err(unresolved());
    }
    Ok(roots)
}

type ContactEvents = (Vec<(f64, V)>, Vec<[(f64, V); 2]>);

// A closed orbit of a convex prism between invariant planes. Write
// its projection as R(bt)(d + R(at)y), with |d|=D and |y|=r.
// The polar rate times squared radius, divided by b, is affine
// in the cosine between d and R(at)y. At the two extremes it is
// (D ± r)(D ± (1+a/b)r). If both factors stay positive, every
// material point crosses each ray exactly once, continuously in y.
// Each radial section is then an interval, by connectedness. Its
// two boundary loops contain the global radial supports seeded by
// Net::radial_starts. The end planes have continuous contacts and
// cannot supply isolated roots to the two-time search.
fn radial_bands(body: &Brep, [a, b]: [Turn; 2]) -> bool {
    use crate::mesh::zero_products;
    use std::f64::consts::TAU;
    if b.travel.abs() != TAU
        || a.travel == 0.
        || a.travel % TAU != 0.
        || (a.k != b.k && a.k != -b.k)
    {
        return false;
    }
    let k = a.k;
    if !body.face_ids().all(|f| {
        let Surface::Plane(p) = &body.face(f).surface else {
            return false;
        };
        let n = p.frame.z;
        zero_products(&[(n.x, k.x), (n.y, k.y), (n.z, k.z)])
            || (zero_products(&[(n.x, k.y), (-n.y, k.x)])
                && zero_products(&[(n.y, k.z), (-n.z, k.y)])
                && zero_products(&[(n.z, k.x), (-n.x, k.z)]))
    }) {
        return false;
    }
    // Both distances include the same factor |k|. Convexity of
    // the projected norm puts its maximum at a vertex.
    let projected = |p| W::point(p).sub(W::point(a.o)).cross(W::point(k));
    let d = projected(b.o);
    let Some(distance) = d.dot(d).sqrt() else {
        return false;
    };
    let outer = if a.k == b.k { b.travel } else { -b.travel };
    let rate = I::point(outer)
        .add(I::point(a.travel))
        .mag()
        .max(outer.abs());
    body.vertex_ids().all(|id| {
        let radius = projected(body.vertex(id).point).mag();
        I::point(radius).scale(rate).hi < distance.scale(outer.abs()).lo
    })
}

fn poly_events(run: &Ctx, body: &Brep, motion: &Motion) -> crate::Result<ContactEvents> {
    let invalid = || crate::Error::Unsupported("expected a polyhedron under two turns".into());
    let turn = |m: &Motion| match m {
        Motion::Turn {
            origin,
            axis,
            from,
            to,
        } => Ok(Turn {
            o: *origin,
            k: axis.unit().ok_or_else(invalid)?,
            start: *from,
            travel: to - from,
        }),
        _ => Err(invalid()),
    };
    let Motion::Then(first, last) = &motion else {
        return Err(invalid());
    };
    let (a, b) = (turn(first)?, turn(last)?);
    let mut events = vec![];
    for id in body.vertex_ids() {
        let y = body.vertex(id).point;
        let p = W::point(y);
        events.extend([(0., y), (1., y)]);
        let radius = I::point(p.sub(W::point(a.o)).mag());
        let speed = radius
            .scale(a.travel.abs())
            .add(
                radius
                    .add(I::point(W::point(a.o).sub(W::point(b.o)).mag()))
                    .scale(b.travel.abs()),
            )
            .hi;
        let components = rates([a, b], p);
        for f in body.face_ids() {
            let face = body.face(f);
            let Surface::Plane(plane) = &face.surface else {
                return Err(invalid());
            };
            let normal = plane.frame.z;
            if normal.dot(y - plane.frame.origin).abs() > tol::LINEAR {
                continue;
            }
            let dot = |values: [I; 3]| W::point(normal).dot(W(values));
            let rate = Harmonic {
                c: dot(components.map(|x| x.c)),
                x: dot(components.map(|x| x.x)),
                y: dot(components.map(|x| x.y)),
            };
            // Exact coordinate-axis test: both angular velocities
            // are parallel to the face normal, at every instant.
            if (0..3).any(|i| {
                [a.k, b.k, normal].iter().all(|v| {
                    let c = [v.x, v.y, v.z];
                    c[i] != 0. && c[(i + 1) % 3] == 0. && c[(i + 2) % 3] == 0.
                })
            }) {
                continue;
            }
            let roots = isolate(run, rate, a, speed)?;
            events.extend(roots.into_iter().map(|t| (t.mid(), y)));
        }
    }
    let pairs = if a.k == b.k
        && a.travel == -b.travel
        && a.travel != 0.
        && (a.o - b.o).cross(a.k).norm() > tol::LINEAR
    {
        arc_remote(run, body, Turn { o: a.o - b.o, ..a })?
    } else if radial_bands(body, [a, b]) {
        Vec::new()
    } else {
        remote(run, body, [a, b])?
    };
    Ok((events, pairs))
}
// When the two rotations cancel, every source point moves by the
// same translation. In the fixed orientation of the body its varying
// part is u(t)=Rot(k,-a(t))(o1-o2), projected off k. A second contact
// x on the body must satisfy x-y=u(t)-u(s).
fn arc_remote(run: &Ctx, body: &Brep, a: Turn) -> crate::Result<Vec<[(f64, V); 2]>> {
    use crate::sweep::solid::grazing::FIT;
    use std::f64::consts::TAU;
    let k = a.k;
    let r = a.o - k * k.dot(a.o);
    let radius = r.norm();
    if radius <= tol::LINEAR || a.travel == 0. {
        return Err(crate::Error::Unsupported(
            "degenerate translation orbit".into(),
        ));
    }
    let x = r * (1. / radius);
    let y = k.cross(x);
    let u = |t: f64| {
        let (s, c) = (-a.start - a.travel * t).sin_cos();
        (x * c + y * s) * radius
    };
    let times = |p: V| -> crate::Result<Vec<f64>> {
        let phase = p.dot(y).atan2(p.dot(x));
        let mut out = vec![];
        let first = ((-a.start - a.travel.max(0.) - phase) / TAU).floor() as i64;
        let last = ((-a.start - a.travel.min(0.) - phase) / TAU).ceil() as i64;
        for i in first..=last {
            run.poll()?;
            let t = ((-a.start - phase - TAU * i as f64) / a.travel).clamp(0., 1.);
            if u(t).dist(p) <= FIT && !out.contains(&t) {
                out.push(t)
            }
        }
        Ok(out)
    };
    let planes: Vec<_> = body
        .face_ids()
        .map(|f| {
            let face = body.face(f);
            let Surface::Plane(p) = &face.surface else {
                return Err(crate::Error::Unsupported("a nonplanar orbit face".into()));
            };
            Ok((
                if face.reversed { -p.frame.z } else { p.frame.z },
                p.frame.origin,
            ))
        })
        .collect::<crate::Result<_>>()?;
    let mut roots = vec![];
    for id in body.vertex_ids() {
        let p = body.vertex(id).point;
        let mut push = |t: f64, s: f64, q: V| {
            if t == s || planes.iter().any(|&(n, o)| n.dot(q - o) > FIT) {
                return;
            }
            if roots.iter().any(|pair: &[(f64, V); 2]| {
                pair[0].1 == p
                    && (pair[0].0 - t).abs() * radius * a.travel.abs() <= FIT
                    && (pair[1].0 - s).abs() * radius * a.travel.abs() <= FIT
            }) {
                return;
            }
            roots.push([(t, p), (s, q)]);
        };
        // A cap or a plane at a stationary instant. The latter occurs
        // when u(s) is parallel to its projected normal.
        for &(n, o) in &planes {
            let h = n - k * k.dot(n);
            let Some(axis) = h.unit() else { continue };
            let mut stops = vec![0., 1.];
            for sign in [-1., 1.] {
                stops.extend(times(axis * (sign * radius))?)
            }
            for s in stops {
                let along = (n.dot(o - p) + h.dot(u(s))) / h.norm();
                if along.abs() > radius + FIT {
                    continue;
                }
                let off = ((radius - along.abs()).max(0.) * (radius + along.abs())).sqrt();
                for sign in [-1., 1.] {
                    for t in times(axis * along + k.cross(axis) * (sign * off))? {
                        let q = p + (u(t) - u(s));
                        if q.dist(p) > FIT && n.dot(q - o).abs() <= FIT {
                            push(t, s, q)
                        }
                    }
                }
            }
        }
        // In the transverse section each nonparallel edge is a point.
        // An edge lying in the section intersects a continuous family
        // of orbits, with limits at its vertices or a stationary face.
        for e in body.edge_ids() {
            let edge = body.edge(e);
            let l = body.vertex(edge.start).point;
            let h = body.vertex(edge.end).point;
            let slope = k.dot(h - l);
            let mut cut = vec![l, h];
            if slope != 0. {
                let at = k.dot(p - l) / slope;
                if (0.0..=1.).contains(&at) {
                    cut.push(l + (h - l) * at)
                }
            }
            for q in cut {
                let d = q - p;
                if k.dot(d).abs() > FIT || d.norm() <= FIT || d.norm() > 2. * radius + FIT {
                    continue;
                }
                let half = d.norm() * 0.5;
                let off = ((radius - half).max(0.) * (radius + half)).sqrt();
                for sign in [-1., 1.] {
                    let mid = k.cross(d) * (sign * off / d.norm());
                    for t in times(mid + d * 0.5)? {
                        for s in times(mid - d * 0.5)? {
                            if (p + (u(t) - u(s))).dist(q) <= FIT {
                                push(t, s, q)
                            }
                        }
                    }
                }
            }
        }
    }

    Ok(roots)
}

// A translated whole sphere is determined by its centre alone. For
// circular travel the displacement is R(t)d-d, where d is the
// starting radius vector. Rotation about centre-d has that same
// displacement at the centre at every instant.
fn circular_turn(body: &Brep, motion: &Motion) -> Option<Motion> {
    let Motion::Translate {
        path: crate::geom::Curve::Circle(c),
        range: (a, b),
    } = motion
    else {
        return None;
    };
    let mut faces = body.face_ids();
    let face = body.face(faces.next()?);
    let Surface::Sphere(ball) = &face.surface else {
        return None;
    };
    if faces.next().is_some() || face.reversed {
        return None;
    }
    let (sin, cos) = a.sin_cos();
    let d = (c.frame.x * cos + c.frame.y * sin) * c.radius;
    Some(Motion::Turn {
        origin: ball.frame.origin - d,
        axis: c.frame.z,
        from: 0.,
        to: b - a,
    })
}

/// Discover contacts, build their exposed boundary and verify it against a fresh carve.
pub(super) fn sweep(
    run: &Ctx,
    body: &Brep,
    motion: &Motion,
    feature: &str,
    report: &mut Report,
) -> crate::Result<Brep> {
    // Exercise the contact tracer alone on the ordinary solid tests:
    // SPRINGREP_TRACE_ONLY=1 cargo test --release --lib sweep::solid::tests
    #[cfg(test)]
    if option_env!("SPRINGREP_TRACE_ONLY") == Some("1") {
        let side = event_side(body)?;
        let (events, pairs) = contacts(run, body, motion)?;
        return moved(run, body, motion, &mut |stock| {
            stock.build_from_events((stock, side), feature, &events, &pairs, side, report)
        });
    }
    // Opposite turns translate the body on an arc. A plane's offset
    // is a sinusoid plus a constant. Equal end offsets on less than
    // one turn put its extremum midway, unless the plane is fixed.
    // Separate the two monotone runs there so that coincident caps
    // never supply two owners for the same stretch of boundary.
    if let Some(runs) = returning_plane(body, motion) {
        let part = |m: &Motion| construct(run, body, m, feature, &mut Report::default(), None);
        let whole = super::joined::join(run, part(&runs[0])?, part(&runs[1])?)?;
        let side = event_side(body)?;
        moved(run, body, motion, &mut |stock| {
            stock.hold(&whole, side, report)
        })?;
        return Ok(whole);
    }
    construct(run, body, motion, feature, report, None)
}

fn returning_plane(body: &Brep, motion: &Motion) -> Option<[Motion; 2]> {
    let Motion::Then(first, last) = motion else {
        return None;
    };
    let turn = |m: &Motion| match *m {
        Motion::Turn {
            origin,
            axis,
            from,
            to,
        } => Some((origin, axis, from, to)),
        _ => None,
    };
    let (a, k, u, v) = turn(first)?;
    let (b, l, x, y) = turn(last)?;
    if k != l || u != -x || v != -y || (v - u).abs() >= std::f64::consts::TAU {
        return None;
    }
    let at = |t| motion.rate(t).0.point(V::ZERO);
    let (start, middle, end) = (at(0.), at(0.5), at(1.));
    if !body.face_ids().any(|f| {
        let Surface::Plane(p) = &body.face(f).surface else {
            return false;
        };
        let n = p.frame.z;
        n.dot(end - start) == 0. && n.dot(middle - start).abs() > tol::LINEAR
    }) {
        return None;
    }
    let mid = u + (v - u) * 0.5;
    Some([(u, mid), (mid, v)].map(|(from, to)| {
        Motion::Then(
            Box::new(Motion::Turn {
                origin: a,
                axis: k,
                from,
                to,
            }),
            Box::new(Motion::Turn {
                origin: b,
                axis: l,
                from: -from,
                to: -to,
            }),
        )
    }))
}

// On each chord parallel to the slide the endpoints sweep two
// intervals. If the travel exceeds the diameter they overlap even
// on the longest chord. Thus a complete cylindrical wall sweeps
// the entire volume swept by its fill, including both end disks.
fn bore(body: &Brep, d: V) -> Option<(crate::math::Frame, f64, f64)> {
    use crate::geom::Curve;
    body.face_ids().find_map(|id| {
        let face = body.face(id);
        let Surface::Cylinder(c) = &face.surface else {
            return None;
        };
        let k = c.frame.z;
        if !face.reversed
            || d.norm() <= 2. * c.radius + tol::LINEAR
            || !crate::mesh::zero_products(&[(k.x, d.x), (k.y, d.y), (k.z, d.z)])
        {
            return None;
        }
        let [l] = face.loops[..] else { return None };
        let mut seam = vec![];
        let mut rims = vec![];
        for &co in &body.lp(l).coedges {
            let edge = body.coedge(co).edge;
            let e = body.edge(edge);
            match &e.curve {
                Some(Curve::Line(line)) if line.dir.cross(k) == V::ZERO => seam.push(edge),
                Some(Curve::Circle(r))
                    if r.frame.z.cross(k) == V::ZERO
                        && r.radius == c.radius
                        && e.start == e.end
                        && e.range.1 - e.range.0 == std::f64::consts::TAU
                        && (r.frame.origin - c.frame.origin).cross(k) == V::ZERO =>
                {
                    rims.push(r.frame.origin)
                }
                _ => return None,
            }
        }
        let (&[a, b], &[p, q]) = (seam.as_slice(), rims.as_slice()) else {
            return None;
        };
        if a != b || body.edge_uses(a).len() != 2 {
            return None;
        }
        let h = (q - p).dot(k);
        let mut frame = c.frame;
        frame.origin = if h > 0. { p } else { q };
        (h.abs() > tol::LINEAR).then_some((frame, c.radius, h.abs()))
    })
}

fn event_side(body: &Brep) -> crate::Result<f64> {
    let Some(span) = super::tracks::spans(body)
        .map(|(_, s)| s)
        .min_by(f64::total_cmp)
    else {
        return Err(crate::Error::Unsupported(
            "a sweep with no edge span".into(),
        ));
    };
    let side = span / (2. * 3f64.sqrt());
    if !side.is_finite() || side <= 0. {
        return Err(crate::Error::Unsupported(
            "a sweep with no positive finite edge span".into(),
        ));
    }
    Ok(side)
}

// A closed boundary on surfaces of revolution about the turn axis
// stays put: the velocity is tangent on each face and runs along
// each circular rim. Seams between two uses of one face are only
// chart cuts. Check the supports and the rims, not sampled speeds.
pub(super) fn fixed_boundary(body: &Brep, motion: &Motion) -> bool {
    let Motion::Turn { origin, axis, .. } = *motion else {
        return false;
    };
    let Some(k) = axis.unit() else { return false };
    let bounds = crate::measure::bbox(body);
    // For rotations through the same angle, unit quaternions differ
    // by at most the distance between the axes' unit vectors. Acting
    // on a point costs at most twice that times its distance from
    // the pivot. Moving the pivot costs at most twice its offset.
    let aligned = |z: V, pivot: V| {
        let gap = (k - z).norm().min((k + z).norm());
        let reach = pivot.dist(bounds.center()) + bounds.diagonal() / 2.;
        gap <= tol::ANGULAR && 2. * ((pivot - origin).cross(k).norm() + gap * reach) <= tol::LINEAR
    };
    let coaxial = |f: &crate::math::Frame| aligned(f.z, f.origin);
    body.face_ids().all(|id| match &body.face(id).surface {
        Surface::Plane(p) => aligned(p.frame.z, origin),
        Surface::Sphere(s) => aligned(k, s.frame.origin),
        Surface::Cylinder(c) => coaxial(&c.frame),
        Surface::Cone(c) => coaxial(&c.frame),
        Surface::Torus(t) => coaxial(&t.frame),
        _ => false,
    }) && body.edge_ids().all(|id| {
        let edge = body.edge(id);
        match &edge.curve {
            None => aligned(k, body.vertex(edge.start).point),
            Some(c) => {
                matches!(body.edge_uses(id), [a,b] if body.coedge_face(*a) == body.coedge_face(*b))
                    || matches!(c, crate::geom::Curve::Circle(c) if coaxial(&c.frame))
            }
        }
    })
}

// A tube is the union of equal balls on its core. A complete turn
// about a parallel axis carries the connected core through every
// radius between its two extrema, at one height. Offsetting that
// annulus by the ball gives two planes and two half torus walls.
// Keep the inner wall clear of the axis throughout.
fn radial_tube(body: &Brep, motion: &Motion) -> Option<(crate::math::Frame, f64, f64, f64)> {
    let Motion::Turn {
        origin,
        axis,
        from,
        to,
    } = *motion
    else {
        return None;
    };
    if (to - from).abs() < std::f64::consts::TAU {
        return None;
    }
    let mut faces = body.face_ids();
    let face = body.face(faces.next()?);
    let Surface::Torus(t) = &face.surface else {
        return None;
    };
    let k = axis.unit()?;
    if faces.next().is_some()
        || face.reversed
        || t.major <= t.minor
        || !crate::sweep::solid::moving::parallel_core(t, k)
    {
        return None;
    }
    let hub = origin + k * (t.frame.origin - origin).dot(k);
    let arm = t.frame.origin - hub;
    let d = arm.norm();
    let (lo, hi) = ((d - t.major).abs(), d + t.major);
    if lo <= t.minor + tol::LINEAR || hi - lo <= tol::LINEAR {
        return None;
    }
    let frame = crate::math::Frame::new(hub, arm.cross(k), arm).ok()?;
    Some((frame, lo, hi, t.minor))
}

pub(super) fn mapped_ball<'a>(
    body: &'a Brep,
    motion: &Motion,
) -> Option<(&'a Brep, V, crate::edit::Affine)> {
    let Motion::Slide(d) = motion else {
        return None;
    };
    let mut faces = body.face_ids();
    if !matches!(body.face(faces.next()?).surface, Surface::Nurbs(_)) || faces.next().is_some() {
        return None;
    }
    body.arena_if_init()?.preimage.get()?.ball_slide(*d)
}

// A transverse slice of a radial cylinder is a rectangle. Its
// nearest point is on the centre line, its farthest on a rim.
// At height z the latter has squared radius h² + r² - z², so
// the rim sweeps a sphere. If the axis crosses the rectangle
// the inner radius is zero: splitting there would create a cap
// whose interior touches the axis throughout the turn.
fn radial_drum(
    body: &Brep,
    motion: &Motion,
) -> Option<(crate::math::Frame, crate::profile::Profile)> {
    use crate::{
        math::{Frame, Vec2},
        profile::{NamedSegment as S, Profile},
        sweep::solid::grazing::FIT,
    };
    use std::f64::consts::{PI, TAU};
    let Motion::Turn {
        origin,
        axis,
        from,
        to,
    } = *motion
    else {
        return None;
    };
    let travel = (to - from).abs();
    if travel < PI || body.face_ids().count() != 3 {
        return None;
    }
    let k = axis.unit()?;
    let mut barrel = None;
    let mut ends = vec![];
    for f in body.face_ids() {
        let face = body.face(f);
        match &face.surface {
            Surface::Cylinder(c) if !face.reversed => barrel = Some(c),
            Surface::Plane(p) if face.loops.len() == 1 => ends.push(p.frame),
            _ => return None,
        }
    }
    let [a, b] = ends[..] else { return None };
    let c = barrel?;
    let z = c.frame.z;
    let r = c.radius;
    let radial = (z - k * z.dot(k)).unit()?;
    let o = c.frame.origin;
    let hub = origin + k * (o - origin).dot(k);
    let level = |end: Frame| {
        let n = end.z;
        let height = n.dot(end.origin - o) / n.dot(z);
        let center = o + z * height;
        let arm = (center - hub).dot(radial);
        // Bound the offset of the end centre, the tilt of its
        // cutting plane across the disk and the rotation of the
        // disk into the ideal transverse frame.
        let tilt = n.cross(z).norm();
        let error = center.dist(hub + radial * arm) + r * (tilt / n.dot(z).abs() + z.dist(radial));
        (tilt <= tol::ANGULAR && error <= FIT).then_some(arm)
    };
    let (x, y) = (level(a)?, level(b)?);
    let far = x.abs().max(y.abs());
    let near = if x * y <= 0. {
        0.
    } else {
        x.abs().min(y.abs())
    };
    // With opposite equal arms each rectangle repeats after π.
    if travel < TAU && (x + y).abs() > FIT
        || far - near <= tol::LINEAR
        || (near > 0. && near <= tol::LINEAR)
    {
        return None;
    }
    let angle = r.atan2(far);
    let p = Vec2::new;
    let outline = Profile::outline(vec![
        S::line(p(near, -r), p(far, -r), "side"),
        S::arc(Vec2::ZERO, far.hypot(r), -angle, 2. * angle, "side"),
        S::line(p(far, r), p(near, r), "side"),
        S::line(p(near, r), p(near, -r), "side"),
    ]);
    Some((Frame::new(hub, radial.cross(k), radial).ok()?, outline))
}

// For a straight extrusion along the turn axis the same radial
// events occur at every height. A full turn fills the connected
// interval from the closest point of the section to its farthest
// corner. Even a partial turn fills a disk if complete radii from
// the axis sweep through every direction.
fn radial_prism(
    body: &Brep,
    motion: &Motion,
) -> Option<(crate::math::Frame, crate::profile::Profile)> {
    use crate::{
        math::{Frame, Vec2},
        profile::Profile,
    };
    use std::f64::consts::TAU;
    let Motion::Turn {
        origin,
        axis,
        from,
        to,
    } = *motion
    else {
        return None;
    };
    let k = axis.unit()?;
    let frame = Frame::from_axis(origin, k).ok()?;
    let flat = |p: V| Vec2::new(p.dot(frame.x), p.dot(frame.y));
    let mut caps = vec![];
    for f in body.face_ids() {
        let face = body.face(f);
        let Surface::Plane(p) = &face.surface else {
            return None;
        };
        if face.loops.len() != 1 {
            return None;
        }
        if p.frame.z.cross(k).norm() <= tol::ANGULAR {
            caps.push(face.loops[0]);
        } else if p.frame.z.dot(k).abs() > tol::ANGULAR || body.lp(face.loops[0]).coedges.len() != 4
        {
            return None;
        }
    }
    let [a, b] = caps[..] else { return None };
    let rim = |lp| {
        body.lp(lp)
            .coedges
            .iter()
            .map(|&c| body.vertex(body.coedge_start(c)).point - origin)
            .collect::<Vec<_>>()
    };
    let (top, bottom) = (rim(a), rim(b));
    let n = top.len();
    if n < 3
        || bottom.len() != n
        || body.vertex_ids().count() != 2 * n
        || body.edge_ids().count() != 3 * n
        || !body
            .edge_ids()
            .all(|e| matches!(body.edge(e).curve, Some(crate::geom::Curve::Line(_))))
    {
        return None;
    }
    let (u, v) = (top[0].dot(k), bottom[0].dot(k));
    let (lo, hi) = (u.min(v), u.max(v));
    if hi - lo <= tol::LINEAR {
        return None;
    }
    // Each generator joins matching corners. The largest endpoint
    // displacement bounds the error throughout each planar panel.
    let mut error = 0_f64;
    for (&p, &c) in top.iter().zip(&body.lp(a).coedges) {
        let side = body.partner(c)?;
        let panel = &body.lp(body.face(body.coedge_face(side)).loops[0]).coedges;
        let i = panel.iter().position(|&h| h == side)?;
        if panel.len() != 4
            || !body
                .lp(b)
                .coedges
                .contains(&body.partner(panel[(i + 2) % 4])?)
        {
            return None;
        }
        let end = body.coedge_start(panel[(i + 2) % 4]);
        let q = p + k * (u - p.dot(k));
        let opposite = q + k * (v - u);
        let dist = (body.vertex(end).point - origin).dist(opposite);
        error = error.max(p.dist(q)).max(dist);
    }
    if error > tol::LINEAR {
        return None;
    }
    let points: Vec<_> = top.into_iter().map(flat).collect();
    let far = points.iter().map(|p| p.norm()).fold(0., f64::max);
    let mut near = f64::INFINITY;
    let mut inside = false;
    let mut signs = (false, false);
    for i in 0..n {
        let (a, b) = (points[i], points[(i + 1) % n]);
        let d = b - a;
        if d.norm() <= tol::LINEAR {
            return None;
        }
        let foot = (-a.dot(d) / d.dot(d)).clamp(0., 1.);
        near = near.min((a + d * foot).norm());
        if (a.y > 0.) != (b.y > 0.) && a.x > a.y * d.x / d.y {
            inside = !inside;
        }
        signs.0 |= a.cross(b) > 0.;
        signs.1 |= a.cross(b) < 0.;
    }
    if inside {
        near = 0.;
    }
    let travel = (to - from).abs();
    if travel < TAU {
        // The axis is in the polygon's kernel iff all directed
        // sides put it on the same side. Only then is each ray
        // to a corner wholly in the section.
        if !inside || signs == (true, true) {
            return None;
        }
        // At exactly closing travel the two azimuths can round
        // apart. Bound the distance to the swept radius by the
        // radial shortfall plus the uncovered arc at the outer rim.
        let mut angles: Vec<_> = points
            .iter()
            .filter(|p| far - p.norm() + error <= tol::LINEAR)
            .map(|p| (p.y.atan2(p.x), far - p.norm()))
            .collect();
        angles.sort_by(|a, b| a.0.total_cmp(&b.0));
        let &(angle, miss) = angles.first()?;
        angles.push((angle + TAU, miss));
        if angles.windows(2).any(|w| {
            let gap = (w[1].0 - w[0].0 - travel).max(0.);
            error + w[0].1.max(w[1].1) + far * gap > tol::LINEAR
        }) {
            return None;
        }
    }
    if far - near <= tol::LINEAR || (near > 0. && near <= tol::LINEAR) {
        return None;
    }
    let p = Vec2::new;
    Some((
        Frame::new(origin, frame.x.cross(k), frame.x).ok()?,
        Profile::polygon(
            &[p(near, lo), p(far, lo), p(far, hi), p(near, hi)],
            &["side"; 4],
        ),
    ))
}

// Between successive vertex heights a convex polyhedron's sections
// have their corners on the same edges. When the two extreme tips
// lie on the axis, every section contains it. Rotation therefore
// fills a disk up to the most distant corner. Read a slab only if
// a single edge supplies that radius throughout.
fn radial_edges(
    body: &Brep,
    motion: &Motion,
) -> Option<(crate::math::Frame, crate::profile::Profile)> {
    use crate::{
        math::{Frame, Vec2},
        profile::{NamedSegment as S, Profile, Segment},
        sweep::solid::grazing::FIT,
    };
    let Motion::Turn {
        origin,
        axis,
        from,
        to,
    } = *motion
    else {
        return None;
    };
    if (to - from).abs() < std::f64::consts::TAU
        || body.solid_ids().count() != 1
        || body.shell_ids().count() != 1
    {
        return None;
    }
    let k = axis.unit()?;
    let mut points = Vec::new();
    for id in body.vertex_ids() {
        let p = body.vertex(id).point;
        let d = p - origin;
        if W::point(p).sub(W::point(origin)).sub(W::point(d)).mag() > FIT {
            return None;
        }
        points.push(d);
    }
    // A face's own vertices share its supporting plane by incidence.
    // Prove strict support for every other vertex, even when rounding
    // a rigid transform has changed the last bits of the coordinates.
    for id in body.face_ids() {
        let f = body.face(id);
        let Surface::Plane(p) = &f.surface else {
            return None;
        };
        let n = if f.reversed { -p.frame.z } else { p.frame.z };
        let co = *body.lp(*f.loops.first()?).coedges.first()?;
        let a = W::point(body.vertex(body.coedge_start(co)).point);
        for v in body.vertex_ids() {
            let gap = W::point(body.vertex(v).point).sub(a).dot(W::point(n));
            let incident = f.loops.iter().any(|&lp| {
                body.lp(lp)
                    .coedges
                    .iter()
                    .any(|&c| body.coedge_start(c) == v)
            });
            if (incident && gap.mag() > FIT) || (!incident && gap.hi >= 0.) {
                return None;
            }
        }
    }
    points.sort_by(|a, b| a.dot(k).total_cmp(&b.dot(k)));
    // Move each vertex to its level by at most FIT. Linear
    // interpolation bounds the displacement on every edge as well.
    let height = |p| W::point(p).dot(W::point(k));
    let same = |a: V, b: V| height(a).sub(I::point(b.dot(k))).mag() <= FIT;
    points.dedup_by(|a, b| same(*a, *b));
    if points
        .windows(2)
        .any(|p| height(p[1]).lo - height(p[0]).hi <= tol::LINEAR)
    {
        return None;
    }
    let on_axis = |v: V| W::point(v).cross(W::point(k)).mag() <= FIT;
    let first = *points.first()?;
    let last = *points.last()?;
    if !on_axis(first) || !on_axis(last) || points.len() < 3 {
        return None;
    }
    let mut slabs = vec![vec![]; points.len() - 1];
    let mut radii = vec![0_f64; points.len()];
    for e in body.edge_ids() {
        let edge = body.edge(e);
        if !matches!(edge.curve, Some(crate::geom::Curve::Line(_))) {
            return None;
        }
        let mut a = body.vertex(edge.start).point - origin;
        let mut b = body.vertex(edge.end).point - origin;
        if a.dot(k) > b.dot(k) {
            std::mem::swap(&mut a, &mut b);
        }
        let level = |v| points.iter().position(|&p| same(v, p));
        let i = level(a)?;
        if level(b)? != i + 1 {
            return None;
        }
        if (i == 0 && !on_axis(a)) || (i + 2 == points.len() && !on_axis(b)) {
            return None;
        }
        let radial = |p: V| if on_axis(p) { V::ZERO } else { p.cross(k) };
        let (x, y) = (radial(a), radial(b));
        radii[i] = radii[i].max(x.norm());
        radii[i + 1] = radii[i + 1].max(y.norm());
        slabs.get_mut(i)?.push((x, y));
    }
    let mut outline = vec![];
    for (i, edges) in slabs.into_iter().enumerate() {
        // For candidate radial vector X(t), competitor Y(t) and a
        // unit direction e, prove |Y|² <= |X|² + 2 FIT e·X. This
        // implies |Y| <= |X| + FIT even at a tip. Compare the three
        // Bernstein coefficients, so the bound holds on the slab.
        let &(x, y) = edges.iter().find(|&&(a, b)| {
            let Some(e) = (a.unit().unwrap_or(V::ZERO) + b.unit().unwrap_or(V::ZERO)).unit() else {
                return false;
            };
            let dot = |p, q| W::point(p).dot(W::point(q));
            let allowance = |p, q| dot(p, e).add(dot(q, e)).scale(FIT);
            let covers = |p, q, r, s| {
                (p == V::ZERO && r == V::ZERO)
                    || (q == V::ZERO && s == V::ZERO)
                    || dot(r, s).hi <= dot(p, q).add(allowance(p, q)).lo
            };
            edges
                .iter()
                .all(|&(c, d)| covers(a, a, c, c) && covers(a, b, c, d) && covers(b, b, d, d))
        })?;
        let (u, v) = (points[i].dot(k), points[i + 1].dot(k));
        // Adjacent slabs share exactly one radius at each level.
        // Raising either end to the maximum there moves its vector
        // by at most FIT and hence every interpolated vector as well.
        let (r, s) = (radii[i], radii[i + 1]);
        let raised = |p: V, r: f64| {
            if p.norm() == r {
                Some(p)
            } else if r - p.norm() <= FIT {
                Some(p.unit()? * r)
            } else {
                None
            }
        };
        let (x, y) = (raised(x, r)?, raised(y, s)?);
        let (p, q) = (Vec2::new(r, u), Vec2::new(s, v));
        if r == 0. || s == 0. || (x.cross(y) == V::ZERO && x.dot(y) > 0.) {
            outline.push(S::line(p, q, "side"));
        } else {
            // For rho² = |(1-t)x + t y|² the endpoint tangents
            // meet at t=r/(r+s). Substitution of the rational
            // quadratic in this identity gives its middle weight.
            let sum = r * s + x.dot(y);
            if sum <= tol::ANGULAR * r * s {
                return None;
            }
            let ctrl = Vec2::new(sum / (r + s), (s * u + r * v) / (r + s));
            let weight = (r + s) / (2. * sum).sqrt();
            outline.push(S::new(
                Segment::Bezier {
                    ctrl: vec![p, ctrl, q],
                    weights: vec![1., weight, 1.],
                },
                "side",
            ));
        }
    }
    outline.push(S::line(
        Vec2::new(0., last.dot(k)),
        Vec2::new(0., first.dot(k)),
        "axis",
    ));
    let x = k.any_perpendicular();
    Some((
        Frame::new(origin, x.cross(k), x).ok()?,
        Profile::outline(outline),
    ))
}

// A line perpendicular to a turn axis sweeps a plane twice
// near its nearest point to that axis. If both adjacent faces
// are oblique planes, both normal rates change sign there.
// Partition on the axial plane through the nearest point.
fn folded_line(body: &Brep, motion: &Motion) -> Option<(V, V)> {
    let Motion::Turn {
        axis,
        origin,
        from,
        to,
    } = *motion
    else {
        return None;
    };
    if (to - from).abs() >= std::f64::consts::TAU {
        return None;
    }
    let k = axis.unit()?;
    body.edge_ids().find_map(|id| {
        let e = body.edge(id);
        let crate::geom::Curve::Line(l) = e.curve.as_ref()? else {
            return None;
        };
        let n = l.dir;
        if !crate::mesh::zero_products(&[(n.x, k.x), (n.y, k.y), (n.z, k.z)]) {
            return None;
        }
        let side = |v| (body.vertex(v).point - origin).dot(n);
        let (a, b) = (side(e.start), side(e.end));
        if a.min(b) >= -tol::LINEAR
            || a.max(b) <= tol::LINEAR
            || (l.origin - origin).dot(k.cross(n)).abs() <= tol::LINEAR
        {
            return None;
        }
        let [c, d] = body.edge_uses(id) else {
            return None;
        };
        let oblique = |co| {
            let face = body.face(body.coedge_face(co));
            matches!(&face.surface, Surface::Plane(p)
                if p.frame.z.dot(k).abs() > tol::ANGULAR
                    && p.frame.z.cross(k).norm() > tol::ANGULAR)
        };
        (oblique(*c) && oblique(*d)).then_some((origin, n))
    })
}

// A notch can interrupt the seam of a cylinder. Each stretch must
// move by the same angle, without crossing a vertex. Place it in the
// widest gap between the neighbouring vertices and grazing rulings
// so that a grazing path does not also appear as a vertex trajectory.
fn slide_seams(run: &Ctx, body: &Brep, d: V) -> crate::Result<Option<Brep>> {
    let mut changed = None;
    for f in body.face_ids() {
        run.poll()?;
        let source = changed.as_ref().unwrap_or(body);
        let Surface::Cylinder(c) = &source.face(f).surface else {
            continue;
        };
        let frame = &c.frame;
        let seams = source.seams_along(f, frame);
        if seams.len() < 2 {
            continue;
        }
        let Some(graze) = frame.z.cross(d).unit() else {
            continue;
        };
        let radial = |v| source.vertex(v).point - frame.origin;
        let y = frame.z.cross(radial(source.edge(seams[0]).start));
        let x = y.cross(frame.z);
        let angle = |p: V| p.dot(y).atan2(p.dot(x));
        // The same interval applies only to stretches of one ruling.
        if !seams.iter().all(|&e| {
            let edge = source.edge(e);
            matches!(&edge.curve, Some(crate::geom::Curve::Line(_)))
                && [edge.start, edge.end]
                    .into_iter()
                    .all(|v| angle(radial(v)).abs() * c.radius <= super::super::grazing::FIT)
        }) {
            continue;
        }
        let mut lo = -std::f64::consts::PI;
        let mut hi = -lo;
        for &lp in &source.face(f).loops {
            for &co in &source.lp(lp).coedges {
                let v = source.coedge_start(co);
                if seams.iter().any(|&e| {
                    let edge = source.edge(e);
                    edge.start == v || edge.end == v
                }) {
                    continue;
                }
                let a = angle(radial(v));
                if a < 0. {
                    lo = lo.max(a);
                } else {
                    hi = hi.min(a);
                }
            }
        }
        let mut cuts = vec![lo, hi];
        cuts.extend(
            [graze, -graze]
                .map(angle)
                .into_iter()
                .filter(|&a| lo < a && a < hi),
        );
        if cuts.len() == 2 {
            continue;
        }
        cuts.sort_by(f64::total_cmp);
        let gap = cuts
            .windows(2)
            .max_by(|a, b| (a[1] - a[0]).total_cmp(&(b[1] - b[0])))
            .expect("the two ends of the interval");
        if let Some(next) = source.slid_seam(f, frame, (gap[0] + gap[1]) * 0.5) {
            changed = Some(next);
        }
    }
    Ok(changed)
}

fn contacts(run: &Ctx, body: &Brep, motion: &Motion) -> crate::Result<ContactEvents> {
    let turns = matches!(motion,Motion::Then(a,b) if matches!(&**a,Motion::Turn{..}) && matches!(&**b,Motion::Turn{..}));
    if turns
        && body
            .edge_ids()
            .all(|id| matches!(body.edge(id).curve, Some(crate::geom::Curve::Line(_))))
        && body.face_ids().all(|id| {
            let f = body.face(id);
            let Surface::Plane(p) = &f.surface else {
                return false;
            };
            let n = if f.reversed { -p.frame.z } else { p.frame.z };
            body.vertex_ids()
                .all(|v| n.dot(body.vertex(v).point - p.frame.origin) <= tol::LINEAR)
        })
    {
        poly_events(run, body, motion)
    } else {
        Ok((vec![], vec![]))
    }
}

fn construct(
    run: &Ctx,
    body: &Brep,
    motion: &Motion,
    feature: &str,
    report: &mut Report,
    cuts_left: Option<usize>,
) -> crate::Result<Brep> {
    run.poll()?;
    let circle = circular_turn(body, motion);
    let motion = circle.as_ref().unwrap_or(motion);
    // The path point, tangent and projected up all turn by the
    // same angle. The initial frame cancels in the relative pose.
    let turn;
    let motion = if let Motion::Along {
        path: crate::geom::Curve::Circle(c),
        range: (a, b),
        up,
    } = motion
        && c.frame.z.cross(*up) == V::ZERO
        && up.norm() > 0.
    {
        turn = Motion::Turn {
            origin: c.frame.origin,
            axis: c.frame.z,
            from: 0.,
            to: b - a,
        };
        &turn
    } else {
        motion
    };
    let (events, pairs) = contacts(run, body, motion)?;
    let side = event_side(body)?;
    moved(run, body, motion, &mut |stock| {
        if fixed_boundary(stock.body, motion) {
            stock.hold(body, side, report)?;
            return Ok(body.clone());
        }
        if let Some((ball, q, map)) = mapped_ball(body, motion) {
            // Place the source equator on the silhouette. Its two
            // images then bound the caps along a rational knot line.
            let id = ball.face_ids().next().unwrap();
            let Surface::Sphere(s) = &ball.face(id).surface else {
                unreachable!()
            };
            let frame = crate::math::Frame::from_axis(s.frame.origin, q)?;
            use crate::{
                math::Vec2,
                profile::{NamedSegment as S, Profile},
            };
            use std::f64::consts::{FRAC_PI_2, TAU};
            let (r, h) = (s.radius, q.norm());
            let p = Vec2::new;
            let profile = Profile::outline(vec![
                S::arc(p(0., 0.), r, -FRAC_PI_2, FRAC_PI_2, "start"),
                S::line(p(r, 0.), p(r, h), "side"),
                S::arc(p(0., h), r, 0., FRAC_PI_2, "end"),
                S::line(p(0., h + r), p(0., -r), "axis"),
            ]);
            let section = crate::math::Frame::new(frame.origin, -frame.y, frame.x)?;
            let mut swept =
                crate::sweep::revolve(&profile, &section, frame.origin, frame.z, TAU, feature)?;
            // Both hemispheres come from the one face of the input
            // ellipsoid. Its names may have changed since mapping.
            let source = &body.face(body.face_ids().next().unwrap()).names;
            for f in swept.face_ids().collect::<Vec<_>>() {
                if matches!(swept.face(f).surface, Surface::Sphere(_)) {
                    swept.set_face_names(f, source.clone());
                }
            }
            let whole = crate::edit::affine(&swept, &map)?;
            // Healing can move a trim, and a near similarity can
            // be replaced by a different map. Both invalidate the
            // error bound for this particular affine image.
            if !whole
                .arena_if_init()
                .and_then(|a| a.preimage.get())
                .is_some_and(|pre| pre.built_by(map))
            {
                return Err(super::walk::unsupported("a capsule changed by mapping"));
            }
            let want = std::f64::consts::PI
                * s.radius.powi(2)
                * (4. * s.radius / 3. + q.norm())
                * map.det().abs();
            let got = crate::measure::volume(&whole);
            if !(got.is_finite()
                && (got - want).abs() <= tol::LINEAR * crate::measure::area(&whole))
            {
                return Err(super::walk::unsupported(&format!(
                    "mapped tube volume {got} expected {want}"
                )));
            }
            stock.hold(&whole, side, report)?;
            return Ok(whole);
        }
        let prism = radial_prism(body, motion);
        let has_caps = prism.is_some();
        if let Some((frame, section)) = prism
            .or_else(|| radial_edges(body, motion))
            .or_else(|| radial_drum(body, motion))
        {
            let mut whole = crate::sweep::revolve(
                &section,
                &frame,
                frame.origin,
                frame.y,
                std::f64::consts::TAU,
                feature,
            )?;
            if has_caps {
                for id in whole.face_ids() {
                    let Surface::Plane(end) = &whole.face(id).surface else {
                        continue;
                    };
                    if let Some(source) = body.face_ids().find(|&f| {
                        matches!(&body.face(f).surface, Surface::Plane(p)
                            if p.frame.z.cross(frame.y).norm() <= tol::ANGULAR
                            && (p.frame.origin-end.frame.origin).dot(frame.y).abs() <= tol::LINEAR)
                    }) {
                        whole.set_face_names(id, body.face(source).names.clone());
                    }
                }
            }
            stock.hold(&whole, side, report)?;
            return Ok(whole);
        }
        if let Some((frame, lo, hi, r)) = radial_tube(body, motion) {
            use crate::{
                math::Vec2,
                profile::{NamedSegment as S, Profile},
            };
            use std::f64::consts::{FRAC_PI_2, PI, TAU};
            let p = Vec2::new;
            let section = Profile::outline(vec![
                S::line(p(lo, -r), p(hi, -r), "side"),
                S::arc(p(hi, 0.), r, -FRAC_PI_2, PI, "side"),
                S::line(p(hi, r), p(lo, r), "side"),
                S::arc(p(lo, 0.), r, FRAC_PI_2, PI, "side"),
            ]);
            let whole =
                crate::sweep::revolve(&section, &frame, frame.origin, frame.y, TAU, feature)?;
            stock.hold(&whole, side, report)?;
            return Ok(whole);
        }
        if let Motion::Slide(d) = motion
            && let Some((frame, r, h)) = bore(body, *d)
        {
            let plug = crate::primitive::cylinder(&frame, r, h, feature)?;
            let filled = super::joined::join(run, body.clone(), plug)?;
            let step = event_side(&filled)?;
            return moved(run, &filled, motion, &mut |source| {
                source.build_from_events((stock, side), feature, &events, &pairs, step, report)
            });
        }
        // The two sides of a folded ruling cover one plane twice.
        // Cut at its stationary circle before tracing either side.
        // Each part ends at that circle, so the same fold cannot
        // be interior again. Verify the union against the whole.
        let fold = stock
            .interior_fold()
            .map(|(_, at, n)| (at, n))
            .or_else(|| folded_line(stock.body, motion));
        if let Some((at, n)) = fold {
            // A cylinder has at most one stationary circle and a
            // straight edge one radial minimum. Limit each descent
            // to the original counts, even if a trim rounds past a
            // cut or a partition introduces more straight edges.
            let remaining = cuts_left.unwrap_or_else(|| {
                body.face_ids()
                    .filter(|&f| matches!(body.face(f).surface, Surface::Cylinder(_)))
                    .count()
                    + body
                        .edge_ids()
                        .filter(|&id| {
                            matches!(body.edge(id).curve, Some(crate::geom::Curve::Line(_)))
                        })
                        .count()
            });
            let Some(next) = remaining.checked_sub(1) else {
                return Err(super::walk::unsupported(
                    "a folded ruling still crosses its partition",
                ));
            };
            let [a, b] = super::joined::across(run, stock.body, at, n)?;
            let part = |body: &Brep| {
                construct(
                    run,
                    body,
                    motion,
                    feature,
                    &mut Report::default(),
                    Some(next),
                )
            };
            let whole = super::joined::join(run, part(&a)?, part(&b)?)?;
            stock.hold(&whole, side, report)?;
            return Ok(whole);
        }
        if let Motion::Slide(d) = motion
            && let Some(placed) = slide_seams(run, body, *d)?
        {
            return moved(run, &placed, motion, &mut |source| {
                source.build_from_events((stock, side), feature, &events, &pairs, side, report)
            });
        }
        stock
            .build_from_events((stock, side), feature, &events, &pairs, side, report)
            .map_err(|error| {
                // Only a whole sphere is known to contain the inside
                // of the bend. Keep the tracer's specific refusal too.
                if let crate::Error::Unsupported(why) = &error
                    && let Some(f) = body.face_ids().next()
                    && body.face_ids().nth(1).is_none()
                    && !body.face(f).reversed
                    && super::super::moving::tight_center(
                        &body.face(f).surface,
                        motion,
                        stock.carve.span,
                    )
                {
                    return crate::Error::Unsupported(format!(
                        "{why}; the ball's center turns tighter than its radius"
                    ));
                }
                error
            })
    })
}

#[cfg(test)]
mod event_tests {
    use super::super::tests::cube;
    use super::*;
    use crate::{check, math::Frame, primitive::block};

    fn oblate(a: f64, c: f64) -> Brep {
        use crate::{
            math::Vec2,
            profile::{NamedSegment as S, Profile, Segment},
        };
        use std::f64::consts::{FRAC_PI_2, PI, TAU};
        let meridian = Profile::outline(vec![
            S::new(
                Segment::Ellipse {
                    center: Vec2::ZERO,
                    rotation: 0.,
                    major: a,
                    minor: c,
                    start: -FRAC_PI_2,
                    sweep: PI,
                },
                "skin",
            ),
            S::line(Vec2::new(0., c), Vec2::new(0., -c), "axis"),
        ]);
        let plane = Frame::new(V::ZERO, -V::Y, V::X).unwrap();
        crate::sweep::revolve(&meridian, &plane, V::ZERO, V::Z, TAU, "oval").unwrap()
    }

    #[test]
    fn a_tilted_screw_keeps_the_same_oblate_contact_across_longitude_lifts() {
        use crate::math::Vec2;
        use crate::sweep::solid::{
            moving::{ClosedForm, all_sheets},
            trim::sheets::SheetMap,
        };
        use std::f64::consts::TAU;
        let body = oblate(2., 1.);
        for to in [TAU, -TAU] {
            let motion = Motion::Screw {
                screw: crate::sweep::Helix {
                    origin: V::ZERO,
                    axis: V::new(0., 0.6, 0.8),
                    rise: 3. * TAU,
                    sign: 1.,
                },
                from: 0.,
                to,
            };
            let sheets = all_sheets(&body, &motion).unwrap().unwrap();
            let mut count = 0;
            for sh in sheets {
                let SheetMap::Graze {
                    surface,
                    form: ClosedForm::Oval,
                    ..
                } = &sh.map
                else {
                    continue;
                };
                count += 1;
                for i in -8..=8 {
                    let q = Vec2::new(0.5, TAU * f64::from(i) / 8.);
                    let uv = sh.face_uv(q).unwrap();
                    let p = surface.eval(uv.x, uv.y);
                    let n = V::new(p.x / 4., p.y / 4., p.z);
                    assert!(n.dot(motion.body_twist(q.x).at(p)).abs() < tol::ANGULAR);
                    let (a, u, v) = sh.d1(q).unwrap();
                    let (b, s, t) = sh.d1(q + Vec2::new(0., TAU)).unwrap();
                    assert!(a.dist(b) < tol::LINEAR);
                    assert!(u.dist(s) < tol::ANGULAR && v.dist(t) < tol::ANGULAR);
                }
            }
            assert_eq!(count, 1);
        }
    }

    #[test]
    #[ignore = "extended ellipsoid sweep regression"]
    fn an_oblate_meridian_grazes_once_per_longitude_on_a_slide() {
        use std::f64::consts::PI;
        let (a, c) = (2., 1.);
        let body = oblate(a, c);
        for d in [V::new(2., 0., 3.), V::new(0., 1., -2.)] {
            let motion = Motion::Slide(d);
            let solid = sweep(&Ctx::NONE, &body, &motion, "slide", &mut Report::default()).unwrap();
            assert_eq!(check::check(&solid), []);
            // In unit-ball coordinates the added volume is the
            // area of the equator times the slide length.
            let want = PI * a * a * c * (4. / 3. + V::new(d.x / a, d.y / a, d.z / c).norm());
            assert!((crate::measure::volume(&solid) / want - 1.).abs() < tol::LINEAR);
        }
    }

    #[test]
    fn an_affine_ball_slide_has_the_volume_of_the_mapped_capsule() {
        use std::f64::consts::PI;
        let center = V::new(1., -2., 0.5);
        let axes = V::new(2., 1.5, 1.);
        let mut body =
            crate::primitive::ellipsoid(&Frame::WORLD.translated(center), axes, "oval").unwrap();
        let face = body.face_ids().next().unwrap();
        body.set_face_names(face, [crate::topo::FaceName::new("tool", "skin")].into());
        for d in [V::new(1., -3., 2.), V::new(-4., 1., 3.)] {
            let motion = Motion::Slide(d);
            let b = sweep(&Ctx::NONE, &body, &motion, "slide", &mut Report::default()).unwrap();
            assert_eq!(check::check(&b), []);
            assert_eq!(
                b.name_counts(),
                [("tool.skin".into(), 2), ("slide.side".into(), 1)].into()
            );
            let length = V::new(d.x / axes.x, d.y / axes.y, d.z / axes.z).norm();
            let want = PI * (4. / 3. + length) * axes.x * axes.y * axes.z;
            let got = crate::measure::volume(&b);
            assert!(
                (got / want - 1.).abs() < tol::LINEAR,
                "{got} expected {want}"
            );
        }
    }

    #[test]
    fn a_diagonal_turn_keeps_its_height_levels_in_a_rotated_frame() {
        use crate::math::Transform;
        use std::f64::consts::{PI, TAU};
        let corner = V::new(3., -2., 1.);
        let diag = V::new(1., 1., 1.);
        for angle in [0.37, -1.13] {
            let t = Transform::rotation(V::ZERO, V::new(1., 2., 2.) / 3., angle);
            let mut body = block(&Frame::WORLD.translated(corner), 2. * diag, "cube").unwrap();
            body.transform(&t);
            let m = Motion::Turn {
                origin: t.point(corner),
                axis: t.vector(diag.unit().unwrap()),
                from: 0.,
                to: TAU,
            };
            let b = crate::sweep::solid(&body, &m, "spin").unwrap();
            assert_eq!(check::check(&b), []);
            // Two cones of height 2/√3 and squared radius 8/3,
            // with r² = 2 + 2z² between z = ±1/√3.
            let want = 8. * PI / 3f64.sqrt();
            assert!((crate::measure::volume(&b) / want - 1.).abs() < tol::ANGULAR);
        }
    }

    #[test]
    fn a_full_turn_takes_the_outer_edge_in_each_height_interval() {
        use std::f64::consts::{PI, TAU};
        // Three oblique edge vectors with equal rises. At the
        // first level the squared radii are 10, 10 and 4; at the
        // second the radial vectors are their negatives. The
        // outer middle edge runs from (3,1) to (3,-1), so its
        // squared radius is 9+(z-3)². Both end pieces are cones.
        let unit = block(&Frame::WORLD, V::new(1., 1., 1.), "block").unwrap();
        let skew = crate::edit::affine(
            &unit,
            &crate::edit::Affine {
                m: [[3., -3., 0.], [1., 1., -2.], [2., 2., 2.]],
                t: V::ZERO,
            },
        )
        .unwrap();
        let turn = |origin, to| Motion::Turn {
            origin,
            axis: V::Z,
            from: 0.,
            to,
        };
        assert!(radial_edges(&skew, &turn(V::ZERO, PI)).is_none());
        assert!(radial_edges(&skew, &turn(V::X, TAU)).is_none());
        let m = turn(V::ZERO, TAU);
        assert!(radial_edges(&skew, &m).is_some());
        let spun = sweep(&Ctx::NONE, &skew, &m, "spin", &mut Report::default()).unwrap();
        assert_eq!(check::check(&spun), []);
        assert!((crate::measure::volume(&spun) - 32. * PI).abs() < tol::LINEAR);
        let h = 1.5;
        let a = V::new(h, h, h);
        let body = block(&Frame::WORLD.translated(-a), 2. * a, "block").unwrap();
        for axis in [a, V::new(h, -h, h)] {
            let motion = Motion::Turn {
                origin: V::ZERO,
                axis: axis.unit().unwrap(),
                from: 0.,
                to: -TAU,
            };
            assert!(radial_edges(&body, &motion).is_some());
            let b = sweep(&Ctx::NONE, &body, &motion, "spin", &mut Report::default()).unwrap();
            assert_eq!(check::check(&b), []);
            // On each of the three equal height intervals the radius
            // squared is quadratic, so Simpson's rule is exact.
            let dz = 2. * h / 3f64.sqrt();
            let at_corner = 8. * h * h / 3.;
            let want = PI * dz / 6.
                * (2. * (at_corner + 4. * at_corner / 4.) + 2. * at_corner + 8. * h * h);
            assert!((crate::measure::volume(&b) - want).abs() < tol::LINEAR * h * h);
            // At unit half-width each cone has slant height 2.
            // The middle edge gives r²=2+2z², hence the area
            // integrand divided by 2π is sqrt(2+6z²).
            let cones = 4. * PI * (8f64 / 3.).sqrt();
            let middle = 4. * PI * (1. / 3f64.sqrt() + 1f64.asinh() / 6f64.sqrt());
            assert!((crate::measure::area(&b) - h * h * (cones + middle)).abs() < tol::LINEAR * h);
            for t in [0., 0.3, 0.5, 1.] {
                let mut placed = body.clone();
                placed.transform(&motion.rate(t).0);
                let common = crate::boolean::intersection(&b, &placed).unwrap();
                assert_eq!(check::check(&common), [], "{axis:?} at {t}");
                let ratio = crate::measure::volume(&common) / (2. * h).powi(3);
                assert!((ratio - 1.).abs() < 1e-7, "{axis:?} at {t}: {ratio}");
            }
            assert_eq!(
                b.face_ids()
                    .filter(|&f| matches!(b.face(f).surface, Surface::Cone(_)))
                    .count(),
                2
            );
            assert_eq!(
                b.face_ids()
                    .filter(|&f| matches!(b.face(f).surface, Surface::Revolution(_)))
                    .count(),
                1
            );
        }
    }

    #[test]
    #[ignore = "extended sweep and partition checks"]
    fn turning_a_diamond_section_partitions_the_horizontal_edges() {
        use std::f64::consts::PI;
        // In a horizontal slice the rectangle is [a,b] × [-1,1],
        // a=6+|z|, b=10-|z|. A half turn joins the two arcs at
        // each radius but never wraps. The area is the half annulus
        // plus the rectangle and the circular segment beyond b.
        let frame = Frame::new(V::new(6., -1., 0.), V::X + V::Z, V::X - V::Z).unwrap();
        let d = 8f64.sqrt();
        let bar = block(&frame, V::new(d, 2., d), "bar").unwrap();
        // Integral of (b²+1) atan(1/b) - b.
        let segment =
            |b: f64| (b * b / 3. + 1.) * b * (1. / b).atan() + ((b * b + 1.).ln() - b * b) / 3.;
        let volume = 2. * (PI * (16. * 2. + 1.) + 8. + segment(10.) - segment(8.));
        for to in [PI, -PI] {
            let turn = Motion::Turn {
                origin: V::ZERO,
                axis: V::Z,
                from: 0.,
                to,
            };
            assert!(folded_line(&bar, &turn).is_some());
            let b = sweep(&Ctx::NONE, &bar, &turn, "turn", &mut Report::default()).unwrap();
            assert_eq!(check::check(&b), []);
            assert!((crate::measure::volume(&b) / volume - 1.).abs() < tol::LINEAR);
        }
    }

    #[test]
    fn rotating_the_core_and_axis_together_preserves_the_annulus() {
        use crate::math::Transform;
        use std::f64::consts::{PI, TAU};
        let t = Transform::rotation(V::ZERO, V::new(1., 2., 2.) / 3., 0.37);
        let mut ring =
            crate::primitive::torus(&Frame::WORLD.translated(5. * V::X), 2., 0.5, "ring").unwrap();
        ring.transform(&t);
        let turn = |axis| Motion::Turn {
            origin: V::ZERO,
            axis,
            from: 0.,
            to: TAU,
        };
        let m = turn(t.vector(V::Z));
        let b = crate::sweep::solid(&ring, &m, "turn").unwrap();
        assert_eq!(check::check(&b), []);
        // Stadium of length 4 between semicircles, centroid radius 5.
        let want = TAU * 5. * (4. + PI / 4.);
        assert!((crate::measure::volume(&b) / want - 1.).abs() < tol::ANGULAR);
        let tilt = t.vector(V::Z + V::X * tol::LINEAR).unit().unwrap();
        assert!(radial_tube(&ring, &turn(tilt)).is_none());
    }

    #[test]
    fn full_turn_offsets_the_radial_interval_of_a_circular_core() {
        use std::f64::consts::{PI, TAU};
        for (d, travel) in [(7., TAU), (1., -TAU)] {
            let frame = Frame::new(V::new(2., d, 0.), V::X, V::Z).unwrap();
            let ring = crate::primitive::torus(&frame, 4., 0.75, "ring").unwrap();
            let turn = |to| Motion::Turn {
                origin: V::ZERO,
                axis: -V::X,
                from: 0.,
                to,
            };
            assert!(radial_tube(&ring, &turn(PI)).is_none());
            let b = sweep(
                &Ctx::NONE,
                &ring,
                &turn(travel),
                "turn",
                &mut Report::default(),
            )
            .unwrap();
            assert_eq!(check::check(&b), []);
            assert_eq!(b.name_counts(), [("turn.side".into(), 4)].into());
            // Pappus applied to the section and to its perimeter.
            let path = TAU * d.max(4.);
            let length = 2. * d.min(4.);
            let r = 0.75;
            let volume = path * (2. * r * length + PI * r * r);
            let area = path * (2. * length + TAU * r);
            assert!((crate::measure::volume(&b) / volume - 1.).abs() < tol::ANGULAR);
            assert!((crate::measure::area(&b) / area - 1.).abs() < tol::ANGULAR);
            assert!(
                b.face_ids()
                    .all(|f| matches!(b.face(f).surface, Surface::Plane(_) | Surface::Torus(_)))
            );
        }
    }

    #[test]
    fn a_rounded_direction_preserves_the_common_trim_of_held_planes() {
        let body = block(&Frame::WORLD, V::new(2., 3., 4.), "bar").unwrap();
        for (axis, length, transverse) in [(V::X, 2., V::Y), (-V::Z, 4., V::X)] {
            let d = (axis + transverse * f64::EPSILON) * 5.;
            let b = sweep(
                &Ctx::NONE,
                &body,
                &Motion::Slide(d),
                "slide",
                &mut Report::default(),
            )
            .unwrap();
            assert_eq!(check::check(&b), []);
            let expected = 24. * (1. + 5. / length);
            assert!((crate::measure::volume(&b) / expected - 1.).abs() < tol::ANGULAR);
        }
    }

    #[test]
    fn a_slide_extends_the_common_trim_of_two_held_planes() {
        let frame = Frame::WORLD.translated(V::new(-2., 3., -1.));
        let body = block(&frame, V::new(2., 3., 4.), "bar").unwrap();
        for (axis, length) in [(V::X, 2.), (V::Y, 3.), (V::Z, 4.)] {
            for travel in [-1., 5.] {
                let motion = Motion::Slide(axis * travel);
                let swept =
                    sweep(&Ctx::NONE, &body, &motion, "slide", &mut Report::default()).unwrap();
                assert_eq!(check::check(&swept), []);
                let want = 24. * (1. + travel.abs() / length);
                assert!((crate::measure::volume(&swept) / want - 1.).abs() < tol::LINEAR / length);
                assert!(
                    swept
                        .face_ids()
                        .all(|f| matches!(swept.face(f).surface, Surface::Plane(_)))
                );
            }
        }
    }

    #[test]
    fn a_transverse_slide_joins_two_cones_at_their_widest_circle() {
        use crate::{math::Vec2, profile::Profile};
        use std::f64::consts::{PI, TAU};
        let frame = Frame::new(V::ZERO, -V::Y, V::X).unwrap();
        let section = Profile::polygon(
            &[
                Vec2::new(0., -1.),
                Vec2::new(1., -1.),
                Vec2::new(2., 0.),
                Vec2::new(1., 1.),
                Vec2::new(0., 1.),
            ],
            &["base", "lower", "upper", "top", "axis"],
        );
        let body = crate::sweep::revolve(&section, &frame, V::ZERO, V::Z, TAU, "solid").unwrap();
        // A whole number of tracing steps can leave a last interval
        // whose midpoint rounds to one of its ends.
        let travel = (8. * event_side(&body).unwrap()).next_up();
        for d in [V::Y, -V::Y, V::Y * travel, -V::Y * travel] {
            let swept = sweep(
                &Ctx::NONE,
                &body,
                &Motion::Slide(d),
                "slide",
                &mut Report::default(),
            )
            .unwrap();
            assert_eq!(check::check(&swept), []);
            // Two frusta plus the prism of their common silhouette.
            let want = 2. * PI * 7. / 3. + 6. * d.norm();
            assert!((crate::measure::volume(&swept) / want - 1.).abs() < tol::LINEAR);
            // The two extreme points of the widest rim travel on
            // straight edges between the two sloping walls.
            for x in [-2., 2.] {
                let p = V::X * x;
                assert!(swept.edge_ids().any(|id| {
                    let e = swept.edge(id);
                    let a = swept.vertex(e.start).point;
                    let b = swept.vertex(e.end).point;
                    matches!(e.curve, Some(crate::geom::Curve::Line(_)))
                        && [(a, b), (b, a)]
                            .iter()
                            .any(|&(a, b)| a.dist(p) <= tol::LINEAR && b.dist(p + d) <= tol::LINEAR)
                }));
            }
        }
    }

    #[test]
    fn a_bore_can_close_only_after_its_longest_chord_is_covered() {
        use crate::{math::Vec2, profile::Profile};
        use std::f64::consts::{PI, TAU};
        let frame = Frame::new(V::ZERO, -V::Y, V::X).unwrap();
        let (a, b, h) = (1., 2., 1.);
        let section = Profile::polygon(
            &[Vec2::new(a, -h), Vec2::new(b, 0.), Vec2::new(a, h)],
            &["lower", "upper", "bore"],
        );
        let make =
            |angle| crate::sweep::revolve(&section, &frame, V::ZERO, V::Z, angle, "ring").unwrap();
        let body = make(TAU);
        let d = V::X * 3.;
        assert!(bore(&body, d).is_some());
        assert!(bore(&body, V::X * (2. * a - tol::LINEAR)).is_none());
        assert!(bore(&body, d + V::Z * tol::LINEAR).is_none());
        assert!(bore(&make(PI), d).is_none());
        let mut report = Report::default();
        let swept = sweep(&Ctx::NONE, &body, &Motion::Slide(d), "slide", &mut report).unwrap();
        assert_eq!(check::check(&swept), []);
        assert!(report.witness.centers.all > 0);
        assert!(!report.curves.is_empty());
        // The stadium radius varies linearly from a to b on each half.
        let want = 2. * h * (PI * (a * a + a * b + b * b) / 3. + d.norm() * (a + b));
        assert!((crate::measure::volume(&swept) / want - 1.).abs() < tol::LINEAR / h);
    }

    #[test]
    fn the_tight_bend_diagnostic_follows_the_center_under_a_spin() {
        use super::super::super::moving::tight_center;
        for (distance, tight) in [(0.5, true), (2., false)] {
            let center = V::new(distance, 0., 1.);
            let ball = Surface::Sphere(crate::geom::Sphere {
                frame: Frame::WORLD.translated(center),
                radius: 1.,
            });
            let turn = |origin, axis| {
                Box::new(Motion::Turn {
                    origin,
                    axis,
                    from: 0.25,
                    to: -1.,
                })
            };
            let motion = Motion::Then(turn(center, V::Y), turn(V::ZERO, V::Z));
            assert_eq!(tight_center(&ball, &motion, (0., 1.)), tight);
        }
    }

    #[test]
    fn a_reversed_turn_keeps_both_cone_returns_before_the_fold() {
        let (s, c) = 30_f64.to_radians().sin_cos();
        let axis = V::new(c, 0., s);
        let half = 25_f64.to_radians();
        let travel = 150_f64.to_radians();
        let apex = -2. * axis;
        let frame = Frame::from_axis(apex, axis).unwrap();
        let body = crate::primitive::cone(&frame, 0., 7. * half.tan(), 7., "cone").unwrap();
        let motion = Motion::Turn {
            origin: V::ZERO,
            axis: V::Z,
            from: travel,
            to: 0.,
        };
        let mut report = Report::default();
        let result = sweep(&Ctx::NONE, &body, &motion, "turn", &mut report).unwrap();
        assert_eq!(check::check(&result), []);
        assert!(report.witness.centers.all > 0);
        let cones = result
            .face_ids()
            .filter(|&f| matches!(result.face(f).surface, Surface::Cone(_)));
        assert_eq!(cones.count(), 8);
        // On each meridian ruling, the level of the turned cone
        // |p-apex|² cos²(half) - ((p-apex)·axis)² is quadratic
        // in the cosine of the relative angle. One root is 1.
        // After removing x*(cos(angle)-1), the remaining factor
        // at half travel is affine in distance along the ruling.
        let (sin, cos) = (travel / 2.).sin_cos();
        for sign in [-1., 1.] {
            let dir = axis + sign * half.tan() * V::new(-s, 0., c);
            let factor = |t: f64| {
                let p = apex + t * dir;
                -2. * apex.x * half.cos().powi(2)
                    - 2. * c * (s * (p.z - apex.z) - c * apex.x)
                    - c * c * p.x * (1. + cos)
            };
            let t = factor(0.) / (factor(0.) - factor(1.));
            assert!((0.0..7.).contains(&t));
            let p = apex + t * dir;
            let expected = V::new(p.x * cos, p.x * sin, p.z);
            assert!(
                result
                    .vertex_ids()
                    .any(|v| result.vertex(v).point.dist(expected) <= tol::LINEAR),
                "{expected:?}"
            );
        }
    }

    #[test]
    fn a_tangent_rim_keeps_the_fixed_point_on_both_caps() {
        use std::f64::consts::PI;
        let (r, h, travel) = (1., 0.375, 1.2);
        let origin = V::new(2., -1., 3.);
        let frame = Frame::new(origin + r * V::X, V::Y, V::X).unwrap();
        let disc = crate::primitive::cylinder(&frame, r, h, "disc").unwrap();
        let motion = Motion::Turn {
            origin,
            axis: V::Z,
            from: 0.25,
            to: 0.25 - travel,
        };
        let mut report = Report::default();
        let result = sweep(&Ctx::NONE, &disc, &motion, "turn", &mut report).unwrap();
        assert_eq!(check::check(&result), []);
        let tori = result.face_ids().filter(|&f| {
            matches!(&result.face(f).surface, Surface::Torus(t)
                if (t.major-r).abs()<=tol::LINEAR && (t.minor-r).abs()<=tol::LINEAR)
        });
        assert_eq!(tori.count(), 2);
        // At height z write w²=r²-z². The radial interval is
        // [r-w,hypot(r+w,h)]. Each arc gains the travel in angle,
        // so the added area is travel times (2rw+h²/2).
        let want = PI * r * r * h + travel * r * (PI * r * r + h * h);
        assert!((crate::measure::volume(&result) - want).abs() < 1e-9 * want);
        assert!(report.removed <= want && want <= report.removed + report.wall);
        assert!(report.witness.centers.all > 0);
        assert!(
            result
                .vertex_ids()
                .any(|v| result.vertex(v).point.dist(origin) <= tol::LINEAR)
        );
    }

    #[test]
    fn folded_rulings_are_checked_against_the_whole_rod() {
        use std::f64::consts::FRAC_PI_2;
        let (d, r, h, travel) = (4., 0.75, 1., 1.5);
        let frame = Frame::new(d * V::X - h * V::Y, V::Y, V::Z).unwrap();
        let body = crate::primitive::cylinder(&frame, r, 2. * h, "rod").unwrap();
        let motion = Motion::Turn {
            origin: V::ZERO,
            axis: V::Z,
            from: 0.25,
            to: 0.25 - travel,
        };
        let mut report = Report::default();
        let stopped = construct(&Ctx::NONE, &body, &motion, "turn", &mut report, Some(0));
        assert!(
            matches!(stopped,Err(crate::Error::Unsupported(reason)) if reason.contains("still crosses its partition"))
        );
        let result = sweep(&Ctx::NONE, &body, &motion, "turn", &mut report).unwrap();
        assert_eq!(check::check(&result), []);
        // At z=r sin(a) the rectangle [l,b] × [-h,h] gains a
        // sector of angle travel. Beyond b the two arcs on a
        // circle of radius u also close the gap 2 acos(b/u).
        let mut section = |a: f64| {
            let w = r * a.cos();
            let (l, b) = (d - w, d + w);
            let outer = b * b + h * h;
            assert!(travel > 2. * (h / b).atan());
            w * (4. * w * h + travel * (outer - l * l) / 2. + outer * (h / b).atan() - b * h)
        };
        let want = crate::numeric::integrate(&mut section, -FRAC_PI_2, FRAC_PI_2, tol::ANGULAR);
        assert!(
            (crate::measure::volume(&result) - want).abs()
                <= tol::LINEAR * crate::measure::area(&result)
        );
        assert!(report.removed <= want && want <= report.removed + report.wall);
        assert!(report.witness.centers.all > 0);
        assert_eq!(
            report.cells,
            (report.witness.centers.all, report.witness.settled.all)
        );
    }

    #[test]
    fn a_diameter_on_the_turn_axis_joins_both_caps() {
        use std::f64::consts::FRAC_PI_2;
        let (r, length, angle) = (0.375, 3.5, 1.5);
        let origin = V::new(1., 2., -3.);
        for (axis, start) in [(V::Z, 0.25), (-V::Z, -0.5)] {
            let frame = Frame::new(origin, V::Y, V::Z).unwrap();
            let body = crate::primitive::cylinder(&frame, r, length, "rod").unwrap();
            let motion = Motion::Turn {
                origin,
                axis,
                from: start,
                to: start - angle,
            };
            let mut report = Report::default();
            let result = sweep(&Ctx::NONE, &body, &motion, "turn", &mut report).unwrap();
            assert_eq!(check::check(&result), []);
            let spheres = result
                .face_ids()
                .filter(|&f| matches!(result.face(f).surface, Surface::Sphere(_)));
            assert_eq!(spheres.count(), 1);
            // At z=r sin(a), the end corners of the section are
            // at radius hypot(length,w). The turn fills the gap
            // between them beyond the end plane, up to that radius.
            let mut section = |a: f64| {
                let w = r * a.cos();
                let phi = (w / length).atan();
                assert!(2. * phi < angle);
                w * (length * w + (length * length + w * w) * (angle / 2. + phi))
            };
            let want = crate::numeric::integrate(&mut section, -FRAC_PI_2, FRAC_PI_2, tol::ANGULAR);
            assert!((crate::measure::volume(&result) - want).abs() < 1e-9 * want);
            assert!(report.removed <= want && want <= report.removed + report.wall);
            assert!(report.witness.centers.all > 0);
        }
    }

    #[test]
    fn circular_translation_preserves_the_whole_spheres_centre() {
        let centre = V::new(1., 2., 3.);
        let ball = crate::primitive::sphere(&Frame::WORLD.translated(centre), 1., "ball").unwrap();
        for range in [(0.3, 1.2), (1.2, 0.3)] {
            let motion = Motion::Translate {
                path: crate::geom::Curve::Circle(crate::geom::Circle {
                    frame: Frame::new(V::X, V::Y, V::X).unwrap(),
                    radius: 5.,
                }),
                range,
            };
            assert!(circular_turn(&cube(), &motion).is_none());
            let turn = circular_turn(&ball, &motion).unwrap();
            for t in [0., 0.3, 0.5, 1.] {
                assert!(
                    motion
                        .rate(t)
                        .0
                        .point(centre)
                        .dist(turn.rate(t).0.point(centre))
                        <= tol::LINEAR
                );
            }
        }
    }

    #[test]
    fn cancellation_interrupts_remote_contact_subdivision() {
        let inner = Turn::new(V::X * 5., V::Z, 0., -3. * std::f64::consts::TAU);
        let outer = Turn::new(V::ZERO, V::Z, 0., std::f64::consts::TAU);
        let run = Ctx::canceling_at(2);
        assert!(matches!(
            remote(&run, &cube(), [inner, outer]),
            Err(crate::Error::Canceled)
        ));
        assert_eq!(run.polls(), 2);
    }

    #[test]
    fn closed_orbits_need_strictly_monotone_longitude_to_use_radial_supports() {
        use std::f64::consts::TAU;
        let hub = V::X * 5.;
        let body = block(
            &Frame::WORLD.translated(hub - V::X - V::Y),
            V::new(2., 2., 2.),
            "tool",
        )
        .unwrap();
        let inner = Turn::new(hub, V::Z, 0., -3. * TAU);
        let outer = Turn::new(V::ZERO, V::Z, 0., TAU);
        assert!(radial_bands(&body, [inner, outer]));
        assert!(radial_bands(
            &body,
            [inner, Turn::new(V::ZERO, -V::Z, 0., -TAU)]
        ));
        for change in [
            Turn {
                travel: -5. * TAU,
                ..inner
            },
            Turn {
                travel: 3. * TAU,
                ..inner
            },
            Turn {
                travel: -2.5 * TAU,
                ..inner
            },
            Turn { k: V::Y, ..inner },
        ] {
            assert!(!radial_bands(&body, [change, outer]));
        }
        let motion = Motion::Then(
            Box::new(Motion::Turn {
                origin: hub,
                axis: V::Z,
                from: 0.,
                to: inner.travel,
            }),
            Box::new(Motion::Turn {
                origin: V::ZERO,
                axis: V::Z,
                from: 0.,
                to: outer.travel,
            }),
        );
        let mut report = Report::default();
        let b = sweep(&Ctx::new(), &body, &motion, "sw", &mut report).unwrap();
        assert!(report.witness.centers.all > 0);
        assert!(report.witness.points.all > 0);
        report.witness.verdict().unwrap();
        let volume = crate::measure::volume(&b);
        assert!((report.removed..=report.removed + report.wall).contains(&volume));
        assert_eq!(check::check(&b), []);
        let planes = b
            .face_ids()
            .filter(|&f| matches!(b.face(f).surface, Surface::Plane(_)))
            .count();
        assert_eq!(planes, 2);
    }
}
