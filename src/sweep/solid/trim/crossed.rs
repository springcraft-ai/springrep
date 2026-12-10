//! A moving sweep's faces cut where they pass through one another, from seeds solved on the
//! surfaces (doc/design.md, "Sweeps of solids"): where a piece of one face's boundary crosses
//! another face, exactly, by the curve's meeting with the surface; from each such point the curve
//! where the two faces cross, traced on both surfaces; where that curve crosses a third face,
//! solved on all three. Each face is split along its crossing curves and keeps the regions the
//! moving body does not reach into (Ilieş and Shapiro 1999), and the pieces are sewn once.
//!
//! The contacts the sweep makes by construction, where a sheet starts on the body's face along a
//! grazing curve or meets an end of the sweep, are the pieces the faces already share: they are
//! never found again by intersecting surfaces.

use std::collections::BTreeSet;
use std::rc::Rc;

use super::{Reach, Sub, cut_trim};
use crate::{
    Error, Result,
    boolean::{
        arrange, csi,
        domain::{Domain, Trim, UvMap, Where},
        march,
        sew::{self, OutFace, PieceGeom},
    },
    ctx::Ctx,
    geom::{Curve, Surface, refine_across},
    hash::HashMap,
    math::{Aabb, Point3, Vec3},
    tol,
};

/// A stretch of the curve where two faces cross, between two vertices.
struct Stretch {
    faces: (usize, usize),
    curve: Rc<Curve>,
    range: (f64, f64),
    ends: (usize, usize),
}

/// The solid `faces` bound once each is cut where the others pass through it and keeps what
/// `reach` does not reach into. `faces` lie on `pieces` between the vertices of `pool`, and
/// share every piece of their boundaries in pairs.
pub(in crate::sweep::solid) fn crossed(
    faces: Vec<OutFace>,
    mut pool: Vec<Point3>,
    mut pieces: Vec<PieceGeom>,
    reach: &Reach,
) -> Result<Brep> {
    let doms: Vec<Domain> = faces
        .iter()
        .map(|f| Domain::new(f.surface.clone(), f.reversed, f.loops.clone()))
        .collect();
    let boxes: Vec<Aabb> = doms.iter().map(crate::boolean::face_bbox).collect();
    let mut owners: HashMap<usize, Vec<usize>> = HashMap::default();
    for (i, f) in faces.iter().enumerate() {
        for t in f.loops.iter().flatten() {
            owners.entry(t.piece).or_default().push(i);
        }
    }
    let used: BTreeSet<usize> = owners.keys().copied().collect();
    // Step 1: where each boundary piece passes through a face it does not bound.
    let mut cuts: HashMap<usize, Vec<f64>> = HashMap::default();
    let mut seeds: HashMap<(usize, usize), Vec<usize>> = HashMap::default();
    for &k in &used {
        let pg = pieces[k].clone();
        let Some(curve) = pg.curve.clone() else {
            continue;
        };
        let bb = crate::boolean::curve_bbox(&curve, pg.range);
        for j in 0..faces.len() {
            // Faces on one surface are regions of one sheet: they meet only where the sheet
            // crosses itself, which is not a meeting of two surfaces.
            let other = |i: usize| faces[i].surface != faces[j].surface;
            if owners[&k].contains(&j)
                || !owners[&k].iter().any(|&i| other(i))
                || !overlap(&bb, &boxes[j])
            {
                continue;
            }
            let s = &faces[j].surface;
            let hits = csi::curve_surface(&curve, pg.range, s);
            // An edge lying in the surface meets the face where it crosses the face's boundary.
            let ts = if hits.on_surface {
                let (inside, at) = in_surface(&curve, pg.range, &doms[j]);
                if inside {
                    return Err(Error::Unsupported(
                        "a swept face's edge runs inside another swept face".into(),
                    ));
                }
                at
            } else {
                hits.ts
            };
            for t in ts {
                let p = curve.eval(t);
                if matches!(doms[j].locate(p), Where::Outside) {
                    continue;
                }
                let uv = s.project(p);
                let sine = curve.d1(t).1.unit_or_zero().dot(s.normal(uv.x, uv.y)).abs();
                // Where the edge only touches the surface, the root is settled only to the band
                // where the edge lies within the tolerance of it, and the gap grows with the
                // square of the distance from the touch: an end of the edge that lies within the
                // tolerance of the surface lies in that band, and is the meeting.
                let on_s = |v: usize| csi::signed_distance(s, pool[v]).abs() <= tol::LINEAR;
                let at_end = [pg.v0, pg.v1]
                    .into_iter()
                    .find(|&v| pool[v].dist(p) <= tol::LINEAR || (sine <= tol::TANGENT && on_s(v)));
                let v = match at_end {
                    Some(v) => v,
                    None => {
                        if sine <= tol::TANGENT {
                            return Err(Error::Unsupported(format!(
                                "a swept face's edge touches another swept face at ({:.6}, \
                                 {:.6}, {:.6}) without crossing it",
                                p.x, p.y, p.z
                            )));
                        }
                        cuts.entry(k).or_default().push(t);
                        vertex(&mut pool, p)
                    }
                };
                for &i in owners[&k].iter().filter(|&&i| other(i)) {
                    let key = (i.min(j), i.max(j));
                    let list = seeds.entry(key).or_default();
                    if !list.contains(&v) {
                        list.push(v);
                    }
                }
            }
        }
    }
    let subs = split_pieces(&mut pool, &mut pieces, &used, &mut cuts);
    // Step 2: the curves where faces cross, traced from the points solved on both.
    let mut stretches: Vec<Stretch> = Vec::new();
    let mut pairs: Vec<(usize, usize)> = seeds.keys().copied().collect();
    pairs.sort_unstable();
    for (a, b) in pairs {
        let vs = &seeds[&(a, b)];
        stretches.extend(trace_pair(&faces, &doms, &boxes, &pool, (a, b), vs)?);
    }
    // Step 3: where a crossing curve passes through a third face.
    let stretches = split_at_thirds(&faces, &doms, &boxes, &mut pool, stretches)?;
    // Step 4: each face split along its crossing curves, keeping what the body does not reach.
    let mut cuts_of: Vec<Vec<Trim>> = vec![Vec::new(); faces.len()];
    for st in &stretches {
        pieces.push(PieceGeom {
            curve: Some(st.curve.clone()),
            range: st.range,
            v0: st.ends.0,
            v1: st.ends.1,
            tol: tol::LINEAR,
        });
        let piece = pieces.len() - 1;
        for f in [st.faces.0, st.faces.1] {
            let (p0, p1) = (pool[st.ends.0], pool[st.ends.1]);
            cuts_of[f].push(Trim {
                piece,
                forward: true,
                curve: Some(st.curve.clone()),
                pole: p0,
                t0: st.range.0,
                t1: st.range.1,
                map: UvMap::Projected,
                uv0: doms[f].own_uv(p0),
                uv1: doms[f].own_uv(p1),
                v0: st.ends.0,
                v1: st.ends.1,
            });
        }
    }
    let mut out: Vec<OutFace> = Vec::new();
    for (i, face) in faces.iter().enumerate() {
        let s = &face.surface;
        let boundary: Vec<Vec<Trim>> = face
            .loops
            .iter()
            .map(|l| {
                l.iter()
                    .flat_map(|tr| cut_trim(s, tr, &subs[&tr.piece]))
                    .map(|(t, _)| t)
                    .collect()
            })
            .collect();
        let cut = std::mem::take(&mut cuts_of[i]);
        let regions = if cut.is_empty() {
            vec![boundary]
        } else {
            arrange::split(
                s,
                face.reversed,
                boundary,
                cut,
                &|_| tol::LINEAR,
                &|_| false,
                &|_| false,
            )?
        };
        for loops in regions {
            let dom = Domain::new(s.clone(), face.reversed, loops.clone());
            let uv = dom.interior_point().ok_or_else(|| {
                Error::Numerical("a piece of a swept face cut where faces cross is empty".into())
            })?;
            if reach.holds(s.eval(uv.x, uv.y)) {
                continue;
            }
            let mut kept = face.clone();
            kept.loops = loops;
            out.push(kept);
        }
    }
    let vtol = vec![tol::LINEAR; pool.len()];
    sew::assemble(out, &pool, &vtol, &pieces)
}

use crate::topo::Brep;

fn overlap(a: &Aabb, b: &Aabb) -> bool {
    !a.is_empty() && !b.is_empty() && (0..3).all(|k| a.min[k] <= b.max[k] && b.min[k] <= a.max[k])
}

/// The vertex at `p`: one already in `pool` within the tolerance of it, or a new one.
fn vertex(pool: &mut Vec<Point3>, p: Point3) -> usize {
    match pool.iter().position(|q| q.dist(p) <= tol::LINEAR) {
        Some(v) => v,
        None => {
            pool.push(p);
            pool.len() - 1
        }
    }
}

/// Each used piece as the stretches its cuts leave of it, every stretch a piece of its own.
fn split_pieces(
    pool: &mut Vec<Point3>,
    pieces: &mut Vec<PieceGeom>,
    used: &BTreeSet<usize>,
    cuts: &mut HashMap<usize, Vec<f64>>,
) -> HashMap<usize, Vec<Sub>> {
    let mut out: HashMap<usize, Vec<Sub>> = HashMap::default();
    for &k in used {
        let pg = pieces[k].clone();
        let mut ts = cuts.remove(&k).unwrap_or_default();
        ts.sort_by(f64::total_cmp);
        let Some(curve) = pg.curve.clone() else {
            out.insert(
                k,
                vec![Sub {
                    range: pg.range,
                    piece: k,
                    v0: pg.v0,
                    v1: pg.v1,
                    held: false,
                }],
            );
            continue;
        };
        let mut stops: Vec<(f64, usize)> = vec![(pg.range.0, pg.v0)];
        for t in ts {
            let v = vertex(pool, curve.eval(t));
            if stops.last().is_some_and(|s| s.1 == v) || v == pg.v1 {
                continue;
            }
            stops.push((t, v));
        }
        stops.push((pg.range.1, pg.v1));
        if stops.len() == 2 {
            out.insert(
                k,
                vec![Sub {
                    range: pg.range,
                    piece: k,
                    v0: pg.v0,
                    v1: pg.v1,
                    held: false,
                }],
            );
            continue;
        }
        let subs = stops
            .windows(2)
            .map(|w| {
                pieces.push(PieceGeom {
                    curve: Some(curve.clone()),
                    range: (w[0].0, w[1].0),
                    v0: w[0].1,
                    v1: w[1].1,
                    tol: pg.tol,
                });
                Sub {
                    range: (w[0].0, w[1].0),
                    piece: pieces.len() - 1,
                    v0: w[0].1,
                    v1: w[1].1,
                    held: false,
                }
            })
            .collect();
        out.insert(k, subs);
    }
    out
}

/// The stretches of the curve where faces `a` and `b` cross that lie in both, each between two of
/// the vertices `vs` solved on both faces' boundaries.
fn trace_pair(
    faces: &[OutFace],
    doms: &[Domain],
    boxes: &[Aabb],
    pool: &[Point3],
    (a, b): (usize, usize),
    vs: &[usize],
) -> Result<Vec<Stretch>> {
    let (sa, sb) = (&faces[a].surface, &faces[b].surface);
    let region = padded(&meet(&boxes[a], &boxes[b]), tol::LINEAR);
    let seed_pts: Vec<(Point3, Option<(crate::math::Vec2, crate::math::Vec2)>)> = vs
        .iter()
        .map(|&v| {
            (
                pool[v],
                Some((doms[a].own_uv(pool[v]), doms[b].own_uv(pool[v]))),
            )
        })
        .collect();
    let known: Vec<Point3> = vs.iter().map(|&v| pool[v]).collect();
    let (branches, _) = march::walk_seeded(&Ctx::NONE, sa, sb, &region, &seed_pts, &known, false)?;
    let inside = |f: usize, p: Point3| !matches!(doms[f].locate(p), Where::Outside);
    let mut out: Vec<Stretch> = Vec::new();
    for br in branches {
        let pts = &br.points;
        if pts.len() < 2 {
            continue;
        }
        // Where along the branch each vertex lies: on the curve the branch follows, in the plane
        // square to the chord at the vertex's foot on it.
        let mut at: Vec<(f64, usize)> = Vec::new();
        for &v in vs {
            if let Some(s) = place_on(sa, sb, pts, pool[v]) {
                at.push((s, v));
            }
        }
        at.sort_by(|x, y| x.0.total_cmp(&y.0));
        at.dedup_by(|x, y| x.1 == y.1);
        for w in at.windows(2) {
            let ((s0, v0), (s1, v1)) = (w[0], w[1]);
            if v0 == v1 {
                continue;
            }
            let mid = exact_at(sa, sb, pts, 0.5 * (s0 + s1));
            if !(inside(a, mid) && inside(b, mid)) {
                continue;
            }
            if out
                .iter()
                .any(|o| (o.ends == (v0, v1) || o.ends == (v1, v0)) && on_curve(o, mid))
            {
                continue;
            }
            let at_s = |f: f64| exact_at(sa, sb, pts, s0 + (s1 - s0) * f);
            let size = pool[v0].dist(pool[v1]).max(tol::LINEAR);
            let (curve, range) =
                super::super::grazing::fit_exact(&at_s, (0.0, 1.0), (pool[v0], pool[v1]), size)?;
            out.push(Stretch {
                faces: (a, b),
                curve: Rc::new(curve),
                range,
                ends: (v0, v1),
            });
        }
        // A branch that goes on into both faces past its last vertex there crosses a face's
        // boundary where no vertex was solved.
        for &(s, _) in at.first().into_iter().chain(at.last()) {
            for dir in [-1.0, 1.0] {
                let len = arc(pts);
                let beyond = s + dir * step_after(pts, s);
                if beyond <= 0.0 || beyond >= len {
                    continue;
                }
                let q = exact_at(sa, sb, pts, beyond);
                let strictly = |f: usize| matches!(doms[f].locate(q), Where::Inside(_));
                let between = at.iter().any(|&(t, _)| (t - s) * dir > 0.0);
                if !between && strictly(a) && strictly(b) {
                    return Err(Error::Numerical(format!(
                        "the curve where two swept faces cross leaves them near ({:.6}, {:.6}, \
                         {:.6}) where no vertex was solved",
                        q.x, q.y, q.z
                    )));
                }
            }
        }
    }
    Ok(out)
}

/// Each stretch cut where it passes through a face other than its two, at the point solved on
/// all three surfaces.
fn split_at_thirds(
    faces: &[OutFace],
    doms: &[Domain],
    boxes: &[Aabb],
    pool: &mut Vec<Point3>,
    stretches: Vec<Stretch>,
) -> Result<Vec<Stretch>> {
    let mut out = Vec::with_capacity(stretches.len());
    for st in stretches {
        let bb = crate::boolean::curve_bbox(&st.curve, st.range);
        let mut ts: Vec<(f64, usize)> = Vec::new();
        for c in 0..faces.len() {
            if c == st.faces.0 || c == st.faces.1 || !overlap(&bb, &boxes[c]) {
                continue;
            }
            let hits = csi::curve_surface(&st.curve, st.range, &faces[c].surface);
            for t in hits.ts {
                let p = st.curve.eval(t);
                if !matches!(doms[c].locate(p), Where::Inside(_)) {
                    continue;
                }
                let surfs = [
                    &faces[st.faces.0].surface,
                    &faces[st.faces.1].surface,
                    &faces[c].surface,
                ];
                let q = csi::on_three(surfs, p).ok_or_else(|| {
                    Error::Numerical(
                        "three swept faces cross at a point not solved on all three".into(),
                    )
                })?;
                let v = vertex(pool, q);
                if v != st.ends.0 && v != st.ends.1 {
                    ts.push((t, v));
                }
            }
        }
        ts.sort_by(|x, y| x.0.total_cmp(&y.0));
        ts.dedup_by(|x, y| x.1 == y.1);
        let mut from = (st.range.0, st.ends.0);
        for (t, v) in ts
            .into_iter()
            .chain(std::iter::once((st.range.1, st.ends.1)))
        {
            out.push(Stretch {
                faces: st.faces,
                curve: st.curve.clone(),
                range: (from.0, t),
                ends: (from.1, v),
            });
            from = (t, v);
        }
    }
    Ok(out)
}

fn meet(a: &Aabb, b: &Aabb) -> Aabb {
    Aabb {
        min: Vec3::new(
            a.min.x.max(b.min.x),
            a.min.y.max(b.min.y),
            a.min.z.max(b.min.z),
        ),
        max: Vec3::new(
            a.max.x.min(b.max.x),
            a.max.y.min(b.max.y),
            a.max.z.min(b.max.z),
        ),
    }
}

fn padded(a: &Aabb, d: f64) -> Aabb {
    Aabb {
        min: a.min - Vec3::new(d, d, d),
        max: a.max + Vec3::new(d, d, d),
    }
}

fn arc(pts: &[Point3]) -> f64 {
    pts.windows(2).map(|w| w[0].dist(w[1])).sum()
}

/// The polyline's point at arc length `s`, and the chord it lies on.
fn along(pts: &[Point3], s: f64) -> (Point3, Vec3) {
    let mut left = s.max(0.0);
    for w in pts.windows(2) {
        let l = w[0].dist(w[1]);
        if left <= l || std::ptr::eq(&w[1], &pts[pts.len() - 1]) {
            let f = if l > 0.0 { (left / l).min(1.0) } else { 0.0 };
            return (w[0].lerp(w[1], f), (w[1] - w[0]).unit_or_zero());
        }
        left -= l;
    }
    (pts[pts.len() - 1], Vec3::ZERO)
}

/// The length of the branch's step at arc length `s`: the walk's own resolution there.
fn step_after(pts: &[Point3], s: f64) -> f64 {
    let mut left = s.max(0.0);
    for w in pts.windows(2) {
        let l = w[0].dist(w[1]);
        if left <= l {
            return l;
        }
        left -= l;
    }
    pts.windows(2).last().map_or(0.0, |w| w[0].dist(w[1]))
}

/// The point of the curve the branch follows at its arc length `s`, solved on both surfaces in
/// the plane square to the chord there.
fn exact_at(a: &Surface, b: &Surface, pts: &[Point3], s: f64) -> Point3 {
    let (p, d) = along(pts, s);
    refine_across(a, b, p, d).unwrap_or(p)
}

/// The arc length along the branch where `p`, a point on both surfaces, lies on the curve it
/// follows, if it does: where the curve passes through the plane square to the nearest chord at
/// `p`'s foot on it, within the tolerance of `p`.
fn place_on(a: &Surface, b: &Surface, pts: &[Point3], p: Point3) -> Option<f64> {
    let mut s0 = 0.0;
    let mut best: Option<(f64, f64)> = None;
    for w in pts.windows(2) {
        let d = w[1] - w[0];
        let l2 = d.norm2();
        let l = l2.sqrt();
        if l2 > 0.0 {
            let t = (p - w[0]).dot(d) / l2;
            if (0.0..=1.0).contains(&t) {
                let foot = w[0] + d * t;
                let gap = p.dist(foot);
                if best.is_none_or(|x| gap < x.1)
                    && let Some(q) = refine_across(a, b, foot, d * (1.0 / l))
                    && q.dist(p) <= tol::LINEAR
                {
                    best = Some((s0 + t * l, gap));
                }
            }
        }
        s0 += l;
    }
    if best.is_none() {
        for (k, q) in pts.iter().enumerate() {
            if q.dist(p) <= tol::LINEAR {
                return Some(arc(&pts[..=k]));
            }
        }
    }
    best.map(|b| b.0)
}

/// Whether `p` lies on stretch `st`'s curve within the tolerance.
fn on_curve(st: &Stretch, p: Point3) -> bool {
    csi::curve_distance(&st.curve, st.range, p).0 <= tol::LINEAR
}

/// For `curve` over `range`, lying in `dom`'s surface: whether it runs inside the face anywhere,
/// and where it crosses the face's boundary. Between those places each stretch is inside or out
/// throughout.
fn in_surface(curve: &Curve, range: (f64, f64), dom: &Domain) -> (bool, Vec<f64>) {
    let mut at = Vec::new();
    for tr in dom.trims() {
        let Some(c) = &tr.curve else { continue };
        let r = (tr.t0.min(tr.t1), tr.t0.max(tr.t1));
        for p in csi::curve_curve(curve, range, c, r) {
            at.push(csi::curve_distance(curve, range, p).1);
        }
    }
    let mut ts = at.clone();
    ts.extend([range.0, range.1]);
    ts.sort_by(f64::total_cmp);
    let inside = ts.windows(2).any(|w| {
        w[1] - w[0] > 0.0
            && matches!(
                dom.locate(curve.eval(0.5 * (w[0] + w[1]))),
                Where::Inside(_)
            )
    });
    (inside, at)
}
