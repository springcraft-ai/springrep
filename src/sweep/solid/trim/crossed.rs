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

use super::{Reach, Sub, cut_trim, pinch, still};
use crate::{
    Error, Result,
    boolean::{
        arrange, csi,
        domain::{Domain, Trim, UvMap, Where},
        fold, march,
        sew::{self, OutFace, PieceGeom},
    },
    ctx::Ctx,
    geom::{
        Bezier, Curve, Surface, UvPair, refine_across, refine_across_near, refine_on_contour,
        refine_onto_both_near, roots_across,
    },
    hash::HashMap,
    math::{Aabb, Point3, Vec2, Vec3},
    sweep::solid::grazing::FIT,
    tol,
    topo::pcurve::fit_spline,
};

/// A stretch of the curve where two faces cross, between two vertices.
struct Stretch {
    faces: (usize, usize),
    curve: Rc<Curve>,
    range: (f64, f64),
    ends: (usize, usize),
    /// Where both faces lie on one surface that crosses itself, the curve's points with their
    /// parameters on each face's sheet: a point of space has two there, and only these say which
    /// is whose.
    sheets: Option<Rc<Vec<(Point3, Vec2, Vec2)>>>,
}

/// The solid `faces` bound once each is cut where the others pass through it and keeps what
/// `reach` does not reach into. `faces` lie on `pieces` between the vertices of `pool`, and
/// share every piece of their boundaries in pairs.
pub(in crate::sweep::solid) fn crossed(
    faces: Vec<OutFace>,
    mut pool: Vec<Point3>,
    mut pieces: Vec<PieceGeom>,
    pinches: &[usize],
    images: &Images,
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
            if k == 15 && j == 0 {
                for &t in &hits.ts {
                    let p = curve.eval(t);
                    eprintln!(
                        "DBG HIT15 feet={:?} proj={:?} sd={:.3e}",
                        s.project_all(p)
                            .into_iter()
                            .map(|uv| (uv, s.eval(uv.x, uv.y).dist(p), doms[j].winding(uv)))
                            .collect::<Vec<_>>(),
                        s.project(p),
                        csi::signed_distance(s, p)
                    );
                }
            }
            if (k == 15 || k == 17) && (j == 0 || j == 1) {
                eprintln!(
                    "DBG HITS k={k} j={j} owners={:?} on={} ts={:?} pts={:?}",
                    owners[&k],
                    hits.on_surface,
                    hits.ts,
                    hits.ts
                        .iter()
                        .map(|&t| (curve.eval(t), doms[j].locate(curve.eval(t))))
                        .collect::<Vec<_>>()
                );
            }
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
                // On a surface that passes through itself the nearest point can lie on the other
                // sheet: the point is on the face where any of its feet is.
                let on_face = |uv: &Vec2| {
                    s.eval(uv.x, uv.y).dist(p) <= tol::LINEAR && doms[j].winding(*uv) != 0
                };
                if matches!(doms[j].locate(p), Where::Outside)
                    && !s.project_all(p).iter().any(on_face)
                {
                    continue;
                }
                let uv = s.project(p);
                let sine = curve.d1(t).1.unit_or_zero().dot(s.normal(uv.x, uv.y)).abs();
                // Where the edge only touches the surface, the root is settled only to the band
                // where the edge lies within the tolerance of it, and the gap grows with the
                // square of the distance from the touch: an end of the edge that lies within the
                // tolerance of the surface lies in that band, and is the meeting. So is an end the
                // edge keeps within the tolerance of the surface all the way to the root.
                let on_s = |v: usize| csi::signed_distance(s, pool[v]).abs() <= tol::LINEAR;
                let at_end = [pg.v0, pg.v1]
                    .into_iter()
                    .find(|&v| {
                        let d = pool[v].dist(p);
                        d <= tol::LINEAR
                            || (on_s(v) && (sine <= tol::TANGENT || d * sine <= tol::LINEAR))
                    });
                if let Some(v) = at_end
                    && pool[v].dist(p) > tol::LINEAR
                {
                    eprintln!(
                        "DBG SNAP k={k} j={j} v={v} dist={:.3e} sine={sine:.3e} p={p:?}",
                        pool[v].dist(p)
                    );
                }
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
                        if pool.len() == 73 { eprintln!("DBG V73MADE k={k} j={j} owners={:?} sine={sine:.3e} t={t} range={:?} d_v0={:.3e} d_v1={:.3e}", owners[&k], pg.range, pool[pg.v0].dist(p), pool[pg.v1].dist(p)); }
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
    // A face's own vertex lying on another face is where the two meet, whatever its pieces' roots
    // at their ends read.
    for (i, face) in faces.iter().enumerate() {
        let corners: BTreeSet<usize> = face.loops.iter().flatten().map(|t| t.v0).collect();
        for j in 0..faces.len() {
            if j == i || face.surface == faces[j].surface || !overlap(&boxes[i], &boxes[j]) {
                continue;
            }
            for &v in &corners {
                let p = pool[v];
                if csi::signed_distance(&faces[j].surface, p).abs() <= tol::LINEAR
                    && !matches!(doms[j].locate(p), Where::Outside)
                {
                    let list = seeds.entry((i.min(j), i.max(j))).or_default();
                    if !list.contains(&v) {
                        list.push(v);
                    }
                }
            }
        }
    }
    // Where an edge of one face passes through another face on the same surface, on another sheet
    // of it: a point of the surface's crossing with itself (`fold::crossings`).
    let mut sheet_seeds: HashMap<(usize, usize), Vec<(usize, Vec2, Vec2)>> = HashMap::default();
    // Each pair's pinches: the vertex, its parameter, and the line its two sheets leave along.
    let mut pinch_of: HashMap<(usize, usize), Vec<Pinched>> = HashMap::default();
    for &k in &used {
        let pg = pieces[k].clone();
        let Some(curve) = pg.curve.clone() else {
            continue;
        };
        for &i in &owners[&k] {
            if k == 17 {
                eprintln!("DBG K17 owner i={i} nurbs={} same0={}", matches!(faces[i].surface, Surface::Nurbs(_)), faces[i].surface == faces[0].surface);
            }
            let Surface::Nurbs(n) = &faces[i].surface else {
                continue;
            };
            let Some(tr) = faces[i].loops.iter().flatten().find(|t| t.piece == k) else {
                continue;
            };
            for j in 0..faces.len() {
                if j == i || owners[&k].contains(&j) || faces[j].surface != faces[i].surface {
                    continue;
                }
                let dom = &doms[j];
                let reach_box = crate::boolean::curve_bbox(&curve, pg.range);
                let image = images.of(i, tr);
                let plane = image.as_ref().and_then(Image::curve);
                let on_edge = fold::Part {
                    patch: &|b: &Bezier| {
                        let bb = b.bbox();
                        overlap(&bb, &reach_box)
                            && csi::curve_distance(&curve, pg.range, bb.center()).0
                                <= 0.5 * bb.diagonal() + tol::LINEAR
                            && image.as_ref().is_none_or(|im| im.meets(b.lo, b.hi))
                    },
                    at: &|uv: Vec2| {
                        csi::curve_distance(&curve, pg.range, dom.surface.eval(uv.x, uv.y)).0
                            <= tol::LINEAR
                    },
                    curve: Some((&curve, pg.range)),
                    plane: plane.as_ref().map(|(c, r)| (c, *r)),
                };
                let in_face = fold::Part {
                    patch: &|b: &Bezier| {
                        b.lo.x <= dom.hi.x
                            && dom.lo.x <= b.hi.x
                            && b.lo.y <= dom.hi.y
                            && dom.lo.y <= b.hi.y
                    },
                    at: &|uv: Vec2| dom.winding(uv) != 0,
                    curve: None,
                    plane: None,
                };
                let key = (i.min(j), i.max(j));
                // Both within a disc about a pinch the edge passes through, where the sheets meet
                // only at the pinch (`pinch::reach`).
                let certified: Vec<(usize, pinch::Disc)> = pinches
                    .iter()
                    .filter(|&&v| pg.v0 == v || pg.v1 == v)
                    .filter_map(|&v| {
                        eprintln!(
                            "DBG CERT v={v} k={k} i={i} pool={:?} image={}",
                            pool[v],
                            image.is_some()
                        );
                        let edge = image.as_ref()?.edge(doms[i].own_uv(pool[v]));
                        eprintln!("DBG edge some={}", edge.is_some());
                        let edge = edge?;
                        let r = pinch::reach(n, edge.end, pool[v], &edge);
                        eprintln!("DBG reach end={:?} some={}", edge.end, r.is_some());
                        Some((v, r?))
                    })
                    .collect();
                let discs: Vec<&pinch::Disc> = certified.iter().map(|c| &c.1).collect();
                for &v in pinches.iter().filter(|&&v| {
                    let corner = |f: usize| faces[f].loops.iter().flatten().any(|t| t.v0 == v);
                    corner(i) && corner(j)
                }) {
                    let list = pinch_of.entry(key).or_default();
                    let at = match list.iter().position(|h| h.v == v) {
                        Some(at) => at,
                        None => {
                            let w = doms[i].own_uv(pool[v]);
                            let k = kernel(&faces[i].surface, w);
                            list.push(Pinched {
                                v,
                                w,
                                k,
                                near: f64::INFINITY,
                                step: k,
                            });
                            list.len() - 1
                        }
                    };
                    // The least room any edge through the pinch leaves about it.
                    if pg.v0 != v && pg.v1 != v {
                        continue;
                    }
                    let room = certified
                        .iter()
                        .find(|c| c.0 == v)
                        .map_or(0.0, |c| c.1.near);
                    if let Some((_, d)) = certified.iter().find(|c| c.0 == v) {
                        list[at].w = d.w;
                        list[at].k = kernel(&faces[i].surface, d.w);
                        list[at].step = d.along();
                    }
                    list[at].near = list[at].near.min(room);
                }
                let inside = |b: &Bezier, d: &pinch::Disc, r: f64| d.holds_box(b.lo, b.hi, r);
                let known = |p: &Bezier, q: &Bezier| {
                    let traced = discs.iter().any(|d| {
                        (inside(p, d, d.near) && inside(q, d, d.far))
                            || (inside(q, d, d.near) && inside(p, d, d.far))
                    });
                    // A patch reaching into a disc is split on, so its parts fall inside the disc
                    // or apart from the pinch, where the search settles them.
                    let about = discs
                        .iter()
                        .any(|d| d.meets_box(p.lo, p.hi, d.far) || d.meets_box(q.lo, q.hi, d.far));
                    // Along an edge of the domain where the derivative drops to rank one, the
                    // sheet folds over onto itself only within the tolerance of that edge.
                    let traced = traced || still::clear(n, p, q);
                    if !traced
                        && p.hi.x >= 0.5
                        && (p.lo.y - 2.054008726829922).abs() < 1e-12
                        && (q.lo.y - 2.0535253367012407).abs() < 1e-9
                    {
                        for d in &discs {
                            let zc = |b: &Bezier| {
                                [
                                    b.lo,
                                    b.hi,
                                    Vec2::new(b.lo.x, b.hi.y),
                                    Vec2::new(b.hi.x, b.lo.y),
                                ]
                                .map(|x| d.z(x).norm())
                            };
                            eprintln!(
                                "DBG DISC w={:?} near={:.3e} far={:.3e} zp={:?} zq={:?} about={about}",
                                d.w,
                                d.near,
                                d.far,
                                zc(p),
                                zc(q)
                            );
                        }
                    }
                    match (traced, about) {
                        (true, _) => fold::Known::Traced,
                        (_, true) => fold::Known::Deeper,
                        _ => fold::Known::Open,
                    }
                };
                let found = fold::crossings(n, &on_edge, &in_face, true, &known).map_err(|u| {
                    eprintln!(
                        "DBG STALL k={k} i={i} j={j} v0={} v1={} pinches={pinches:?}",
                        pg.v0, pg.v1
                    );
                    Error::Unsupported(format!(
                        "could not decide where a swept sheet passes through itself near \
                         ({:.6}, {:.6}, {:.6})",
                        u.at.x, u.at.y, u.at.z
                    ))
                })?;
                if k == 17 {
                    eprintln!("DBG K17 i={i} j={j} found={:?}", found.iter().map(|x| (x.p, x.second)).collect::<Vec<_>>());
                }
                for x in found {
                    let t = csi::curve_distance(&curve, pg.range, x.p).1;
                    let own = tr.uv(&faces[i].surface, t, tr.uv0);
                    // Within a pinch's disc the sheets meet only at the pinch: a meeting found
                    // there, within the tolerance, is the pinch.
                    if discs
                        .iter()
                        .any(|d| d.holds(own, d.near) && d.holds(x.second, d.far))
                    {
                        continue;
                    }
                    let v = match [pg.v0, pg.v1]
                        .into_iter()
                        .find(|&v| pool[v].dist(x.p) <= tol::LINEAR)
                    {
                        Some(v) => v,
                        None => {
                            cuts.entry(k).or_default().push(t);
                            vertex(&mut pool, x.p)
                        }
                    };
                    let (key, hint) = if i < j {
                        ((i, j), (v, own, x.second))
                    } else {
                        ((j, i), (v, x.second, own))
                    };
                    let list = sheet_seeds.entry(key).or_default();
                    if !list.iter().any(|h| h.0 == v) {
                        list.push(hint);
                    }
                    // The piece's other faces, off this sheet, cross `j` there too.
                    for &o in owners[&k].iter().filter(|&&o| o != i) {
                        if faces[o].surface != faces[j].surface {
                            let list = seeds.entry((j.min(o), j.max(o))).or_default();
                            if !list.contains(&v) {
                                list.push(v);
                            }
                        }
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
        stretches.extend(trace_pair(&faces, &doms, &boxes, &pool, &subs, (a, b), vs)?);
    }
    let mut sheet_pairs: Vec<(usize, usize)> =
        sheet_seeds.keys().chain(pinch_of.keys()).copied().collect();
    sheet_pairs.sort_unstable();
    sheet_pairs.dedup();
    for (a, b) in sheet_pairs {
        stretches.extend(trace_sheet(
            &faces,
            &doms,
            &boxes,
            &pool,
            (a, b),
            sheet_seeds.get(&(a, b)).map_or(&[], |v| v.as_slice()),
            pinch_of.get(&(a, b)).map_or(&[], |v| v.as_slice()),
        )?);
    }
    // Step 3: where a crossing curve passes through a third face.
    let stretches = split_at_thirds(&faces, &doms, &boxes, &mut pool, stretches)?;
    // Step 4: each face split along its crossing curves, keeping what the body does not reach.
    let mut cuts_of: Vec<Vec<Trim>> = vec![Vec::new(); faces.len()];
    let mut dbg_regions: Vec<(usize, bool, Vec<usize>, Point3)> = Vec::new();
    for st in &stretches {
        pieces.push(PieceGeom {
            curve: Some(st.curve.clone()),
            range: st.range,
            v0: st.ends.0,
            v1: st.ends.1,
            tol: tol::LINEAR,
        });
        let piece = pieces.len() - 1;
        eprintln!("DBG STRETCH piece={piece} faces={:?} sheet={} ends={:?} p0={:?} p1={:?} uv0={:?} uv1={:?}", st.faces, st.sheets.is_some(), st.ends, pool[st.ends.0], pool[st.ends.1], (doms[st.faces.0].own_uv(pool[st.ends.0]), doms[st.faces.1].own_uv(pool[st.ends.0])), (doms[st.faces.0].own_uv(pool[st.ends.1]), doms[st.faces.1].own_uv(pool[st.ends.1])));
        for (side, f) in [st.faces.0, st.faces.1].into_iter().enumerate() {
            let (p0, p1) = (pool[st.ends.0], pool[st.ends.1]);
            let (map, uv0, uv1) = match &st.sheets {
                None => (UvMap::Projected, doms[f].own_uv(p0), doms[f].own_uv(p1)),
                Some(h) => {
                    let s = &faces[f].surface;
                    // The samples' own parameters, solved on the sheet, in order along the curve.
                    let uvs: Vec<Vec2> = h
                        .iter()
                        .map(|x| if side == 0 { x.1 } else { x.2 })
                        .collect();
                    let spline = fit_spline(s, &st.curve, st.range, &uvs).ok_or_else(|| {
                        Error::Numerical(
                            "a swept sheet's crossing with itself has no image on it".into(),
                        )
                    })?;
                    (UvMap::Spline(Rc::new(spline)), uvs[0], uvs[uvs.len() - 1])
                }
            };
            cuts_of[f].push(Trim {
                piece,
                forward: true,
                curve: Some(st.curve.clone()),
                pole: p0,
                t0: st.range.0,
                t1: st.range.1,
                map,
                uv0,
                uv1,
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
            let held = reach.holds(s.eval(uv.x, uv.y));
            dbg_regions.push((i, held, loops.iter().flatten().map(|t| t.piece).collect::<Vec<_>>(), s.eval(uv.x, uv.y)));
            if [0, 1, 17, 23, 30].contains(&i) { eprintln!("DBG HELD face={i} held={held} depth={:.3e} hair={:.3e} uv={uv:?} p={:?} nloops={} ntrims={}", reach.deepest_past(s.eval(uv.x, uv.y), Some(reach.hair)).0, reach.hair, s.eval(uv.x, uv.y), loops.len(), loops.iter().map(|l| l.len()).sum::<usize>()); }
            if held {
                continue;
            }
            let mut kept = face.clone();
            kept.loops = loops;
            out.push(kept);
        }
    }
    {
        let mut uses: HashMap<usize, usize> = HashMap::default();
        for r in dbg_regions.iter().filter(|r| !r.1) {
            for &k in &r.2 {
                *uses.entry(k).or_default() += 1;
            }
        }
        for (&k, &n) in &uses {
            if n != 2 {
                let pg = &pieces[k];
                let mid = pg.curve.as_ref().map(|c| c.eval(0.5 * (pg.range.0 + pg.range.1)));
                let regs: Vec<_> = dbg_regions.iter().filter(|r| r.2.contains(&k)).map(|r| (r.0, r.1, r.3)).collect();
                eprintln!("DBG OPEN piece={k} uses={n} v={:?} mid={mid:?} regions={regs:?}", (pg.v0, pg.v1));
            }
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
#[track_caller]
fn vertex(pool: &mut Vec<Point3>, p: Point3) -> usize {
    match pool.iter().position(|q| q.dist(p) <= tol::LINEAR) {
        Some(v) => v,
        None => {
            if pool.len() == 73 || pool.len() == 44 {
                eprintln!("DBG VNEW v={} at={} p={p:?}", pool.len(), std::panic::Location::caller());
            }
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
    subs: &HashMap<usize, Vec<Sub>>,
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
    let (branches, crossings) =
        march::walk_seeded(&Ctx::NONE, sa, sb, &region, &seed_pts, &known, false)?;
    let inside = |f: usize, p: Point3| !matches!(doms[f].locate(p), Where::Outside);
    for c in &crossings {
        eprintln!(
            "DBG CROSSING a={a} b={b} c={c:?} loc_a={:?} loc_b={:?}",
            doms[a].locate(*c),
            doms[b].locate(*c)
        );
    }
    let of = |f: usize| {
        faces[f]
            .loops
            .iter()
            .flatten()
            .map(|t| t.piece)
            .collect::<BTreeSet<_>>()
    };
    let (pa, pb) = (of(a), of(b));
    let shared: Vec<(&Curve, (f64, f64))> = faces[a]
        .loops
        .iter()
        .flatten()
        .filter(|t| pb.contains(&t.piece) && pa.contains(&t.piece))
        .filter_map(|t| Some((t.curve.as_deref()?, (t.t0.min(t.t1), t.t0.max(t.t1)))))
        .collect();
    let mut out: Vec<Stretch> = Vec::new();
    for br in branches {
        if br.points.len() < 2 {
            continue;
        }
        let (pts, uvs) = closed_onto(sa, sb, &br.points, &br.uvs, vs.iter().map(|&v| pool[v]));
        let (pts, uvs) = (&pts, &uvs);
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
            let mid = exact_at(sa, sb, (pts, uvs), &shared, 0.5 * (s0 + s1));
            if [v0, v1].contains(&73) || [v0, v1].contains(&44) {
                eprintln!("DBG V73 a={a} b={b} v0={v0} v1={v1} mid_a={:?} mid_b={:?} e0a={:?} e1a={:?} e0b={:?} e1b={:?} nshared={}", doms[a].locate(mid), doms[b].locate(mid), doms[a].locate(pool[v0]), doms[a].locate(pool[v1]), doms[b].locate(pool[v0]), doms[b].locate(pool[v1]), shared.len());
            }
            if !(inside(a, mid) && inside(b, mid)) {
                continue;
            }
            // A stretch along an edge of a face's own boundary, between that edge's ends, is the
            // edge, already in its loop.
            let copy = |f: usize| {
                let ends = |x: usize, y: usize| (x, y) == (v0, v1) || (x, y) == (v1, v0);
                faces[f].loops.iter().flatten().any(|t| match subs.get(&t.piece) {
                    Some(list) => list.iter().any(|u| ends(u.v0, u.v1)),
                    None => ends(t.v0, t.v1),
                }) && matches!(doms[f].locate(mid), Where::Boundary)
            };
            if copy(a) || copy(b) {
                continue;
            }
            // Along an edge the two faces share they meet by construction: not a crossing. Where
            // they meet at a tiny angle, they lie within the tolerance of each other out to the
            // tolerance over its sine from the edge: a stretch within that band between two of
            // the edge's points is the edge.
            let (ua, ub) = (sa.project(mid), sb.project(mid));
            let sine = sa.normal(ua.x, ua.y).cross(sb.normal(ub.x, ub.y)).norm();
            let on_edge = |c: &Curve, r: (f64, f64), p: Point3| {
                csi::curve_distance(c, r, p).0 <= tol::LINEAR
            };
            if shared.iter().any(|&(c, r)| {
                let d = csi::curve_distance(c, r, mid).0;
                d <= tol::LINEAR
                    || (d * sine <= tol::LINEAR
                        && on_edge(c, r, pool[v0])
                        && on_edge(c, r, pool[v1]))
            }) {
                continue;
            }
            if out
                .iter()
                .any(|o| (o.ends == (v0, v1) || o.ends == (v1, v0)) && on_curve(o, mid))
            {
                continue;
            }
            let on = |f: f64| exact_at(sa, sb, (pts, uvs), &shared, s0 + (s1 - s0) * f);
            // A vertex lies within the tolerance of the curve, not on it: the offset at each end is
            // blended out along the stretch, so the fitted curve meets the vertex without a hook.
            let (d0, d1) = (pool[v0] - on(0.0), pool[v1] - on(1.0));
            let at_s = |f: f64| on(f) + d0 * (1.0 - f) + d1 * f;
            let size = pool[v0].dist(pool[v1]).max(tol::LINEAR);
            // A curve where two surfaces cross is within the tolerance where it is within the
            // tolerance of both: where they meet at a tiny angle the crossing itself is settled only
            // to the gap over that angle, and points a hair apart along it scatter across it.
            let gaps = |x: Point3| {
                Point3::new(csi::signed_distance(sa, x), csi::signed_distance(sb, x), 0.0)
            };
            let (curve, range) = super::super::grazing::fit_exact_lifted(
                &at_s,
                (0.0, 1.0),
                (pool[v0], pool[v1]),
                size,
                &gaps,
            )
            .map(|(c, r, _)| (c, r))
                    .inspect_err(|e| {
                        let sn = |x: Point3| { let (ua, ub) = (sa.project(x), sb.project(x)); sa.normal(ua.x, ua.y).cross(sb.normal(ub.x, ub.y)).norm() };
                        for v in [v0, v1] { eprintln!("DBG FITEND v={v} on_a={:.3e} on_b={:.3e}", csi::signed_distance(sa, pool[v]), csi::signed_distance(sb, pool[v])); }
                        eprintln!("DBG FITFAIL a={a} b={b} v0={v0} v1={v1} s0={s0} s1={s1} len={} size={size:.3e} p0={:?} p1={:?} sin0={:.3e} sinmid={:.3e} sin1={:.3e} e={e:?}", arc(pts), pool[v0], pool[v1], sn(pool[v0]), sn(mid), sn(pool[v1]));
                        for f in [0.0, 0.25, 0.5, 0.75, 1.0] { let x = at_s(f); eprintln!("DBG FITFAIL   f={f} x={x:?} on_a={:.3e} on_b={:.3e}", csi::signed_distance(sa, x), csi::signed_distance(sb, x)); }
                    })?;
            out.push(Stretch {
                faces: (a, b),
                curve: Rc::new(curve),
                range,
                ends: (v0, v1),
                sheets: None,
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
                let q = exact_at(sa, sb, (pts, uvs), &shared, beyond);
                let strictly = |f: usize| matches!(doms[f].locate(q), Where::Inside(_));
                let between = at.iter().any(|&(t, _)| (t - s) * dir > 0.0);
                // Beside an edge the two faces share and meet tangent along, the faces lie within
                // the tolerance of each other out to the tolerance over the sine of their angle:
                // a branch there is the edge, not a curve leaving it.
                let (ua, ub) = (sa.project(q), sb.project(q));
                let sine = sa.normal(ua.x, ua.y).cross(sb.normal(ub.x, ub.y)).norm();
                let by_edge = shared
                    .iter()
                    .any(|&(c, r)| csi::curve_distance(c, r, q).0 * sine <= tol::LINEAR);
                if !between && !by_edge && strictly(a) && strictly(b) {
                    let near = pool
                        .iter()
                        .enumerate()
                        .map(|(i, p)| (p.dist(q), i))
                        .fold((f64::MAX, 0), |m, x| if x.0 < m.0 { x } else { m });
                    let p0 = pts[0];
                    for &v in vs {
                        if at.iter().any(|x| x.1 == v) {
                            continue;
                        }
                        for (k, w) in pts.windows(2).enumerate() {
                            let d = w[1] - w[0];
                            let t = (pool[v] - w[0]).dot(d) / d.norm2();
                            if !(-1.0..=2.0).contains(&t) {
                                continue;
                            }
                            let foot = w[0] + d * t.clamp(0.0, 1.0);
                            let r = refine_across(sa, sb, foot, d * (1.0 / d.norm()));
                            let rs = roots_across(sa, sb, foot, d * (1.0 / d.norm()), d.norm());
                            let onb = |x: Point3| {
                                let (ua, ub) = (sa.project(x), sb.project(x));
                                sa.eval(ua.x, ua.y).dist(x).max(sb.eval(ub.x, ub.y).dist(x))
                            };
                            eprintln!(
                                "DBG WPTS v={v} chord={k} d0={:.3e} d1={:.3e} mid0={:?} mid1={:?}",
                                w[0].dist(pool[v]),
                                w[1].dist(pool[v]),
                                (1..4)
                                    .map(|f| onb(w[0].lerp(pool[v], f as f64 / 4.0)))
                                    .collect::<Vec<_>>(),
                                (1..4)
                                    .map(|f| onb(w[1].lerp(pool[v], f as f64 / 4.0)))
                                    .collect::<Vec<_>>()
                            );
                            eprintln!(
                                "DBG ROOTS v={v} n={} d={:?} foot_on={:.3e} v_on={:.3e} mid_on={:?}",
                                rs.len(),
                                rs.iter().map(|q| q.dist(pool[v])).collect::<Vec<_>>(),
                                onb(foot),
                                onb(pool[v]),
                                rs.iter()
                                    .map(|q| onb(q.lerp(pool[v], 0.5)))
                                    .collect::<Vec<_>>()
                            );
                            let sin_at = |x: Point3| {
                                let (ua, ub) = (sa.project(x), sb.project(x));
                                sa.normal(ua.x, ua.y).cross(sb.normal(ub.x, ub.y)).norm()
                            };
                            eprintln!(
                                "DBG UNPLACED a={a} b={b} v={v} chord={k} t={t:.4} gap={:.3e} refined_d={:?} sin_v={:.3e} sin_pts={:.3e} uv_v_a={:?} uv_v_b={:?} br_uv={:?}",
                                pool[v].dist(foot),
                                r.map(|q| q.dist(pool[v])),
                                sin_at(pool[v]),
                                sin_at(w[0]),
                                sa.project(pool[v]),
                                sb.project(pool[v]),
                                br.uvs.get(k)
                            );
                        }
                    }
                    let near0 = pool
                        .iter()
                        .enumerate()
                        .map(|(i, p)| (p.dist(p0), i))
                        .fold((f64::MAX, 0), |m, x| if x.0 < m.0 { x } else { m });
                    for &v in vs {
                        eprintln!(
                            "DBG NOVERT v={v} d_first={:.3e} d_last={:.3e} on_a={:.3e} on_b={:.3e} loc_a={:?} loc_b={:?}",
                            pool[v].dist(pts[0]),
                            pool[v].dist(pts[pts.len() - 1]),
                            csi::signed_distance(sa, pool[v]),
                            csi::signed_distance(sb, pool[v]),
                            doms[a].locate(pool[v]),
                            doms[b].locate(pool[v])
                        );
                    }
                    for (i, x) in pts.iter().enumerate().take(6) {
                        let fb = faces[b]
                            .loops
                            .iter()
                            .flatten()
                            .map(|t| {
                                (
                                    t.piece,
                                    t.curve.as_deref().map(|c| {
                                        csi::curve_distance(c, (t.t0.min(t.t1), t.t0.max(t.t1)), *x)
                                            .0
                                    }),
                                )
                            })
                            .filter(|(_, d)| d.is_some_and(|d| d < 0.05))
                            .collect::<Vec<_>>();
                        let fa = faces[a]
                            .loops
                            .iter()
                            .flatten()
                            .map(|t| {
                                (
                                    t.piece,
                                    t.curve.as_deref().map(|c| {
                                        csi::curve_distance(c, (t.t0.min(t.t1), t.t0.max(t.t1)), *x)
                                            .0
                                    }),
                                )
                            })
                            .filter(|(_, d)| d.is_some_and(|d| d < 0.05))
                            .collect::<Vec<_>>();
                        eprintln!(
                            "DBG PTS i={i} x={x:?} loc_a={:?} loc_b={:?} near_b_pieces={fb:?} near_a_pieces={fa:?}",
                            doms[a].locate(*x),
                            doms[b].locate(*x)
                        );
                    }
                    let p0 = pts[0];
                    eprintln!(
                        "DBG NOVERT first_loc_a={:?} first_loc_b={:?} all_a={:?} all_b={:?}",
                        doms[a].locate(p0),
                        doms[b].locate(p0),
                        sa.project_all(p0)
                            .into_iter()
                            .map(|uv| (uv, doms[a].winding(uv)))
                            .collect::<Vec<_>>(),
                        sb.project_all(p0)
                            .into_iter()
                            .map(|uv| (uv, doms[b].winding(uv)))
                            .collect::<Vec<_>>()
                    );
                    eprintln!(
                        "DBG NOVERT q={q:?} last_loc_a={:?} last_loc_b={:?}",
                        doms[a].locate(pts[pts.len() - 1]),
                        doms[b].locate(pts[pts.len() - 1])
                    );
                    eprintln!(
                        "DBG NOVERT near0 on_a={:.3e} on_b={:.3e} loc_a={:?} loc_b={:?}",
                        csi::signed_distance(sa, pool[near0.1]),
                        csi::signed_distance(sb, pool[near0.1]),
                        doms[a].locate(pool[near0.1]),
                        doms[b].locate(pool[near0.1])
                    );
                    eprintln!(
                        "DBG NOVERT nearest_to_pts0={near0:?} pool={:?}",
                        pool[near0.1]
                    );
                    eprintln!(
                        "DBG NOVERT a={a} b={b} vs={vs:?} at={at:?} s={s} dir={dir} len={} npts={} first={:?} last={:?} nearest={near:?}",
                        arc(pts),
                        pts.len(),
                        pts.first(),
                        pts.last()
                    );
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

/// The branch `pts` closed onto a known point of both surfaces just past either end: where the
/// surfaces touch, a march stalls short of the touching by more than the tolerance, the curve
/// there settled only to a few millionths. A point closes an end when it lies beyond it within
/// the end's last step, the surfaces are tangent there, and the way to it keeps on both (as
/// `march::stalled_onto` closes a walk).
fn closed_onto(
    a: &Surface,
    b: &Surface,
    pts: &[Point3],
    uvs: &[UvPair],
    known: impl Iterator<Item = Point3> + Clone,
) -> (Vec<Point3>, Vec<UvPair>) {
    let on_both = |x: Point3| {
        let (ua, ub) = (a.project(x), b.project(x));
        a.eval(ua.x, ua.y).dist(x).max(b.eval(ub.x, ub.y).dist(x))
    };
    let tangent_at = |x: Point3| {
        let (ua, ub) = (a.project(x), b.project(x));
        a.normal(ua.x, ua.y).cross(b.normal(ub.x, ub.y)).norm() <= tol::TANGENT
    };
    let onto = |end: Point3, before: Point3| {
        let step = end.dist(before);
        let dir = (end - before).unit_or_zero();
        known
            .clone()
            .filter(|&q| {
                let d = q.dist(end);
                d > tol::LINEAR
                    && d <= step
                    && (q - end).dot(dir) > 0.0
                    && on_both(q) <= tol::LINEAR
                    && tangent_at(q)
                    && (1..4).all(|k| on_both(end.lerp(q, k as f64 / 4.0)) <= 0.5 * tol::LINEAR)
            })
            .min_by(|x, y| x.dist(end).total_cmp(&y.dist(end)))
    };
    let n = pts.len();
    let near = |q: Point3, uv: UvPair| (a.project_near(q, uv.0), b.project_near(q, uv.1));
    let (mut out, mut out_uv) = (pts.to_vec(), uvs.to_vec());
    if let Some(q) = onto(pts[n - 1], pts[n - 2]) {
        out.push(q);
        out_uv.push(near(q, uvs[n - 1]));
    }
    if let Some(q) = onto(pts[0], pts[1]) {
        out.insert(0, q);
        out_uv.insert(0, near(q, uvs[0]));
    }
    (out, out_uv)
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
                // A meeting at a small angle is settled only to the band where the curve lies
                // within the tolerance of the surface, `LINEAR / sine` long: an end of the
                // stretch on the surface within it is the meeting.
                let sc = &faces[c].surface;
                let uv = sc.project(p);
                let sine = st
                    .curve
                    .d1(t)
                    .1
                    .unit_or_zero()
                    .dot(sc.normal(uv.x, uv.y))
                    .abs();
                let on_c = |v: usize| csi::signed_distance(sc, pool[v]).abs() <= tol::LINEAR;
                if [st.ends.0, st.ends.1].into_iter().any(|v| {
                    let d = pool[v].dist(p);
                    d <= tol::LINEAR
                        || ((sine <= tol::TANGENT || d * sine <= tol::LINEAR) && on_c(v))
                }) {
                    continue;
                }
                let surfs = [
                    &faces[st.faces.0].surface,
                    &faces[st.faces.1].surface,
                    &faces[c].surface,
                ];
                let q = if st.sheets.is_some() {
                    Some(p)
                } else {
                    csi::on_three(surfs, p)
                };
                let q = q.ok_or_else(|| {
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
                sheets: st.sheets.clone(),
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
fn exact_at(
    a: &Surface,
    b: &Surface,
    (pts, uvs): (&[Point3], &[UvPair]),
    shared: &[(&Curve, (f64, f64))],
    s: f64,
) -> Point3 {
    let (p, d) = along(pts, s);
    let (k, f) = chord_at(pts, s);
    let lerp = |x: Vec2, y: Vec2| x + (y - x) * f;
    let hint = (lerp(uvs[k].0, uvs[k + 1].0), lerp(uvs[k].1, uvs[k + 1].1));
    // On a surface that passes through itself a start from no parameters can settle on the other
    // sheet: the walk's own parameters keep the point on the branch's.
    // Beside an edge the two faces share and touch at, the plane across the curve meets both the
    // curve and the edge close by: a point on the edge is not the branch's.
    let off_edge = |q: &Point3| {
        shared
            .iter()
            .all(|&(c, r)| csi::curve_distance(c, r, *q).0 > tol::LINEAR)
    };
    let reach = pts[k].dist(pts[k + 1]);
    refine_across_near(a, b, p, d, hint)
        .filter(off_edge)
        .or_else(|| {
            roots_across(a, b, p, d, reach)
                .into_iter()
                .filter(off_edge)
                .min_by(|x, y| x.dist(p).total_cmp(&y.dist(p)))
        })
        .or_else(|| refine_across_near(a, b, p, d, hint))
        .or_else(|| refine_on_contour(a, b, hint, Vec3::ZERO).map(|r| r.0))
        .unwrap_or(p)
}

/// The chord the arc length `s` falls in, and how far along it.
fn chord_at(pts: &[Point3], s: f64) -> (usize, f64) {
    let mut left = s.max(0.0);
    for (k, w) in pts.windows(2).enumerate() {
        let l = w[0].dist(w[1]);
        if left <= l || k + 2 == pts.len() {
            return (k, if l > 0.0 { (left / l).min(1.0) } else { 0.0 });
        }
        left -= l;
    }
    (0, 0.0)
}

/// The arc length along the branch where `p`, a point on both surfaces, lies on the curve it
/// follows, if it does: where the curve passes through the plane square to the nearest chord at
/// `p`'s foot on it, within the tolerance of `p`.
fn place_on(a: &Surface, b: &Surface, pts: &[Point3], p: Point3) -> Option<f64> {
    let on_both = |x: Point3| {
        let (ua, ub) = (a.project(x), b.project(x));
        a.eval(ua.x, ua.y).dist(x).max(b.eval(ub.x, ub.y).dist(x))
    };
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
                // Where the surfaces meet at a tiny angle Newton's steps wander; the roots on the
                // line across the chord are bracketed and halved instead. Where they meet at an
                // angle `φ` the curve is settled only to the tolerance over `sin φ`, and where they
                // touch the line holds no root at all: a known point the way to which from the
                // nearest point of the branch keeps on both surfaces is that point.
                if best.is_none_or(|x| gap < x.1)
                    && refine_across(a, b, foot, d * (1.0 / l))
                        .into_iter()
                        .chain(roots_across(a, b, foot, d * (1.0 / l), l))
                        .chain([w[0], w[1]])
                        .min_by(|x, y| x.dist(p).total_cmp(&y.dist(p)))
                        .is_some_and(|q| {
                            q.dist(p) <= tol::LINEAR
                                || (q.dist(p) <= l
                                    && (1..4).all(|k| {
                                        on_both(q.lerp(p, k as f64 / 4.0)) <= 0.5 * tol::LINEAR
                                    }))
                        })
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

/// The stretches of the curve where faces `a` and `b`, on one surface, meet where it passes
/// through itself, each between two of the seeds `vs` (a vertex and its parameters on each face's
/// sheet). Each point is told to a face by its parameters there, not by where it projects.
fn trace_sheet(
    faces: &[OutFace],
    doms: &[Domain],
    boxes: &[Aabb],
    pool: &[Point3],
    (a, b): (usize, usize),
    vs: &[(usize, Vec2, Vec2)],
    pinched: &[Pinched],
) -> Result<Vec<Stretch>> {
    let s = &faces[a].surface;
    let mut out: Vec<Stretch> = Vec::new();
    // From a pinch the curve runs, parameterized by how far apart its two parameters lie along
    // the line they leave on, to the first vertex of both faces on it.
    for &Pinched {
        v,
        w,
        k,
        near,
        step,
    } in pinched
    {
        // Within `near` both of the curve's parameters keep to a cusp about the kernel line that
        // no edge through the pinch enters (`pinch::reach`): the faces there are the curve's.
        let (p, q) = (w + step * (0.5 * near), w - step * (0.5 * near));
        let has = |f: usize, x: Vec2| doms[f].winding(x) != 0;
        if near > 0.0 && near.is_finite() && !((has(a, p) && has(b, q)) || (has(a, q) && has(b, p)))
        {
            continue;
        }
        let on = |sep: f64| {
            if sep == 0.0 {
                return Some((w, w));
            }
            double_point(s, k, w + k * (0.5 * sep), w - k * (0.5 * sep), sep)
        };
        let end = vs
            .iter()
            .filter_map(|&(x, ua, ub)| {
                let sep = (ua - ub).dot(k);
                let at = on(sep)?;
                (sep != 0.0 && s.eval(at.0.x, at.0.y).dist(pool[x]) <= tol::LINEAR)
                    .then_some((x, sep))
            })
            .min_by(|x, y| x.1.abs().total_cmp(&y.1.abs()));
        let Some((x, sep)) = end else {
            return Err(Error::Numerical(format!(
                "the curve where a swept sheet passes through itself from its pinch at \
                 ({:.6}, {:.6}, {:.6}) reaches no vertex",
                pool[v].x, pool[v].y, pool[v].z
            )));
        };
        let failed = std::cell::Cell::new(false);
        let at_f = |f: f64| match on(sep * f) {
            Some((ua, _)) => s.eval(ua.x, ua.y),
            None => {
                failed.set(true);
                pool[v]
            }
        };
        let size = pool[v].dist(pool[x]).max(tol::LINEAR);
        let (curve, range) =
            super::super::grazing::fit_exact(&at_f, (0.0, 1.0), (pool[v], pool[x]), size)?;
        if failed.get() {
            return Err(Error::Numerical(
                "a swept sheet's crossing with itself from its pinch could not be solved".into(),
            ));
        }
        let n = curve.breakpoints(range.0, range.1).len() + 2;
        // Along the curve its parameters move as the root of the distance from the pinch: the
        // samples halve toward it until the curve lies within the image's fit of the pinch.
        let mut fs: Vec<f64> = (0..=n).map(|i| i as f64 / n as f64).collect();
        let mut f = 1.0 / n as f64;
        while let Some((ua, _)) = on(sep * f * 0.5) {
            f *= 0.5;
            fs.push(f);
            if s.eval(ua.x, ua.y).dist(pool[v]) <= crate::topo::pcurve::SPLINE_FIT || f == 0.0 {
                break;
            }
        }
        fs.sort_by(f64::total_cmp);
        let samples: Vec<(Point3, Vec2, Vec2)> = fs
            .into_iter()
            .filter_map(|f| {
                let (ua, ub) = on(sep * f)?;
                Some((s.eval(ua.x, ua.y), ua, ub))
            })
            .collect();
        out.push(Stretch {
            faces: (a, b),
            curve: Rc::new(curve),
            range,
            ends: (v, x),
            sheets: Some(Rc::new(samples)),
        });
    }
    let region = padded(&meet(&boxes[a], &boxes[b]), tol::LINEAR);
    // A pinch is a point of the curve with one parameter on both sheets: no walk starts there.
    let seed_pts: Vec<(Point3, Option<(Vec2, Vec2)>)> = vs
        .iter()
        .filter(|h| h.1 != h.2)
        .map(|&(v, ua, ub)| (pool[v], Some((ua, ub))))
        .collect();
    let known: Vec<Point3> = vs.iter().map(|h| pool[h.0]).collect();
    let (branches, _) = march::walk_seeded(&Ctx::NONE, s, s, &region, &seed_pts, &known, true)?;
    let held = |f: usize, uv: Vec2| doms[f].inside_image(uv).is_some();
    for br in branches {
        let pts = &br.points;
        if pts.len() < 2 {
            continue;
        }
        let lens: Vec<f64> = std::iter::once(0.0)
            .chain(pts.windows(2).scan(0.0, |acc, w| {
                *acc += w[0].dist(w[1]);
                Some(*acc)
            }))
            .collect();
        // The point at arc length `x`, refined onto both sheets from the branch's parameters.
        let exact = |x: f64| -> (Point3, Vec2, Vec2) {
            let k = lens.partition_point(|&l| l < x).clamp(1, pts.len() - 1);
            let span = lens[k] - lens[k - 1];
            let f = if span > 0.0 {
                ((x - lens[k - 1]) / span).clamp(0.0, 1.0)
            } else {
                0.0
            };
            let p = pts[k - 1].lerp(pts[k], f);
            let hint = (
                br.uvs[k - 1].0.lerp(br.uvs[k].0, f),
                br.uvs[k - 1].1.lerp(br.uvs[k].1, f),
            );
            match refine_onto_both_near(s, s, p, Some(hint)) {
                Some((q, uv)) => (q, uv.0, uv.1),
                None => (p, hint.0, hint.1),
            }
        };
        let mut at: Vec<(f64, usize)> = Vec::new();
        for &(v, _, _) in vs {
            let p = pool[v];
            let k = (0..pts.len() - 1)
                .min_by(|&i, &j| {
                    seg_dist(p, pts[i], pts[i + 1]).total_cmp(&seg_dist(p, pts[j], pts[j + 1]))
                })
                .unwrap_or(0);
            let d = pts[k + 1] - pts[k];
            let l2 = d.norm2();
            let f = if l2 > 0.0 {
                ((p - pts[k]).dot(d) / l2).clamp(0.0, 1.0)
            } else {
                0.0
            };
            let x = lens[k] + f * (lens[k + 1] - lens[k]);
            if exact(x).0.dist(p) <= tol::LINEAR {
                at.push((x, v));
            }
        }
        at.sort_by(|x, y| x.0.total_cmp(&y.0));
        at.dedup_by(|x, y| x.1 == y.1);
        for w in at.windows(2) {
            let ((x0, v0), (x1, v1)) = (w[0], w[1]);
            let (_, ma, mb) = exact(0.5 * (x0 + x1));
            if v0 == v1 || !(held(a, ma) && held(b, mb)) {
                continue;
            }
            let n = pts.len().max(2);
            let samples: Vec<(Point3, Vec2, Vec2)> = (0..=n)
                .map(|k| exact(x0 + (x1 - x0) * k as f64 / n as f64))
                .collect();
            let at_f = |f: f64| exact(x0 + (x1 - x0) * f).0;
            let size = pool[v0].dist(pool[v1]).max(tol::LINEAR);
            let (curve, range) =
                super::super::grazing::fit_exact(&at_f, (0.0, 1.0), (pool[v0], pool[v1]), size)?;
            out.push(Stretch {
                faces: (a, b),
                curve: Rc::new(curve),
                range,
                ends: (v0, v1),
                sheets: Some(Rc::new(samples)),
            });
        }
    }
    Ok(out)
}

fn seg_dist(p: Point3, a: Point3, b: Point3) -> f64 {
    let d = b - a;
    let l2 = d.norm2();
    let t = if l2 > 0.0 {
        ((p - a).dot(d) / l2).clamp(0.0, 1.0)
    } else {
        0.0
    };
    p.dist(a + d * t)
}

/// The direction of `s`'s parameters at `w` along which it does not move to first order: the
/// lesser singular vector of its derivative, at a pinch the line along which its two sheets leave.
fn kernel(s: &Surface, w: Vec2) -> Vec2 {
    let (_, su, sv) = s.d1(w.x, w.y);
    let (a, b, c) = (su.dot(su), su.dot(sv), sv.dot(sv));
    let least = 0.5 * (a + c) - (0.25 * (a - c) * (a - c) + b * b).sqrt();
    let k = if (a - least).abs() >= (c - least).abs() {
        Vec2::new(-b, a - least)
    } else {
        Vec2::new(c - least, -b)
    };
    k * (1.0 / k.norm())
}

/// Two parameters of `s` with one point, `sep` apart along `k` (Newton on `S(a) = S(b)`).
fn double_point(s: &Surface, k: Vec2, a: Vec2, b: Vec2, sep: f64) -> Option<(Vec2, Vec2)> {
    let (mut a, mut b) = (a, b);
    for _ in 0..50 {
        let (pa, ua, va) = s.d1(a.x, a.y);
        let (pb, ub, vb) = s.d1(b.x, b.y);
        let r = pa - pb;
        let rows = [
            [ua.x, va.x, -ub.x, -vb.x, -r.x],
            [ua.y, va.y, -ub.y, -vb.y, -r.y],
            [ua.z, va.z, -ub.z, -vb.z, -r.z],
            [k.x, k.y, -k.x, -k.y, -((a - b).dot(k) - sep)],
        ];
        let d = solve4(rows)?;
        a = a + Vec2::new(d[0], d[1]);
        b = b + Vec2::new(d[2], d[3]);
        if d.iter().all(|x| x.abs() <= 1e-15)
            || r.norm() <= 1e-2 * tol::LINEAR && d.iter().all(|x| x.abs() <= 1e-12)
        {
            return Some((a, b));
        }
    }
    let r = s.eval(a.x, a.y).dist(s.eval(b.x, b.y));
    (r <= 1e-2 * tol::LINEAR).then_some((a, b))
}

fn solve4(mut m: [[f64; 5]; 4]) -> Option<[f64; 4]> {
    for c in 0..4 {
        let piv = (c..4).max_by(|&i, &j| m[i][c].abs().total_cmp(&m[j][c].abs()))?;
        if m[piv][c].abs() <= f64::MIN_POSITIVE {
            return None;
        }
        m.swap(c, piv);
        for r in 0..4 {
            if r != c {
                let f = m[r][c] / m[c][c];
                for k in c..5 {
                    m[r][k] -= f * m[c][k];
                }
            }
        }
    }
    Some([
        m[0][4] / m[0][0],
        m[1][4] / m[1][1],
        m[2][4] / m[2][2],
        m[3][4] / m[3][3],
    ])
}

/// A bound on a polynomial spline's second derivative in the plane: its second derivative's
/// B-spline control points, the steps of the first's over their knot spans (de Boor), hold it.
fn bend(s: &crate::geom::BSpline) -> f64 {
    let (p, t, c) = (s.degree(), s.knots(), s.control_points());
    if p < 2 || c.len() < 3 {
        return 0.0;
    }
    let step = |a: Vec2, b: Vec2, k: f64, den: f64| {
        if den > 0.0 {
            (b - a) * (k / den)
        } else {
            Vec2::new(0.0, 0.0)
        }
    };
    let q: Vec<Vec2> = (0..c.len() - 1)
        .map(|i| {
            let (a, b) = (Vec2::new(c[i].x, c[i].y), Vec2::new(c[i + 1].x, c[i + 1].y));
            step(a, b, p as f64, t[i + p + 1] - t[i + 1])
        })
        .collect();
    (0..q.len() - 1)
        .map(|i| step(q[i], q[i + 1], (p - 1) as f64, t[i + p + 1] - t[i + 2]).norm())
        .fold(0.0, f64::max)
}

/// The faces fitted at an edge's plane of (τ, edge parameter), and the grazing pieces' curves in
/// those planes: on such a face a piece's parameters are known exactly, not by projection.
pub(in crate::sweep::solid) struct Images {
    /// For each face, the edge whose plane its surface is fitted at.
    pub planes: Vec<Option<usize>>,
    /// Each grazing piece's edge, its curve in that edge's plane, and how far the piece's own
    /// parameters there may lie from that curve.
    pub curves: HashMap<usize, (usize, Rc<Curve>, (f64, f64), f64)>,
}

/// A pinch two faces share: its vertex, its parameter, the unit kernel there, the least room any
/// edge through it leaves (in [`pinch::Disc`]'s units), and the step along the kernel that is one
/// of those units.
#[derive(Clone, Copy)]
struct Pinched {
    v: usize,
    w: Vec2,
    k: Vec2,
    near: f64,
    step: Vec2,
}

/// A piece's curve in its face's parameters: a line exactly, or a curve within its tolerance.
enum Image {
    Line(Vec2, Vec2),
    Curve(Rc<Curve>, (f64, f64), f64),
}

impl Images {
    fn of(&self, face: usize, tr: &Trim) -> Option<Image> {
        // A face fitted at no edge's plane still has its own boundary's spline in its parameters.
        let Some(e) = self.planes.get(face).copied().flatten() else {
            let UvMap::Spline(sp) = &tr.map else {
                return None;
            };
            let range = (tr.t0.min(tr.t1), tr.t0.max(tr.t1));
            return Some(Image::Curve(
                Rc::new(Curve::BSpline((**sp).clone())),
                range,
                FIT,
            ));
        };
        if let UvMap::Affine { origin, dir } = tr.map {
            return Some(Image::Line(origin + dir * tr.t0, origin + dir * tr.t1));
        }
        let (edge, curve, range, pad) = self.curves.get(&tr.piece)?;
        (*edge == e).then(|| Image::Curve(curve.clone(), *range, *pad))
    }
}

impl Image {
    /// The curve as one of points `(u, v, 0)`, and its range.
    fn curve(&self) -> Option<(Curve, (f64, f64))> {
        match self {
            Image::Line(a, b) => {
                let (line, len) = crate::geom::Line::through(
                    Point3::new(a.x, a.y, 0.0),
                    Point3::new(b.x, b.y, 0.0),
                )?;
                Some((Curve::Line(line), (0.0, len)))
            }
            Image::Curve(c, range, _) => Some(((**c).clone(), *range)),
        }
    }

    /// The curve as an edge leaving its end nearer `near`, for [`pinch::reach`].
    fn edge(&self, near: Vec2) -> Option<pinch::Edge> {
        match self {
            Image::Line(a, b) => {
                let (end, other) = if (*a - near).norm() <= (*b - near).norm() {
                    (*a, *b)
                } else {
                    (*b, *a)
                };
                Some(pinch::Edge {
                    end,
                    tangent: other - end,
                    bend: 0.0,
                    clear: f64::INFINITY,
                })
            }
            Image::Curve(c, (r0, r1), _) => {
                let flat = |p: Point3| Vec2::new(p.x, p.y);
                let (t, toward) =
                    if (flat(c.eval(*r0)) - near).norm() <= (flat(c.eval(*r1)) - near).norm() {
                        (*r0, *r1)
                    } else {
                        (*r1, *r0)
                    };
                let end = flat(c.eval(t));
                let d = c.d1(t).1;
                let tangent = Vec2::new(d.x, d.y);
                let bend = match &**c {
                    Curve::Line(_) => 0.0,
                    Curve::BSpline(s) if !s.is_periodic() => bend(s),
                    _ => return None,
                };
                // Past `reach` along its parameter the curve may turn back toward its end: it is
                // kept out by its control box there.
                let reach = tangent.norm() / bend;
                let clear = if reach >= (toward - t).abs() {
                    f64::INFINITY
                } else {
                    let from = t + reach * (toward - t).signum();
                    let bb = c.bbox(from.min(toward), from.max(toward));
                    let dx = (bb.min.x - end.x).max(end.x - bb.max.x).max(0.0);
                    let dy = (bb.min.y - end.y).max(end.y - bb.max.y).max(0.0);
                    dx.hypot(dy)
                };
                Some(pinch::Edge {
                    end,
                    tangent,
                    bend,
                    clear,
                })
            }
        }
    }

    /// Whether the curve passes within its tolerance of the box `(lo, hi)`: its stretches' boxes,
    /// split until one meeting the box is no bigger than it.
    fn meets(&self, lo: Vec2, hi: Vec2) -> bool {
        let pad = match self {
            Image::Line(..) => FIT,
            Image::Curve(.., pad) => *pad,
        };
        let target = Aabb {
            min: Point3::new(lo.x - pad, lo.y - pad, 0.0),
            max: Point3::new(hi.x + pad, hi.y + pad, 0.0),
        };
        let size = (hi - lo).norm();
        let flat = |q: Vec2| Point3::new(q.x, q.y, 0.0);
        let bbox = |t0: f64, t1: f64| match self {
            Image::Line(a, b) => {
                let (p, q) = (flat(a.lerp(*b, t0)), flat(a.lerp(*b, t1)));
                Aabb {
                    min: Point3::new(p.x.min(q.x), p.y.min(q.y), 0.0),
                    max: Point3::new(p.x.max(q.x), p.y.max(q.y), 0.0),
                }
            }
            Image::Curve(c, (r0, r1), _) => {
                let at = |f: f64| r0 + (r1 - r0) * f;
                let mut b = c.bbox(at(t0), at(t1));
                b.min.z = 0.0;
                b.max.z = 0.0;
                b
            }
        };
        let mut stack = vec![(0.0, 1.0)];
        while let Some((t0, t1)) = stack.pop() {
            let b = bbox(t0, t1);
            if !overlap(&b, &target) {
                continue;
            }
            let mid = 0.5 * (t0 + t1);
            if b.diagonal() <= size || mid <= t0 || mid >= t1 {
                return true;
            }
            stack.push((t0, mid));
            stack.push((mid, t1));
        }
        false
    }
}
