//! Section blends on a ring edge, a circle between two faces turned about its axis: a plane
//! square to it, or a cylinder, cone, sphere or torus about it. Each face meets every plane
//! through the axis in the same line or circle, so the blend is its section turned about the axis,
//! and the tool that cuts it is that section's region turned once round.
//!
//! The section is drawn in the half plane through the axis at the edge's start, `x` the distance
//! from the axis and `y` the height along it, as [`crate::blend`]'s own rings are. A setback on a
//! face whose section is a circle is the chord from the edge, as a chamfer's is there; the
//! section's legs are the faces' tangents at its two contacts, and its apex where they meet.

use std::collections::BTreeSet;
use std::f64::consts::{PI, TAU};

use super::{Section, SectionTool, fit::Band, named};
use crate::{
    blend::{Path, Picked, Trace, chord_end, ring_frame, section},
    error::{Error, Result},
    math::{Point3, Vec2, Vec3},
    profile::{ProfileLoop, Segment},
    tol,
    topo::{Brep, EdgeId},
};

/// `N(t) = |X(t) − c·W(t)|² − r²·W(t)²` for the rational quadratic `ctrl`, `weights`, `X` and `W`
/// its numerator and denominator: its sign says on which side of the circle about `c` of radius
/// `r` the arc is at `t`. Its coefficients in powers of `t`, lowest first.
fn circle_quartic(ctrl: &[Vec2], weights: &[f64], c: Vec2, r: f64) -> [f64; 5] {
    // Bernstein to powers: B0 = 1 − 2t + t², B1 = 2t − 2t², B2 = t².
    let pw = |v: [f64; 3]| [v[0], 2.0 * (v[1] - v[0]), v[0] - 2.0 * v[1] + v[2]];
    let w = pw([weights[0], weights[1], weights[2]]);
    let coord = |f: &dyn Fn(Vec2) -> f64| {
        pw([
            weights[0] * f(ctrl[0] - c),
            weights[1] * f(ctrl[1] - c),
            weights[2] * f(ctrl[2] - c),
        ])
    };
    let (x, y) = (coord(&|v| v.x), coord(&|v| v.y));
    let mul = |a: [f64; 3], b: [f64; 3]| {
        let mut out = [0.0; 5];
        for i in 0..3 {
            for j in 0..3 {
                out[i + j] += a[i] * b[j];
            }
        }
        out
    };
    let (xx, yy, ww) = (mul(x, x), mul(y, y), mul(w, w));
    std::array::from_fn(|i| xx[i] + yy[i] - r * r * ww[i])
}

/// Whether the conic `seg`, which touches the circle about `c` of radius `r` at its start, lies
/// strictly on the side `side` of it (−1 inside, +1 outside) everywhere past its start: `N(t)/t²`,
/// a quadratic, keeps that sign on [0, 1].
fn conic_clear_of(ctrl: &[Vec2], weights: &[f64], c: Vec2, r: f64, side: f64) -> bool {
    let n = circle_quartic(ctrl, weights, c, r);
    let q = |t: f64| side * (n[2] + n[3] * t + n[4] * t * t);
    let scale = r * r * weights.iter().fold(0.0f64, |m, w| m.max(w * w));
    let margin = 1e-12 * scale;
    let mut at = vec![0.0, 1.0];
    if n[4] != 0.0 {
        let v = -n[3] / (2.0 * n[4]);
        if v > 0.0 && v < 1.0 {
            at.push(v);
        }
    }
    at.into_iter().all(|t| q(t) > margin)
}

/// The tool [`super::section_tool`] cuts at the ring edge `e`: setbacks `back(α)` along each face,
/// `α` the angle between the faces at the edge, the section `blend(a, apex, b)` between them.
pub(super) fn tool(
    s: &Brep,
    e: EdgeId,
    ends: Option<&[(Point3, Vec3)]>,
    back: &dyn Fn(f64) -> [f64; 2],
    blend: &dyn Fn(Vec2, Vec2, Vec2) -> Segment,
) -> Result<SectionTool> {
    let coedges: Vec<_> = s.coedge_ids().filter(|&c| s.coedge(c).edge == e).collect();
    let [c0, c1] = coedges[..] else {
        return Err(Error::InvalidInput(
            "a blended edge lies between two faces".into(),
        ));
    };
    let faces = [s.coedge_face(c0), s.coedge_face(c1)];
    let pk = Picked {
        edge: e,
        pairs: BTreeSet::new(),
        faces,
        coedges: [c0, c1],
    };
    let sec = section(s, &pk)?;
    let convex = sec.convex;
    let Path::Ring { circle, t0, .. } = sec.path else {
        return Err(Error::Unsupported(
            "a section blend on an edge that is not straight".into(),
        ));
    };
    let (o, axis) = (circle.origin, circle.z);
    let p = sec.p;
    let alpha = sec.m[0].dot(sec.m[1]).clamp(-1.0, 1.0).acos();
    let d = back(alpha);
    if !(d[0] > tol::LINEAR && d[1] > tol::LINEAR) {
        return Err(Error::InvalidInput(
            "a section blend's setbacks must be positive".into(),
        ));
    }
    // Each contact, the face's outward normal and its direction on from the edge there.
    let mut t = [Vec2::ZERO; 2];
    let mut nt = [Vec2::ZERO; 2];
    let mut ut = [Vec2::ZERO; 2];
    let mut bands = [Band::Linear {
        o,
        dir: axis,
        len: 0.0,
    }; 2];
    for k in 0..2 {
        match sec.trace[k] {
            Trace::Line => {
                t[k] = p + sec.m[k] * d[k];
                nt[k] = sec.n[k];
                ut[k] = sec.m[k];
                // Along the axis where the face climbs it, out from it where it is flat.
                bands[k] = if sec.m[k].y.abs() > 1e-9 {
                    Band::Linear {
                        o: o + axis * p.y,
                        dir: axis * (1.0 / sec.m[k].y),
                        len: d[k],
                    }
                } else {
                    Band::Radial {
                        o,
                        axis,
                        r0: p.x,
                        sign: sec.m[k].x.signum(),
                        len: d[k],
                    }
                };
            }
            Trace::Circle { centre, radius } => {
                t[k] = chord_end(centre, radius, p, sec.m[k], d[k])?;
                let away = if sec.n[k].dot(p - centre) > 0.0 {
                    1.0
                } else {
                    -1.0
                };
                nt[k] = (t[k] - centre) * (away / radius);
                let turn = (p - centre).cross(sec.m[k]).signum();
                ut[k] = (t[k] - centre).perp() * (turn / radius);
                bands[k] = if centre.x.abs() <= tol::LINEAR {
                    // A sphere: its section's turn rises with height, so the band is a span of
                    // heights.
                    let rise = t[k].y - p.y;
                    if rise.abs() <= tol::LINEAR {
                        return Err(Error::InvalidInput(
                            "a section blend's setback runs past its face".into(),
                        ));
                    }
                    Band::Linear {
                        o: o + axis * p.y,
                        dir: axis * (d[k] / rise),
                        len: d[k],
                    }
                } else {
                    let (f, g) = (p - centre, t[k] - centre);
                    Band::Turn {
                        o,
                        axis,
                        centre,
                        from: p,
                        sign: turn,
                        len: turn * f.cross(g).atan2(f.dot(g)),
                    }
                };
            }
        }
    }
    // The legs: each face's tangent at its contact, back to where they meet.
    let curved = sec
        .trace
        .iter()
        .any(|tr| matches!(tr, Trace::Circle { .. }));
    let apex = if curved {
        let cr = ut[0].cross(ut[1]);
        let r = t[0] - t[1];
        let (sa, sb) = (r.cross(ut[1]) / cr, -ut[0].cross(r) / cr);
        if !(cr.abs() > 1e-9 && sa > tol::LINEAR && sb > tol::LINEAR) {
            return Err(Error::InvalidInput(
                "a section blend whose section would fold".into(),
            ));
        }
        t[0] - ut[0] * sa
    } else {
        p
    };
    let section_seg = blend(t[1], apex, t[0]);
    if curved {
        // The section must keep to the material side of each curved face past its contact at a
        // convex edge, and to the air's at a concave one.
        let Segment::Bezier { ctrl, weights } = &section_seg else {
            return Err(Error::Unsupported(
                "a section other than a conic against a face curved in its section".into(),
            ));
        };
        if ctrl.len() != 3 {
            return Err(Error::Unsupported(
                "a section other than a conic against a face curved in its section".into(),
            ));
        }
        for k in 0..2 {
            if let Trace::Circle { centre, radius } = sec.trace[k] {
                let away = nt[k].dot(t[k] - centre).signum();
                // From face k's contact: the section runs from face 1's to face 0's.
                let (c, w): (Vec<Vec2>, Vec<f64>) = if k == 1 {
                    (ctrl.clone(), weights.clone())
                } else {
                    (
                        ctrl.iter().rev().copied().collect(),
                        weights.iter().rev().copied().collect(),
                    )
                };
                let side = if convex { -away } else { away };
                if !conic_clear_of(&c, &w, centre, radius, side) {
                    return Err(Error::InvalidInput(
                        "a section blend whose section leaves a face it is set back on".into(),
                    ));
                }
            }
        }
    }
    // Face k's section offset `h` along its outward normal, from `from` to `to`, both on it; none
    // where that would reach the axis.
    let offset = |k: usize, from: Vec2, to: Vec2, h: f64| -> Option<Segment> {
        match sec.trace[k] {
            Trace::Line => Some(Segment::Line { a: from, b: to }),
            Trace::Circle { centre, radius } => {
                let away = nt[k].dot(t[k] - centre).signum();
                let r = radius + away * h;
                if r <= tol::LINEAR {
                    return None;
                }
                let start = (from - centre).y.atan2((from - centre).x);
                let end = (to - centre).y.atan2((to - centre).x);
                let sweep = (end - start + PI).rem_euclid(TAU) - PI;
                // Its least distance from the axis, where it faces away from it.
                let west = (PI - start).rem_euclid(TAU);
                let passes = if sweep > 0.0 {
                    west < sweep
                } else {
                    (start - PI).rem_euclid(TAU) < -sweep
                };
                if passes && centre.x - r <= tol::LINEAR {
                    return None;
                }
                Some(Segment::Arc {
                    center: centre,
                    radius: r,
                    start,
                    sweep,
                })
            }
        }
    };
    // A convex edge's tool: the section, out from each contact along its face's normal, back
    // along the face offset by `h`, and round the edge outside it.
    let loop_at = |h: f64| -> Option<Vec<Segment>> {
        let mut segs = vec![section_seg.clone()];
        segs.push(Segment::Line {
            a: t[0],
            b: t[0] + nt[0] * h,
        });
        let (pa, pb) = (p + sec.n[0] * h, p + sec.n[1] * h);
        segs.push(offset(0, t[0] + nt[0] * h, pa, h)?);
        let far = p + (sec.n[0] + sec.n[1]) * h;
        segs.push(Segment::Line { a: pa, b: far });
        segs.push(Segment::Line { a: far, b: pb });
        segs.push(offset(1, pb, t[1] + nt[1] * h, h)?);
        segs.push(Segment::Line {
            a: t[1] + nt[1] * h,
            b: t[1],
        });
        let pts = [
            t[0] + nt[0] * h,
            pa,
            far,
            pb,
            t[1] + nt[1] * h,
            t[0],
            t[1],
            apex,
        ];
        pts.iter().all(|q| q.x > tol::LINEAR).then_some(segs)
    };
    let mut segments = None;
    if convex {
        let mut h = d[0].max(d[1]);
        for _ in 0..8 {
            segments = loop_at(h);
            if segments.is_some() {
                break;
            }
            h /= 2.0;
        }
    } else {
        // A concave edge's tool is the region the blend adds: the section and the faces back to
        // the edge.
        segments = (|| {
            let segs = vec![
                section_seg.clone(),
                offset(0, t[0], p, 0.0)?,
                offset(1, p, t[1], 0.0)?,
            ];
            [t[0], t[1], p, apex]
                .iter()
                .all(|q| q.x > tol::LINEAR)
                .then_some(segs)
        })();
    }
    let Some(mut segments) = segments else {
        return Err(Error::InvalidInput(
            "a section blend that reaches its ring's axis".into(),
        ));
    };
    // Counter-clockwise by the shoelace over each segment's start and middle.
    let ring: Vec<Vec2> = segments
        .iter()
        .flat_map(|g| [g.start(), g.at(0.5)])
        .collect();
    let twice: f64 = (0..ring.len())
        .map(|i| ring[i].cross(ring[(i + 1) % ring.len()]))
        .sum();
    if twice < 0.0 {
        for g in &mut segments {
            g.reverse();
        }
        segments.reverse();
    }
    let lp = ProfileLoop {
        segments: segments
            .into_iter()
            .enumerate()
            .map(|(i, g)| named(g, &format!("s{i}")))
            .collect(),
    };
    // An arc of the ring ends on the faces at the ends of its run. Where both lie in planes
    // through the axis the tool is turned through the run's own angle, its ends on them; otherwise
    // it is turned once round and cut back to their planes, which must then each hold the whole
    // run on its inner side.
    let run = super::ends::run_of(s, e, faces);
    let ends = match ends {
        Some(given) => given.to_vec(),
        None => super::ends::ends_of(s, &run, faces, &|_| true)?,
    };
    let radial = ends
        .iter()
        .all(|&(q, n)| n.dot(axis).abs() <= tol::ANGULAR && (q - o).dot(n).abs() <= tol::LINEAR);
    let (mut from, mut turn) = (t0, TAU);
    if radial && ends.len() == 2 {
        let angle = |q: Point3| {
            let l = circle.to_local(q);
            l.y.atan2(l.x)
        };
        let sweep = (angle(ends[1].0) - angle(ends[0].0)).rem_euclid(TAU);
        if sweep > tol::ANGULAR {
            (from, turn) = (angle(ends[0].0), sweep);
        }
    }
    if !radial {
        for &y in &run.edges {
            let x = s.edge(y);
            let curve = x.curve.as_ref().expect("a ring edge's circle");
            let (a, b) = (x.range.0.min(x.range.1), x.range.0.max(x.range.1));
            for &(q, n) in &ends {
                let mut ts = vec![a, b];
                ts.extend(curve.extremes(n, a, b));
                if ts
                    .iter()
                    .any(|&t| (curve.eval(t) - q).dot(n) < -tol::LINEAR)
                {
                    return Err(Error::Unsupported(
                        "a section blend on an arc that crosses the plane of a face it ends on"
                            .into(),
                    ));
                }
            }
        }
    }
    let frame = ring_frame(&circle, from);
    Ok(SectionTool {
        edge: e,
        sec: Section {
            frame,
            len: 0.0,
            ring: true,
            turn,
        },
        lp,
        held: Vec::new(),
        sliver: [p, t[0], t[1]],
        faces,
        bands,
        run,
        ends,
        clip: !radial,
        convex,
    })
}
