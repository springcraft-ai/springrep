//! Whether a section blend's setbacks keep to its faces: the part of each face the blend takes,
//! from the edge to the contact, must hold no other edge of that face, or the setback runs past
//! the face and what is left is not the blend asked for.

use crate::{
    error::{Error, Result},
    geom::Curve,
    math::{Point3, Vec2, Vec3},
    tol,
    topo::{Brep, Edge, EdgeId, FaceId},
};

/// Where a face's part of a section blend lies on it: the points `q` of the face with `λ(q)`
/// strictly between nought, at the edge, and `len`, at the contact. Any measure along the face
/// that rises steadily from the edge serves.
#[derive(Clone, Copy, Debug)]
pub(super) enum Band {
    /// `λ(q) = (q − o)·dir`: along a plane from a straight edge, or along the axis on a
    /// cylinder, cone or sphere about it, whose sections climb steadily.
    Linear { o: Point3, dir: Vec3, len: f64 },
    /// `λ(q) = sign·(r(q) − r0)`, `r(q)` the distance from the axis through `o` along the unit
    /// `axis`: on a plane square to it.
    Radial {
        o: Point3,
        axis: Vec3,
        r0: f64,
        sign: f64,
        len: f64,
    },
    /// `λ` the turn in the sense `sign` about `centre` from `from`, in the section through the
    /// axis at `o` along `axis`: on a torus about it, whose other edges must be circles about it.
    Turn {
        o: Point3,
        axis: Vec3,
        centre: Vec2,
        from: Vec2,
        sign: f64,
        len: f64,
    },
}

impl Band {
    fn len(&self) -> f64 {
        match *self {
            Band::Linear { len, .. } | Band::Radial { len, .. } | Band::Turn { len, .. } => len,
        }
    }
}

/// The point `q`'s distance from the axis through `o` along the unit `axis`, and its height along
/// it.
pub(super) fn meridian(o: Point3, axis: Vec3, q: Point3) -> Vec2 {
    let v = q - o;
    let h = v.dot(axis);
    Vec2::new((v - axis * h).norm(), h)
}

/// The faces either side of `e`, in the order its coedges come.
pub(super) fn faces_of(s: &Brep, e: EdgeId) -> Result<[FaceId; 2]> {
    let faces: Vec<FaceId> = s
        .coedge_ids()
        .filter(|&c| s.coedge(c).edge == e)
        .map(|c| s.coedge_face(c))
        .collect();
    match faces[..] {
        [f, g] => Ok([f, g]),
        _ => Err(Error::InvalidInput(
            "a blended edge lies between two faces".into(),
        )),
    }
}

/// The least and greatest `λ` of `band` over the edge `x` on `curve`: at the edge's ends and where
/// its curve is stationary along the measure.
fn band_range(x: &Edge, curve: &Curve, band: &Band) -> Result<(f64, f64)> {
    let (t0, t1) = (x.range.0.min(x.range.1), x.range.0.max(x.range.1));
    let over = |dir: Vec3, lam: &dyn Fn(Point3) -> f64| {
        let mut ts = vec![t0, t1];
        ts.extend(curve.extremes(dir, t0, t1));
        span(ts.iter().map(|&t| lam(curve.eval(t))))
    };
    let unplaced = || {
        Err(Error::Unsupported(
            "a section blend on a ring edge whose face has an edge it cannot place".into(),
        ))
    };
    match *band {
        Band::Linear { o, dir, .. } => Ok(over(dir, &|q| (q - o).dot(dir))),
        Band::Radial {
            o, axis, r0, sign, ..
        } => {
            let lam = |q: Point3| sign * (meridian(o, axis, q).x - r0);
            match curve {
                Curve::Line(l) => {
                    // Least where the line comes closest to the axis, greatest at an end.
                    let (a, b) = (curve.eval(t0), curve.eval(t1));
                    let d = l.dir - axis * l.dir.dot(axis);
                    let w = (a - o) - axis * (a - o).dot(axis);
                    let mut vals = vec![lam(a), lam(b)];
                    if d.dot(d) > 0.0 {
                        let t = (-w.dot(d) / d.dot(d)).clamp(0.0, (b - a).norm());
                        vals.push(lam(a + l.dir * t));
                    }
                    Ok(span(vals.into_iter()))
                }
                Curve::Circle(c) if c.frame.z.cross(axis).norm() <= tol::ANGULAR => {
                    // In a plane square to the axis a circle's distance from the axis's foot is
                    // stationary on the line through the foot and its centre.
                    let foot = o + axis * (c.frame.origin - o).dot(axis);
                    let towards = c.frame.origin - foot;
                    if towards.norm() <= tol::LINEAR {
                        let r = lam(curve.eval(t0));
                        return Ok((r, r));
                    }
                    Ok(over(towards, &lam))
                }
                _ => unplaced(),
            }
        }
        Band::Turn {
            o,
            axis,
            centre,
            from,
            sign,
            ..
        } => match curve {
            Curve::Circle(c)
                if c.frame.z.cross(axis).norm() <= tol::ANGULAR
                    && (c.frame.origin - o).cross(axis).norm() <= tol::LINEAR =>
            {
                let (f, q) = (from - centre, meridian(o, axis, curve.eval(t0)) - centre);
                let lam = sign * f.cross(q).atan2(f.dot(q));
                Ok((lam, lam))
            }
            _ => unplaced(),
        },
    }
}

/// The least and greatest of `vals`.
fn span(vals: impl Iterator<Item = f64>) -> (f64, f64) {
    vals.fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), v| {
        (lo.min(v), hi.max(v))
    })
}

/// Refuses a section blend of `e` whose part on face `faces[k]`, `bands[k]`, holds another edge
/// of that face. Edges at `e`'s own ends are where the blend runs out, and a seam bounds nothing.
pub(super) fn fits(s: &Brep, e: EdgeId, faces: [FaceId; 2], bands: &[Band; 2]) -> Result<()> {
    let ends = [s.edge(e).start, s.edge(e).end];
    for (f, band) in faces.into_iter().zip(bands) {
        for &lp in &s.face(f).loops {
            let coedges = &s.lp(lp).coedges;
            for &c in coedges {
                let id = s.coedge(c).edge;
                let x = s.edge(id);
                let seam = coedges.iter().filter(|&&o| s.coedge(o).edge == id).count() > 1;
                if id == e || seam || ends.contains(&x.start) || ends.contains(&x.end) {
                    continue;
                }
                let Some(curve) = &x.curve else {
                    continue;
                };
                let (lo, hi) = band_range(x, curve, band)?;
                if hi > tol::LINEAR && lo < band.len() - tol::LINEAR {
                    return Err(Error::InvalidInput(
                        "a section blend's setback runs past its face".into(),
                    ));
                }
            }
        }
    }
    Ok(())
}
