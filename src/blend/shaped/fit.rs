//! Whether a section blend's setbacks keep to its faces: the part of each face the blend takes,
//! from the edge to the contact, must hold no other edge of that face, or the setback runs past
//! the face and what is left is not the blend asked for.

use crate::{
    error::{Error, Result},
    geom::Curve,
    math::{Point3, Vec3},
    tol,
    topo::{Brep, Edge, EdgeId, FaceId},
};

/// Where a face's part of a section blend lies on it: the points `q` of the face with `λ(q)`
/// strictly between nought, at the edge, and `len`, at the contact. Any measure along the face
/// that rises steadily from the edge serves.
#[derive(Clone, Copy, Debug)]
pub(super) enum Band {
    /// `λ(q) = (q − o)·dir`: along a plane from a straight edge.
    Linear { o: Point3, dir: Vec3, len: f64 },
}

impl Band {
    fn len(&self) -> f64 {
        match *self {
            Band::Linear { len, .. } => len,
        }
    }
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
    match *band {
        Band::Linear { o, dir, .. } => {
            let mut ts = vec![t0, t1];
            ts.extend(curve.extremes(dir, t0, t1));
            Ok(span(ts.iter().map(|&t| (curve.eval(t) - o).dot(dir))))
        }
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
