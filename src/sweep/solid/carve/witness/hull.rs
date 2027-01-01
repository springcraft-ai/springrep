//! Independent support checks for straight slides of convex polyhedra.

use crate::{
    ctx::Ctx,
    geom::{Curve, Surface},
    math::Vec3,
    numeric::iv::Iv3,
    sweep::{Motion, solid::grazing::FIT},
    topo::Brep,
};

// Use the background step only when a single straight edge would
// exhaust the trace budget even at full steps. A coarser trace must
// pass the support check below before its result can be accepted.
pub(in super::super) struct Slide {
    pub step: f64,
    corners: Vec<Iv3>,
}

impl Slide {
    pub(in super::super) fn new(
        run: &Ctx,
        body: &Brep,
        motion: &Motion,
        side: f64,
    ) -> Option<Self> {
        let Motion::Slide(d) = *motion else {
            return None;
        };
        if !body
            .edge_ids()
            .all(|e| matches!(body.edge(e).curve, Some(Curve::Line(_))))
        {
            return None;
        }
        let mut spans: Vec<_> = super::super::tracks::spans(body).map(|(_, s)| s).collect();
        if !spans
            .iter()
            .any(|&s| s > side * super::super::walk::STEPS as f64)
        {
            return None;
        }
        spans.sort_unstable_by(f64::total_cmp);
        let step = spans[(spans.len() - 1) / 2] / (2. * 3f64.sqrt());
        if step <= side {
            return None;
        }
        supports(run, body)?;
        Some(Self::endpoints(body, d, step))
    }

    fn endpoints(body: &Brep, d: Vec3, step: f64) -> Self {
        let corners = body
            .vertex_ids()
            .flat_map(|v| {
                let p = Iv3::point(body.vertex(v).point);
                [p, p.add(Iv3::point(d))]
            })
            .collect();
        Self { step, corners }
    }
}

// Each face must support the entire shell. Require strict separation
// at every nonincident vertex, and a single convex polygon in each
// supporting plane. Straight edges extend these tests to their interiors.
fn supports(run: &Ctx, body: &Brep) -> Option<Vec<(Iv3, Iv3)>> {
    if body.solid_ids().count() != 1
        || body.shell_ids().count() != 1
        || !body
            .edge_ids()
            .all(|e| matches!(body.edge(e).curve, Some(Curve::Line(_))))
    {
        return None;
    }
    let vertex = |v| Iv3::point(body.vertex(v).point);
    let mut planes = vec![];
    for f in body.face_ids() {
        if run.is_canceled() {
            return None;
        }
        let face = body.face(f);
        let Surface::Plane(p) = &face.surface else {
            return None;
        };
        let [outer] = face.loops[..] else { return None };
        let n = Iv3::point(if face.reversed { -p.frame.z } else { p.frame.z });
        let o = Iv3::point(p.frame.origin);
        let ids: Vec<_> = body
            .lp(outer)
            .coedges
            .iter()
            .map(|&c| body.coedge_start(c))
            .collect();
        if ids.len() < 3 {
            return None;
        }
        for v in body.vertex_ids() {
            let gap = vertex(v).sub(o).dot(n);
            if ids.contains(&v) {
                if gap.mag() > FIT {
                    return None;
                }
            } else if gap.hi >= 0. {
                return None;
            }
        }
        for (&a, &b) in ids.iter().zip(ids.iter().cycle().skip(1)) {
            let inward = n.cross(vertex(b).sub(vertex(a)));
            if ids
                .iter()
                .any(|&v| v != a && v != b && vertex(v).sub(vertex(a)).dot(inward).lo <= 0.)
            {
                return None;
            }
        }
        // Use triangles through the actual vertices for the inside
        // test. A small error in a nominal supporting plane can move
        // its intersection with another plane far along a narrow wedge.
        let a = vertex(ids[0]);
        for pair in ids[1..].windows(2) {
            let normal = vertex(pair[0]).sub(a).cross(vertex(pair[1]).sub(a));
            if normal.dot(n).lo <= 0. {
                return None;
            }
            planes.push((a, normal));
        }
    }
    (planes.len() >= 4).then_some(planes)
}

// Sliding a convex body by d gives the convex hull of its vertices
// and their translates: interpolate the two end copies with weights
// 1-t and t. For both inclusions use actual vertices, independently
// of the sheets, contacts and times selected by the trace.
impl Slide {
    pub(in super::super) fn covers(&self, run: &Ctx, result: &Brep) -> bool {
        let Some(planes) = supports(run, result) else {
            return false;
        };
        let corners = &self.corners;
        let got: Vec<_> = result
            .vertex_ids()
            .map(|v| Iv3::point(result.vertex(v).point))
            .collect();
        got.iter()
            .all(|&p| !run.is_canceled() && corners.iter().any(|&q| q.sub(p).mag() <= FIT))
            && corners.iter().all(|&p| {
                !run.is_canceled()
                    && (got.iter().any(|&q| q.sub(p).mag() <= FIT)
                        || planes.iter().all(|&(o, n)| p.sub(o).dot(n).hi < 0.))
            })
    }
}
