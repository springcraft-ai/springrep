//! Which cuts of a held cap disappear over a turn.

use super::*;
use crate::sweep::{Motion, solid::grazing::FIT};

impl Net<'_> {
    // Outside a sector narrower than the turn, require the original
    // boundary to be the uncut support. Every orbit then visits material
    // there. Inside the sector the cut faces must stay within the support,
    // or they could sweep additional boundary.
    pub(super) fn covered_cap(
        body: &Brep,
        carve: &Carve,
        faces: &[FaceRec],
    ) -> Option<(FaceId, usize)> {
        let Motion::Turn {
            origin,
            axis,
            from,
            to,
        } = *carve.motion
        else {
            return None;
        };
        if faces.len() < 2 || body.shell_ids().count() != 1 {
            return None;
        }
        let mut curved = faces
            .iter()
            .filter(|f| !matches!(f.surface, Surface::Plane(_)));
        let f = curved.next()?;
        if !f.held || f.out < 0. || curved.next().is_some() {
            return None;
        }
        let k = axis.unit()?;
        let (o, z, major, r) = match &f.surface {
            Surface::Sphere(s) => (s.frame.origin, k, 0., s.radius),
            Surface::Torus(t) if t.major > t.minor => (t.frame.origin, t.frame.z, t.major, t.minor),
            _ => return None,
        };
        // Bound the displacement of the entire support as in keeps_trims.
        let chord = (k - z).norm().min((k + z).norm());
        if chord > tol::ANGULAR || 2. * ((o - origin).cross(k).norm() + chord * (major + r)) > FIT {
            return None;
        }
        // Keep a complete chart. A cut running through a seam needs
        // new seam edges and cannot be removed as a separate loop.
        let seam = |e| {
            body.edge_uses(e)
                .iter()
                .all(|&c| body.coedge_face(c) == f.id)
        };
        let mut chart = None;
        for (i, &lp) in body.face(f.id).loops.iter().enumerate() {
            let edges = &body.lp(lp).coedges;
            let count = edges.iter().filter(|&&c| seam(body.coedge(c).edge)).count();
            if count == 0 {
                continue;
            }
            if count != edges.len() || chart.is_some() {
                return None;
            }
            chart = Some(i);
        }
        let chart = chart?;
        let project = |v: Vec3| v - z * v.dot(z);
        // The mean direction only proposes the bisector. Check both
        // bounding planes against the full extent of every finite edge.
        let mut center = Vec3::ZERO;
        for e in body.edge_ids().filter(|&e| !seam(e)) {
            let edge = body.edge(e);
            for v in [edge.start, edge.end] {
                center += project(body.vertex(v).point - o).unit()?;
            }
        }
        let y = z.cross(center).unit()?;
        let x = y.cross(z).unit()?;
        let (sn, cs) = (0.5 * (to - from).abs().min(std::f64::consts::PI)).sin_cos();
        let normals = [x * sn - y * cs, x * sn + y * cs, x];
        for e in body.edge_ids().filter(|&e| !seam(e)) {
            let edge = body.edge(e);
            let (a, b) = edge.range;
            let c = edge.curve.as_ref()?;
            let margin = body.edge_tolerance(e).max(tol::LINEAR) + tol::LINEAR;
            let clear = |p: Point3| {
                normals[0].dot(p - o) > margin
                    && normals[1].dot(p - o) > margin
                    && x.dot(p - o) > major + margin
            };
            let inside = if let Some(s) = c.spline() {
                s.control_points().iter().copied().all(clear)
            } else {
                matches!(c, Curve::Line(_) | Curve::Circle(_) | Curve::Ellipse(_))
                    && [a, b]
                        .into_iter()
                        .chain(normals.into_iter().flat_map(|n| c.extremes(n, a, b)))
                        .all(|t| clear(c.eval(t)))
            };
            if !inside {
                return None;
            }
            // Beyond the plane x·(p-o) = major the distance to the core
            // circle is convex: the radial excess is nonnegative and
            // convex, and height is affine. A planar patch lies in its
            // boundary's convex hull. Its edges on the cap are on the
            // support; on straight joins it suffices to check both ends.
            if !body
                .edge_uses(e)
                .iter()
                .any(|&c| body.coedge_face(c) == f.id)
            {
                if !matches!(c, Curve::Line(_)) {
                    return None;
                }
                for v in [edge.start, edge.end] {
                    let p = body.vertex(v).point - o;
                    if (project(p).norm() - major).hypot(p.dot(z)) > r + FIT {
                        return None;
                    }
                }
            }
        }
        // The complement of the sector on this support is connected.
        // No trim crosses it, so one finite point settles membership.
        let p = o - x * (major + r);
        carve
            .parts
            .within(f.id, f.surface.project(p))
            .then_some((f.id, chart))
    }
}
