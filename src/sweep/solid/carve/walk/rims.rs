//! Ownership of opposite circular rims under a transverse turn.

use super::*;
use crate::sweep::{Motion, solid::grazing::FIT};

struct End {
    cap: usize,
    sheet: usize,
    center: Point3,
    arm: f64,
}

impl Net<'_> {
    // Require two complete end discs. A hole or a cut in the side
    // can expose a part of the shorter arm through the longer one.
    fn opposite_rims(&self, g: usize) -> Option<[End; 2]> {
        let Motion::Turn { origin, axis, .. } = *self.carve.motion else {
            return None;
        };
        let Surface::Cylinder(c) = &self.faces[g].surface else {
            return None;
        };
        let [a, b] = self.faces[g].edges[..] else {
            return None;
        };
        let k = axis.unit()?;
        let n = c.frame.z;
        if k.dot(n).abs() > ROUNDED {
            return None;
        }
        let rim = |e: usize| {
            let edge = &self.edges[e];
            let Curve::Circle(r) = &edge.curve else {
                return None;
            };
            let sheet = self.edge_sheet(e)?;
            let (cap, wall) = self.zone_border(sheet)?;
            let center = r.frame.origin;
            let radial = center - origin - k * k.dot(center - origin);
            let arm = radial.dot(n);
            (wall == g
                && edge.closed
                && self.faces[cap].edges.as_slice() == [e]
                && r.radius == c.radius
                && arm * self.normal(cap, center).dot(n) > tol::LINEAR
                && (center - c.frame.origin).cross(n).norm() <= FIT
                && (radial - n * arm).norm() + c.radius * k.dot(n).abs() <= FIT)
                .then_some(End {
                    cap,
                    sheet,
                    center,
                    arm,
                })
        };
        let (a, b) = (rim(a)?, rim(b)?);
        (a.arm * b.arm < 0.).then_some([a, b])
    }

    // A half turn exchanges the two end planes. The displacement
    // of a disc is bounded by that of its centre plus the chord
    // of its normal times its radius. The side interpolates the rims.
    pub(super) fn returning_rims(&self) -> Option<Vec<usize>> {
        let Motion::Turn { from, to, .. } = *self.carve.motion else {
            return None;
        };
        if (to - from).abs() != std::f64::consts::PI || self.edges.is_empty() {
            return None;
        }
        let mut map = vec![usize::MAX; self.faces.len()];
        for (g, face) in self.faces.iter().enumerate() {
            let Surface::Cylinder(c) = &face.surface else {
                continue;
            };
            let [a, b] = self.opposite_rims(g)?;
            let (u, v) = (a.center, b.center);
            let (start, end) = (self.carve.pose(0.), self.carve.pose(1.));
            let chord = start.vector(c.frame.z).dist(-end.vector(c.frame.z));
            if start
                .point(u)
                .dist(end.point(v))
                .max(start.point(v).dist(end.point(u)))
                + c.radius * chord
                > FIT
            {
                return None;
            }
            map[a.cap] = b.cap;
            map[b.cap] = a.cap;
            map[g] = g;
        }
        map.iter().all(|&s| s != usize::MAX).then_some(map)
    }

    // At each height along the axis, a complete turn of either
    // arm fills a disk. Its squared radius is arm² + r² − height².
    // Only the longer arm owns the outer sphere and the radial
    // seams on the two end disks. Break ties by source order.
    pub(super) fn overlapping_rims(&mut self) {
        if !self.full_cycle() {
            return;
        }
        for g in 0..self.faces.len() {
            let Some([a, b]) = self.opposite_rims(g) else {
                continue;
            };
            let inner = if a.arm.abs() < b.arm.abs() { a } else { b };
            let mut kept = Vec::new();
            for cv in std::mem::take(&mut self.curves) {
                if cv.beside.contains(&inner.sheet) {
                    continue;
                }
                // On a ruling at fixed time the axial coordinate is
                // affine. Its extrema are at the two trim endpoints.
                if let Sys::On(s, Con::Tau(0.)) = cv.sys
                    && cv.beside == [s, s]
                    && self.face_of(s) == Some(g)
                    && self.factor(s) == Some(true)
                    && let Surface::Cylinder(c) = &self.faces[g].surface
                    && let Motion::Turn { origin, axis, .. } = *self.carve.motion
                    && let Some(k) = axis.unit()
                    && cv.ends.iter().all(|&i| {
                        let d = self.carve.pose(0.).inverse().point(self.corners[i].p) - origin;
                        (d - k * d.dot(k)).dot(c.frame.z) * inner.arm.signum() >= -FIT
                    })
                {
                    continue;
                }
                kept.push(cv);
            }
            self.curves = kept;
        }
    }
}
