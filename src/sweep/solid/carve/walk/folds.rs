//! Finite ownership where a pair of grazing rulings doubles back in a plane.

use super::*;
use crate::sweep::{Motion, solid::grazing::FIT};
use std::f64::consts::PI;

pub(super) struct Fold {
    origin: Point3,
    axis: Vec3,
    foot: Point3,
    long: Vec3,
    short: f64,
    radius: f64,
    travel: f64,
    end: f64,
    rim: usize,
}

fn unresolved() -> Error {
    unsupported("unresolved return across a folded ruling")
}

impl Fold {
    // Both borders are straight in their source charts: a ruling
    // at fixed time or a fixed rim point through time. Keep the
    // original sampling density on the shortened interval.
    fn trim(net: &Net<'_>, cv: &mut WallCurve, i: usize, tip: usize, q: Vec2) -> Result<()> {
        let mut ends = [
            cv.nodes[0].q[0],
            cv.nodes.last().ok_or_else(unresolved)?.q[0],
        ];
        ends[i] = q;
        let count = cv.nodes.len() - 1;
        if count == 0 {
            return Err(unresolved());
        }
        for (j, node) in cv.nodes.iter_mut().enumerate() {
            *node = net
                .node(cv.sys, [ends[0].lerp(ends[1], j as f64 / count as f64); 2])
                .ok_or_else(unresolved)?;
        }
        if cv.nodes[i * count].p.dist(net.corners[tip].p) > FIT {
            return Err(unresolved());
        }
        cv.ends[i] = tip;
        Ok(())
    }

    fn plane(&self, net: &mut Net<'_>, g: usize, circ: usize, s: usize) -> Result<(usize, f64)> {
        let mut sh = net.sheets[s].clone();
        let sign = (sh.generator(sh.lo).ok_or_else(unresolved)?.1 - self.foot)
            .dot(self.axis)
            .signum();
        let point = self.foot + self.axis * (sign * self.radius);
        let v = net.inverse(circ, 0., point, None).ok_or_else(unresolved)?.y;
        let radial = self.radial();
        let frame = Frame::new(point, self.axis, radial)?;
        sh.map = SheetMap::Cap {
            surface: Surface::Plane(crate::geom::Plane { frame }),
            out: sign,
            tau: 0.,
        };
        let extent = 2. * radial.norm() + sh.hi.y - sh.lo.y;
        sh.lo = Vec2::new(-extent, -extent);
        sh.hi = Vec2::new(extent, extent);
        let owner = net.sheets.len();
        Arc::make_mut(&mut net.sheets).push(sh);
        net.at.of.push(Feature::Face(g));
        net.charts.push(None);

        let dt = 2. * self.short.atan2(radial.norm()) / self.travel;
        let tau = self.end + (1. - 2. * self.end) * dt;
        let z = point + self.long * self.short;
        let y = point - self.long * self.short;
        let p = net.carve.pose(self.end).point(z);
        if p.dist(net.carve.pose(tau).point(y)) > FIT {
            return Err(unresolved());
        }
        let tip = net.corner(
            p,
            vec![
                Contact {
                    tau: self.end,
                    y: z,
                },
                Contact { tau, y },
            ],
            &mut vec![],
        );
        let mut fold = [None; 2];
        let mut angle = None;
        let mut clipped = false;
        for mut cv in std::mem::take(&mut net.curves) {
            if let Some(side) = cv.beside.iter().position(|&a| a == s) {
                let a = cv.nodes[0].q[0];
                let b = cv.nodes.last().ok_or_else(unresolved)?.q[0];
                cv.beside[side] = owner;
                if let Sys::On(r, Con::Tau(t)) = cv.sys
                    && r == s
                {
                    // The short arm contributes only at the returning
                    // end. There the long arm starts at its reflection.
                    let u = net.inverse(s, t, point, None).ok_or_else(unresolved)?.y;
                    let short = (net.sheets[s]
                        .generator(a.lerp(b, 0.5))
                        .ok_or_else(unresolved)?
                        .1
                        - point)
                        .dot(self.long)
                        < 0.;
                    if short && t != self.end {
                        continue;
                    }
                    let i = usize::from((b.y - u).abs() < (a.y - u).abs());
                    if net.corners[cv.ends[i]]
                        .p
                        .dist(net.carve.pose(t).point(point))
                        > SAME
                    {
                        return Err(unresolved());
                    }
                    if short || t != self.end {
                        if fold[t as usize].replace(cv.ends[i]).is_some() {
                            return Err(unresolved());
                        }
                    } else {
                        if clipped {
                            return Err(unresolved());
                        }
                        let q = net.inverse(s, t, z, None).ok_or_else(unresolved)?;
                        Self::trim(net, &mut cv, i, tip, q)?;
                        clipped = true;
                    }
                } else if cv.beside.contains(&self.rim) {
                    let i = usize::from((b.x - self.end).abs() > (a.x - self.end).abs());
                    let v = [a, b][i].y;
                    if angle.replace(v).is_some() {
                        return Err(unresolved());
                    }
                    Self::trim(net, &mut cv, i, tip, Vec2::new(tau, v))?;
                }
            }
            net.curves.push(cv);
        }
        if !clipped {
            return Err(unresolved());
        }
        let sys = Sys::On(circ, Con::Par(v));
        let count = (radial.norm() * self.travel / net.side).ceil().max(2.) as usize;
        if count > STEPS {
            return Err(unresolved());
        }
        let ends = [
            fold[0].ok_or_else(unresolved)?,
            fold[1].ok_or_else(unresolved)?,
        ];
        let mut nodes = Vec::with_capacity(count + 1);
        for j in 0..=count {
            net.run.poll()?;
            let q = Vec2::new(j as f64 / count as f64, v);
            nodes.push(net.node(sys, [q; 2]).ok_or_else(unresolved)?);
        }
        net.curves.push(WallCurve {
            sys,
            nodes,
            ends,
            beside: vec![circ, owner],
            eased: [None; 2],
        });
        Ok((tip, angle.ok_or_else(unresolved)?))
    }

    fn radial(&self) -> Vec3 {
        let d = self.foot - self.origin;
        d - self.axis * d.dot(self.axis)
    }

    // Reflect the short rim in the plane of the stationary circle.
    // The two points have the same height and radius. Their angle
    // gives the earlier (or later) time on the moving rim. Use the
    // continuous angular lift on both sheets, even across a seam.
    fn reflected(&self, net: &Net<'_>, cap: usize, tips: [(usize, f64); 2]) -> Result<WallCurve> {
        let sys = Sys::Cross(cap, self.rim);
        let curve = &net.edges[net.edge_of(self.rim).ok_or_else(unresolved)?].curve;
        let radial = self.radial().unit().ok_or_else(unresolved)?;
        let base = tips[0].1;
        let span = PI * curve.d1(base).1.dot(radial).signum();
        let count = (self.radius * PI / net.side).ceil().max(2.) as usize;
        if count > STEPS {
            return Err(unresolved());
        }
        let mut nodes = Vec::with_capacity(count + 1);
        let mut prev = None;
        for j in 0..=count {
            net.run.poll()?;
            let v = base + span * (j as f64 / count as f64);
            let y = curve.eval(v);
            let q = (y - self.origin).dot(radial);
            let t = self.end + (1. - 2. * self.end) * 2. * self.short.atan2(q) / self.travel;
            let z = y + self.long * (2. * self.short);
            let u = net.inverse(cap, self.end, z, prev).ok_or_else(unresolved)?;
            let w = Vec2::new(t, v);
            let node = net.node(sys, [u, w]).ok_or_else(unresolved)?;
            if !(0.0..=1.0).contains(&t)
                || !net.on_face(net.face_of(cap).ok_or_else(unresolved)?, z)
                || net.sheets[self.rim]
                    .point(w)
                    .is_none_or(|p| p.dist(node.p) > FIT)
            {
                return Err(unresolved());
            }
            prev = Some(u);
            nodes.push(node);
        }
        let ends = tips.map(|t| t.0);
        for (i, j) in ends.into_iter().zip([0, count]) {
            if net.corners[i].p.dist(nodes[j].p) > FIT {
                return Err(unresolved());
            }
        }
        Ok(WallCurve {
            sys,
            nodes,
            ends,
            beside: vec![cap, self.rim],
            eased: [None; 2],
        })
    }
}

impl Net<'_> {
    // The plane of an extremal ruling touches the cylinder at
    // either end along precisely that ruling. Its time cut already
    // owns the line; the two tangent surfaces give no second curve.
    pub(super) fn folded_contact(&self, sys: Sys) -> bool {
        match sys {
            // The circle and ruling meet at a fixed material point.
            // Fold::plane adds its full orbit once, with the two time
            // cuts as endpoints. The bend vanishes all along it.
            Sys::On(s, Con::Part(f, ruling)) => {
                self.face_of(s) == Some(f)
                    && self.factor(s) == Some(!ruling)
                    && self.ruling_fold(f).is_some()
            }
            Sys::On(s, Con::Tau(t)) if t == 0. || t == 1. => self.covered_fold_cut(s, t),
            Sys::Cross(a, b) => [(a, b), (b, a)].into_iter().any(|(s, t)| {
                matches!(self.sheets[s].map, SheetMap::Cap { .. })
                    && self.factor(t) == Some(true)
                    && self.face_of(s).is_some_and(|g| {
                        self.face_of(t) == Some(g) && self.ruling_fold(g).is_some()
                    })
            }),
            _ => false,
        }
    }

    // At the opposite time limit the near half of the short rim
    // enters material immediately. The far half re-enters at the
    // reflected point before the turn ends, by the gap bound below.
    fn covered_fold_cut(&self, s: usize, t: f64) -> bool {
        self.edge_of(s).is_some_and(|e| {
            self.edges[e].faces.iter().any(|&g| {
                self.ruling_fold(g)
                    .is_some_and(|fold| fold.rim == s && t != fold.end)
            })
        })
    }

    pub(super) fn folded_planes(&mut self) -> Result<()> {
        let Some((g, fold)) =
            (0..self.faces.len()).find_map(|g| self.ruling_fold(g).map(|f| (g, f)))
        else {
            return Ok(());
        };
        let circ = self
            .grazes(g)
            .find(|&s| self.factor(s) == Some(false))
            .ok_or_else(unresolved)?;
        let cap = self.cap_sheet(g, fold.end).ok_or_else(unresolved)?;
        let rulings: Vec<_> = self
            .grazes(g)
            .filter(|&s| self.factor(s) == Some(true))
            .collect();
        let [a, b] = rulings[..] else {
            return Err(unresolved());
        };
        let tips = [fold.plane(self, g, circ, a)?, fold.plane(self, g, circ, b)?];
        self.curves.push(fold.reflected(self, cap, tips)?);
        Ok(())
    }

    // At a fixed height along the turn axis the barrel cuts out a
    // rectangle. Write b for the radial distance to its centre line,
    // w for its half width and l for the length of its shorter arm.
    // Beyond q = b+w a circle visits both arms up to hypot(q,l).
    // The gap between visits grows to 2 atan(l/q), largest at w=0.
    // Require overlap even there, without wrapping around the axis.
    pub(super) fn ruling_fold(&self, g: usize) -> Option<Fold> {
        let Motion::Turn {
            origin,
            axis,
            from,
            to,
        } = *self.carve.motion
        else {
            return None;
        };
        let travel = (to - from).abs();
        let face = &self.faces[g];
        let Surface::Cylinder(c) = &face.surface else {
            return None;
        };
        let [a, b] = face.edges[..] else { return None };
        if self.faces.len() != 3 || face.out <= 0. || travel >= PI {
            return None;
        }
        let k = axis.unit()?;
        let n = c.frame.z;
        let slope = k.dot(n).abs();
        if slope > ROUNDED {
            return None;
        }
        let disc = |e: usize| {
            let edge = &self.edges[e];
            let Curve::Circle(r) = &edge.curve else {
                return None;
            };
            let cap = self.other(e, g);
            let center = r.frame.origin;
            let h = (center - origin).dot(n);
            let tilt = r.frame.z.cross(n).norm();
            (edge.closed
                && edge.convex
                && self.faces[cap].edges.as_slice() == [e]
                && matches!(self.faces[cap].surface, Surface::Plane(_))
                && r.radius == c.radius
                && tilt <= ROUNDED
                && (center - c.frame.origin).cross(n).norm() + tilt * r.radius <= FIT
                && h * self.normal(cap, center).dot(n) > SAME)
                .then_some((h, e, center))
        };
        let (mut a, mut b) = (disc(a)?, disc(b)?);
        if a.0.abs() > b.0.abs() {
            std::mem::swap(&mut a, &mut b)
        }
        let l = a.0.abs();
        let foot = a.2 - n * a.0;
        let arm = foot - origin - k * k.dot(foot - origin);
        let d = arm.norm();
        if a.0 * b.0 >= 0.
            || b.0.abs() - l <= SAME
            || d - c.radius <= SAME
            || (travel - 2. * l.atan2(d)) * d <= SAME
            || (arm.dot(n).abs() + slope * (b.0.abs() + c.radius)) * 2. > FIT
        {
            return None;
        }
        let long = n * b.0.signum();
        let end = if k.cross(long).dot(arm) * (to - from) > 0. {
            1.
        } else {
            0.
        };
        Some(Fold {
            origin,
            axis: k,
            foot,
            long,
            short: l,
            radius: c.radius,
            travel,
            end,
            rim: self.edge_sheet(a.1)?,
        })
    }
}
