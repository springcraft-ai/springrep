//! The two parallels of a ring moving in its own plane sweep the same
//! places more than once. Their wall can be read from horizontal sections.
//! At height h a torus of radii R and r covers distances R ± sqrt(r²-h²)
//! from its center. If two center positions are at least 2R apart, every
//! point is at distance at least R from one of them. By continuity it is
//! swept exactly when its nearest distance to the center path is at most
//! R + sqrt(r²-h²). Thus each section is the offset of that path, including
//! at the two flat sides h = ±r. For shorter paths remove the points that
//! stay in the hole throughout. Check the assembled wall against the
//! original ring's carve, including both of those sides.

use super::{
    Carve,
    build::{Report, Stock},
    walk::unsupported,
};
use crate::{
    Result,
    ctx::{Ctx, boolean, check},
    geom::{Surface, Torus},
    math::{Frame, Vec2},
    profile::{NamedSegment, Profile, Segment},
    sweep::{Motion, extrude, revolve, solid::moving},
    topo::Brep,
};
use std::f64::consts::{FRAC_PI_2, PI, TAU};

enum Part {
    Middle,
    End,
    Hole,
}

/// The stadium across the path, its positive half for an end cap,
/// or that half with the arc turned inwards for the hole.
fn section(big: f64, r: f64, part: Part) -> Profile {
    let half = !matches!(part, Part::Middle);
    let a = if half { 0.0 } else { -big };
    let line = |a, b, name| NamedSegment::new(Segment::Line { a, b }, name);
    let arc = |x, start, name| {
        NamedSegment::new(
            Segment::Arc {
                center: Vec2::new(x, 0.0),
                radius: r,
                start,
                sweep: if matches!(part, Part::Hole) { -PI } else { PI },
            },
            name,
        )
    };
    let p = Vec2::new;
    Profile::outline(vec![
        line(p(a, -r), p(big, -r), "top"),
        arc(big, -FRAC_PI_2, "outside"),
        line(p(big, r), p(a, r), "bottom"),
        if half {
            line(p(a, r), p(a, -r), "axis")
        } else {
            arc(a, FRAC_PI_2, "inside")
        },
    ])
}

pub(super) fn ring(
    run: &Ctx,
    body: &Brep,
    motion: &Motion,
    name: &str,
    side: f64,
    rep: &mut Report,
) -> Result<Option<Brep>> {
    if !matches!(motion, Motion::Slide(_) | Motion::Turn { .. }) {
        return Ok(None);
    }
    let mut rings = Vec::new();
    for f in body.face_ids() {
        let face = body.face(f);
        let Surface::Torus(t) = &face.surface else {
            return Ok(None);
        };
        if t.major <= t.minor || face.reversed {
            return Ok(None);
        }
        if !rings.contains(&t) {
            rings.push(t);
        }
    }
    let Some(&first) = rings.first() else {
        return Ok(None);
    };
    let Some(mut whole) = swept(run, first, motion, name)? else {
        return Ok(None);
    };
    if body.face_ids().nth(1).is_some() {
        // Sweeping distributes over union. Two outward toroidal patches
        // could also bound an intersection, so first check both inclusions
        // against the union of the complete rings.
        let parts = rings
            .iter()
            .map(|t| crate::primitive::torus(&t.frame, t.major, t.minor, name))
            .collect::<Result<Vec<_>>>()?;
        let joined = boolean::union_all(run, &parts.iter().collect::<Vec<_>>())?;
        for (a, b) in [(body, &joined), (&joined, body)] {
            if boolean::difference(run, a, b)?.solid_ids().next().is_some() {
                return Ok(None);
            }
        }
        for t in &rings[1..] {
            let Some(part) = swept(run, t, motion, name)? else {
                return Ok(None);
            };
            whole = boolean::union(run, &whole, &part)?;
        }
    }
    if !check::check(run, &whole)?.is_empty() {
        return Err(unsupported("a ring's planar sweep did not close"));
    }
    let carve =
        Carve::new(body, motion).ok_or_else(|| unsupported("a ring whose depth is not read"))?;
    let sheets = moving::ring_sheets(body, motion)?
        .ok_or_else(|| unsupported("a ring whose parallels are not read"))?;
    Stock {
        run,
        body,
        carve: &carve,
        sheets,
    }
    .hold(&whole, side, rep)?;
    Ok(Some(whole))
}

fn swept(run: &Ctx, t: &Torus, motion: &Motion, name: &str) -> Result<Option<Brep>> {
    let (big, r, z, c) = (t.major, t.minor, t.frame.z, t.frame.origin);
    let (start, end) = (motion.rate(0.0).0, motion.rate(1.0).0);
    let (a, b) = (start.point(c), end.point(c));
    let round = section(big, r, Part::Middle);
    run.poll()?;
    let (mut whole, first, last, axis, closed) = match *motion {
        Motion::Slide(d) if d.dot(z) == 0.0 => {
            let frame = Frame::new(a, d, d.cross(z))?;
            (
                extrude(&round, &frame, d.norm(), name)?,
                frame,
                frame.translated(d),
                z,
                false,
            )
        }
        Motion::Turn {
            origin,
            axis,
            from,
            to,
        } if axis.cross(z).norm() == 0.0 => {
            let angle = (to - from).abs();
            let axis = axis.unit_or_zero() * (to - from).signum();
            let center = origin + axis * (a - origin).dot(axis);
            let radius = a.dist(center);
            let closed = angle >= TAU;
            // The offset stays clear of the axis. Past a half turn the
            // end discs must also be disjoint across the remaining gap.
            if radius <= big + r || (!closed && angle > PI && a.dist(b) <= 2.0 * (big + r)) {
                return Ok(None);
            }
            let frame = |p| Frame::new(p, axis.cross(p - center), p - center);
            let first = frame(a)?;
            (
                revolve(&round, &first, center, axis, angle.min(TAU), name)?,
                first,
                frame(b)?,
                axis,
                closed,
            )
        }
        _ => return Ok(None),
    };
    if !closed {
        let half = section(big, r, Part::End);
        for (frame, angle) in [(first, -PI), (last, PI)] {
            let cap = revolve(&half, &frame, frame.origin, axis, angle, name)?;
            whole = boolean::union(run, &whole, &cap)?;
        }
        if a.dist(b) < 2.0 * big {
            // On a segment the farthest center is an endpoint. On an arc
            // of at most half a turn, points in both end holes lie on the
            // midpoint side of the diameter perpendicular to its radius:
            // the end discs have radius less than the path radius. Hence
            // their antipodal directions lie outside the arc, and again
            // the farthest center is an endpoint.
            let hole = section(big, r, Part::Hole);
            let at = |f: &Frame| revolve(&hole, f, f.origin, axis, TAU, name);
            let common = boolean::intersection(run, &at(&first)?, &at(&last)?)?;
            whole = boolean::difference(run, &whole, &common)?;
        }
    }
    Ok(Some(whole))
}
