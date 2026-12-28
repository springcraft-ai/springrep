//! Separation of a trimmed polynomial patch from a ring torus.

use super::domain::{Domain, UvMap};
use crate::{
    Result,
    ctx::Ctx,
    geom::{Bezier, Surface, bezier_runs},
    math::Vec2,
};

// A de Boor step takes two differences and a division for the
// ratio, used in both coefficients, then a sum of two products.
// Allow eight epsilons of the largest coordinate per convex
// combination, doubled for accumulation.
fn rounding(scale: f64, steps: usize) -> f64 {
    let e = 16. * f64::EPSILON * (steps + 1) as f64;
    if e < 1. {
        e * scale.max(1.)
    } else {
        f64::INFINITY
    }
}

/// A trim span and a box holding it. Outside the box the span has
/// the winding of its chord: the straight homotopy stays in the box.
struct Span {
    lo: Vec2,
    hi: Vec2,
    start: f64,
    end: f64,
}

fn outline(a: &Domain) -> Option<Vec<Span>> {
    let mut chain = Vec::new();
    let count = a.trims().count() as f64;
    for l in &a.loops {
        let last = l.last()?;
        let mut prev = last.uv1;
        let mut from = prev;
        let mut add = |q: Vec2, lo: Vec2, hi: Vec2, pad: Vec2| {
            chain.push(Span {
                lo: lo.min(prev).min(q) - pad,
                hi: hi.max(prev).max(q) + pad,
                start: prev.y,
                end: q.y,
            });
            prev = q;
        };
        for tr in l {
            let UvMap::Spline(uv) = &tr.map else {
                return None;
            };
            let (x, y) = uv.domain();
            if (tr.t0.min(tr.t1), tr.t0.max(tr.t1)) != (x, y) || uv.is_periodic() {
                return None;
            }
            let mut k = uv.knots().to_vec();
            if k[0] != x || k.last() != Some(&y) {
                return None;
            }
            k.dedup();
            let pts: Vec<_> = uv
                .control_points()
                .iter()
                .map(|p| [p.x, p.y, 0., 1.])
                .collect();
            let (mut spans, steps) = bezier_runs(uv.degree(), uv.knots(), &pts, &k)?;
            let scale = uv
                .control_points()
                .iter()
                .map(|p| p.max_abs())
                .fold(0., f64::max);
            let e = rounding(scale, steps);
            let pad = Vec2::new(e, e);
            if tr.t0 > tr.t1 {
                spans.reverse();
            }
            // Domain winding sums the angles of the trims without
            // connecting their ends. A straight join of length L at
            // distance D turns by at most L/D radians. Keep each join
            // at least count*L away, so together they turn by at most
            // one radian, less than the half turn needed to round away
            // from the closed winding.
            let gap = tr.uv0 - from;
            let extra = count * (gap.x.abs() + gap.y.abs());
            add(tr.uv0, tr.uv0, tr.uv0, pad + Vec2::new(extra, extra));
            from = tr.uv1;
            let mut start = tr.uv0;
            for mut span in spans {
                if tr.t0 > tr.t1 {
                    span.reverse();
                }
                let p = Vec2::new(span[0][0], span[0][1]);
                if p != start {
                    return None;
                }
                let (mut lo, mut hi, mut end) = (p, p, p);
                for c in span {
                    end = Vec2::new(c[0], c[1]);
                    lo = lo.min(end);
                    hi = hi.max(end);
                }
                add(end, lo, hi, pad);
                start = end;
            }
            if start != tr.uv1 {
                return None;
            }
        }
    }
    (!chain.is_empty()).then_some(chain)
}

fn outside(chain: &[Span], q: &Bezier, error: f64) -> bool {
    let pad = Vec2::new(error, error);
    let (a, b) = (q.lo - pad, q.hi + pad);
    let mut w = 0i64;
    for s in chain {
        if s.hi.y < a.y || s.lo.y > b.y || s.hi.x < a.x {
            continue;
        }
        if s.lo.x <= b.x {
            return false;
        }
        // Only spans wholly to the right can cross the ray from a.
        w += i64::from(s.start <= a.y) - i64::from(s.end <= a.y);
    }
    w == 0
}

pub(super) fn apart(ctx: &Ctx, a: &Domain, b: &Domain) -> Result<bool> {
    let (face, n, t) = match (&a.surface, &b.surface) {
        (Surface::Nurbs(n), Surface::Torus(t)) => (a, n, t),
        (Surface::Torus(t), Surface::Nurbs(n)) => (b, n, t),
        _ => return Ok(false),
    };
    if n.weights().is_some()
        || n.u_period().is_some()
        || n.v_period().is_some()
        || t.major <= t.minor
    {
        return Ok(false);
    }
    ctx.poll()?;
    let Some(chain) = outline(face) else {
        return Ok(false);
    };
    let f = t.frame;
    let axes = [f.x, f.y, f.z];
    // For frame matrix F the largest absolute row sum bounds the
    // norm of F'F-I. F' stretches distances by at most 1+defect
    // and maps the torus within defect*(R+r) of the local ring.
    let mut defect = 0.0f64;
    for (i, x) in axes.iter().enumerate() {
        let mut row = 0.;
        for (j, y) in axes.iter().enumerate() {
            row += (x.dot(*y) - f64::from(i == j)).abs();
        }
        defect = defect.max(row);
    }
    defect += rounding(1., 3);
    if defect >= 1. {
        return Ok(false);
    }
    let (du, dv) = n.degrees();
    let ((u0, u1), (v0, v1)) = n.domain();
    let uv_scale = u0.abs().max(u1.abs()).max(v0.abs()).max(v1.abs());
    let scale = n
        .control_points()
        .iter()
        .map(|p| p.max_abs())
        .fold(f.origin.max_abs(), f64::max)
        + t.major
        + t.minor;
    let pad = (1. + defect) * (a.widest() + b.widest()) + defect * (t.major + t.minor);
    let patches = n.beziers();
    // Bound subdivision work by the two parameter precisions.
    // Exhaustion leaves the original trace error in place.
    let bits = f64::MANTISSA_DIGITS as usize;
    let mut budget = patches.len().saturating_add(bits * bits);
    for tile in patches {
        ctx.poll()?;
        let mut queue = vec![(tile.clone(), 0usize)];
        while let Some((patch, d)) = queue.pop() {
            let bb = patch.bbox();
            let p = f.to_local((bb.min + bb.max) * 0.5);
            let rho = (p.x * p.x + p.y * p.y).sqrt();
            let distance = ((rho - t.major).powi(2) + p.z * p.z).sqrt();
            // Distance to the spine circle is 1-Lipschitz. Include
            // extraction, each bisection and both 3D norm evaluations.
            // Bound a vector error by the sum of its component bounds.
            let error = (1. + defect)
                * axes.len() as f64
                * rounding(scale, du + dv + d * du.max(dv) + axes.len() * 2);
            if (distance.is_finite()
                && distance > t.minor + pad + (1. + defect) * bb.diagonal() * 0.5 + error)
                || outside(&chain, &patch, rounding(uv_scale, d))
            {
                continue;
            }
            if budget == 0 || d >= f64::MANTISSA_DIGITS as usize {
                return Ok(false);
            }
            budget -= 1;
            ctx.poll()?;
            queue.extend(patch.halves(d % 2 == 0).map(|q| (q, d + 1)));
        }
    }
    Ok(true)
}

#[test]
fn a_hole_can_exclude_a_whole_tube_but_must_clear_its_rim() {
    use super::domain::Trim;
    use crate::{
        geom::{BSpline, NurbsSurface, Torus},
        math::{Frame, Vec3},
        tol,
    };
    use std::rc::Rc;
    // x=2u+1, y=0, z=2v-1. In the square the tube cuts a disc
    // centred at (1/2,1/2), radius 1/8 in both parameters.
    let k = vec![0., 0., 1., 1.];
    let pts = [1., 3.]
        .into_iter()
        .flat_map(|x| [-1., 1.].map(|z| Vec3::new(x, 0., z)))
        .collect();
    let n = Surface::Nurbs(Box::new(
        NurbsSurface::new((1, 1), (k.clone(), k.clone()), (2, 2), pts, None).unwrap(),
    ));
    let ring = Domain::new(
        Surface::Torus(Torus {
            frame: Frame::WORLD,
            major: 2.,
            minor: 0.25,
        }),
        false,
        vec![],
    );
    let square = |r: f64, rev: bool| {
        let (x, y) = (0.5 - r, 0.5 + r);
        let mut corners = [
            Vec2::new(x, x),
            Vec2::new(y, x),
            Vec2::new(y, y),
            Vec2::new(x, y),
        ];
        if rev {
            corners.reverse()
        }
        (0..4)
            .map(|i| {
                let j = (i + 1) % 4;
                let (a, b) = (corners[i], corners[j]);
                let pts = [a, b].map(|p| Vec3::new(p.x, p.y, 0.)).to_vec();
                let uv = BSpline::new(1, k.clone(), pts).unwrap();
                Trim {
                    piece: i,
                    forward: true,
                    curve: None,
                    pole: Vec3::ZERO,
                    t0: 0.,
                    t1: 1.,
                    map: UvMap::Spline(Rc::new(uv)),
                    uv0: a,
                    uv1: b,
                    v0: i,
                    v1: j,
                }
            })
            .collect::<Vec<_>>()
    };
    for (r, rev, clear) in [
        (0.25, true, true),
        (0.25, false, false),
        (0.125, true, false),
        (0.125 + tol::LINEAR / 2., true, false),
    ] {
        let dom = Domain::new(n.clone(), false, vec![square(0.5, false), square(r, rev)]);
        assert_eq!(apart(&Ctx::NONE, &dom, &ring).unwrap(), clear);
        assert_eq!(apart(&Ctx::NONE, &ring, &dom).unwrap(), clear);
    }

    // Short runs starting at the corners do not wind around the
    // centre. Joining their ends would manufacture a hole there.
    let mut broken = square(0.25, true);
    for tr in &mut broken {
        tr.uv1 = tr.uv0 + (tr.uv1 - tr.uv0) * 0.25;
        let pts = [tr.uv0, tr.uv1].map(|p| Vec3::new(p.x, p.y, 0.));
        tr.map = UvMap::Spline(Rc::new(BSpline::new(1, k.clone(), pts.to_vec()).unwrap()));
    }
    let dom = Domain::new(n.clone(), false, vec![square(0.5, false), broken]);
    assert_eq!(dom.winding(Vec2::new(0.5, 0.5)), 1);
    assert!(!apart(&Ctx::NONE, &dom, &ring).unwrap());

    // The right side of the hole bows in to x=5/8 at its middle,
    // tangent to the disc. Its chord alone would clear the disc.
    let mut hole = square(0.25, true);
    let side = &mut hole[1];
    let points = [side.uv1, Vec2::new(0.5, 0.5), side.uv0].map(|p| Vec3::new(p.x, p.y, 0.));
    let bow = BSpline::new(2, vec![0., 0., 0., 1., 1., 1.], points.to_vec()).unwrap();
    side.map = UvMap::Spline(Rc::new(bow));
    (side.t0, side.t1) = (1., 0.);
    let dom = Domain::new(n, false, vec![square(0.5, false), hole]);
    assert!(!apart(&Ctx::NONE, &dom, &ring).unwrap());
}
