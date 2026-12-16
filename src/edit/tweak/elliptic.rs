//! The two parallel curves of an elliptic extrusion at its end planes. At fixed
//! ellipse parameter the displacement is linear in height, so a ruled loft
//! between the curves has the prescribed draft throughout.
use super::{OFFSET_FIT, unsupported};
use crate::{
    Result,
    error::invalid,
    geom::{Curve, Ellipse, NurbsCurve, Surface, bernstein::binomial},
    loft::{Section, loft},
    math::{Point3, Vec3},
    profile::{NamedSegment, Profile, Segment},
    tol,
    topo::{Brep, FaceId},
};
use std::f64::consts::PI;

pub(super) fn draft(
    b: &Brep,
    wall: FaceId,
    e: &Ellipse,
    origin: Point3,
    k: Vec3,
    angle: f64,
) -> Result<Brep> {
    if !angle.is_finite() || angle.abs() >= PI / 2. {
        return invalid("a draft angle must be strictly between −π/2 and π/2");
    }
    let frame = e.frame;
    let mut ends = Vec::new();
    for id in b.face_ids().filter(|&f| f != wall) {
        let face = b.face(id);
        let Surface::Plane(p) = &face.surface else {
            return unsupported("a trimmed elliptic extrusion");
        };
        if p.frame.z.cross(frame.z).norm() > tol::ANGULAR || face.loops.len() != 1 {
            return unsupported("an elliptic extrusion without plain square ends");
        }
        let edges = &b.lp(face.loops[0]).coedges;
        let [edge] = edges.as_slice() else {
            return unsupported("a trimmed end of an elliptic extrusion");
        };
        let rim = b.edge(b.coedge(*edge).edge);
        if rim.start != rim.end || !matches!(rim.curve, Some(Curve::Ellipse(_))) {
            return unsupported("a partial elliptic extrusion");
        }
        let z = (p.frame.origin - frame.origin).dot(frame.z);
        let d = (origin - p.frame.origin).dot(k) * angle.tan();
        ends.push((z, d, id));
    }
    if ends.len() != 2 || b.solid_ids().count() != 1 {
        return unsupported("a draft without two elliptic caps");
    }
    if angle == 0. {
        return Ok(b.clone());
    }
    ends.sort_by(|a, b| a.0.total_cmp(&b.0));
    let least = e.major.min(e.minor).powi(2) / e.major.max(e.minor);
    if ends.iter().any(|&(_, d, _)| d + least <= tol::LINEAR) {
        return invalid("the elliptic draft reaches the minimum radius of curvature");
    }
    // Use the same angular knots at both ends so corresponding points
    // stay on the same ruling. Bound the work for very eccentric ellipses.
    let mut n = 2;
    while n <= 256 {
        let mut sections = Vec::new();
        for &(z, d, _) in &ends {
            let Some(upper) = parallel(e.major, e.minor, d, n)? else {
                break;
            };
            let lower =
                upper.transformed(&crate::math::Transform::rotation(Vec3::ZERO, Vec3::Z, PI));
            let profile = Profile::outline(
                [upper, lower]
                    .into_iter()
                    .map(|curve| {
                        NamedSegment::new(
                            Segment::Nurbs {
                                curve,
                                reversed: false,
                            },
                            "wall",
                        )
                    })
                    .collect(),
            );
            sections.push(Section::new(profile, frame.translated(frame.z * z)));
        }
        if sections.len() == 2 {
            let mut out = loft(&sections, true, "draft")?;
            let middle = (ends[0].0 + ends[1].0) * 0.5;
            for f in out.face_ids().collect::<Vec<_>>() {
                let source = match &out.face(f).surface {
                    Surface::Plane(p) if (p.frame.origin - frame.origin).dot(frame.z) < middle => {
                        ends[0].2
                    }
                    Surface::Plane(_) => ends[1].2,
                    _ => wall,
                };
                out.face_mut(f).names = b.face(source).names.clone();
            }
            return Ok(out);
        }
        n *= 2;
    }
    unsupported("an elliptic draft whose parallel curves do not fit within tolerance")
}

fn parallel(a: f64, b: f64, d: f64, n: usize) -> Result<Option<NurbsCurve>> {
    let at = |t: f64| {
        let (s, c) = t.sin_cos();
        Vec3::new(a * c, b * s, 0.) + Vec3::new(b * c, a * s, 0.).unit_or_zero() * d
    };
    // Hold both end derivatives and four interior points on each degree-seven
    // span. The derivative scales by 1 + d κ, κ = ab / speed³.
    let tangent = |t: f64| {
        let (s, c) = t.sin_cos();
        let v = Vec3::new(-a * s, b * c, 0.);
        v * (1. + d * a * b / v.norm().powi(3))
    };
    let mut knots = vec![0.; 8];
    let mut ctrl = vec![at(0.)];
    let step = PI / n as f64;
    for i in 0..n {
        let t = i as f64 * step;
        let p = at(t);
        let q = at(t + step);
        let left = p + tangent(t) * (step / 7.);
        let right = q - tangent(t + step) * (step / 7.);
        let mut mat = Vec::new();
        let mut rhs = Vec::new();
        for j in 1..=4 {
            let u = j as f64 / 5.;
            let basis = |k: usize| binomial(7, k) * u.powi(k as i32) * (1. - u).powi(7 - k as i32);
            mat.extend((2..=5).map(basis));
            rhs.extend(
                (at(t + u * step)
                    - p * basis(0)
                    - left * basis(1)
                    - right * basis(6)
                    - q * basis(7))
                .to_array(),
            );
        }
        ctrl.push(left);
        let inner = crate::numeric::solve_dense(mat, rhs, 4, 3)?;
        ctrl.extend(
            inner
                .as_chunks::<3>()
                .0
                .iter()
                .copied()
                .map(Vec3::from_array),
        );
        ctrl.extend([right, q]);
        knots.extend([step * (i + 1) as f64; 7]);
    }
    knots.push(PI);
    let curve = NurbsCurve::new(7, knots, ctrl, None)?;
    Ok((0..16 * n)
        .all(|i| {
            let t = PI * i as f64 / (16 * n) as f64;
            curve.eval(t).dist(at(t)) <= OFFSET_FIT
        })
        .then_some(curve))
}
