use super::*;

// If all edges are seams, the face has no boundary on the periodic
// surface. Determine its signed covering number in the parameter plane.
// Choose one lift per vertex, then collapse the vertices to the same
// point modulo periods. Opposite edge uses still cancel on the surface.
// Replacing each lifted edge by its chord changes the signed area by
// equal and opposite amounts on the two uses. The remaining polygon's
// coordinates are integer periods, so its area gives the degree.
fn period_degree(b: &Brep, f: FaceId, u: f64, v: f64) -> Option<i64> {
    use crate::hash::HashMap;
    let mut vertices = HashMap::<VertexId, Vec2>::default();
    let mut edges = HashMap::default();
    let mut twice = 0i64;
    let tables = pcurve_tables(b, f);
    for (&lp, tables) in b.face(f).loops.iter().zip(tables) {
        let mut first = None;
        let mut last = None;
        for (&id, table) in b.lp(lp).coedges.iter().zip(tables) {
            let h = b.coedge(id);
            let edge = b.edge(h.edge);
            edge.curve.as_ref()?;
            let ends = [b.coedge_start(id), b.coedge_end(id)];
            let affine;
            let uv = if table.is_empty() {
                affine = b.coedge_uvs(id, &coedge_params(b, id, 1));
                &affine
            } else {
                table
            };
            let mut lift = |vertex, q: Vec2| {
                let delta = q - *vertices.entry(vertex).or_insert(q);
                let count = |x: f64| {
                    // Leave half the distance to an ambiguous lift unused.
                    // The signed cross product of two such pairs fits in i64.
                    let n = x.round();
                    (n.abs() <= i32::MAX as f64 && (x - n).abs() < 0.25).then_some(n as i64)
                };
                Some([count(delta.x / u)?, count(delta.y / v)?])
            };
            let a = lift(ends[0], *uv.first()?)?;
            let z = lift(ends[1], *uv.last()?)?;
            first.get_or_insert((ends[0], a));
            if last.is_some_and(|p| p != (ends[0], a)) {
                return None;
            }
            last = Some((ends[1], z));
            let step = [z[0] - a[0], z[1] - a[1]];
            let entry = edges.entry(h.edge).or_insert([None; 2]);
            if entry[usize::from(h.reversed)].replace(step).is_some() {
                return None;
            }
            twice = twice.checked_add(a[0] * z[1] - a[1] * z[0])?;
        }
        if first != last {
            return None;
        }
    }
    for [a, z] in edges.into_values() {
        let [x, y] = a?;
        if z? != [-x, -y] {
            return None;
        }
    }
    matches!(twice, -2 | 2).then_some(twice / 2)
}

/// Integrate a full period once. Independently fitted images of a seam
/// can differ within tolerance, leaving a spurious strip in a loop integral.
pub(super) fn whole(b: &Brep, f: FaceId, inner_v: bool) -> Option<Domain> {
    let s = &b.face(f).surface;
    let (u, v) = (s.u_period()?, s.v_period()?);
    if !(u > 0. && v > 0. && u.is_finite() && v.is_finite()) {
        return None;
    }
    let degree = period_degree(b, f, u, v)?;
    let (x, y) = match s {
        Surface::Nurbs(n) => {
            let ((a, _), (b, _)) = n.domain();
            (a, b)
        }
        Surface::Revolution(r) => (0., r.curve.domain().0),
        _ => (0., 0.),
    };
    let (lo, to, outer) = if inner_v {
        (y, y + v, (x, x + u))
    } else {
        (x, x + u, (y, y + v))
    };
    if !(to > lo && outer.1 > outer.0 && to.is_finite() && outer.1.is_finite()) {
        return None;
    }
    Some(Domain {
        inner_v,
        lo,
        outer,
        whole: Some((to, degree)),
    })
}

#[test]
fn a_closed_periodic_face_with_a_bowed_seam_keeps_its_flux() {
    use crate::{
        geom::{BSpline, Circle, Torus},
        topo::CoedgeSpec,
    };
    let (major, minor) = (1., 0.015);
    let area = TAU * TAU * major * minor;
    for (reversed, split) in [(false, false), (true, false), (false, true)] {
        let mut b = Brep::new();
        let face = b.add_face(
            Surface::Torus(Torus {
                frame: Frame::WORLD,
                major,
                minor,
            }),
            reversed,
            [],
        );
        let v = b.add_vertex(Vec3::X * (major + minor));
        let mut circle =
            |frame, radius| b.add_edge(Curve::Circle(Circle { frame, radius }), (0., TAU), v, v);
        let equator = circle(Frame::WORLD, major + minor);
        let other = if split {
            circle(Frame::WORLD, major + minor)
        } else {
            equator
        };
        let meridian = circle(
            Frame::new(Vec3::X * major, -Vec3::Y, Vec3::X).unwrap(),
            minor,
        );
        let side = |edge, reversed, origin, dir| CoedgeSpec {
            edge,
            reversed,
            pcurve: PCurve::Affine { origin, dir },
        };
        let x = Vec2::new(1., 0.);
        let y = Vec2::new(0., 1.);
        let zero = Vec2::new(0., 0.);
        let uv = BSpline::new(
            2,
            vec![0., 0., 0., TAU, TAU, TAU],
            vec![
                Vec3::new(0., TAU, 0.),
                Vec3::new(TAU / 2., TAU - tol::LINEAR / minor, 0.),
                Vec3::new(TAU, TAU, 0.),
            ],
        )
        .unwrap();
        let mut sides = vec![
            side(equator, false, zero, x),
            side(meridian, false, x * TAU, y),
            CoedgeSpec {
                edge: other,
                reversed: true,
                pcurve: PCurve::Spline { uv },
            },
            side(meridian, true, zero, y),
        ];
        if reversed {
            sides.reverse();
            for h in &mut sides {
                h.reversed = !h.reversed;
            }
        }
        b.add_loop(face, sides);
        // The same drawing on distinct edges bounds a cut, not a paired seam.
        if split {
            assert!(whole(&b, face, false).is_none());
            continue;
        }
        let sign = if reversed { -1. } else { 1. };
        assert_eq!(period_degree(&b, face, TAU, TAU), Some(sign as i64));
        let vol = sign * area * minor / 2.;
        for apex in [Vec3::ZERO, Vec3::X, Vec3::Y, Vec3::Z] {
            let got = face_volume(&b, face, apex);
            assert!((got - vol).abs() < 1e-12 * vol.abs(), "{got} {vol}");
        }
        assert!((face_area(&b, face) - area).abs() < 1e-12 * area);
        assert!(face_centroid(&b, face).norm() < 1e-12);
        assert!(
            (face_moments_anew(&b, face, Vec3::ZERO, major)[0] - vol).abs() < 1e-12 * vol.abs()
        );
    }
}
