// Keep the free angle as a third variable. This avoids dividing by
// the rate amplitude at a whole grazing meridian.
type Domain3 = [Iv; 3];
type Jacobian3 = [Domain3; 3];

fn contract_order(x: Domain3, f: Domain3, j: Jacobian3, fj: Jacobian3) -> Option<(Domain3, bool)> {
    let m = x.map(|a| Iv::point(a.mid()));
    let d: [Iv; 3] = std::array::from_fn(|i| x[i].sub(m[i]));
    for i in 0..3 {
        let residual = (0..3).fold(f[i], |v, k| v.add(j[i][k].mul(d[k])));
        if !residual.holds_zero() {
            return None;
        }
    }
    let [a, b, c] = fj.map(|r| Vec3::new(r[0].mid(), r[1].mid(), r[2].mid()));
    let det = a.dot(b.cross(c));
    if det == 0. || !det.is_finite() {
        return Some((x, false));
    }
    let inv = [b.cross(c), c.cross(a), a.cross(b)].map(|v| v / det);
    let mut y = x;
    let mut inside = true;
    for i in 0..3 {
        let dot = |v: Domain3| (0..3).fold(Iv::ZERO, |r, k| r.add(v[k].scale(inv[k][i])));
        let mut q = m[i].sub(dot(f));
        for k in 0..3 {
            let e = Iv::point(if i == k { 1. } else { 0. }).sub(dot(j.map(|r| r[k])));
            q = q.add(e.mul(d[k]));
        }
        inside &= q.lo > x[i].lo && q.hi < x[i].hi;
        y[i] = x[i].meet(q)?;
    }
    Some((y, inside))
}

// The frame riding a planar curve keeps its up direction. Require
// exact coordinate alignment and constant control heights: even a
// small tilt can break up a continuous family of contacts.
pub(super) fn level_riding(motion: &Motion, axis: Vec3) -> bool {
    let Motion::Along {
        path: Curve::BSpline(path),
        up,
        ..
    } = motion
    else {
        return false;
    };
    [Vec3::X, Vec3::Y, Vec3::Z].into_iter().any(|k| {
        if (axis != k && axis != -k) || up.cross(k) != Vec3::ZERO || up.dot(k) == 0. {
            return false;
        }
        let points = path.control_points();
        points.iter().all(|p| p.dot(k) == points[0].dot(k))
    })
}

#[test]
fn planar_order_keeps_both_isolated_curvature_contacts() {
    // y=x²/3, x=3t-1. At the vertex the centre of curvature is
    // (0,3/2), and the squared distance to it is 9/4 + x⁴/9.
    let start = Vec3::new(-1., 1. / 3., 0.);
    let path = crate::geom::BSpline::new(
        2,
        vec![0., 0., 0., 1., 1., 1.],
        vec![
            start,
            Vec3::new(0.5, -2. / 3., 0.),
            Vec3::new(2., 4. / 3., 0.),
        ],
    )
    .unwrap();
    let motion = Motion::Along {
        path: Curve::BSpline(path),
        range: (0., 1.),
        up: Vec3::Z,
    };
    assert!(level_riding(&motion, Vec3::Z));
    assert!(!level_riding(&motion, Vec3::new(f64::EPSILON, 0., 1.)));
    let surface = Surface::Torus(crate::geom::Torus {
        frame: Frame::WORLD.translated(start),
        major: 1.4,
        minor: 0.2,
    });
    let mut open = 0;
    let roots = interior_contacts(
        &Run::NONE,
        &surface,
        &motion,
        (0., std::f64::consts::TAU),
        &mut open,
    )
    .unwrap();
    assert_eq!(open, 0);
    assert_eq!(roots.len(), 2);
    for sign in [-1., 1.] {
        let expected = Vec3::new(0., 1.5, sign * 0.03f64.sqrt());
        assert!(roots.iter().any(|&(t, q)| {
            let p = motion.rate(t).0.point(surface.eval(q.x, q.y));
            (t - 1. / 3.).abs() <= tol::ANGULAR && p.dist(expected) <= tol::LINEAR
        }));
    }
}

#[test]
fn curvature_contacts_on_a_time_split_are_counted_once() {
    // The same parabola traversed in reverse, with the vertex
    // exactly on the first subdivision of the time interval.
    let start = Vec3::new(1., 1. / 3., 0.);
    let path = crate::geom::BSpline::new(
        2,
        vec![0., 0., 0., 1., 1., 1.],
        vec![
            start,
            Vec3::new(0., -1. / 3., 0.),
            Vec3::new(-1., 1. / 3., 0.),
        ],
    )
    .unwrap();
    let motion = Motion::Along {
        path: Curve::BSpline(path),
        range: (0., 1.),
        up: -Vec3::Z,
    };
    let surface = Surface::Torus(crate::geom::Torus {
        frame: Frame::WORLD.translated(start),
        major: 1.4,
        minor: 0.2,
    });
    let mut open = 0;
    let roots = interior_contacts(
        &Run::NONE,
        &surface,
        &motion,
        (0., std::f64::consts::TAU),
        &mut open,
    )
    .unwrap();
    assert_eq!(open, 0);
    assert_eq!(roots.len(), 2);
    for sign in [-1., 1.] {
        let expected = Vec3::new(0., 1.5, sign * 0.03f64.sqrt());
        assert!(roots.iter().any(|&(t, q)| {
            let p = motion.rate(t).0.point(surface.eval(q.x, q.y));
            (t - 0.5).abs() <= tol::ANGULAR && p.dist(expected) <= tol::LINEAR
        }));
    }
}

// When the axis rides the path itself, the radial distance is
// distance to the path point in the fixed horizontal plane. Write
// V = v.v and W = z.(v × a). At contact the radius vector is normal
// to v; second order requires its signed length to be V^(3/2)/W.
// Third order requires this quotient to be stationary. The riding
// frame keeps the tangent and normal fixed in body coordinates.
struct Curvature<'a> {
    torus: &'a crate::geom::Torus,
    path: &'a Curve,
    start: Iv3,
    range: (f64, f64),
}

impl<'a> Curvature<'a> {
    fn cubic(&self) -> Option<([Vec3; 4], (f64, f64))> {
        let Curve::BSpline(path) = self.path else {
            return None;
        };
        let &[p, q, r, s] = path.control_points() else {
            return None;
        };
        let (lo, hi) = path.domain();
        if path.degree() != 3
            || path.is_periodic()
            || lo >= hi
            || path.knots()[..4].iter().any(|&k| k != lo)
            || path.knots()[4..].iter().any(|&k| k != hi)
        {
            return None;
        }
        Some(([p, q, r, s], (lo, hi)))
    }

    // On one cubic span let P(s)=A s³+B s²+C s, relative to
    // the first control point. For a circle tangent three times
    // |P-X|²-r² has three double roots: it is n(s³+u s²+v s+w)².
    // Coefficients 6,5,4 give n,u,v. Coefficients 3,2,1 are
    // linear in the two coordinates of X and the constant w.
    fn tangent_circle(&self) -> Option<(Vec3, [f64; 3])> {
        let ([p, q, r, s], (lo, hi)) = self.cubic()?;
        let (a, b, c) = (
            (s - r) - 2. * (r - q) + (q - p),
            3. * ((r - q) - (q - p)),
            3. * (q - p),
        );
        let n = a.norm2();
        if n == 0. {
            return None;
        }
        let u = a.dot(b) / n;
        let v = (b.norm2() + 2. * a.dot(c) - n * u * u) / (2. * n);
        let frame = &self.torus.frame;
        let row = |d: Vec3, k: f64| Vec3::new(d.dot(frame.x), d.dot(frame.y), n * k);
        let (l, m, h) = (row(a, 1.), row(b, u), row(c, v));
        let det = l.dot(m.cross(h));
        if det == 0. {
            return None;
        }
        let z = (m.cross(h) * (b.dot(c) - n * u * v)
            + h.cross(l) * ((c.norm2() - n * v * v) * 0.5))
            / det;
        let disc = u * u - 3. * v;
        if disc <= 0. {
            return None;
        }
        let [i, j] = [-1., 1.].map(|sign| (-u + sign * disc.sqrt()) / 3.);
        let mut f = |t: f64| ((t + u) * t + v) * t + z.z;
        if !(0. < i && i < j && j < 1. && f(0.) < 0. && f(i) > 0. && f(j) < 0. && f(1.) > 0.) {
            return None;
        }
        let times = [(0., i), (i, j), (j, 1.)].map(|(a, b)| {
            let t = crate::numeric::bisect(&mut f, a, b);
            (lo + (hi - lo) * t - self.range.0) / (self.range.1 - self.range.0)
        });
        if !times.iter().all(|&t| t > 0. && t < 1.) {
            return None;
        }
        Some((p + frame.x * z.x + frame.y * z.y, times))
    }

    fn new(surface: &'a Surface, motion: &'a Motion) -> Option<Self> {
        let Surface::Torus(torus) = surface else {
            return None;
        };
        let Motion::Along { path, range, .. } = motion else {
            return None;
        };
        let z = torus.frame.z;
        if (torus.frame.origin - path.eval(range.0)).cross(z) != Vec3::ZERO {
            return None;
        }
        let v = Iv3(path_bounds(path, Iv::point(range.0))?[1]);
        let start = v.scale(v.dot(v).sqrt()?.recip()?);
        Some(Self {
            torus,
            path,
            start,
            range: *range,
        })
    }

    fn equations(&self, [x, h, t]: Domain3) -> Option<(Domain3, Jacobian3)> {
        let r = self.torus;
        let z = Iv3::point(r.frame.z);
        let dt = self.range.1 - self.range.0;
        let s = t.scale(dt).add(Iv::point(self.range.0));
        let b = path_bounds(self.path, s)?;
        let derivative = |n: usize| {
            D3(std::array::from_fn(|i| D {
                v: b[n][i],
                d: b[n + 1][i].scale(dt),
            }))
        };
        let (v, a, j) = (derivative(1), derivative(2), derivative(3));
        let axis = D3::constant(r.frame.z);
        let speed = v.dot(v);
        let w = axis.dot(v.cross(a));
        let dw = axis.dot(v.cross(j));
        let stationary = speed.mul(dw).sub(w.mul(v.dot(a)).scale(3.));
        let cube = speed.mul(speed.sqrt()?);
        let e = D3::along(r.frame.x, D::var(x.lo, x.hi).cos())
            .add(D3::along(r.frame.y, D::var(x.lo, x.hi).sin()));
        let n = z.cross(self.start);
        let normal = e.value().dot(n);
        let rho = D::var(h.lo, h.hi).cos().scale(r.minor).plus(r.major);
        let bend = w
            .mul(D {
                v: rho.v.mul(normal),
                d: Iv::ZERO,
            })
            .sub(cube);
        Some((
            [e.value().dot(self.start), bend.v, stationary.v],
            [
                [e.rate().dot(self.start), Iv::ZERO, Iv::ZERO],
                [
                    w.v.mul(rho.v).mul(e.rate().dot(n)),
                    w.v.mul(rho.d).mul(normal),
                    bend.d,
                ],
                [Iv::ZERO, Iv::ZERO, stationary.d],
            ],
        ))
    }
}

// A chord normal at both ends gives a stationary radius on the
// locus of circles tangent twice. Put the ends at m±h. The chord
// divided by 2h is W=P'(m)+Ah². Both tangents are normal to W,
// so their mean P'(m)+3Ah² is parallel to D=3Am+B. Their cross
// product gives h²=m²+u m+v. The remaining W·D=0 is cubic in m.
pub(super) fn normal_chords(surface: &Surface, motion: &Motion) -> Vec<([Vec3; 2], [f64; 2])> {
    let mut out = vec![];
    let Some(curve) = Curvature::new(surface, motion) else {
        return out;
    };
    let r = curve.torus;
    let axis = r.frame.z;
    if r.major <= r.minor || !level_riding(motion, axis) {
        return out;
    }
    let Some(([p, q, r1, s], (lo, hi))) = curve.cubic() else {
        return out;
    };
    // Centre the parameter before forming the cubic. In particular
    // a symmetric path can have a triple zero at the midpoint:
    // evaluating expanded powers about the start loses its sign.
    // Pair opposite controls directly so reversing the path negates
    // the odd coefficients and leaves the even coefficient unchanged.
    let a = (s - p) - 3. * (r1 - q);
    let b = 1.5 * ((s - r1) - (q - p));
    let c = 0.75 * ((s - p) + (r1 - q));
    let cross = |p: Vec3, q: Vec3| axis.dot(p.cross(q));
    let det = cross(a, b);
    if det == 0. {
        return out;
    }
    let u = cross(a, c) / det;
    let v = cross(b, c) / (3. * det);
    let l = 2. * b + a * u;
    let k = c + a * v;
    let (aa, bb, cc) = (
        12. * a.norm2(),
        4. * a.dot(b) + 3. * a.dot(l),
        l.dot(b) + 3. * a.dot(k),
    );
    let mut f = |m: f64| ((aa * m + bb) * m + cc) * m + k.dot(b);
    let mut cuts = vec![-0.5];
    let disc = bb * bb - 3. * aa * cc;
    if disc > 0. {
        for s in [-1., 1.] {
            let m = (-bb + s * disc.sqrt()) / (3. * aa);
            if m > -0.5 && m < 0.5 {
                cuts.push(m);
            }
        }
    }
    cuts.push(0.5);
    for ends in cuts.windows(2) {
        let [x, y] = [ends[0], ends[1]];
        if (f(x) < 0.) == (f(y) < 0.) {
            continue;
        }
        let m = crate::numeric::bisect(&mut f, x, y);
        let square = (m + u) * m + v;
        if square <= 0. {
            continue;
        }
        let h = square.sqrt();
        let times = [0.5 + m - h, 0.5 + m + h]
            .map(|s| (lo + (hi - lo) * s - curve.range.0) / (curve.range.1 - curve.range.0));
        if !times.iter().all(|&t| t > 0. && t < 1.) {
            continue;
        }
        let [p, q] = times.map(|t| motion.rate(t).0.point(r.frame.origin));
        let radius = p.dist(q) * 0.5;
        let height2 = r.minor * r.minor - (radius - r.major).powi(2);
        if height2 > 0. {
            let center = (p + q) * 0.5;
            let dz = axis * height2.sqrt();
            out.push(([center - dz, center + dz], times));
        }
    }
    out
}

#[test]
fn three_tangencies_and_a_normal_chord_on_a_cubic() {
    // P(s)=(s³-s, 1-s²), s=2t-1. Its squared distance to
    // (0,5/8) is (3/8)² + s²(s²-1/2)².
    let path = crate::geom::BSpline::new(
        3,
        vec![0., 0., 0., 0., 1., 1., 1., 1.],
        vec![
            Vec3::ZERO,
            Vec3::new(4. / 3., 4. / 3., 0.),
            Vec3::new(-4. / 3., 4. / 3., 0.),
            Vec3::ZERO,
        ],
    )
    .unwrap();
    let motion = Motion::Along {
        path: Curve::BSpline(path),
        range: (0., 1.),
        up: Vec3::Z,
    };
    let torus = |major| {
        Surface::Torus(crate::geom::Torus {
            frame: Frame::WORLD,
            major,
            minor: 0.125,
        })
    };
    let (points, times) = triple_contacts(&torus(0.3), &motion).unwrap();
    for (p, h) in points.into_iter().zip([-0.1, 0.1]) {
        assert!(p.dist(Vec3::new(0., 0.625, h)) <= tol::LINEAR);
    }
    let a = std::f64::consts::FRAC_1_SQRT_2;
    for (t, s) in times.into_iter().zip([-a, 0., a]) {
        assert!((2. * t - 1. - s).abs() <= tol::ANGULAR);
    }
    assert!(triple_contacts(&torus(0.6), &motion).is_none());
    // At s=±1/√3 the tangents are vertical. The chord joining
    // those places is horizontal, with half-length 2/(3√3).
    let pairs = normal_chords(&torus(0.3), &motion);
    assert_eq!(pairs.len(), 1);
    let (points, times) = pairs[0];
    let h = 1. / 3f64.sqrt();
    let height = (0.125f64.powi(2) - (2. * h / 3. - 0.3).powi(2)).sqrt();
    for (p, dz) in points.into_iter().zip([-height, height]) {
        assert!(p.dist(Vec3::new(0., 2. / 3., dz)) <= tol::LINEAR);
    }
    for (t, s) in times.into_iter().zip([-h, h]) {
        assert!((2. * t - 1. - s).abs() <= tol::ANGULAR);
    }
    assert!(normal_chords(&torus(0.6), &motion).is_empty());
}

#[test]
fn a_normal_chord_needs_both_instants_in_the_motion() {
    // In s=4t-1, P=(3s²-2s³, s³-s). The chord from s=0 to
    // s=1 has vertical tangents of unequal speed at its ends.
    let value = |s: f64| Vec3::new(s * s * (3. - 2. * s), s * s * s - s, 0.);
    let deriv = |s: f64| Vec3::new(6. * s * (1. - s), 3. * s * s - 1., 0.);
    let p = value(-1.);
    let q = value(3.);
    let path = Curve::BSpline(
        crate::geom::BSpline::new(
            3,
            vec![0., 0., 0., 0., 1., 1., 1., 1.],
            vec![p, p + deriv(-1.) * (4. / 3.), q - deriv(3.) * (4. / 3.), q],
        )
        .unwrap(),
    );
    for range in [(0., 1.), (0.75, 0.), (0.375, 1.)] {
        let mut frame = Frame::WORLD;
        frame.origin = path.eval(range.0);
        let surface = Surface::Torus(crate::geom::Torus {
            frame,
            major: 0.5,
            minor: 0.125,
        });
        let motion = Motion::Along {
            path: path.clone(),
            range,
            up: Vec3::Z,
        };
        let pairs = normal_chords(&surface, &motion);
        let find = pairs
            .iter()
            .find(|(points, _)| points[0].dist(Vec3::new(0.5, 0., -0.125)) <= tol::LINEAR);
        if range.0 == 0.375 {
            assert!(find.is_none());
        } else {
            let (_, times) = find.unwrap();
            for (&t, u) in times.iter().zip([0.25, 0.5]) {
                assert!((range.0 + t * (range.1 - range.0) - u).abs() <= tol::ANGULAR);
            }
        }
    }
}

pub(super) fn triple_contacts(surface: &Surface, motion: &Motion) -> Option<([Vec3; 2], [f64; 3])> {
    let c = Curvature::new(surface, motion)?;
    let r = c.torus;
    let axis = r.frame.z;
    if r.major <= r.minor || !level_riding(motion, axis) {
        return None;
    }
    let (center, times) = c.tangent_circle()?;
    let at = |t: f64| motion.rate(t).0.point(r.frame.origin);
    let center = center + axis * axis.dot(at(times[0]) - center);
    let radius = center.dist(at(times[0]));
    let h = r.minor * r.minor - (radius - r.major).powi(2);
    if h <= 0. {
        return None;
    }
    Some(([center - axis * h.sqrt(), center + axis * h.sqrt()], times))
}

// Write the pose B(t) A(t), with A a spin preserving the carrier
// and B steady. At a fixed carrier point y = A(t) p the inverse
// orbit at t+h has the same signed distance as B(t+h)^-1 B(t) y.
// This depends only on h and y. Every interior zero thus persists
// along p(t) = A(t)^-1 y. The finite trims still move on the carrier.
fn steady_carrier(surface: &Surface, motion: &Motion) -> bool {
    use crate::mesh::zero_products;
    let Motion::Then(a, b) = motion else {
        return motion.steady().is_some();
    };
    let Motion::Turn { origin, axis, .. } = **a else {
        return false;
    };
    let frame = match surface {
        Surface::Cylinder(c) => c.frame,
        Surface::Torus(t) => t.frame,
        _ => return false,
    };
    let z = frame.z;
    let p = frame.origin;
    b.steady().is_some()
        && axis != Vec3::ZERO
        && [(0, 1), (1, 2), (2, 0)].into_iter().all(|(i, j)| {
            zero_products(&[(axis[i], z[j]), (-axis[j], z[i])])
                && zero_products(&[
                    (origin[i], z[j]),
                    (-origin[j], z[i]),
                    (-p[i], z[j]),
                    (p[j], z[i]),
                ])
        })
}

#[test]
fn a_carrier_spin_preserves_contact_order_only_on_its_axis() {
    use crate::{geom::Cylinder, math::Frame};
    let p = Vec3::new(0., 4., -2.);
    let frame = Frame::new(p, Vec3::X, Vec3::Y).unwrap();
    let surface = Surface::Cylinder(Cylinder { frame, radius: 2. });
    let turn = |origin, axis| Motion::Turn {
        origin,
        axis,
        from: 0.25,
        to: -1.,
    };
    let outer = turn(Vec3::ZERO, Vec3::Z);
    let then = |a: Motion, b: Motion| Motion::Then(Box::new(a), Box::new(b));
    let spin = turn(p + Vec3::X, -Vec3::X);
    let motion = then(spin.clone(), outer.clone());
    assert!(steady_carrier(&surface, &motion));
    let ring = Surface::Torus(crate::geom::Torus {
        frame,
        major: 2.,
        minor: 0.5,
    });
    assert!(steady_carrier(&ring, &motion));
    let mut unresolved = 0;
    assert!(
        interior_contacts(&Run::NONE, &surface, &motion, (-1., 1.), &mut unresolved)
            .unwrap()
            .is_empty()
    );
    assert_eq!(unresolved, 0);
    for a in [
        turn(p + tol::LINEAR * Vec3::Y, Vec3::X),
        turn(p, Vec3::X + tol::ANGULAR * Vec3::Z),
    ] {
        assert!(!steady_carrier(&ring, &then(a.clone(), outer.clone())));
        assert!(!steady_carrier(&surface, &then(a, outer.clone())));
    }
    assert!(!steady_carrier(&surface, &then(spin, motion)));
}

pub(super) fn interior_contacts(
    run: &Run,
    surface: &Surface,
    motion: &Motion,
    range: (f64, f64),
    unresolved: &mut usize,
) -> Result<Vec<(f64, Vec2)>> {
    use std::f64::consts::TAU;
    let mut roots = vec![];
    // Under constant body twist the inverse path at a fixed source
    // point depends only on elapsed time. Every zero of the three
    // derivatives persists in time, so none is isolated.
    if steady_carrier(surface, motion) {
        return Ok(roots);
    }
    // With height fixed, cylinder contacts persist along the whole
    // ruling. For a torus write the squared tube distance as
    // (rho - R)^2 + z^2. Away from rho=R its first three derivatives
    // vanish exactly when rho's do. At rho=R they vanish whenever
    // rho'=0: the two meridians normal to the centre velocity at
    // every instant, or all longitudes if the centre is stationary.
    // Those are not isolated. Solve only the radial equations.
    let radial = match surface {
        Surface::Cylinder(c) if level_riding(motion, c.frame.z) => return Ok(roots),
        Surface::Torus(r) => r.major > r.minor && level_riding(motion, r.frame.z),
        _ => false,
    };
    let curvature = if radial {
        Curvature::new(surface, motion)
    } else {
        None
    };
    let contact = |bx| match &curvature {
        Some(c) => c.equations(bx),
        None => contact_box(surface, motion, bx, radial),
    };
    // A strict inclusion in a box around a split can certify the
    // same zero from both children. Keep the box of uniqueness:
    // any surviving subbox inside it can add no other contact.
    let mut isolated: Vec<Domain3> = vec![];
    let mut undecided = vec![];
    let covered = |b: Domain3, known: &[Domain3]| {
        known
            .iter()
            .any(|outer| (0..3).all(|i| outer[i].lo <= b[i].lo && b[i].hi <= outer[i].hi))
    };
    let span = [range.1 - range.0, TAU, 1.];
    if span[0] <= 0. || twist2(motion, D2::var(0., 1.)).is_none() {
        return Ok(roots);
    }
    let mut pending = vec![(
        [Iv::new(range.0, range.1), Iv::new(0., TAU), Iv::new(0., 1.)],
        false,
    )];
    while let Some((mut bx, mut proved)) = pending.pop() {
        run.poll()?;
        let [x, h, t] = bx;
        let harmonic = |[a, b]: [Iv; 2]| a.mul(h.cos()).add(b.mul(h.sin()));
        let first = match surface {
            Surface::Torus(r) if radial => match &curvature {
                Some(c) => Iv3::along(r.frame.x, x.cos())
                    .add(Iv3::along(r.frame.y, x.sin()))
                    .dot(c.start),
                None => coefficients(r, motion, x, t).0[0],
            },
            Surface::Torus(r) => harmonic(coefficients(r, motion, x, t).0),
            Surface::Cylinder(r) => harmonic(cylinder_coefficients(r, motion, x, t).0),
            Surface::Sphere(r) => {
                let f = &r.frame;
                let Some((w, v)) = twist(motion, D::var(t.lo, t.hi)) else {
                    return Ok(roots);
                };
                let velocity = w.cross(D3::constant(f.origin)).add(v).value();
                let dot = |e| Iv3::point(e).dot(velocity);
                harmonic([dot(f.x), dot(f.y)])
                    .mul(x.cos())
                    .add(dot(f.z).mul(x.sin()))
            }
            _ => return Ok(roots),
        };
        if !first.holds_zero() {
            continue;
        }
        let size = |v: Domain3| std::array::from_fn::<_, 3, _>(|i| v[i].rad() / span[i]);
        let old = size(bx);
        if let Some((v, j)) = contact(bx) {
            if v.iter().any(|f| !f.holds_zero()) {
                continue;
            }
            if let Some((f, jm)) = contact(bx.map(|z| Iv::point(z.mid()))) {
                let Some((next, inside)) = contract_order(bx, f, j, jm) else {
                    continue;
                };
                proved |= inside;
                bx = next;
                if proved && bx.iter().all(|v| v.rad() <= tol::ANGULAR) {
                    if covered(bx, &isolated) {
                        continue;
                    }
                    let [x, h, t] = bx.map(Iv::mid);
                    let uv = if matches!(surface, Surface::Torus(_)) {
                        Vec2::new(x, h)
                    } else {
                        Vec2::new(h, x)
                    };
                    roots.push((t, uv));
                    continue;
                }
                if proved {
                    if size(bx).iter().sum::<f64>() < old.iter().sum() {
                        pending.push((bx, true))
                    } else {
                        *unresolved += 1;
                    }
                    continue;
                }
            }
        }
        let w = size(bx);
        let k = (0..3).max_by(|&i, &j| w[i].total_cmp(&w[j])).unwrap();
        let m = bx[k].mid();
        if bx[k].rad() <= tol::ANGULAR || !(bx[k].lo < m && m < bx[k].hi) {
            // A root on a bisection plane cannot be strictly inside
            // either child. Test a box centred on the surviving enclosure.
            let wide = bx.map(|v| {
                let r = v.rad().max(tol::ANGULAR);
                Iv::new(v.lo - r, v.hi + r)
            });
            if let Some((_, j)) = contact(wide)
                && let Some((f, jm)) = contact(wide.map(|v| Iv::point(v.mid())))
            {
                // Exclusion does not require strict inclusion. Even
                // when the image reaches outside the wider box, it
                // must contain every root of the original box.
                let Some((unique, inside)) = contract_order(wide, f, j, jm) else {
                    continue;
                };
                let [Some(x), Some(h), Some(t)] = std::array::from_fn(|i| bx[i].meet(unique[i]))
                else {
                    continue;
                };

                if inside && unique.iter().all(|v| v.rad() <= tol::ANGULAR) {
                    // The enclosure can touch the original domain without
                    // proving membership. Keep endpoint cases separate.
                    if unique[2].lo <= 0. || unique[2].hi >= 1. {
                        *unresolved += 1;
                        continue;
                    }
                    let at = if curvature.is_some() {
                        if covered(unique, &isolated) {
                            continue;
                        }
                        isolated.push(wide);
                        unique
                    } else {
                        [x, h, t]
                    };
                    let [x, h, t] = at.map(Iv::mid);
                    let uv = if matches!(surface, Surface::Torus(_)) {
                        Vec2::new(x, h)
                    } else {
                        Vec2::new(h, x)
                    };
                    roots.push((t, uv));
                    continue;
                }
            }

            if curvature.is_some() {
                undecided.push(bx);
            } else {
                *unresolved += 1;
            }
            continue;
        }
        let mut right = bx;
        right[k].lo = m;
        bx[k].hi = m;
        pending.extend([(right, false), (bx, false)]);
    }

    *unresolved += undecided
        .into_iter()
        .filter(|b| !covered(*b, &isolated))
        .count();
    Ok(roots)
}
