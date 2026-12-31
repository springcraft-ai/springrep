/// A carried edge can be needed just past an end when the trims are
/// drawn. Continue the end polynomial in homogeneous coordinates, then
/// bound the entire added arc by its positive-weight control hull.
fn continued(net: &Net<'_>, range: (f64, f64)) -> Result<NurbsCurve> {
    use crate::loft::rail;

    let p = net.degree;
    let (a, b) = (net.knots[p], net.knots[net.pts.len()]);
    let ends = (a.min(range.0), b.max(range.1));
    let points: Vec<_> = net
        .pts
        .iter()
        .enumerate()
        .map(|(i, &x)| rail::hom(x, net.weights.map_or(1., |w| w[i])))
        .collect();
    let (knots, points) = rail::extended_to(p, net.knots, &points, ends);
    if !points
        .iter()
        .all(|h| h[3] > 0. && h.iter().all(|x| x.is_finite()))
    {
        return Err(Error::Numerical(
            "a carried curve loses positive weights at its end".into(),
        ));
    }
    for (lo, hi, end) in [
        (ends.0, a, net.pts[0]),
        (b, ends.1, net.pts[net.pts.len() - 1]),
    ] {
        if lo < hi {
            let (_, extra) = spline_piece(p, &knots, &points, (lo, hi));
            if !extra
                .iter()
                .all(|&h| h[3] > 0. && rail::point(h).dist(end) <= tol::LINEAR)
            {
                return Err(Error::Numerical(
                    "a carried edge extends farther than the linear tolerance".into(),
                ));
            }
        }
    }
    let weights = net.weights.map(|_| points.iter().map(|h| h[3]).collect());
    NurbsCurve::new(
        p,
        knots,
        points.into_iter().map(rail::point).collect(),
        weights,
    )
}

#[test]
fn a_carried_curve_covers_both_requested_ends() {
    let at = |x| Transform::translation(Vec3::Y * x);
    let pts = vec![Vec3::ZERO, Vec3::X * 0.5, Vec3::X];
    let knots = vec![0., 0., 0., 1., 1., 1.];
    let poly = BSpline::new(2, knots.clone(), pts.clone()).unwrap();
    let rat = NurbsCurve::new(2, knots, pts, Some(vec![1., 1.5, 2.])).unwrap();
    let h = tol::LINEAR / 4.;
    for (a, b) in [(-h, 1.), (0., 1. + h), (-h, 1. + h)] {
        let (lo, hi) = (Vec2::new(0., a), Vec2::new(1., b));
        let surfaces = [
            carried(&poly, &at, lo, hi, &[], &[]).unwrap().unwrap(),
            carried_rational(&rat, &at, lo, hi, &[], &[])
                .unwrap()
                .unwrap(),
        ];
        for (i, s) in surfaces.iter().enumerate() {
            let Surface::Nurbs(n) = s else {
                panic!("expected carried spline")
            };
            assert_eq!(n.domain().1, (a, b));
            for y in [a, 0., 0.5, 1., b] {
                let x = if i == 0 {
                    y
                } else {
                    (1.5 * y + 0.5 * y * y) / (1. + y)
                };
                assert!(s.eval(0.5, y).dist(Vec3::new(x, 0.5, 0.)) <= SHEET_FIT);
            }
        }
    }
}

#[test]
fn a_stationary_end_does_not_authorize_a_long_extension() {
    let net = Net {
        degree: 2,
        knots: &[0., 0., 0., 1., 1., 1.],
        pts: &[Vec3::ZERO, Vec3::ZERO, Vec3::X],
        weights: None,
    };
    // x(t)=t² has zero speed at zero, but this extension travels 4 LINEAR.
    assert!(continued(&net, (-2. * tol::LINEAR.sqrt(), 1.)).is_err());
}
