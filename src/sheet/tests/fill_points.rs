use super::*;
use crate::{
    geom::Circle,
    math::Transform,
    sew::Span,
    sheet::{Fill, fill_with},
};

fn lines(points: &[Vec3]) -> Vec<Span> {
    (0..points.len())
        .map(|i| Span::line(points[i], points[(i + 1) % points.len()]).unwrap())
        .collect()
}

fn square(z: f64) -> Vec<Span> {
    lines(&[(0.0, 0.0), (20.0, 0.0), (20.0, 20.0), (0.0, 20.0)].map(|(x, y)| Vec3::new(x, y, z)))
}

fn arcs(radius: f64, count: usize) -> Vec<Span> {
    let circle = Curve::Circle(Circle {
        frame: Frame::WORLD,
        radius,
    });
    let at = |i: usize| TAU * i as f64 / count as f64;
    (0..count)
        .map(|i| Span::new(circle.clone(), at(i), at(i + 1)))
        .collect()
}

fn through(spans: &[Span], points: &[Vec3]) -> crate::Result<Brep> {
    fill_with(spans, &Fill::default().points(points.to_vec()), "f")
}

fn surface(s: &Brep) -> Surface {
    s.face(named(s, &["f.filled"])[0]).surface.clone()
}

/// A sheet through the points, with each edge still on its span and on the face.
fn passes(spans: &[Span], points: &[Vec3]) -> Brep {
    let s = through(spans, points).unwrap();
    assert!(check::check_sheet(&s).is_empty());
    assert_eq!(s.face_count(), 1);
    // A side of the patch that is a point has a pole, an edge with no curve.
    let edges: Vec<_> = s
        .edge_ids()
        .filter(|&e| s.edge(e).curve.is_some())
        .collect();
    assert_eq!(edges.len(), spans.len());
    let face = surface(&s);
    let off = |p: Vec3| {
        let uv = face.project(p);
        face.eval(uv.x, uv.y).dist(p)
    };
    for &p in points {
        assert!(off(p) <= tol::LINEAR, "{p:?} is {} off", off(p));
    }
    for (e, span) in edges.into_iter().zip(spans) {
        assert_eq!(s.edge(e).curve.as_ref(), Some(&span.curve));
        for p in span.samples(7) {
            assert!(off(p) <= tol::LINEAR);
        }
    }
    s
}

fn highest(s: &Brep) -> f64 {
    let face = surface(s);
    (0..=64)
        .flat_map(|i| (0..=64).map(move |j| (i as f64 / 64.0, j as f64 / 64.0)))
        .map(|(u, v)| face.eval(u, v).z)
        .fold(f64::MIN, f64::max)
}

#[test]
fn no_points_or_points_already_on_it_leave_the_fill() {
    for points in [vec![], vec![Vec3::new(3.0, 8.0, 10.0)]] {
        let s = through(&square(10.0), &points).unwrap();
        assert!(matches!(surface(&s), Surface::Plane(_)));
        close(measure::area(&s), 400.0);
    }
    // The bilinear patch xy/20 through a point of its own.
    let twisted = lines(&[
        Vec3::ZERO,
        Vec3::X * 20.0,
        Vec3::new(20.0, 20.0, 20.0),
        Vec3::Y * 20.0,
    ]);
    let s = passes(&twisted, &[Vec3::new(10.0, 5.0, 2.5)]);
    assert_eq!(surface(&s), surface(&fill(&twisted, "f").unwrap()));
}

#[test]
fn a_domed_lid_over_a_square_is_highest_at_its_point_and_even() {
    let s = passes(&square(10.0), &[Vec3::new(10.0, 10.0, 14.0)]);
    close(highest(&s), 14.0);
    assert!(measure::area(&s) > 400.0);
    let face = surface(&s);
    for (u, v) in [(0.1, 0.3), (0.4, 0.25), (0.45, 0.02)] {
        let p = face.eval(u, v);
        close(p.x, 20.0 * u);
        close(p.y, 20.0 * v);
        assert!(p.z > 10.0);
        for q in [(v, u), (1.0 - u, v), (u, 1.0 - v)] {
            close(face.eval(q.0, q.1).z, p.z);
        }
    }
    let Surface::Nurbs(n) = &face else {
        panic!("a lid is a spline")
    };
    assert_eq!((n.degrees(), n.counts()), ((3, 3), (11, 11)));
}

// A simply supported square plate of side a under a load at its middle bends by the Navier series
// Σ sin(mπ/2)·sin(mπx/a)·sin(nπ/2)·sin(nπy/a)/(m² + n²)² over odd m and n (Timoshenko and
// Woinowsky-Krieger 1959, §34), here with the height at the middle scaled to 4.
#[test]
fn the_lid_bends_as_a_thin_plate() {
    let deflection = |x: f64, y: f64| -> f64 {
        let wave = |m: usize, t: f64| (m as f64 * PI / 2.0).sin() * (m as f64 * PI * t).sin();
        (1..200)
            .step_by(2)
            .flat_map(|m| (1..200).step_by(2).map(move |n| (m, n)))
            .map(|(m, n)| wave(m, x) * wave(n, y) / ((m * m + n * n) as f64).powi(2))
            .sum()
    };
    let s = through(&square(10.0), &[Vec3::new(10.0, 10.0, 14.0)]).unwrap();
    let face = surface(&s);
    for (u, v) in [(0.25, 0.25), (0.5, 0.25), (0.375, 0.5), (0.125, 0.625)] {
        let exact = 10.0 + 4.0 * deflection(u, v) / deflection(0.5, 0.5);
        let got = face.eval(u, v).z;
        assert!((got - exact).abs() < 0.02, "{got} for {exact}");
    }
}

#[test]
fn an_oblong_lid_does_not_depend_on_where_its_loop_starts() {
    let corners = [(0.0, 0.0), (60.0, 0.0), (60.0, 10.0), (0.0, 10.0)];
    let mut corners = corners.map(|(x, y)| Vec3::new(x, y, 0.0));
    let point = Vec3::new(20.0, 4.0, 3.0);
    let a = measure::area(&passes(&lines(&corners), &[point]));
    corners.rotate_left(1);
    close(measure::area(&passes(&lines(&corners), &[point])), a);
}

#[test]
fn points_above_and_below_near_and_far() {
    let at = |x: f64, y: f64, z: f64| Vec3::new(x, y, z);
    passes(
        &square(0.0),
        &[at(5.0, 5.0, 2.0), at(15.0, 5.0, -2.0), at(10.0, 16.0, 1.0)],
    );
    // Half a millimetre apart, a tenth of a millimetre from an edge, and the same point twice.
    let near = at(10.0, 10.0, 1.0);
    passes(
        &square(0.0),
        &[near, near, at(10.5, 10.0, 1.1), at(3.0, 0.1, 0.02)],
    );
    let grid: Vec<Vec3> = (1..10)
        .flat_map(|i| (1..10).map(move |j| (2.0 * i as f64, 2.0 * j as f64)))
        .map(|(x, y)| at(x, y, (x * y / 40.0).sin()))
        .collect();
    passes(&square(0.0), &grid);
}

#[test]
fn a_disc_of_two_three_four_or_six_arcs() {
    for count in [2, 3, 4, 6] {
        let s = passes(&arcs(10.0, count), &[Vec3::new(1.0, 2.0, 3.0)]);
        assert!(measure::area(&s) > 100.0 * PI);
        assert!(highest(&s) < 3.5);
    }
}

#[test]
fn loops_that_are_not_flat() {
    let (x, y, z) = (Vec3::X * 10.0, Vec3::Y * 20.0, Vec3::Z * 15.0);
    let six = lines(&[Vec3::ZERO, x, x + z, x + y + z, y + z, z]);
    let inside = Vec3::new(5.0, 8.0, 12.0);
    let up = (0..6)
        .map(|i| six[i].start().cross(six[(i + 1) % 6].start()))
        .fold(Vec3::ZERO, |a, b| a + b)
        .unit()
        .unwrap();
    for height in [-2.0, 2.0] {
        passes(&six, &[inside + up * height]);
    }
    let wave = BSpline::interpolate(&[
        Vec3::ZERO,
        Vec3::new(5.0, 0.5, 2.0),
        Vec3::new(13.0, -0.5, -1.0),
        Vec3::X * 20.0,
    ])
    .unwrap();
    let (a, b) = wave.domain();
    let mut spans = vec![Span::new(Curve::BSpline(wave), a, b)];
    let rest = [
        Vec3::X * 20.0,
        Vec3::new(20.0, 15.0, 4.0),
        Vec3::Y * 15.0,
        Vec3::ZERO,
    ];
    spans.extend(rest.windows(2).map(|w| Span::line(w[0], w[1]).unwrap()));
    passes(
        &spans,
        &[Vec3::new(8.0, 7.0, 6.0), Vec3::new(15.0, 9.0, 0.0)],
    );
}

#[test]
fn a_turned_and_moved_lid_is_the_same_lid() {
    let turn = Transform::rotation(Vec3::new(3.0, 1.0, 2.0), Vec3::new(1.0, 2.0, 3.0), 1.1);
    let corners =
        [(0.0, 0.0), (20.0, 0.0), (17.0, 14.0), (2.0, 20.0)].map(|(x, y)| Vec3::new(x, y, 0.0));
    let point = Vec3::new(7.0, 9.0, 4.0);
    let area = measure::area(&passes(&lines(&corners), &[point]));
    let moved = passes(
        &lines(&corners.map(|p| turn.point(p))),
        &[turn.point(point)],
    );
    close(measure::area(&moved), area);
}

#[test]
fn a_lid_thickens_into_a_solid() {
    let s = through(&square(10.0), &[Vec3::new(10.0, 10.0, 12.0)]).unwrap();
    let solid = thicken(&s, 1.0, 0.0, Corners::Rounded, "t").unwrap();
    assert!(check::check(&solid).is_empty());
    assert!(measure::volume(&solid) > 400.0);
}

#[test]
fn points_a_fill_cannot_take() {
    let at = |x: f64, y: f64, z: f64| Vec3::new(x, y, z);
    let flat = square(0.0);
    let refused = |points: &[Vec3]| matches!(through(&flat, points), Err(Error::InvalidInput(_)));
    assert!(refused(&[at(25.0, 10.0, 1.0)]));
    assert!(refused(&[at(20.0, 10.0, 1.0)]));
    assert!(refused(&[at(20.0, 10.0, 0.0)]));
    assert!(refused(&[at(0.0, 0.0, 1.0)]));
    assert!(refused(&[at(5.0, 5.0, 1.0), at(5.0, 5.0, 2.0)]));
    assert!(refused(&[at(f64::NAN, 5.0, 1.0)]));
    assert!(matches!(
        through(&arcs(5.0, 1), &[Vec3::Z]),
        Err(Error::InvalidInput(_))
    ));
    let ell = [
        (0.0, 0.0),
        (20.0, 0.0),
        (20.0, 4.0),
        (4.0, 4.0),
        (4.0, 20.0),
        (0.0, 20.0),
    ];
    let ell = lines(&ell.map(|(x, y)| at(x, y, 0.0)));
    assert!(matches!(
        through(&ell, &[at(2.0, 2.0, 1.0)]),
        Err(Error::Unsupported(_))
    ));
    assert!(matches!(
        through(&flat, &[at(5.0, 5.0, 0.0), at(5.0 + 1e-6, 5.0, 1.0)]),
        Err(Error::Unsupported(_))
    ));
}
