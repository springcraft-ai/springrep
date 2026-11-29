//! The exact pipe about a plane curve, and the tube of the points near an edge built on it. A tube
//! whose radius is below its spine's radius of curvature has, by Pappus and Guldin's theorem, the
//! disc's area times the spine's length for its volume, and the circle's length times the spine's
//! for its side's area; the lengths are found by Gauss–Legendre quadrature in the test.

use std::f64::consts::{PI, TAU};

use super::tube_along;
use crate::{
    Error, check,
    geom::{BSpline, Curve, Ellipse, Pipe, Surface},
    math::{Frame, Point3, Vec3},
    measure, step,
};

/// The length of `c` over `(a, b)`: five-point Gauss–Legendre on 512 panels to each smooth piece
/// between its breakpoints, where its speed's derivatives jump.
fn length(c: &Curve, (a, b): (f64, f64)) -> f64 {
    let mut cuts = vec![a];
    cuts.extend(c.breakpoints(a, b));
    cuts.push(b);
    cuts.windows(2).map(|w| piece_length(c, (w[0], w[1]))).sum()
}

fn piece_length(c: &Curve, (a, b): (f64, f64)) -> f64 {
    let x = [0.0, 0.5384693101056831, 0.906179845938664];
    let w = [0.5688888888888889, 0.47862867049936647, 0.23692688505618908];
    let panels = 512;
    let mut sum = 0.0;
    for k in 0..panels {
        let (lo, hi) = (
            a + (b - a) * k as f64 / panels as f64,
            a + (b - a) * (k + 1) as f64 / panels as f64,
        );
        let (mid, half) = (0.5 * (lo + hi), 0.5 * (hi - lo));
        for (i, &xi) in x.iter().enumerate() {
            let ts = if xi == 0.0 {
                vec![mid]
            } else {
                vec![mid - half * xi, mid + half * xi]
            };
            for t in ts {
                sum += half * w[i] * c.d1(t).1.norm();
            }
        }
    }
    sum
}

/// The ellipse of semi-axes `a` along x and `b` along y about `(1, 2, 3)`, in a plane tilted off
/// the axes.
fn ellipse(a: f64, b: f64) -> Curve {
    let frame = Frame::new(
        Point3::new(1.0, 2.0, 3.0),
        Vec3::new(0.3, -0.2, 1.0),
        Vec3::new(1.0, 0.5, 0.0),
    )
    .unwrap();
    Curve::Ellipse(Ellipse {
        frame,
        major: a,
        minor: b,
    })
}

fn assert_close(got: f64, want: f64, rel: f64, what: &str) {
    assert!(
        (got - want).abs() <= rel * want.abs(),
        "{what}: {got} vs {want}"
    );
}

#[test]
fn a_pipes_points_lie_at_its_radius_and_project_back_to_their_parameters() {
    let spine = ellipse(10.0, 6.0);
    let pipe = Surface::Pipe(Box::new(Pipe::new(spine.clone(), (0.0, TAU), 1.5).unwrap()));
    for i in 0..7 {
        for j in 0..9 {
            let (u, v) = (0.3 + i as f64 * 0.8, 0.1 + j as f64 * 0.7);
            let p = pipe.eval(u, v);
            let (c, d) = spine.d1(u);
            // At the radius from the spine's point, in the plane square to it there.
            assert!((p.dist(c) - 1.5).abs() <= 1e-12);
            assert!((p - c).dot(d).abs() <= 1e-12 * d.norm());
            // Its normal is the radial direction, out from the spine.
            let n = pipe.normal(u, v);
            assert!(n.dist((p - c) * (1.0 / 1.5)) <= 1e-12);
            let uv = pipe.project(p);
            assert!(
                (uv.x - u).abs() <= 1e-9 && (uv.y - v).abs() <= 1e-9,
                "({u}, {v}) → {uv:?}"
            );
            // A point off the pipe along its normal projects to the same parameters.
            let off = pipe.project(p + n * 0.4);
            assert!((off.x - u).abs() <= 1e-9 && (off.y - v).abs() <= 1e-9);
        }
    }
    // Its derivatives are the point's rates of change.
    let h = 1e-6;
    for (u, v) in [(0.4, 1.1), (2.0, 4.0), (5.5, 0.3)] {
        let (_, su, sv) = pipe.d1(u, v);
        let du = (pipe.eval(u + h, v) - pipe.eval(u - h, v)) * (0.5 / h);
        let dv = (pipe.eval(u, v + h) - pipe.eval(u, v - h)) * (0.5 / h);
        assert!(su.dist(du) <= 1e-6 * su.norm() && sv.dist(dv) <= 1e-6 * sv.norm());
    }
}

#[test]
fn a_tube_about_an_elliptic_arc_holds_the_disc_along_its_length() {
    // The ellipse 10 × 6 bends no tighter than 6²/10 = 3.6, so a tube of radius 1.5 does not fold.
    let spine = ellipse(10.0, 6.0);
    let (r, range) = (1.5, (0.4, 2.9));
    let tube = tube_along(&spine, range, r, "t").unwrap();
    assert!(check::check(&tube).is_empty(), "{:?}", check::check(&tube));
    let len = length(&spine, range);
    assert_close(measure::volume(&tube), PI * r * r * len, 1e-9, "volume");
    assert_close(
        measure::area(&tube),
        2.0 * PI * r * len + 2.0 * PI * r * r,
        1e-9,
        "area",
    );
    // It meshes watertight, its mesh's volume within its area times the deflection.
    let opt = crate::mesh::MeshOptions::new(0.01, 0.2);
    let m = crate::mesh::tessellate(&tube, &opt).unwrap();
    let solid = tube.solid_ids().next().unwrap();
    let rep = crate::mesh::report(&tube, &m, solid);
    assert!(rep.watertight(), "{rep:?}");
    let want = PI * r * r * len;
    assert!((rep.volume.abs() - want).abs() <= measure::area(&tube) * 0.01);
}

#[test]
fn a_tube_about_a_whole_ellipse_closes_on_itself() {
    let spine = ellipse(10.0, 6.0);
    let r = 1.5;
    let tube = tube_along(&spine, (0.0, TAU), r, "t").unwrap();
    assert!(check::check(&tube).is_empty(), "{:?}", check::check(&tube));
    assert_eq!(tube.face_count(), 1);
    let len = length(&spine, (0.0, TAU));
    assert_close(measure::volume(&tube), PI * r * r * len, 1e-9, "volume");
    assert_close(measure::area(&tube), 2.0 * PI * r * len, 1e-9, "area");
}

#[test]
fn a_tube_about_a_plane_spline_holds_the_disc_along_its_length() {
    // A cubic in the plane z = 2 that bends gently: its control polygon turns little.
    let p = |x: f64, y: f64| Vec3::new(x, y, 2.0);
    let knots = vec![0.0, 0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0, 1.0];
    let ctrl = vec![p(0., 0.), p(4., 1.), p(8., 3.), p(12., 3.), p(16., 1.)];
    let spine = Curve::BSpline(BSpline::new(3, knots, ctrl).unwrap());
    let r = 0.5;
    let tube = tube_along(&spine, (0.0, 1.0), r, "t").unwrap();
    assert!(check::check(&tube).is_empty(), "{:?}", check::check(&tube));
    let len = length(&spine, (0.0, 1.0));
    assert_close(measure::volume(&tube), PI * r * r * len, 1e-9, "volume");
}

#[test]
fn a_tube_wider_than_its_spines_bend_is_refused() {
    // The ellipse 10 × 2 bends to a radius of 2²/10 = 0.4 at the ends of its long axis.
    let spine = ellipse(10.0, 2.0);
    assert!(matches!(
        tube_along(&spine, (0.0, TAU), 1.0, "t"),
        Err(Error::Unsupported(_))
    ));
    assert!(tube_along(&spine, (0.0, TAU), 0.3, "t").is_ok());
    // A curve off every plane has no pipe.
    let knots = vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0];
    let twisted = vec![
        Vec3::new(0., 0., 0.),
        Vec3::new(1., 0., 1.),
        Vec3::new(2., 1., 0.),
        Vec3::new(3., 0., 1.),
    ];
    let spine = Curve::BSpline(BSpline::new(3, knots, twisted).unwrap());
    assert!(matches!(
        tube_along(&spine, (0.0, 1.0), 0.1, "t"),
        Err(Error::Unsupported(_))
    ));
}

#[test]
fn a_tube_written_to_step_reads_back_within_the_tolerance() {
    let spine = ellipse(10.0, 6.0);
    let tube = tube_along(&spine, (0.4, 2.9), 1.5, "t").unwrap();
    let text = step::write(&tube, "tube").unwrap();
    let back = step::read_part(text.as_bytes(), "tube").unwrap();
    assert!(check::check(&back).is_empty(), "{:?}", check::check(&back));
    // The pipe is written as a bicubic within a tenth of the tolerance of it.
    assert_close(
        measure::volume(&back),
        measure::volume(&tube),
        1e-7,
        "volume",
    );
    assert_close(measure::area(&back), measure::area(&tube), 1e-7, "area");
}

#[test]
fn a_tube_about_a_spine_that_comes_back_near_itself_is_built_only_clear_of_itself() {
    // The Ω's legs pass about 0.36 apart near its pinch (the cubic through its points overshoots
    // the 0.6 they are drawn at), with the whole loop, some 28 long, between those points along
    // it; it bends no tighter than its bound, 0.54.
    let spine = omega(0.6);
    let Curve::BSpline(s) = &spine else {
        unreachable!("a spline")
    };
    let range = s.domain();
    let least = super::least_bend_radius(&spine, range, Vec3::Z).unwrap();
    assert!(least > 0.25, "{least}");
    // A tube of radius 0.25 bends well within the spine's curvature but meets itself across the
    // pinch: refused for that.
    let Err(Error::Unsupported(why)) = tube_along(&spine, range, 0.25, "t") else {
        panic!("built")
    };
    assert!(why.contains("comes back within twice"), "{why}");
    // One of radius 0.15 clears it, and holds the disc along the spine's length.
    let r = 0.15;
    let tube = tube_along(&spine, range, r, "t").unwrap();
    assert!(check::check(&tube).is_empty(), "{:?}", check::check(&tube));
    let len = length(&spine, range);
    assert_close(measure::volume(&tube), PI * r * r * len, 1e-9, "volume");
}

/// An Ω in the plane z = 0: legs coming in from (∓12, −6), pinching to `gap` apart at the origin,
/// and a loop of radius 5 about (0, 6) between them; the cubic through points along it.
fn omega(gap: f64) -> Curve {
    let mut pts = vec![Point3::new(-12.0, -6.0, 0.0), Point3::new(-6.0, -3.0, 0.0)];
    pts.push(Point3::new(-0.5 * gap, 0.0, 0.0));
    let k = 16;
    for i in 0..=k {
        let a = -std::f64::consts::FRAC_PI_2 - 0.35 - (TAU - 0.7) * i as f64 / k as f64;
        pts.push(Point3::new(5.0 * a.cos(), 6.0 + 5.0 * a.sin(), 0.0));
    }
    pts.push(Point3::new(0.5 * gap, 0.0, 0.0));
    pts.push(Point3::new(6.0, -3.0, 0.0));
    pts.push(Point3::new(12.0, -6.0, 0.0));
    Curve::BSpline(BSpline::interpolate(&pts).unwrap())
}
