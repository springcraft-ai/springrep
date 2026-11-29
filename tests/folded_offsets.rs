//! Offsets past a face's radius of curvature, where the moved face would loop over itself and the
//! loop is trimmed where it crosses itself (Farouki and Neff, "Analytic properties of plane offset
//! curves", Computer Aided Geometric Design 7, 1990).

use std::f64::consts::PI;

use springrep::{
    check, edit,
    math::{Frame, Vec2},
    measure,
    profile::{NamedSegment, Profile, ProfileLoop, Segment},
    sweep::extrude,
    topo::Brep,
};

/// The ellipse x²/a² + y²/b² ≤ 1 drawn in two halves and extruded from z = 0 up `h`.
fn elliptic_cylinder(a: f64, b: f64, h: f64) -> Brep {
    let half = |start: f64| {
        NamedSegment::new(
            Segment::Ellipse {
                center: Vec2::ZERO,
                rotation: 0.0,
                major: a,
                minor: b,
                start,
                sweep: PI,
            },
            "side",
        )
    };
    let outline = Profile {
        loops: vec![ProfileLoop {
            segments: vec![half(0.0), half(PI)],
        }],
    };
    extrude(&outline, &Frame::WORLD, h, "drum").unwrap()
}

/// The ellipse x²/a² + y²/b² ≤ 1 shrunk by `d`, past its least radius of curvature b²/a: its area
/// and the length of its boundary. The inner parallel q(t) = p(t) − d·n(t), p = (a cos t, b sin t)
/// and n its unit outward normal (b cos t, a sin t)/w with w = √(b² cos² t + a² sin² t), crosses
/// the long axis away from its ends where w = da/b, at sin² t* = ((da/b)² − b²)/(a² − b²); of it
/// the stretches t* ≤ t ≤ π − t* and π + t* ≤ t ≤ 2π − t* bound the shrunk region, the loops past
/// the crossings trimmed. Its area ½∮(x y′ − y x′) and length ∮|q′| by 8-point Gauss–Legendre
/// quadrature over 400 panels of each stretch, with q′ = p′ − d·n′ in closed form.
fn shrunk_ellipse(a: f64, b: f64, d: f64) -> (f64, f64) {
    let t_star = (((d * a / b).powi(2) - b * b) / (a * a - b * b))
        .sqrt()
        .asin();
    let q = |t: f64| {
        let (s, c) = t.sin_cos();
        let w = (b * b * c * c + a * a * s * s).sqrt();
        let dw = (a * a - b * b) * s * c / w;
        let (nx, ny) = (b * c / w, a * s / w);
        let (dnx, dny) = (
            (-b * s * w - b * c * dw) / (w * w),
            (a * c * w - a * s * dw) / (w * w),
        );
        (
            [a * c - d * nx, b * s - d * ny],
            [-a * s - d * dnx, b * c - d * dny],
        )
    };
    let nodes = [
        (0.183_434_642_495_649_8, 0.362_683_783_378_362),
        (0.525_532_409_916_329, 0.313_706_645_877_887_3),
        (0.796_666_477_413_626_7, 0.222_381_034_453_374_5),
        (0.960_289_856_497_536_3, 0.101_228_536_290_376_3),
    ];
    let (mut area, mut length) = (0.0, 0.0);
    for (lo, hi) in [(t_star, PI - t_star), (PI + t_star, 2.0 * PI - t_star)] {
        let panels = 400;
        let h = (hi - lo) / panels as f64;
        for k in 0..panels {
            let mid = lo + h * (k as f64 + 0.5);
            for &(x, w) in &nodes {
                for t in [mid - 0.5 * h * x, mid + 0.5 * h * x] {
                    let (p, dp) = q(t);
                    area += 0.5 * h * w * 0.5 * (p[0] * dp[1] - p[1] * dp[0]);
                    length += 0.5 * h * w * dp[0].hypot(dp[1]);
                }
            }
        }
    }
    (area, length)
}

#[test]
fn an_elliptic_cylinder_shrunk_past_its_curvature_meets_itself_in_sharp_edges() {
    // The ellipse 5, 3 has its least radius of curvature b²/a = 1.8 at the ends of its long axis;
    // shrunk by 2.5 the side's parallel loops there, and the trimmed side meets itself in a vertical
    // edge at each end. The ends move to z = 2.5 and z = 7.5.
    let (a, b, h, d) = (5.0, 3.0, 10.0, 2.5);
    let shrunk = edit::offset(&elliptic_cylinder(a, b, h), -d, "shrunk").unwrap();
    let issues = check::check(&shrunk);
    assert!(issues.is_empty(), "{issues:?}");
    let (section, rim) = shrunk_ellipse(a, b, d);
    let tall = h - 2.0 * d;
    let (volume, area) = (section * tall, 2.0 * section + rim * tall);
    let (v, s) = (measure::volume(&shrunk), measure::area(&shrunk));
    // The trimmed side is fitted to within a tenth of the tolerance, 1e-8 mm, of the true parallel:
    // the section's area can differ by no more than that times its rim, and its rim's length by no
    // more than the angle it turns through times that.
    let fit = 1e-8;
    assert!(
        (v - volume).abs() <= fit * rim * tall + 1e-12 * volume,
        "volume {v} vs {volume}"
    );
    assert!(
        (s - area).abs() <= fit * (2.0 * rim + 4.0 * PI * tall) + 1e-12 * area,
        "area {s} vs {area}"
    );
}
