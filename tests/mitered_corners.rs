//! Constant rounds meeting at a sharp upright. Integrate horizontal slices, independently
//! of the construction of the blend surfaces and the curve where they meet.

use springrep::{
    blend::{
        EdgeName, Edges, FilletOptions, Radius, chamfer, chamfer_edges, fillet, fillet_edges,
        fillet_radii, fillet_with,
    },
    boolean::union,
    check, edit,
    math::{Frame, Vec2, Vec3},
    measure, pick,
    profile::{NamedSegment, Profile},
    sweep::extrude,
    topo::Brep,
};
use std::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI};

type Blend = fn(&Brep, &[(&str, &str)], f64, &str) -> springrep::Result<Brep>;

fn verify(b: &Brep, volume: f64, area: f64) {
    let issues = check::check(b);
    assert!(issues.is_empty(), "{issues:?}");
    for (got, want) in [(measure::volume(b), volume), (measure::area(b), area)] {
        assert!((got - want).abs() < 1e-9 * want, "{got} against {want}");
    }
}

fn defaults(b: &Brep, pairs: &[(&str, &str)], points: &[Vec3], volume: f64, area: f64) {
    let ids: Vec<_> = points
        .iter()
        .map(|&p| {
            let (e, d) = measure::edge_at(b, p).unwrap();
            assert!(d < 1e-9);
            e
        })
        .collect();
    let names: Vec<_> = pairs
        .iter()
        .map(|&(a, b)| EdgeName { a, b, exact: true })
        .collect();
    verify(&fillet(b, pairs, 1., "f").unwrap(), volume, area);
    verify(&fillet_edges(b, &ids, 1., "f").unwrap(), volume, area);
    for edges in [Edges::Names(&names), Edges::Ids(&ids)] {
        let out = fillet_with(
            b,
            edges,
            Radius::Constant(1.),
            &FilletOptions::default(),
            "f",
        )
        .unwrap();
        verify(&out, volume, area);
    }
}

// At distance z from the horizontal face a unit round reaches w = 1 - √(2z - z²).
// Integrals of w and w² for z in [0,1], and of w along the quarter arc.
const STRIP: f64 = 1. - FRAC_PI_4;
const SQUARE: f64 = 5. / 3. - FRAC_PI_2;
const ARC: f64 = FRAC_PI_2 - 1.;

#[test]
fn the_two_inner_walls_of_an_l_keep_a_square_corner() {
    let p = [
        (-10., -10.),
        (10., -10.),
        (10., 0.),
        (2., 0.),
        (2., 10.),
        (-10., 10.),
    ]
    .map(|(x, y)| Vec2::new(x, y));
    let l = Profile::polygon(&p, &["a", "b", "c", "d", "e", "f"]);
    let b = extrude(&l, &Frame::WORLD, 10., "l").unwrap();
    // Remove two strips and their square, two end sections, the top footprint and two
    // wall strips. The two cylinders together run 18 + 2w along the arc.
    let volume = 3200. - 18. * STRIP - SQUARE;
    let area = 1440. - 2. * STRIP - 19. - 18. + 18. * FRAC_PI_2 + 2. * ARC;
    let points = [Vec3::new(6., 0., 10.), Vec3::new(2., 5., 10.)];
    defaults(
        &b,
        &[("l.end", "l.c"), ("l.end", "l.d")],
        &points,
        volume,
        area,
    );
    // Radii a < b: the smaller miter takes the square. The step between the
    // end sections adds (b²-a²) STRIP, leaving a net loss of 2a² STRIP.
    let (a, big) = (0.5_f64, 0.8);
    let volume = 3200. - (8. * a * a + 10. * big * big) * STRIP - a.powi(3) * SQUARE;
    let area =
        1440. + (8. * a + 10. * big) * (FRAC_PI_2 - 2.) + a * a * (2. * ARC - 1. - 2. * STRIP);
    let [i, j] = points.map(|p| measure::edge_at(&b, p).unwrap().0);
    let names = ["l.c", "l.d"].map(|a| EdgeName {
        a,
        b: "l.end",
        exact: true,
    });
    let named = fillet_with(
        &b,
        Edges::Names(&names),
        Radius::PerEdge(&[a, big]),
        &FilletOptions::default(),
        "f",
    )
    .unwrap();
    verify(&named, volume, area);
    verify(
        &fillet_radii(&b, &[(j, big), (i, a)], "f").unwrap(),
        volume,
        area,
    );
}

#[test]
fn the_larger_round_continues_around_a_distant_tangent_arc() {
    // The far corner can be swallowed by both radii, just the larger one,
    // or neither. The only change from two independent cuts is at the L.
    for r in [0.25, 0.6, 0.8, 2.] {
        let line = |[x, y]: [f64; 2], [u, v]: [f64; 2], name| {
            NamedSegment::line(Vec2::new(x, y), Vec2::new(u, v), name)
        };
        let p = Profile::outline(vec![
            line([-10., -10.], [10., -10.], "a"),
            line([10., -10.], [10., 0.], "b"),
            line([10., 0.], [2., 0.], "c"),
            line([2., 0.], [2., 10. - r], "d"),
            NamedSegment::arc(Vec2::new(2. - r, 10. - r), r, 0., FRAC_PI_2, "arc"),
            line([2. - r, 10.], [-10., 10.], "e"),
            line([-10., 10.], [-10., -10.], "f"),
        ]);
        let b = extrude(&p, &Frame::WORLD, 10., "l").unwrap();
        let [i, j] = [Vec3::new(6., 0., 10.), Vec3::new(2., 2., 10.)]
            .map(|p| measure::edge_at(&b, p).unwrap().0);
        let small = fillet_edges(&b, &[i], 0.5, "s").unwrap();
        let big = fillet_edges(&b, &[j], 0.8, "b").unwrap();
        let both = fillet_radii(&b, &[(i, 0.5), (j, 0.8)], "f").unwrap();
        // Replace the two exposed end sections with the step between
        // them, extend both cylinders, and remove the square on the top.
        let volume =
            measure::volume(&small) + measure::volume(&big) - measure::volume(&b) - 0.125 * SQUARE;
        let area = measure::area(&small) + measure::area(&big) - measure::area(&b)
            + 0.25 * (2. * ARC - 1. - 2. * STRIP);
        verify(&both, volume, area);
    }
}

fn on_plate(post: &Brep) -> Brep {
    let plate = extrude(
        &Profile::rect(Vec2::ZERO, 30., 30.),
        &Frame::WORLD,
        -3.,
        "plate",
    )
    .unwrap();
    union(&plate, post).unwrap()
}

#[test]
fn a_short_foot_still_extends_outward_to_the_miter() {
    // The short edge is only half the radius but the miter lies beyond it, not on it.
    let post = extrude(
        &Profile::rect(Vec2::ZERO, 5., 0.5),
        &Frame::WORLD,
        5.,
        "post",
    )
    .unwrap();
    let b = on_plate(&post);
    let volume = 2700. + 5. * 0.5 * 5. + 5.5 * STRIP + SQUARE;
    // Two exposed end sections, two cylinders extended by w, minus the covered
    // plate footprint and the strips on the walls.
    let area = 2160. + 11. * 5. + 2. * STRIP + 5.5 * FRAC_PI_2 + 2. * ARC - 6.5 - 5.5;
    // The bevel adds two triangular ends and a diagonal of length √2
    // along the two edges extended by 1-z. Its corner volume is ∫(1-z)² dz.
    let bevel = springrep::blend::chamfer(
        &b,
        &[("post.u_max", "plate.start"), ("post.v_max", "plate.start")],
        1.,
        "c",
    )
    .unwrap();
    verify(
        &bevel,
        2712.5 + 5.5 / 2. + 1. / 3.,
        2215. + 1. + 6.5 * 2f64.sqrt() - 6.5 - 5.5,
    );
    defaults(
        &b,
        &[("post.u_max", "plate.start"), ("post.v_max", "plate.start")],
        &[Vec3::new(2.5, 0., 0.), Vec3::new(0., 0.25, 0.)],
        volume,
        area,
    );
}

#[test]
fn unequal_sides_of_a_triangle_meet_at_three_different_angles() {
    let p = [(0., 0.), (8., 0.), (0., 6.)].map(|(x, y)| Vec2::new(x, y));
    let tri = Profile::polygon(&p, &["a", "b", "c"]);
    let b = on_plate(&extrude(&tri, &Frame::WORLD, 5., "post").unwrap());
    // A parallel triangle w out has inradius 2 + w, hence area 6(2 + w)² and
    // perimeter 12(2 + w). The three new patches have that perimeter along the arc.
    let volume = 2700. + 24. * 5. + 24. * STRIP + 6. * SQUARE;
    let area = 2160. + 24. * 5. - 30. - 24. + 24. * FRAC_PI_2 + 12. * ARC;
    defaults(
        &b,
        &[
            ("post.a", "plate.start"),
            ("post.b", "plate.start"),
            ("post.c", "plate.start"),
        ],
        &[
            Vec3::new(4., 0., 0.),
            Vec3::new(4., 3., 0.),
            Vec3::new(0., 3., 0.),
        ],
        volume,
        area,
    );
}

#[test]
fn a_drafted_post_meets_the_plate_in_four_mitered_rounds() {
    let post = extrude(
        &Profile::rect(Vec2::ZERO, 8., 8.),
        &Frame::WORLD,
        5.,
        "post",
    )
    .unwrap();
    let walls = ["post.u_min", "post.u_max", "post.v_min", "post.v_max"];
    let faces: Vec<_> = walls
        .iter()
        .flat_map(|name| pick::faces_named(&post, name))
        .collect();
    let slope: f64 = 0.2;
    let post = edit::draft(&post, &faces, &Frame::WORLD, slope.atan()).unwrap();
    let b = on_plate(&post);
    // At z the square's side is 8 - 2 slope z. Up to tangency at h replace it
    // by 8 + 2(c - √(2z - z²)), c the center's distance past the bottom edge.
    let scale = slope.hypot(1.);
    let c = scale - slope;
    let theta = FRAC_PI_2 - slope.atan();
    let h = 1. - theta.cos();
    let side = 8. + 2. * c;
    // ∫√(2z - z²) dz from 0 to h is the circular segment below.
    let segment = (theta - theta.sin() * theta.cos()) / 2.;
    let rounded = side * side * h - 4. * side * segment + 4. * (h * h - h.powi(3) / 3.);
    let top = 8. - 2. * slope * h;
    let frustum = |a: f64, b: f64, z: f64| z * (a * a + a * b + b * b) / 3.;
    let volume = 2700. + rounded + frustum(top, 6., 5. - h);
    // Exposed plate, top, remaining sloped walls and the perimeter along the arc.
    let area = 2160. - side * side
        + 36.
        + 2. * (top + 6.) * (5. - h) * scale
        + 4. * (side * theta - 2. * h);
    defaults(
        &b,
        &walls.map(|s| (s, "plate.start")),
        &[
            Vec3::new(-4., 0., 0.),
            Vec3::new(4., 0., 0.),
            Vec3::new(0., -4., 0.),
            Vec3::new(0., 4., 0.),
        ],
        volume,
        area,
    );
}

#[test]
fn a_cylindrical_wall_meets_a_flat_back_at_right_and_acute_angles() {
    for angle in [0., PI / 6., PI / 4.] {
        circular_segment(angle);
    }
}

fn circular_segment(angle: f64) {
    let (x, h) = (4. * angle.cos(), 4. * angle.sin());
    let profile = Profile::outline(vec![
        NamedSegment::arc(Vec2::ZERO, 4., angle, PI - 2. * angle, "arc"),
        NamedSegment::line(Vec2::new(-x, h), Vec2::new(x, h), "back"),
    ]);
    let b = on_plate(&extrude(&profile, &Frame::WORLD, 5., "post").unwrap());
    let pairs = [("post.arc", "plate.start"), ("post.back", "plate.start")];
    // At z = 1 - cos t the disk of radius 4 + w is clipped at y = h-w,
    // w = 1 - sin t. Integrate its area in z and perimeter along the arc.
    let section = |w: f64| {
        let r = 4. + w;
        let w = w - h;
        let half = FRAC_PI_2 + (w / r).asin();
        let x = (r * r - w * w).sqrt();
        (r * r * half + w * x, 2. * (r * half + x))
    };
    let integral = |f: &dyn Fn(f64) -> f64| {
        let dt = FRAC_PI_2 / 512.;
        (0..512)
            .map(|i| {
                let t = i as f64 * dt;
                dt * (f(t) + 4. * f(t + dt / 2.) + f(t + dt)) / 6.
            })
            .sum::<f64>()
    };
    let volume = 2700. + 4. * section(0.).0 + integral(&|t| section(1. - t.sin()).0 * t.sin());
    let area = 2160. - section(1.).0
        + section(0.).0
        + 4. * section(0.).1
        + integral(&|t| section(1. - t.sin()).1);
    defaults(
        &b,
        &pairs,
        &[Vec3::new(0., 4., 0.), Vec3::new(0., h, 0.)],
        volume,
        area,
    );
}

/// Simpson's rule for `f` over [0, 1].
fn unit_integral(f: impl Fn(f64) -> f64) -> f64 {
    let du = 1. / 512.;
    (0..512)
        .map(|i| {
            let u = i as f64 * du;
            du * (f(u) + 4. * f(u + du / 2.) + f(u + du)) / 6.
        })
        .sum()
}

/// The volume and area of a prism `h` high with a blend of size `t` round its top. `section`
/// gives the area and perimeter of its outline moved in by w. At depth z a chamfer has moved in
/// w = t - z, and a round w = t(1 - sin a) at z = t(1 - cos a); the blend's own area is the
/// perimeter's integral along its section, as at each depth all its faces have one slope.
fn blended_prism(h: f64, t: f64, round: bool, section: impl Fn(f64) -> (f64, f64)) -> (f64, f64) {
    let at = |u: f64| {
        if round {
            let sin = (u * FRAC_PI_2).sin();
            (section(t * (1. - sin)), FRAC_PI_2 * sin, FRAC_PI_2)
        } else {
            (section(t * (1. - u)), 1., 2_f64.sqrt())
        }
    };
    let (area, around) = section(0.);
    let volume = (h - t) * area
        + t * unit_integral(|u| {
            let ((area, _), dz, _) = at(u);
            area * dz
        });
    let skin = area
        + section(t).0
        + (h - t) * around
        + t * unit_integral(|u| {
            let ((_, around), _, along) = at(u);
            around * along
        });
    (volume, skin)
}

#[test]
fn overlapping_discs_meet_in_a_miter_at_both_inward_corners() {
    // Past an inward corner between two bumps the contacts turn away from each other and meet
    // farther on than two lines at the corner's angle would. The centers run from nearly one
    // to nearly as far apart as the contacts still meet, and the radii are equal or not.
    let block = springrep::primitive::block(
        &Frame::WORLD.translated(Vec3::new(-20., -20., -3.)),
        Vec3::new(60., 40., 8.),
        "block",
    )
    .unwrap();
    for (r, s, d, sizes) in [
        (10., 10., 0.5, [0.1, 1., 4.]),
        (10., 10., 12., [0.1, 1., 3.]),
        (10., 10., 15., [0.1, 1., 2.4]),
        (10., 10., 19., [0.01, 0.1, 0.49]),
        (10., 5., 6., [0.1, 1., 4.]),
        (10., 5., 13., [0.1, 0.5, 0.9]),
    ] {
        // Half the angle each disc's part inside the other spans at its center.
        let halves = |r: f64, s: f64| {
            let x = (d * d + r * r - s * s) / (2. * d);
            [(x / r).acos(), ((d - x) / s).acos()]
        };
        let [a, b] = halves(r, s);
        let outline = Profile::outline(vec![
            NamedSegment::arc(Vec2::ZERO, r, a, 2. * (PI - a), "one"),
            NamedSegment::arc(Vec2::new(d, 0.), s, b - PI, 2. * (PI - b), "two"),
        ]);
        let body = extrude(&outline, &Frame::WORLD, 5., "p").unwrap();
        let pocket = springrep::boolean::difference(&block, &body).unwrap();
        let section = |w: f64| {
            let (r, s) = (r - w, s - w);
            let [a, b] = halves(r, s);
            let part = |r: f64, a: f64| r * r * (PI - a + a.sin() * a.cos());
            (part(r, a) + part(s, b), 2. * (r * (PI - a) + s * (PI - b)))
        };
        let rim = [("p.end", "p.one"), ("p.end", "p.two")];
        let turned = [rim[1], rim[0]];
        for t in sizes {
            let (volume, area) = blended_prism(5., t, false, section);
            verify(&chamfer(&body, &rim, t, "c").unwrap(), volume, area);
            verify(&chamfer(&body, &turned, t, "c").unwrap(), volume, area);
            let (volume, area) = blended_prism(5., t, true, section);
            verify(&fillet(&body, &rim, t, "f").unwrap(), volume, area);
            verify(&fillet(&body, &turned, t, "f").unwrap(), volume, area);
            // The floor of the pocket the body leaves: the same solid is missing, open on top.
            let floor = [("p.start", "p.one"), ("p.start", "p.two")];
            verify(
                &fillet(&pocket, &floor, t, "f").unwrap(),
                60. * 40. * 8. - volume,
                2. * (60. * 40. + 60. * 8. + 40. * 8.) + area - 2. * section(0.).0,
            );
        }
    }
    // Discs of 10 whose centers are 15 apart: rounds of 2.5 touch on the top, and larger ones pass.
    let a = 0.75_f64.acos();
    let outline = Profile::outline(vec![
        NamedSegment::arc(Vec2::ZERO, 10., a, 2. * (PI - a), "one"),
        NamedSegment::arc(Vec2::new(15., 0.), 10., a - PI, 2. * (PI - a), "two"),
    ]);
    let body = extrude(&outline, &Frame::WORLD, 5., "p").unwrap();
    let rim = [("p.end", "p.one"), ("p.end", "p.two")];
    for made in [
        fillet(&body, &rim, 2.51, "f"),
        chamfer(&body, &rim, 2.51, "c"),
    ] {
        assert!(matches!(made, Err(springrep::Error::Unsupported(_))));
    }
}

#[test]
fn a_blend_round_a_disc_with_a_narrow_tab_stops_short_of_its_other_end() {
    // The rim's arc is most of a circle: swept much past the miter with one side of the tab, its
    // strip would come round to the other side's.
    for (y, sizes) in [(2., [0.5, 1.5, 1.9]), (6., [1., 4., 4.9])] {
        let x = (100_f64 - y * y).sqrt();
        let a = (y / 10.).asin();
        let line = |a: [f64; 2], b: [f64; 2], name| {
            NamedSegment::line(Vec2::new(a[0], a[1]), Vec2::new(b[0], b[1]), name)
        };
        let outline = Profile::outline(vec![
            NamedSegment::arc(Vec2::ZERO, 10., a, 2. * (PI - a), "disc"),
            line([x, -y], [16., -y], "near"),
            line([16., -y], [16., y], "tip"),
            line([16., y], [x, y], "far"),
        ]);
        let body = extrude(&outline, &Frame::WORLD, 5., "p").unwrap();
        // The disc, and the tab less its part in the disc.
        let section = |w: f64| {
            let (r, x, y) = (10. - w, 16. - w, y - w);
            let (a, across) = ((y / r).asin(), (r * r - y * y).sqrt());
            (
                r * r * (PI - a) + y * (2. * x - across),
                2. * (r * (PI - a) + y + x - across),
            )
        };
        let rim = ["p.disc", "p.near", "p.tip", "p.far"].map(|side| ("p.end", side));
        for t in sizes {
            let (volume, area) = blended_prism(5., t, false, section);
            verify(&chamfer(&body, &rim, t, "c").unwrap(), volume, area);
            let (volume, area) = blended_prism(5., t, true, section);
            verify(&fillet(&body, &rim, t, "f").unwrap(), volume, area);
        }
    }
}

#[test]
fn two_round_bumps_meet_at_an_inward_corner() {
    let v = Vec2::new;
    let c = 1_f64;
    let w = 5. + c;
    let a = FRAC_PI_2 + (c / 5.).asin();
    let profile = Profile::outline(vec![
        NamedSegment::line(v(-w, -10.), v(w, -10.), "back"),
        NamedSegment::line(v(w, -10.), v(w, 0.), "right"),
        NamedSegment::arc(v(c, 0.), 5., 0., a, "one"),
        NamedSegment::arc(v(-c, 0.), 5., PI - a, a, "two"),
        NamedSegment::line(v(-w, 0.), v(-w, -10.), "left"),
    ]);
    let b = extrude(&profile, &Frame::WORLD, 5., "p").unwrap();
    let rim = ["p.back", "p.right", "p.one", "p.two", "p.left"].map(|side| ("p.end", side));
    // The two contacts of radius 4 meet above the line of centers.
    let tip = Vec3::new(0., (16. - c * c).sqrt(), 5.);
    for blend in [chamfer, fillet] {
        let out = blend(&b, &rim, 1., "f").unwrap();
        assert!(check::check(&out).is_empty());
        assert!(
            out.vertex_ids()
                .any(|v| out.vertex(v).point.dist(tip) < 1e-7)
        );
    }
}

/// A plate 30 wide and 10 deep whose far side, y = 0, has a bump of radius 5 about (0, `c`), and the
/// area and perimeter of its outline moved in by w.
fn plate_with_a_bump(c: f64) -> (Brep, impl Fn(f64) -> (f64, f64)) {
    let v = Vec2::new;
    let x = (25. - c * c).sqrt();
    let a = (-c).atan2(x);
    let profile = Profile::outline(vec![
        NamedSegment::line(v(-15., -10.), v(15., -10.), "near"),
        NamedSegment::line(v(15., -10.), v(15., 0.), "right"),
        NamedSegment::line(v(15., 0.), v(x, 0.), "far"),
        NamedSegment::arc(v(0., c), 5., a, PI - 2. * a, "bump"),
        NamedSegment::line(v(-x, 0.), v(-15., 0.), "beyond"),
        NamedSegment::line(v(-15., 0.), v(-15., -10.), "left"),
    ]);
    let section = move |w: f64| {
        // The arc's part past the far side, which is `h` below its center.
        let (r, h) = (5. - w, c + w);
        let half = FRAC_PI_2 + (h / r).asin();
        let x = (r * r - h * h).sqrt();
        let (width, depth) = (30. - 2. * w, 10. - 2. * w);
        (
            width * depth + r * r * half + h * x,
            2. * (width + depth + r * half - x),
        )
    };
    let plate = extrude(&profile, &Frame::WORLD, 5., "p").unwrap();
    (plate, section)
}

const PLATE_WITH_A_BUMP: [(&str, &str); 6] = [
    ("p.near", "p.end"),
    ("p.right", "p.end"),
    ("p.far", "p.end"),
    ("p.bump", "p.end"),
    ("p.beyond", "p.end"),
    ("p.left", "p.end"),
];

#[test]
fn a_round_bump_meets_a_straight_side_at_an_inward_corner() {
    // The far side's contact meets the bump's twice, once by each corner. At c = -4.9 the corner
    // turns by 11°, at 4 by 143°.
    for (c, sizes) in [
        (-4.9, [0.1, 1., 4.]),
        (-3., [0.1, 1., 3.9]),
        (0., [0.1, 1., 2.4]),
        (1., [0.1, 1., 1.9]),
        (4., [0.1, 0.3, 0.45]),
    ] {
        let (b, section) = plate_with_a_bump(c);
        for t in sizes {
            for (round, blend) in [(false, chamfer as Blend), (true, fillet)] {
                let out = blend(&b, &PLATE_WITH_A_BUMP, t, "f")
                    .unwrap_or_else(|e| panic!("{c}, {t}, {round}: {e}"));
                let (volume, area) = blended_prism(5., t, round, &section);
                verify(&out, volume, area);
            }
        }
    }
}

#[test]
fn a_bore_by_the_corner_of_a_bump_and_a_straight_side_cuts_the_miter() {
    // The contacts of a unit blend, y = -1 and a circle of radius 4 about the origin, meet at
    // (±√15, -1), and the corner is at (5, 0). The region between them stops at x = 0.
    let (plate, _) = plate_with_a_bump(0.);
    let tip = 15_f64.sqrt();
    for (x, y, room) in [
        (4.3, -0.6, false),
        (tip, -1.04, false),
        (tip - 0.04, -1., false),
        (tip - 0.06, -1.06, true),
        (0., -1.1, true),
        (0., 3.9, true),
    ] {
        let start = Frame::WORLD.translated(Vec3::new(x, y, -1.));
        let bore = springrep::primitive::cylinder(&start, 0.05, 10., "bore").unwrap();
        let b = springrep::boolean::difference(&plate, &bore).unwrap();
        for blend in [chamfer as Blend, fillet] {
            let cut = blend(&b, &PLATE_WITH_A_BUMP, 1., "f");
            if room {
                // The bore takes its own prism, and swaps two disks for its wall.
                let whole = blend(&plate, &PLATE_WITH_A_BUMP, 1., "f").unwrap();
                verify(
                    &cut.unwrap(),
                    measure::volume(&whole) - 5. * PI * 0.0025,
                    measure::area(&whole) + 0.1 * PI * (5. - 0.05),
                );
            } else {
                assert!(
                    matches!(cut, Err(springrep::Error::Unsupported(why)) if why.contains("rim")),
                    "{x}, {y}"
                );
            }
        }
    }
}

/// A disc of radius 10 and a bar 12 wide run off it to x = `far`, as an outline: the bar's sides
/// meet the disc at (8, ±6), across uprights bent the other way from the edges round the outline.
fn disc_and_bar(far: f64) -> Profile {
    let a = 6_f64.atan2(8.);
    let [p, q, r, s] = [(8., -6.), (far, -6.), (far, 6.), (8., 6.)].map(|(x, y)| Vec2::new(x, y));
    Profile::outline(vec![
        NamedSegment::arc(Vec2::ZERO, 10., a, 2. * (PI - a), "disc"),
        NamedSegment::line(p, q, "right"),
        NamedSegment::line(q, r, "far"),
        NamedSegment::line(r, s, "left"),
    ])
}

/// What one side of the bar runs up to.
#[derive(Clone, Copy)]
enum Stop {
    /// A block from x = 18 as wide as the bar, its upright rounded by this, no less than the
    /// blend, or sharp at 0.
    Block(f64),
    /// A round post, or a round hole, of this radius about (18 + radius, 0).
    Round(f64),
    /// The bar's own end at x = 30, blended with the rest.
    End,
}

impl Stop {
    /// With the bar's side `w` in from y = 6: how far out it runs, the area between it and the
    /// axis from x = 0, and how much of the stop's outline that uncovers.
    fn at(self, w: f64) -> [f64; 3] {
        let q = 6. - w;
        match self {
            Stop::Block(rho) => {
                if rho == 0. {
                    return [18., 18. * q, w];
                }
                let u = q - (6. - rho);
                let (turn, back) = ((u / rho).asin(), (rho * rho - u * u).sqrt());
                let under = rho * u - 0.5 * (rho * rho * turn + u * back);
                [18. + rho - back, 18. * q + under, rho * (FRAC_PI_2 - turn)]
            }
            Stop::Round(r) => {
                let (turn, back) = ((q / r).asin(), (r * r - q * q).sqrt());
                let under = (18. + r) * q - 0.5 * (r * r * turn + q * back);
                [18. + r - back, under, r * ((6. / r).asin() - turn)]
            }
            Stop::End => [30. - w, (30. - w) * q, 0.],
        }
    }
}

/// What a blend of `r` round the top of [`disc_and_bar`] takes, and what it changes the area by. At
/// the height where it stands `w` in from the walls it leaves the disc of radius 10 - w and the bar
/// between y = ±(6 - w), up to the stops. The blend's own area is the length of that outline along
/// the section, and the walls lose the outline they had over the height `r`.
fn round_disc_and_bar(r: f64, round: bool, stops: [Stop; 2]) -> (f64, f64) {
    let slice = |w: f64| {
        let (s, q) = (10. - w, 6. - w);
        let (turn, x) = ((q / s).asin(), (s * s - q * q).sqrt());
        let ends = stops.map(|stop| stop.at(w));
        let mut area = s * s * (PI - turn) - q * x;
        let mut edge = 2. * s * (PI - turn);
        let mut bared = 0.;
        for [out, under, clear] in ends {
            area += under;
            edge += out - x;
            bared += clear;
        }
        if let Stop::End = stops[0] {
            edge += 2. * q;
        }
        [area, edge, bared]
    };
    let whole = slice(0.);
    // How far in, and how fast the height and the length along the section run, for t in [0, 1].
    // A bevel's inset is t² of it, as an upright's outline clears by the root of the inset.
    let along = |t: f64| {
        if round {
            let (sin, turn) = ((FRAC_PI_2 * t).sin(), FRAC_PI_2 * r);
            [r * (1. - sin), turn * sin, turn]
        } else {
            [r * t * t, 2. * r * t, 8_f64.sqrt() * r * t]
        }
    };
    let volume = simpson(|t| {
        let [w, dz, _] = along(t);
        (whole[0] - slice(w)[0]) * dz
    });
    let blend = simpson(|t| {
        let [w, dz, ds] = along(t);
        let [_, edge, bared] = slice(w);
        edge * ds + bared * dz
    });
    (volume, blend + slice(r)[0] - whole[0] - r * whole[1])
}

/// The integral of `f` over [0, 1], by Simpson's rule.
fn simpson(f: impl Fn(f64) -> f64) -> f64 {
    const N: usize = 1024;
    let at = |i: usize| f(i as f64 / N as f64);
    let inner: f64 = (1..N).map(|i| [2., 4.][i % 2] * at(i)).sum();
    (at(0) + inner + at(N)) / (3 * N) as f64
}

#[test]
fn a_bar_s_blends_miter_at_a_disc_and_end_on_a_rounded_upright() {
    let line = |a: [f64; 2], b: [f64; 2], name| {
        NamedSegment::line(Vec2::new(a[0], a[1]), Vec2::new(b[0], b[1]), name)
    };
    let plate = extrude(&disc_and_bar(26.), &Frame::WORLD, 12., "p").unwrap();
    // Both uprights rounded, by more than the blend and by as much, or one of them, or a post.
    for (stops, sizes) in [
        ([Stop::Block(2.); 2], [0.4, 2.]),
        ([Stop::Block(1.), Stop::Block(0.)], [0.4, 1.]),
        ([Stop::Round(8.); 2], [0.4, 1.5]),
    ] {
        let block = match stops {
            [Stop::Block(a), Stop::Block(b)] => {
                let mut outline = vec![
                    line([18. + b, -6.], [30., -6.], "right"),
                    line([30., -6.], [30., 6.], "far"),
                    line([30., 6.], [18. + a, 6.], "left"),
                    NamedSegment::arc(Vec2::new(18. + a, 6. - a), a, FRAC_PI_2, FRAC_PI_2, "up"),
                    line([18., 6. - a], [18., b - 6.], "near"),
                ];
                if b > 0. {
                    let center = Vec2::new(18. + b, b - 6.);
                    outline.push(NamedSegment::arc(center, b, PI, FRAC_PI_2, "low"));
                }
                Profile::outline(outline)
            }
            _ => Profile::named_circle(Vec2::new(26., 0.), 16., "side"),
        };
        let body = union(&plate, &extrude(&block, &Frame::WORLD, 16., "b").unwrap()).unwrap();
        let (volume, area) = (measure::volume(&body), measure::area(&body));
        let edges = ["p.right", "p.disc", "p.left"].map(|side| ("p.end", side));
        for r in sizes {
            let (taken, changed) = round_disc_and_bar(r, true, stops);
            let b = fillet(&body, &edges, r, "f").unwrap();
            verify(&b, volume - taken, area + changed);
            // A round on each of the three walls and nothing else that is new.
            assert_eq!(b.face_count(), body.face_count() + 3);
            let turned = [edges[2], edges[1], edges[0]].map(|(a, b)| (b, a));
            let b = fillet(&body, &turned, r, "f").unwrap();
            verify(&b, volume - taken, area + changed);
            let (taken, changed) = round_disc_and_bar(r, false, stops);
            let b = chamfer(&body, &edges, r, "c").unwrap();
            verify(&b, volume - taken, area + changed);
            assert_eq!(b.face_count(), body.face_count() + 3);
        }
    }
}

#[test]
fn a_keyhole_pocket_s_floor_fills_miter_and_end_on_a_round_hole() {
    // The same outline sunk 12 deep into a block, its slot opening into a hole of radius 8: a fill
    // round the pocket's floor adds what the round of the bar's top takes.
    let block = Profile::rect(Vec2::new(12., 0.), 60., 40.);
    let hole = Profile::named_circle(Vec2::new(26., 0.), 16., "side");
    let mut body = extrude(&block, &Frame::WORLD.translated(Vec3::Z * -3.), 15., "s").unwrap();
    for (tool, low, name) in [(disc_and_bar(26.), 0., "p"), (hole, -5., "h")] {
        let at = Frame::WORLD.translated(Vec3::Z * low);
        let tool = extrude(&tool, &at, 20., name).unwrap();
        body = springrep::boolean::difference(&body, &tool).unwrap();
    }
    let edges = ["p.right", "p.disc", "p.left"].map(|side| ("p.start", side));
    for r in [0.4, 1.5] {
        let (added, changed) = round_disc_and_bar(r, true, [Stop::Round(8.); 2]);
        let b = fillet(&body, &edges, r, "f").unwrap();
        verify(
            &b,
            measure::volume(&body) + added,
            measure::area(&body) + changed,
        );
        assert_eq!(b.face_count(), body.face_count() + 3);
    }
}

#[test]
fn rounds_that_miter_at_a_disc_meet_in_balls_at_the_bar_s_end() {
    // Every edge round the top and the two uprights at the bar's end. Beside the rounds of the top
    // alone each upright loses (1 - π/4) r² along the 12 - r below its ball, and in the cube of
    // side r at the corner the octant of a ball, π/6 r³, stays where the two rounds of the top
    // would leave ∫ (r sin t)² r sin t dt = 2/3 r³.
    let body = extrude(&disc_and_bar(30.), &Frame::WORLD, 12., "p").unwrap();
    let mut edges = ["p.right", "p.far", "p.left", "p.disc"]
        .map(|side| ("p.end", side))
        .to_vec();
    edges.extend([("p.right", "p.far"), ("p.far", "p.left")]);
    for r in [0.4_f64, 1.5] {
        let (taken, _) = round_disc_and_bar(r, true, [Stop::End; 2]);
        let corner = STRIP * r * r * (12. - r) + (2. / 3. - PI / 6.) * r.powi(3);
        let b = fillet(&body, &edges, r, "f").unwrap();
        let issues = check::check(&b);
        assert!(issues.is_empty(), "{issues:?}");
        let (got, want) = (
            measure::volume(&body) - measure::volume(&b),
            taken + 2. * corner,
        );
        assert!((got - want).abs() < 1e-6, "{r}: {got} against {want}");
    }
}

#[test]
fn a_miter_on_a_short_bowed_rim_takes_any_radius_the_toe_cuts_the_rim_s_round_at() {
    // A plate whose side y = 0 turns at the origin onto an arc about (-1, 50), which bows out below
    // it back to y = 0 at (-2, 0), where a toe from (-10, -3) stands in a reflex corner. The two
    // rounds miter at the origin and the rim's ends on the toe's plane, which leans over the rim:
    // from w = 0.7446 in it cuts off all the rim's own round, and only the miter is left there.
    let (c, radius) = (Vec2::new(-1., 50.), 2501_f64.sqrt());
    let half = (1. / 50_f64).atan();
    let (toe, end) = (Vec2::new(-10., -3.), Vec2::new(-2., 0.));
    let points = [(0., 0.), (60., 0.), (60., 20.), (-10., 20.)].map(|(x, y)| Vec2::new(x, y));
    let mut outline = vec![NamedSegment::arc(
        c,
        radius,
        -FRAC_PI_2 - half,
        2. * half,
        "rim",
    )];
    for (i, name) in ["side", "butt", "back"].into_iter().enumerate() {
        outline.push(NamedSegment::line(points[i], points[i + 1], name));
    }
    outline.push(NamedSegment::line(points[3], toe, "heel"));
    outline.push(NamedSegment::line(toe, end, "toe"));
    let body = extrude(&Profile::outline(outline), &Frame::WORLD, 4., "p").unwrap();
    let u = (end - toe) * (1. / (end - toe).norm());
    // The length of the rounds' outline `w` in: from x = 60 to the tip of the miter, on round the
    // arc to the plane square to it at the origin, and to the toe's plane where that's farther.
    let length = |w: f64| {
        let s = radius - w;
        let turn = |x: f64| ((x - c.x) / s).asin();
        let tip = c.x + (s * s - (50. - w).powi(2)).sqrt();
        let b = (end - c).dot(u);
        let q = end + u * (-b - (b * b - radius * radius + s * s).sqrt());
        60. - tip + s * (turn(tip) - half + (half - turn(q.x)).max(0.))
    };
    for r in [0.5_f64, 1., 1.5, 3.] {
        // The round is r - √(w(2r - w)) deep `w` in, and what it takes is the integral of that
        // over the lengths, in two at w = 0.7446, where the rim's own round ends: w = r(1 - cos t).
        let split = (1. - (0.7446 / r).min(1.)).acos();
        let part = |from: f64, to: f64| {
            simpson(|x| {
                let t = from + (to - from) * x;
                (to - from) * length(r * (1. - t.cos())) * r * (1. - t.sin()) * r * t.sin()
            })
        };
        let taken = part(0., split) + part(split, FRAC_PI_2);
        let b = fillet(&body, &[("p.end", "p.side"), ("p.end", "p.rim")], r, "f").unwrap();
        assert!(check::check(&b).is_empty());
        let got = measure::volume(&body) - measure::volume(&b);
        assert!((got - taken).abs() < 1e-6, "{r}: {got} against {taken}");
    }
}

#[test]
fn a_round_passes_a_slight_kink_beside_an_arc_far_smaller_than_the_ball() {
    // A square plate of side 20 with a square notch of side 10, whose inner corner an arc of
    // radius R rounds, turned from either side by a kink of k toward the notch. Past the kink the
    // arc's strip needs to run on by a turn of about k, and a length measured in the ball's radius
    // is most of a circle there. Moved in by w the arc has the radius ρ = R + w, and its center lies
    // h = R cos k + w from both sides of the notch, so it stops φ = acos(h/ρ) short of the foot of
    // either: with its center it holds ρ²(π/4 − φ) + ρh sin φ of the square h² there.
    for (r, k) in [
        (0.01_f64, 0.003_f64),
        (0.01, 0.03),
        (0.02, 0.01),
        (0.02, 0.04),
    ] {
        let (at, along) = (10. + r * k.cos(), 10. + r * (k.cos() - k.sin()));
        let line = |a: [f64; 2], b: [f64; 2], name| {
            NamedSegment::line(Vec2::new(a[0], a[1]), Vec2::new(b[0], b[1]), name)
        };
        let turn = 2. * k - FRAC_PI_2;
        let outline = Profile::outline(vec![
            line([0., 0.], [20., 0.], "a"),
            line([20., 0.], [20., 10.], "b"),
            line([20., 10.], [along, 10.], "c"),
            NamedSegment::arc(Vec2::new(at, at), r, -FRAC_PI_2 - k, turn, "round"),
            line([10., along], [10., 20.], "d"),
            line([10., 20.], [0., 20.], "e"),
            line([0., 20.], [0., 0.], "f"),
        ]);
        let body = extrude(&outline, &Frame::WORLD, 5., "p").unwrap();
        let section = |w: f64| {
            let (rho, h) = (r + w, r * k.cos() + w);
            let phi = (h / rho).acos();
            let held = rho * rho * (FRAC_PI_4 - phi) + rho * h * phi.sin();
            let arc = 2. * rho * (FRAC_PI_4 - phi + phi.sin());
            let side = 20. - 2. * w;
            (side * side - 100. + h * h - held, 4. * side - 2. * h + arc)
        };
        let rim = ["p.a", "p.b", "p.c", "p.round", "p.d", "p.e", "p.f"].map(|side| ("p.end", side));
        let (volume, area) = blended_prism(5., 1., true, section);
        verify(&fillet(&body, &rim, 1., "f").unwrap(), volume, area);
    }
}

#[test]
fn a_diagonal_rim_can_clear_the_sweep_but_cut_the_miter() {
    // From (2,2) to x+y=5.6 is 1.6/√2, between 1 and √2.
    let p = [
        (-10., -10.),
        (10., -10.),
        (10., -4.4),
        (-4.4, 10.),
        (-10., 10.),
    ]
    .map(|(x, y)| Vec2::new(x, y));
    let plate = extrude(
        &Profile::polygon(&p, &["a", "b", "c", "d", "e"]),
        &Frame::WORLD,
        -3.,
        "plate",
    )
    .unwrap();
    let post = extrude(
        &Profile::rect(Vec2::ZERO, 4., 4.),
        &Frame::WORLD,
        5.,
        "post",
    )
    .unwrap();
    let b = union(&plate, &post).unwrap();
    assert_only_sweep_fits(&b);
}

#[test]
fn a_hole_can_clear_the_sweep_and_the_tip_but_cut_the_miter() {
    let post = extrude(
        &Profile::rect(Vec2::ZERO, 4., 4.),
        &Frame::WORLD,
        5.,
        "post",
    )
    .unwrap();
    let plate = on_plate(&post);
    // Relative to (2,2), the entire bore lies outside the unit disk.
    // The first two bores lie inside opposite halves of the unit square,
    // the third crosses its side. None contains the tip (3,3).
    let drill = |x, y| {
        let hole = springrep::primitive::cylinder(
            &Frame::WORLD.translated(Vec3::new(x, y, -4.)),
            0.06,
            5.,
            "hole",
        )
        .unwrap();
        springrep::boolean::difference(&plate, &hole).unwrap()
    };
    for (x, y) in [(2.92, 2.64), (2.64, 2.92), (2.98, 2.9)] {
        assert_only_sweep_fits(&drill(x, y));
    }
    // A bore just beyond the square leaves the entire miter intact.
    let b = drill(3.1, 2.85);
    // The bevel covers the same unit square at the plate. At height z
    // the extra square has side 1-z; its two sloping faces gain √2 in area.
    let pairs = [("post.u_max", "plate.start"), ("post.v_max", "plate.start")];
    verify(
        &chamfer(&b, &pairs, 1., "c").unwrap(),
        measure::volume(&b) + 4. + 1. / 3.,
        measure::area(&b) + 1. + 9. * 2_f64.sqrt() - 17.,
    );
    defaults(
        &b,
        &[("post.u_max", "plate.start"), ("post.v_max", "plate.start")],
        &[Vec3::new(2., 0., 0.), Vec3::new(0., 2., 0.)],
        measure::volume(&b) + 8. * STRIP + SQUARE,
        measure::area(&b) + 2. * STRIP + 8. * FRAC_PI_2 + 2. * ARC - 17.,
    );
}

#[test]
fn a_bore_under_the_crossing_of_differently_drafted_walls_is_detected() {
    let post = extrude(
        &Profile::rect(Vec2::ZERO, 4., 4.),
        &Frame::WORLD,
        5.,
        "post",
    )
    .unwrap();
    let face = [*pick::faces_named(&post, "post.u_max").first().unwrap()];
    let slope = 0.2_f64;
    let post = edit::draft(&post, &face, &Frame::WORLD, slope.atan()).unwrap();
    // Only one wall leans. The plate contacts extend to x = 2 + √1.04 - 0.2
    // and y = 3. The bore is wholly inside, clear of both end sections.
    let drill = springrep::primitive::cylinder(
        &Frame::WORLD.translated(Vec3::new(2.7, 2.9, -4.)),
        0.05,
        5.,
        "hole",
    )
    .unwrap();
    let b = springrep::boolean::difference(&on_plate(&post), &drill).unwrap();
    let names = [("post.u_max", "plate.start"), ("post.v_max", "plate.start")];
    let ids =
        [Vec3::new(2., 0., 0.), Vec3::new(0., 2., 0.)].map(|p| measure::edge_at(&b, p).unwrap().0);
    for result in [fillet(&b, &names, 1., "f"), fillet_edges(&b, &ids, 1., "f")] {
        assert!(matches!(result,Err(springrep::Error::Unsupported(why)) if why.contains("rim")));
    }
}

#[test]
fn the_circular_contact_bounds_the_miter_on_a_plate() {
    let profile = Profile::outline(vec![
        NamedSegment::arc(Vec2::ZERO, 4., 0., PI, "arc"),
        NamedSegment::line(Vec2::new(-4., 0.), Vec2::new(4., 0.), "back"),
    ]);
    let b = on_plate(&extrude(&profile, &Frame::WORLD, 5., "post").unwrap());
    // At the right upright the contacts are x²+y²=25 and y=-1.
    // The first bore is enclosed, the second crosses the circle and
    // the third clears it even though its center has x < 5.
    check_bores(
        &b,
        [("post.arc", "plate.start"), ("post.back", "plate.start")],
        [Vec3::new(0., 4., 0.), Vec3::ZERO],
        1.,
        0.05,
        [4.82, 4.97, 4.99].map(|x| Vec3::new(x, -0.83, -4.)),
    );
}

#[test]
fn the_contact_circles_bound_the_miter_on_a_ball() {
    let radius = 41.23_f64;
    let ball = springrep::primitive::sphere(&Frame::WORLD, radius, "ball").unwrap();
    let post = extrude(
        &Profile::rect(Vec2::ZERO, 28.5, 28.5),
        &Frame::WORLD,
        60.,
        "post",
    )
    .unwrap();
    let b = union(&ball, &post).unwrap();
    // The rolling center lies at x or y = 14.25+r on the sphere
    // of radius R+r. Project it radially to get the contact planes.
    let r = 5.92;
    let tip = (14.25 + r) * radius / (radius + r);
    let z = (radius * radius - 14.25_f64.powi(2) - 1.).sqrt();
    check_bores(
        &b,
        [("post.u_max", "ball.skin"), ("post.v_max", "ball.skin")],
        [Vec3::new(14.25, 1., z), Vec3::new(1., 14.25, z)],
        r,
        0.13,
        [tip - 0.3, tip, tip + 0.3].map(|x| Vec3::new(x, tip - 0.3, 25.)),
    );
}

fn check_bores(
    body: &Brep,
    names: [(&str, &str); 2],
    points: [Vec3; 2],
    r: f64,
    bore: f64,
    starts: [Vec3; 3],
) {
    let options = FilletOptions::default().corner_other(springrep::blend::CornerOther::Sweep);
    for (i, start) in starts.into_iter().enumerate() {
        let tool =
            springrep::primitive::cylinder(&Frame::WORLD.translated(start), bore, 30., "hole")
                .unwrap();
        let b = springrep::boolean::difference(body, &tool).unwrap();
        let ids = points.map(|p| measure::edge_at(&b, p).unwrap().0);
        for out in [fillet(&b, &names, r, "f"), fillet_edges(&b, &ids, r, "f")] {
            if i < 2 {
                assert!(
                    matches!(out,Err(springrep::Error::Unsupported(ref why)) if why.contains("rim")),
                    "{start:?}: {:?}",
                    out.err()
                );
            } else {
                assert!(check::check(&out.unwrap()).is_empty());
            }
        }
        let swept = fillet_with(&b, Edges::Ids(&ids), Radius::Constant(r), &options, "f").unwrap();
        assert!(check::check(&swept).is_empty());
    }
}

fn assert_only_sweep_fits(b: &Brep) {
    let names = [("post.u_max", "plate.start"), ("post.v_max", "plate.start")];
    let ids =
        [Vec3::new(2., 0., 0.), Vec3::new(0., 2., 0.)].map(|p| measure::edge_at(b, p).unwrap().0);
    for result in [
        fillet(b, &names, 1., "f"),
        fillet_edges(b, &ids, 1., "f"),
        chamfer(b, &names, 1., "c"),
        chamfer_edges(b, &ids, 1., "c"),
    ] {
        assert!(matches!(result,Err(springrep::Error::Unsupported(why)) if why.contains("rim")));
    }
    let options = FilletOptions::default().corner_other(springrep::blend::CornerOther::Sweep);
    let sweep = fillet_with(b, Edges::Ids(&ids), Radius::Constant(1.), &options, "f").unwrap();
    assert!(check::check(&sweep).is_empty());
    assert!(
        (measure::volume(&sweep) - measure::volume(b) - 8. * STRIP - FRAC_PI_4 * SQUARE).abs()
            < 1e-9
    );
}
