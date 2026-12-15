//! Rounds made with `keep`: the faces named are taken out, the gap closed by their neighbours
//! run on, the rounds made on that solid, and the feature put back. A kept pocket is cut from
//! the rounds, and a kept boss stands on through them.

use std::f64::consts::{FRAC_PI_4, PI, TAU};

use springrep::{
    Error,
    blend::{
        EdgeName, Edges, FilletOptions, FilletSection, Measure, Radius, fillet_edges, fillet_with,
    },
    boolean::{difference, union},
    check,
    math::{Frame, Point3, Vec2, Vec3},
    measure,
    primitive::{block, cylinder},
    profile::{NamedSegment, Profile, Segment},
    sweep::extrude,
    topo::Brep,
};

fn boxed(lo: [f64; 3], hi: [f64; 3], name: &str) -> Brep {
    let corner = Frame::new(Vec3::new(lo[0], lo[1], lo[2]), Vec3::Z, Vec3::X).unwrap();
    let size = Vec3::new(hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]);
    block(&corner, size, name).unwrap()
}

/// A plate 20 × 10 × 4.
fn plate() -> Brep {
    boxed([0.0; 3], [20.0, 10.0, 4.0], "plate")
}

/// The plate's top edge along x at y = 0.
const RIM: Point3 = Point3::new(15.0, 0.0, 4.0);

fn edge(b: &Brep, at: Point3) -> springrep::topo::EdgeId {
    let (e, off) = measure::edge_at(b, at).unwrap();
    assert!(off <= 1e-9, "{off} from an edge");
    e
}

fn keeping(points: &[Point3]) -> FilletOptions {
    FilletOptions::default().keep(points.to_vec())
}

fn sound(b: &Brep) {
    let problems = check::check(b);
    assert!(problems.is_empty(), "{:?}", problems.first());
}

fn close(got: f64, want: f64) {
    assert!(
        (got - want).abs() <= 1e-9 * want.abs().max(1.0),
        "{got:.12} against {want:.12}: off by {:e}",
        got - want
    );
}

#[test]
fn a_round_over_a_kept_hole_is_the_round_with_the_hole_drilled_after() {
    // A hole of radius 0.5 down through the plate, 1 in from its edge, which is rounded 2: the
    // hole's rim lies within the round. The round is the bare plate's, and the hole loses what
    // the round takes above it: at `y` from the edge the round stands
    // `2 − √(4 − (2 − y)²)` under the top.
    let (r, bore) = (2.0, 0.5);
    let down = Frame::from_axis(Point3::new(10.0, 1.0, -1.0), Vec3::Z).unwrap();
    let hole = cylinder(&down, bore, 6.0, "hole").unwrap();
    let body = difference(&plate(), &hole).unwrap();
    let options = keeping(&[Point3::new(10.0 + bore, 1.0, 2.0)]);
    let e = edge(&body, RIM);
    let got = fillet_with(&body, Edges::Ids(&[e]), Radius::Constant(r), &options, "f").unwrap();
    sound(&got);
    // The round's part over the hole, by Simpson's rule round the hole and across it.
    let n = 400;
    let simpson = |i: usize| match i {
        0 => 1.0,
        i if i == n => 1.0,
        i if i % 2 == 1 => 4.0,
        _ => 2.0,
    };
    let mut over = 0.0;
    for i in 0..=n {
        let rho = bore * i as f64 / n as f64;
        let mut ring = 0.0;
        for j in 0..=n {
            let y = 1.0 + rho * (TAU * j as f64 / n as f64).sin();
            ring += simpson(j) * (r - (r * r - (r - y) * (r - y)).sqrt());
        }
        over += simpson(i) * rho * ring * (TAU / n as f64 / 3.0);
    }
    over *= bore / n as f64 / 3.0;
    let want = 800.0 - 20.0 * r * r * (1.0 - FRAC_PI_4) - (4.0 * PI * bore * bore - over);
    close(measure::volume(&got), want);
    // Both halves of the edge the hole does not part are one round.
    let after = difference(
        &fillet_edges(&plate(), &[edge(&plate(), RIM)], r, "f").unwrap(),
        &hole,
    );
    close(measure::volume(&got), measure::volume(&after.unwrap()));
}

#[test]
fn a_kept_boss_stands_on_through_the_round() {
    // A post 2 × 2 standing on the plate's top, 1 in from the edge rounded 2: half of its foot
    // lies over the round, which is made under it.
    let post = boxed([9.0, 1.0, 4.0], [11.0, 3.0, 8.0], "post");
    let body = union(&plate(), &post).unwrap();
    let sides = [
        Point3::new(10.0, 1.0, 6.0),
        Point3::new(10.0, 3.0, 6.0),
        Point3::new(9.0, 2.0, 6.0),
        Point3::new(11.0, 2.0, 6.0),
        Point3::new(10.0, 2.0, 8.0),
    ];
    let e = edge(&body, RIM);
    let got = fillet_with(
        &body,
        Edges::Ids(&[e]),
        Radius::Constant(2.0),
        &keeping(&sides),
        "f",
    )
    .unwrap();
    sound(&got);
    let bare = fillet_edges(&plate(), &[edge(&plate(), RIM)], 2.0, "f").unwrap();
    close(
        measure::volume(&got),
        measure::volume(&union(&bare, &post).unwrap()),
    );
    close(
        measure::volume(&got),
        800.0 - 20.0 * 4.0 * (1.0 - FRAC_PI_4) + 16.0,
    );
}

/// The plate with a notch 2 wide, 1 deep and 1 down cut through the rim at x from 9 to 11, and
/// a point on each of the notch's faces.
fn notched() -> (Brep, Brep, [Point3; 4]) {
    let notch = boxed([9.0, -1.0, 3.0], [11.0, 1.0, 5.0], "notch");
    let faces = [
        Point3::new(9.0, 0.5, 3.5),
        Point3::new(11.0, 0.5, 3.5),
        Point3::new(10.0, 1.0, 3.5),
        Point3::new(10.0, 0.5, 3.0),
    ];
    (difference(&plate(), &notch).unwrap(), notch, faces)
}

#[test]
fn a_kept_notch_through_the_edge_is_cut_from_the_one_round() {
    // The notch parts the edge in two. Either half, or both, picked by id is the bare plate's
    // whole edge, as the names of its faces pick it; the notch is cut from that round.
    let (body, notch, faces) = notched();
    let bare = fillet_edges(&plate(), &[edge(&plate(), RIM)], 2.0, "f").unwrap();
    let want = measure::volume(&difference(&bare, &notch).unwrap());
    let (left, right) = (edge(&body, Point3::new(4.0, 0.0, 4.0)), edge(&body, RIM));
    let named = [EdgeName {
        a: "plate.end",
        b: "plate.v_min",
        exact: false,
    }];
    for edges in [
        Edges::Ids(&[left]),
        Edges::Ids(&[right]),
        Edges::Ids(&[left, right]),
        Edges::Names(&named),
    ] {
        let got = fillet_with(&body, edges, Radius::Constant(2.0), &keeping(&faces), "f").unwrap();
        sound(&got);
        close(measure::volume(&got), want);
    }
}

#[test]
fn other_sizes_and_sections_keep_a_feature() {
    let (body, notch, faces) = notched();
    let (left, right) = (edge(&body, Point3::new(4.0, 0.0, 4.0)), edge(&body, RIM));
    let whole = edge(&plate(), RIM);
    let varies = Radius::Variable {
        from: Point3::new(0.0, 0.0, 4.0),
        r_from: 1.0,
        r_to: 2.0,
    };
    let conic = FilletSection::Conic {
        rho: 0.5,
        measure: Measure::Straight,
    };
    for (given, radius, bare, section) in [
        (
            Edges::Ids(&[right]),
            varies,
            varies,
            FilletSection::Circular,
        ),
        (
            Edges::Ids(&[left, right]),
            Radius::PerEdge(&[1.5, 1.5]),
            Radius::PerEdge(&[1.5]),
            FilletSection::Circular,
        ),
        (
            Edges::Ids(&[left]),
            Radius::Constant(2.0),
            Radius::Constant(2.0),
            conic,
        ),
    ] {
        let plain = FilletOptions::default().section(section.clone());
        let round = fillet_with(&plate(), Edges::Ids(&[whole]), bare, &plain, "f").unwrap();
        let want = measure::volume(&difference(&round, &notch).unwrap());
        let options = keeping(&faces).section(section);
        let got = fillet_with(&body, given, radius, &options, "f").unwrap();
        sound(&got);
        close(measure::volume(&got), want);
    }
    // Two halves of unlike sizes are one edge of the bare plate, which has one.
    let unlike = fillet_with(
        &body,
        Edges::Ids(&[left, right]),
        Radius::PerEdge(&[1.0, 1.5]),
        &keeping(&faces),
        "f",
    );
    assert!(matches!(unlike, Err(Error::InvalidInput(_))), "{unlike:?}");
}

#[test]
fn a_filling_round_keeps_a_pocket_and_a_boss() {
    // An L: a wall 6 high on a floor. Its foot rounded 2 fills over a pocket sunk in the floor
    // and round a peg standing out of the wall, both within the round. Kept, the peg stands
    // through the fill, and the pocket is what it was, the floor's part of it: the fill, which
    // closing the pocket did not make, runs on over its mouth.
    let ell = union(
        &boxed([0.0; 3], [20.0, 10.0, 2.0], "floor"),
        &boxed([0.0, 0.0, 2.0], [20.0, 2.0, 8.0], "wall"),
    )
    .unwrap();
    let pocket = boxed([4.0, 2.5, 1.0], [6.0, 3.5, 2.0], "pocket");
    let peg = boxed([14.0, 1.0, 2.5], [16.0, 5.0, 3.5], "peg");
    let body = union(&difference(&ell, &pocket).unwrap(), &peg).unwrap();
    let faces = [
        Point3::new(5.0, 2.5, 1.5),
        Point3::new(5.0, 3.5, 1.5),
        Point3::new(4.0, 3.0, 1.5),
        Point3::new(6.0, 3.0, 1.5),
        Point3::new(5.0, 3.0, 1.0),
        Point3::new(15.0, 3.0, 2.5),
        Point3::new(15.0, 3.0, 3.5),
        Point3::new(14.0, 3.0, 3.0),
        Point3::new(16.0, 3.0, 3.0),
        Point3::new(15.0, 5.0, 3.0),
    ];
    let foot = Point3::new(10.0, 2.0, 2.0);
    let got = fillet_with(
        &body,
        Edges::Ids(&[edge(&body, foot)]),
        Radius::Constant(2.0),
        &keeping(&faces),
        "f",
    )
    .unwrap();
    sound(&got);
    let bare = fillet_edges(&ell, &[edge(&ell, foot)], 2.0, "f").unwrap();
    let want = union(&difference(&bare, &pocket).unwrap(), &peg).unwrap();
    close(measure::volume(&got), measure::volume(&want));
}

#[test]
fn faces_that_touch_are_kept_as_one_feature() {
    // A counterbored hole 1.2 in from the edge rounded 2: its bore, its counterbore and the
    // shoulder between them share edges, and go and come back together.
    let down = |z: f64| Frame::from_axis(Point3::new(10.0, 1.2, z), Vec3::Z).unwrap();
    let hole = union(
        &cylinder(&down(-1.0), 0.4, 6.0, "bore").unwrap(),
        &cylinder(&down(3.0), 0.8, 2.0, "counterbore").unwrap(),
    )
    .unwrap();
    let body = difference(&plate(), &hole).unwrap();
    let faces = [
        Point3::new(10.4, 1.2, 1.0),
        Point3::new(10.8, 1.2, 3.5),
        Point3::new(10.6, 1.2, 3.0),
    ];
    let e = edge(&body, RIM);
    let got = fillet_with(
        &body,
        Edges::Ids(&[e]),
        Radius::Constant(2.0),
        &keeping(&faces),
        "f",
    )
    .unwrap();
    sound(&got);
    let bare = fillet_edges(&plate(), &[edge(&plate(), RIM)], 2.0, "f").unwrap();
    close(
        measure::volume(&got),
        measure::volume(&difference(&bare, &hole).unwrap()),
    );
}

/// A plate 20 × 20 × 4 with an elliptic boss 8 × 6 standing 6 on its middle, and the point of
/// the boss's foot furthest along y.
fn bossed() -> (Brep, Point3) {
    let ellipse = Profile::outline(vec![NamedSegment::new(
        Segment::Ellipse {
            center: Vec2::new(10.0, 10.0),
            rotation: 0.0,
            major: 4.0,
            minor: 3.0,
            start: 0.0,
            sweep: std::f64::consts::TAU,
        },
        "side",
    )]);
    let on_top = Frame::new(Point3::new(0.0, 0.0, 4.0), Vec3::Z, Vec3::X).unwrap();
    let boss = extrude(&ellipse, &on_top, 6.0, "boss").unwrap();
    let body = union(&boxed([0.0; 3], [20.0, 20.0, 4.0], "plate"), &boss).unwrap();
    (body, Point3::new(10.0, 13.0, 4.0))
}

#[test]
fn a_rolled_round_keeps_a_hole_beside_its_edge() {
    // The boss's foot is a closed chain the ball rolls round, filling 1.2. A hole of radius 0.4
    // down through the plate 0.8 out from the foot lies under the fill: kept, it is the hole it
    // was, through the plate, and the fill runs on over its mouth.
    let (bare, foot) = bossed();
    let through = Frame::from_axis(Point3::new(14.8, 10.0, 0.0), Vec3::Z).unwrap();
    let hole = cylinder(&through, 0.4, 4.0, "hole").unwrap();
    let body = difference(&bare, &hole).unwrap();
    let options = keeping(&[Point3::new(15.2, 10.0, 2.0)]);
    let e = edge(&body, foot);
    let got = fillet_with(
        &body,
        Edges::Ids(&[e]),
        Radius::Constant(1.2),
        &options,
        "f",
    )
    .unwrap();
    sound(&got);
    let round = fillet_edges(&bare, &[edge(&bare, foot)], 1.2, "f").unwrap();
    close(
        measure::volume(&got),
        measure::volume(&difference(&round, &hole).unwrap()),
    );
}

#[test]
fn a_feature_no_neighbour_closes_over_is_refused_by_the_setting_s_name() {
    // A hole down through the boss's foot itself, half in the boss and half out: taken out, the
    // boss's wall and the plate's top would each have to run on across the other.
    let (bare, foot) = bossed();
    let through = Frame::from_axis(Point3::new(14.0, 10.0, -1.0), Vec3::Z).unwrap();
    let body = difference(&bare, &cylinder(&through, 0.5, 12.0, "hole").unwrap()).unwrap();
    let options = keeping(&[Point3::new(13.5, 10.0, 7.0)]);
    let e = edge(&body, foot);
    let got = fillet_with(
        &body,
        Edges::Ids(&[e]),
        Radius::Constant(1.2),
        &options,
        "f",
    );
    assert!(
        matches!(&got, Err(Error::Unsupported(why)) if why.contains("keep")),
        "{got:?}"
    );
}
