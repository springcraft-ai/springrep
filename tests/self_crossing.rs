//! Sweeps whose swept faces lie on one spline surface that crosses itself, where two faces meet on
//! two of its sheets. Overlaying such faces on the surface's parameters misses where they cross,
//! so the sweep is refused as unsupported, never built wrong.

use std::f64::consts::FRAC_1_SQRT_2;

use springrep::{
    Error,
    math::{Frame, Point3, Vec3},
    primitive::block,
    sweep::{Motion, solid},
};

fn unsupported(r: springrep::Result<springrep::topo::Brep>) {
    match r {
        Err(Error::Unsupported(why)) => assert!(why.contains("crosses itself"), "{why}"),
        Err(e) => panic!("{e}"),
        Ok(b) => panic!("built {} faces", b.face_count()),
    }
}

// A cube tumbling: turned a quarter as fast about the z axis through (2, 0, 0) as back about an
// axis along x through (0, ½, ½). The sheet one of its edges sweeps folds over, and the sweeps of
// the two faces beside the edge lie on it either side of the fold, crossing on two of its sheets.
#[test]
fn a_tumbling_cube_whose_edge_sweeps_a_sheet_crossing_itself_is_refused() {
    let cube = block(
        &Frame::WORLD.translated(Vec3::new(2.4, -0.6, 1.4)),
        Vec3::new(1.2, 1.2, 1.2),
        "cube",
    )
    .unwrap();
    let (lean, h) = (45f64.to_radians(), FRAC_1_SQRT_2);
    let (from, to) = ((-75f64).to_radians(), 75f64.to_radians());
    let motion = Motion::Then(
        Box::new(Motion::Turn {
            origin: Point3::new(2.0, 0.0, 0.0),
            axis: Vec3::Z,
            from: 0.25 * from,
            to: 0.25 * to,
        }),
        Box::new(Motion::Turn {
            origin: Point3::new(0.0, h * lean.cos(), h * lean.sin()),
            axis: Vec3::X,
            from: -from,
            to: -to,
        }),
    );
    unsupported(solid(&cube, &motion, "tumble"));
}
