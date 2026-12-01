//! The functions of [`crate::blend`], with a [`Ctx`] first, each marking its context done when it
//! returns.
//!
//! The blends of named or given edges, [`fillet`], [`chamfer`] and their kin, report
//! [`Stage::Blending`](super::Stage::Blending) and poll as they go, within their rolling-ball fits
//! and the booleans they run. The other functions poll before they start.

pub use crate::blend::twins::*;

use crate::{
    Result,
    ctx::Ctx,
    math::Point3,
    topo::{Brep, EdgeId, FaceId},
};

/// [`crate::blend::fillet_faces`], under `ctx`.
pub fn fillet_faces(
    ctx: &Ctx,
    s: &Brep,
    a: FaceId,
    b: FaceId,
    radius: f64,
    feature: &str,
) -> Result<Brep> {
    ctx.poll()?;
    ctx.finish(crate::blend::fillet_faces(s, a, b, radius, feature))
}

/// [`crate::blend::full_round`], under `ctx`.
pub fn full_round(
    ctx: &Ctx,
    s: &Brep,
    side_a: FaceId,
    middle: FaceId,
    side_b: FaceId,
    feature: &str,
) -> Result<Brep> {
    ctx.poll()?;
    ctx.finish(crate::blend::full_round(s, side_a, middle, side_b, feature))
}

/// [`crate::blend::fillet_conic`], under `ctx`.
pub fn fillet_conic(
    ctx: &Ctx,
    s: &Brep,
    edges: &[EdgeId],
    setback: f64,
    rho: f64,
    feature: &str,
) -> Result<Brep> {
    ctx.poll()?;
    ctx.finish(crate::blend::fillet_conic(s, edges, setback, rho, feature))
}

/// [`crate::blend::fillet_conic_two_edges`], under `ctx`.
#[allow(clippy::too_many_arguments)]
pub fn fillet_conic_two_edges(
    ctx: &Ctx,
    s: &Brep,
    edge: EdgeId,
    first: FaceId,
    along_first: f64,
    along_other: f64,
    rho: f64,
    feature: &str,
) -> Result<Brep> {
    ctx.poll()?;
    ctx.finish(crate::blend::fillet_conic_two_edges(
        s,
        edge,
        first,
        along_first,
        along_other,
        rho,
        feature,
    ))
}

/// [`crate::blend::fillet_g2`], under `ctx`.
pub fn fillet_g2(
    ctx: &Ctx,
    s: &Brep,
    edges: &[EdgeId],
    offset: f64,
    center: f64,
    feature: &str,
) -> Result<Brep> {
    ctx.poll()?;
    ctx.finish(crate::blend::fillet_g2(s, edges, offset, center, feature))
}

/// [`crate::blend::fillet_variable`], under `ctx`.
pub fn fillet_variable(
    ctx: &Ctx,
    s: &Brep,
    e: EdgeId,
    from: Point3,
    r_from: f64,
    r_to: f64,
    feature: &str,
) -> Result<Brep> {
    ctx.poll()?;
    ctx.finish(crate::blend::fillet_variable(
        s, e, from, r_from, r_to, feature,
    ))
}

/// [`crate::blend::fillet_radii`], under `ctx`.
pub fn fillet_radii(ctx: &Ctx, s: &Brep, edges: &[(EdgeId, f64)], feature: &str) -> Result<Brep> {
    ctx.poll()?;
    ctx.finish(crate::blend::fillet_radii(s, edges, feature))
}

/// [`crate::blend::chamfer_distances`], under `ctx`.
pub fn chamfer_distances(
    ctx: &Ctx,
    s: &Brep,
    edges: &[(EdgeId, f64)],
    feature: &str,
) -> Result<Brep> {
    ctx.poll()?;
    ctx.finish(crate::blend::chamfer_distances(s, edges, feature))
}

/// [`crate::blend::fillet_setback`], under `ctx`.
pub fn fillet_setback(
    ctx: &Ctx,
    s: &Brep,
    edges: &[EdgeId],
    radius: f64,
    setback: f64,
    feature: &str,
) -> Result<Brep> {
    ctx.poll()?;
    ctx.finish(crate::blend::fillet_setback(
        s, edges, radius, setback, feature,
    ))
}

/// [`crate::blend::fillet_setback_g2`], under `ctx`.
pub fn fillet_setback_g2(
    ctx: &Ctx,
    s: &Brep,
    edges: &[EdgeId],
    radius: f64,
    setback: f64,
    feature: &str,
) -> Result<Brep> {
    ctx.poll()?;
    ctx.finish(crate::blend::fillet_setback_g2(
        s, edges, radius, setback, feature,
    ))
}

/// [`crate::blend::fillet_variable_section`], under `ctx`.
pub fn fillet_variable_section(
    ctx: &Ctx,
    s: &Brep,
    e: EdgeId,
    from: Point3,
    r_from: f64,
    r_to: f64,
    feature: &str,
) -> Result<Brep> {
    ctx.poll()?;
    ctx.finish(crate::blend::fillet_variable_section(
        s, e, from, r_from, r_to, feature,
    ))
}

/// [`crate::blend::chamfer_variable`], under `ctx`.
#[allow(clippy::too_many_arguments)]
pub fn chamfer_variable(
    ctx: &Ctx,
    s: &Brep,
    e: EdgeId,
    from: Point3,
    first: FaceId,
    on_first: [f64; 2],
    on_other: [f64; 2],
    feature: &str,
) -> Result<Brep> {
    ctx.poll()?;
    ctx.finish(crate::blend::chamfer_variable(
        s, e, from, first, on_first, on_other, feature,
    ))
}
