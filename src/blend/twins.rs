//! The functions of [`crate::ctx::blend`] that poll as they go: the blends of the edges a
//! solid names or gives, with a [`Ctx`] first. Each reports
//! [`Stage::Blending`](crate::ctx::Stage::Blending), and runs its rolling-ball fits and booleans
//! under the same context without progress of their own.

use super::EdgeName;
use crate::{
    Result,
    ctx::{Ctx, Stage},
    topo::{Brep, EdgeId, FaceId},
};

/// [`crate::blend::chamfer`], under `ctx`.
pub fn chamfer(
    ctx: &Ctx,
    body: &Brep,
    pairs: &[(&str, &str)],
    distance: f64,
    feature: &str,
) -> Result<Brep> {
    ctx.poll()?;
    ctx.enter(Stage::Blending, None);
    let inner = ctx.clone_without_progress();
    ctx.finish(super::chamfer_in(&inner, body, pairs, distance, feature))
}

/// [`crate::blend::chamfer_named`], under `ctx`.
pub fn chamfer_named(
    ctx: &Ctx,
    body: &Brep,
    pairs: &[EdgeName],
    distance: f64,
    feature: &str,
) -> Result<Brep> {
    ctx.poll()?;
    ctx.enter(Stage::Blending, None);
    let inner = ctx.clone_without_progress();
    ctx.finish(super::chamfer_named_in(
        &inner, body, pairs, distance, feature,
    ))
}

/// [`crate::blend::chamfer_two_named`], under `ctx`.
pub fn chamfer_two_named(
    ctx: &Ctx,
    body: &Brep,
    pairs: &[EdgeName],
    along_a: f64,
    along_b: f64,
    feature: &str,
) -> Result<Brep> {
    ctx.poll()?;
    ctx.enter(Stage::Blending, None);
    let inner = ctx.clone_without_progress();
    ctx.finish(super::chamfer_two_named_in(
        &inner, body, pairs, along_a, along_b, feature,
    ))
}

/// [`crate::blend::fillet`], under `ctx`.
pub fn fillet(
    ctx: &Ctx,
    body: &Brep,
    pairs: &[(&str, &str)],
    radius: f64,
    feature: &str,
) -> Result<Brep> {
    ctx.poll()?;
    ctx.enter(Stage::Blending, None);
    let inner = ctx.clone_without_progress();
    ctx.finish(super::fillet_in(&inner, body, pairs, radius, feature))
}

/// [`crate::blend::fillet_edges`], under `ctx`.
pub fn fillet_edges(
    ctx: &Ctx,
    body: &Brep,
    edges: &[EdgeId],
    radius: f64,
    feature: &str,
) -> Result<Brep> {
    ctx.poll()?;
    ctx.enter(Stage::Blending, None);
    let inner = ctx.clone_without_progress();
    ctx.finish(super::fillet_edges_in(&inner, body, edges, radius, feature))
}

/// [`crate::blend::chamfer_edges`], under `ctx`.
pub fn chamfer_edges(
    ctx: &Ctx,
    body: &Brep,
    edges: &[EdgeId],
    distance: f64,
    feature: &str,
) -> Result<Brep> {
    ctx.poll()?;
    ctx.enter(Stage::Blending, None);
    let inner = ctx.clone_without_progress();
    ctx.finish(super::chamfer_edges_in(
        &inner, body, edges, distance, feature,
    ))
}

/// [`crate::blend::chamfer_two_edges`], under `ctx`.
pub fn chamfer_two_edges(
    ctx: &Ctx,
    body: &Brep,
    edge: EdgeId,
    first: FaceId,
    along_first: f64,
    along_other: f64,
    feature: &str,
) -> Result<Brep> {
    ctx.poll()?;
    ctx.enter(Stage::Blending, None);
    let inner = ctx.clone_without_progress();
    ctx.finish(super::chamfer_two_edges_in(
        &inner,
        body,
        edge,
        first,
        along_first,
        along_other,
        feature,
    ))
}

/// [`crate::blend::chamfer_distance_angle`], under `ctx`.
pub fn chamfer_distance_angle(
    ctx: &Ctx,
    body: &Brep,
    edge: EdgeId,
    first: FaceId,
    distance: f64,
    angle: f64,
    feature: &str,
) -> Result<Brep> {
    ctx.poll()?;
    ctx.enter(Stage::Blending, None);
    let inner = ctx.clone_without_progress();
    ctx.finish(super::chamfer_distance_angle_in(
        &inner, body, edge, first, distance, angle, feature,
    ))
}

/// [`crate::blend::fillet_named`], under `ctx`.
pub fn fillet_named(
    ctx: &Ctx,
    body: &Brep,
    pairs: &[EdgeName],
    radius: f64,
    feature: &str,
) -> Result<Brep> {
    ctx.poll()?;
    ctx.enter(Stage::Blending, None);
    let inner = ctx.clone_without_progress();
    ctx.finish(super::fillet_named_in(&inner, body, pairs, radius, feature))
}
