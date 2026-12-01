//! The functions of [`crate::sheet`], with a [`Ctx`] first. Each polls before it starts and
//! marks its context done when it returns.

use crate::{
    Result,
    ctx::Ctx,
    sheet::Corners,
    topo::{Brep, FaceId},
};

/// [`crate::sheet::from_faces`], under `ctx`.
pub fn from_faces(ctx: &Ctx, s: &Brep, faces: &[FaceId]) -> Result<Brep> {
    ctx.poll()?;
    ctx.finish(crate::sheet::from_faces(s, faces))
}

/// [`crate::sheet::flipped`], under `ctx`.
pub fn flipped(ctx: &Ctx, sheet: &Brep) -> Result<Brep> {
    ctx.poll()?;
    ctx.finish(crate::sheet::flipped(sheet))
}

/// [`crate::sheet::thicken`], under `ctx`.
pub fn thicken(
    ctx: &Ctx,
    sheet: &Brep,
    front: f64,
    back: f64,
    corners: Corners,
    feature: &str,
) -> Result<Brep> {
    ctx.poll()?;
    ctx.finish(crate::sheet::thicken(sheet, front, back, corners, feature))
}
