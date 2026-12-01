//! The functions of [`crate::edit`], with a [`Ctx`] first. Each polls before it starts and
//! marks its context done when it returns.

use crate::{
    Result,
    ctx::Ctx,
    edit::{Affine, Wall},
    geom::Surface,
    math::{Frame, Transform},
    topo::{Brep, FaceId},
};

/// [`crate::edit::shell`], under `ctx`.
pub fn shell(
    ctx: &Ctx,
    s: &Brep,
    open: &[FaceId],
    thickness: f64,
    wall: Wall,
    feature: &str,
) -> Result<Brep> {
    ctx.poll()?;
    ctx.finish(crate::edit::shell(s, open, thickness, wall, feature))
}

/// [`crate::edit::offset`], under `ctx`.
pub fn offset(ctx: &Ctx, s: &Brep, distance: f64, feature: &str) -> Result<Brep> {
    ctx.poll()?;
    ctx.finish(crate::edit::offset(s, distance, feature))
}

/// [`crate::edit::thicken`], under `ctx`.
pub fn thicken(ctx: &Ctx, s: &Brep, faces: &[FaceId], thickness: f64) -> Result<Brep> {
    ctx.poll()?;
    ctx.finish(crate::edit::thicken(s, faces, thickness))
}

/// [`crate::edit::affine`], under `ctx`.
pub fn affine(ctx: &Ctx, b: &Brep, a: &Affine) -> Result<Brep> {
    ctx.poll()?;
    ctx.finish(crate::edit::affine(b, a))
}

/// [`crate::edit::delete_faces`], under `ctx`.
pub fn delete_faces(ctx: &Ctx, s: &Brep, faces: &[FaceId]) -> Result<Brep> {
    ctx.poll()?;
    ctx.finish(crate::edit::delete_faces(s, faces))
}

/// [`crate::edit::draft_parted`], under `ctx`.
pub fn draft_parted(
    ctx: &Ctx,
    b: &Brep,
    faces: &[FaceId],
    parting: &Frame,
    angle: f64,
) -> Result<Brep> {
    ctx.poll()?;
    ctx.finish(crate::edit::draft_parted(b, faces, parting, angle))
}

/// [`crate::edit::shell_rounded`], under `ctx`.
pub fn shell_rounded(
    ctx: &Ctx,
    s: &Brep,
    open: &[FaceId],
    thickness: f64,
    wall: Wall,
    feature: &str,
) -> Result<Brep> {
    ctx.poll()?;
    ctx.finish(crate::edit::shell_rounded(
        s, open, thickness, wall, feature,
    ))
}

/// [`crate::edit::draft`], under `ctx`.
pub fn draft(ctx: &Ctx, b: &Brep, faces: &[FaceId], neutral: &Frame, angle: f64) -> Result<Brep> {
    ctx.poll()?;
    ctx.finish(crate::edit::draft(b, faces, neutral, angle))
}

/// [`crate::edit::offset_faces`], under `ctx`.
#[allow(clippy::disallowed_types)]
pub fn offset_faces(
    ctx: &Ctx,
    b: &Brep,
    by: &std::collections::HashMap<FaceId, f64>,
) -> Result<Brep> {
    ctx.poll()?;
    ctx.finish(crate::edit::offset_faces(b, by))
}

/// [`crate::edit::move_faces`], under `ctx`.
#[allow(clippy::disallowed_types)]
pub fn move_faces(
    ctx: &Ctx,
    b: &Brep,
    moved: &std::collections::HashMap<FaceId, Surface>,
) -> Result<Brep> {
    ctx.poll()?;
    ctx.finish(crate::edit::move_faces(b, moved))
}

/// [`crate::edit::move_faces_by`], under `ctx`.
pub fn move_faces_by(ctx: &Ctx, b: &Brep, faces: &[FaceId], motion: &Transform) -> Result<Brep> {
    ctx.poll()?;
    ctx.finish(crate::edit::move_faces_by(b, faces, motion))
}
