//! The functions of [`crate::sew`], with a [`Ctx`] first. Each polls before it starts and
//! marks its context done when it returns.

use crate::{
    Result,
    ctx::Ctx,
    geom::NurbsSurface,
    sew::{Piece, Span},
    topo::Brep,
};

/// [`crate::sew::sew`], under `ctx`.
pub fn sew(ctx: &Ctx, pieces: &[Piece], tolerance: f64, feature: &str) -> Result<Brep> {
    ctx.poll()?;
    ctx.finish(crate::sew::sew(pieces, tolerance, feature))
}

/// [`crate::sew::coons`], under `ctx`.
pub fn coons(ctx: &Ctx, boundary: &[Span; 4]) -> Result<NurbsSurface> {
    ctx.poll()?;
    ctx.finish(crate::sew::coons(boundary))
}
