//! The functions of [`crate::probe`], with a [`Ctx`] first. Each polls before it starts and
//! marks its context done when it returns.

use crate::{
    Result,
    ctx::Ctx,
    probe::{Narrow, Thin},
    topo::Brep,
};

/// [`crate::probe::narrow_faces`], under `ctx`.
pub fn narrow_faces(ctx: &Ctx, b: &Brep, below: f64) -> Result<Vec<Narrow>> {
    ctx.poll()?;
    ctx.finish(Ok(crate::probe::narrow_faces(b, below)))
}

/// [`crate::probe::thin_places`], under `ctx`.
pub fn thin_places(ctx: &Ctx, b: &Brep, below: f64) -> Result<Vec<Thin>> {
    ctx.poll()?;
    ctx.finish(crate::probe::thin_places(b, below))
}
