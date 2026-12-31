//! The union of the positions of a solid under a rigid motion.
//! Find contacts in the moving body's coordinates, trace and assemble
//! the exposed boundary, then check the result against the motion.

mod carve;
pub(crate) use carve::Bend;
#[cfg(test)]
mod catalogue;
#[cfg_attr(not(test), allow(dead_code))]
mod funnel;
mod grazing;
mod motion;
mod moving;
mod sheet;
#[cfg(test)]
mod tests;
mod trim;

pub use motion::Motion;

use crate::{Error, Result, ctx::Ctx, error::invalid, topo::Brep};

/// The solid `body` passes through as `motion` carries it, `τ` from 0 to 1: the union of
/// `M(τ)·body`. The faces the body's faces are cut from keep their names; each face a curve sweeps
/// is `feature.side`.
pub fn solid(body: &Brep, motion: &Motion, feature: &str) -> Result<Brep> {
    twins::solid(&Ctx::NONE, body, motion, feature)
}

/// The function of [`crate::ctx::sweep`] that polls as it goes: [`solid`], with a [`Ctx`] first.
pub(crate) mod twins {
    use crate::{
        Result,
        ctx::{Ctx, Stage},
        sweep::Motion,
        topo::Brep,
    };

    /// [`crate::sweep::solid`], under `ctx`. It reports
    /// [`Stage::Sweeping`](crate::ctx::Stage::Sweeping), and runs its booleans under the same
    /// context without progress of their own.
    pub fn solid(ctx: &Ctx, body: &Brep, motion: &Motion, feature: &str) -> Result<Brep> {
        ctx.poll()?;
        ctx.enter(Stage::Sweeping, None);
        let inner = ctx.clone_without_progress();
        ctx.finish(super::solid_in(&inner, body, motion, feature))
    }
}

/// [`solid`] under `ctx`, leaving it as it is.
fn solid_in(ctx: &Ctx, body: &Brep, motion: &Motion, feature: &str) -> Result<Brep> {
    motion.validate()?;
    let plain = motion.plain();
    let motion = &plain.slides().unwrap_or(plain);
    if motion.rests() {
        return invalid(
            "a body that turns nowhere is translated along a path that does not come to rest",
        );
    }
    let mut solids = body.solid_ids();
    let (Some(s), None) = (solids.next(), solids.next()) else {
        return invalid("a sweep moves one solid");
    };
    if body.solid(s).shells.len() != 1 {
        return Err(Error::Unsupported("a sweep of a solid with a void".into()));
    }
    carve::sweep(ctx, body, motion, feature)
}
