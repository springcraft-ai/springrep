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

/// Builds the union of all positions of `body` under `motion`, including both endpoints.
/// Faces cut from the body's faces keep their names. A face swept by a curve is `feature.side`.
///
/// Supply one solid without internal voids. The sweep checks the assembled boundary
/// against the motion independently. Very short edges can make that check expensive.
/// The operation returns an error if it cannot construct or verify the solid.
///
/// Sliding a ball makes a capsule. Its two ends together have the volume of the ball:
///
/// ```
/// use springrep::{math::{Frame, Vec3}, measure, primitive, sweep::{self, Motion}};
/// use std::f64::consts::PI;
///
/// # fn main() -> springrep::Result<()> {
/// let ball = primitive::sphere(&Frame::WORLD, 1.5, "ball")?;
/// let travel = Vec3::new(3., -2., 4.);
/// let capsule = sweep::solid(&ball, &Motion::Slide(travel), "travel")?;
/// let expected = measure::volume(&ball) + PI * 1.5_f64.powi(2) * travel.norm();
/// assert!((measure::volume(&capsule) / expected - 1.).abs() < 1e-9);
/// # Ok(())
/// # }
/// ```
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
