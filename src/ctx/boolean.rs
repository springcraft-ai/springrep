//! The functions of [`crate::boolean`], with a [`Ctx`] first. Each polls before it starts and
//! marks its context done when it returns.

use crate::{
    Result,
    boolean::Op,
    ctx::Ctx,
    geom::Surface,
    math::{Point3, Vec3},
    topo::{Brep, SolidId},
};

/// [`crate::boolean::union`], under `ctx`.
pub fn union(ctx: &Ctx, a: &Brep, b: &Brep) -> Result<Brep> {
    ctx.poll()?;
    ctx.finish(crate::boolean::union(a, b))
}

/// [`crate::boolean::difference`], under `ctx`.
pub fn difference(ctx: &Ctx, a: &Brep, b: &Brep) -> Result<Brep> {
    ctx.poll()?;
    ctx.finish(crate::boolean::difference(a, b))
}

/// [`crate::boolean::intersection`], under `ctx`.
pub fn intersection(ctx: &Ctx, a: &Brep, b: &Brep) -> Result<Brep> {
    ctx.poll()?;
    ctx.finish(crate::boolean::intersection(a, b))
}

/// [`crate::boolean::apart_groups`], under `ctx`.
pub fn apart_groups(ctx: &Ctx, parts: &[&Brep]) -> Result<Vec<Vec<usize>>> {
    ctx.poll()?;
    ctx.finish(Ok(crate::boolean::apart_groups(parts)))
}

/// [`crate::boolean::union_all`], under `ctx`.
pub fn union_all(ctx: &Ctx, parts: &[&Brep]) -> Result<Brep> {
    ctx.poll()?;
    ctx.finish(crate::boolean::union_all(parts))
}

/// [`crate::boolean::difference_all`], under `ctx`.
pub fn difference_all(ctx: &Ctx, target: &Brep, tools: &[&Brep]) -> Result<Brep> {
    ctx.poll()?;
    ctx.finish(crate::boolean::difference_all(target, tools))
}

/// [`crate::boolean::boolean`], under `ctx`.
pub fn boolean(ctx: &Ctx, a: &Brep, b: &Brep, op: Op) -> Result<Brep> {
    ctx.poll()?;
    ctx.finish(crate::boolean::boolean(a, b, op))
}

/// [`crate::boolean::solids_of`], under `ctx`.
pub fn solids_of(ctx: &Ctx, x: &Brep, solids: &[SolidId]) -> Result<Brep> {
    ctx.poll()?;
    ctx.finish(Ok(crate::boolean::solids_of(x, solids)))
}

/// [`crate::boolean::half_space`], under `ctx`.
pub fn half_space(ctx: &Ctx, s: &Brep, origin: Point3, normal: Vec3) -> Result<Brep> {
    ctx.poll()?;
    ctx.finish(crate::boolean::half_space(s, origin, normal))
}

/// [`crate::boolean::split`], under `ctx`.
pub fn split(ctx: &Ctx, s: &Brep, origin: Point3, normal: Vec3) -> Result<(Brep, Brep)> {
    ctx.poll()?;
    ctx.finish(crate::boolean::split(s, origin, normal))
}

/// [`crate::boolean::same_domain`], under `ctx`.
pub fn same_domain(ctx: &Ctx, a: &Surface, b: &Surface) -> Result<bool> {
    ctx.poll()?;
    ctx.finish(Ok(crate::boolean::same_domain(a, b)))
}

/// [`crate::boolean::unify`], under `ctx`.
pub fn unify(ctx: &Ctx, b: &Brep) -> Result<Brep> {
    ctx.poll()?;
    ctx.finish(crate::boolean::unify(b))
}
