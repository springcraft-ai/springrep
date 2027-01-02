//! Where a face of the body grazes the motion at each τ, as a curve of one coordinate `x`: on a
//! plane, the line `A x + B y + C = 0` by the place along it from its point nearest the face's
//! middle; on a cylinder, cone or extrusion, whose rate is affine along `v`, and on a torus, whose
//! rate is `a cos v + b sin v`, the surface's first parameter `u`, the curve's `v` at each `u` read
//! from that closed form (doc/design.md, "Finding the curves"). A torus grazes along two curves, half
//! a turn of `v` apart.

use std::f64::consts::{FRAC_PI_2, PI};

use super::{Ctx, ruled, whole};
use crate::sweep::solid::funnel;

use crate::{
    Error, Result,
    geom::Surface,
    math::{Vec2, Vec3},
    numeric::jet::{Jet, Jet3},
};

/// The point of a plane, cylinder, cone, sphere or torus at the jets `u` and `v`, and its normal as
/// [`Surface::normal`] gives it there; `None` for any other surface.
pub(in crate::sweep::solid) fn surface_jet(s: &Surface, u: Jet, v: Jet) -> Option<(Jet3, Jet3)> {
    let c = Jet3::constant;
    let radial = |f: &crate::math::Frame| c(f.x).scale(u.cos()) + c(f.y).scale(u.sin());
    let (p, n) = match s {
        Surface::Plane(s) => {
            let f = &s.frame;
            (c(f.origin) + c(f.x).scale(u) + c(f.y).scale(v), c(f.z))
        }
        Surface::Cylinder(s) => {
            let f = &s.frame;
            let e = radial(f);
            (c(f.origin) + e.times(s.radius) + c(f.z).scale(v), e)
        }
        Surface::Cone(s) => {
            let f = &s.frame;
            let (sa, ca) = s.half_angle.sin_cos();
            let e = radial(f);
            let rho = v * sa + s.radius;
            (
                c(f.origin) + e.scale(rho) + c(f.z).scale(v * ca),
                e.times(ca) - c(f.z).times(sa),
            )
        }
        Surface::Sphere(s) => {
            let f = &s.frame;
            let e = radial(f);
            let n = e.scale(v.cos()) + c(f.z).scale(v.sin());
            (c(f.origin) + n.times(s.radius), n)
        }
        Surface::Revolution(r) => {
            let crate::geom::Curve::Ellipse(e) = &r.curve else {
                return None;
            };
            if e.frame.origin != r.origin || e.frame.y != r.axis {
                return None;
            }
            let d = c(e.frame.x).scale(u.cos()) + c(r.axis.cross(e.frame.x)).scale(u.sin());
            let (x, y) = (d.scale(v.cos()), c(r.axis).scale(v.sin()));
            let n = x.times(e.minor) + y.times(e.major);
            (
                c(r.origin) + x.times(e.major) + y.times(e.minor),
                n.scale(Jet::constant(1.) / n.dot(n).sqrt()),
            )
        }
        Surface::Torus(s) => {
            let f = &s.frame;
            let e = radial(f);
            let n = e.scale(v.cos()) + c(f.z).scale(v.sin());
            (c(f.origin) + e.times(s.major) + n.times(s.minor), n)
        }
        _ => return None,
    };
    // The natural normal turns over past a cone's apex or a torus's axis: the surface's own says
    // which way it faces.
    let own = s.normal(u.value(), v.value());
    Some(if own.dot(n.value()) < 0.0 {
        (p, -n)
    } else {
        (p, n)
    })
}

/// A grazing curve's closed form ([`CharMap`]'s kinds that have one), with what it reads of the
/// face: a plane's line by its point nearest `center`, an affine rate's zero along `v` between the
/// face's two bounds `v`, a harmonic rate's branch, or a cylinder's or cone's branch across its
/// rulings; of a torus that grazes along whole meridians throughout, one of them
/// ([`super::whole`]); or, where a carve asks for it, the boxes a curve with no closed form is solved in.
#[derive(Clone, Debug)]
pub(in crate::sweep::solid) enum ClosedForm {
    Oval,
    Great {
        pole: Vec3,
        first: Vec3,
    },
    Line {
        center: Vec2,
    },
    Linear {
        v: (f64, f64),
    },
    Harmonic {
        half: bool,
    },
    Across {
        minus: bool,
    },
    /// Where the rate is a product at every instant ([`super::ruled`]), the circle that grazes and
    /// each of the two rulings that do.
    Circle,
    Ruling {
        minus: bool,
    },
    Meridian {
        half: bool,
    },
    /// Of a torus that grazes along two whole meridians at every instant ([`super::whole`]), each of the
    /// two whole parallels that do too.
    Parallel {
        half: bool,
    },
    /// About a place and an instant at which a whole circle grazes, by the chart that solves both
    /// ([`super::pole`]).
    Round(super::Pole),
    Solved(std::sync::Arc<crate::sweep::solid::trim::sheets::spline::Boxes>),
}

/// The curve's point in the face's parameters as jets, at the place `x` (a jet) along it, under
/// the body twist `(ω, V)` (jets), on `surface` whose outward side `out` says: the closed forms
/// [`CharMap::uv`] reads, each derivative carried. `None` where the surface has no jet.
pub(in crate::sweep::solid) fn closed_uv(
    form: &ClosedForm,
    surface: &Surface,
    out: f64,
    (omega, vel): (Jet3, Jet3),
    xj: Jet,
) -> Option<(Jet, Jet)> {
    let rate =
        |u: Jet, v: Jet| surface_jet(surface, u, v).map(|(p, n)| n.dot(omega.cross(p) + vel) * out);
    let k = Jet::constant;
    match *form {
        ClosedForm::Oval => {
            let Surface::Revolution(r) = surface else {
                return None;
            };
            let crate::geom::Curve::Ellipse(e) = &r.curve else {
                return None;
            };
            let c = Jet3::constant;
            let axis = c(r.axis);
            let d = c(e.frame.x).scale(xj.cos()) + c(r.axis.cross(e.frame.x)).scale(xj.sin());
            let w = omega.cross(c(r.origin)) + vel;
            // Divide the normal rate by cos(v), positive between
            // the poles. The result is a+b tan(v)+h sin(v).
            let a = w.dot(d) * (e.minor / e.major);
            let b = w.dot(axis);
            let h = omega.cross(d).dot(axis) * (e.major - e.minor * e.minor / e.major);
            if b.value().abs() <= h.value().abs() {
                return None;
            }
            let (mut lo, mut hi) = (-FRAC_PI_2, FRAC_PI_2);
            loop {
                let v = (lo + hi) * 0.5;
                if v == lo || v == hi {
                    break;
                }
                let g = a.value() + b.value() * v.tan() + h.value() * v.sin();
                if g == 0. {
                    lo = v;
                    break;
                }
                if g.is_sign_positive() == b.value().is_sign_positive() {
                    hi = v
                } else {
                    lo = v
                }
            }
            // Newton doubles the number of correct Taylor orders.
            let mut v = k(lo);
            for _ in 0..2 {
                let cos = v.cos();
                v = v - (a + b * v.sin() / cos + h * v.sin()) / (b / (cos * cos) + h * cos);
            }
            Some((xj, v))
        }
        ClosedForm::Line { center } => {
            let c = rate(k(0.0), k(0.0))?;
            // For a steady twist the grazing line is fixed. Compute
            // its direction before adding the translation: differencing
            // placed points can lose alignment with the turn axis.
            // For a changing twist keep the full rate jets used by
            // the moving contact equations, including near tangency.
            let (a, b) = if let Surface::Plane(p) = surface
                && omega == Jet3::constant(omega.value())
                && vel == Jet3::constant(vel.value())
            {
                let grad = p.frame.z.cross(omega.value());
                (k(grad.dot(p.frame.x) * out), k(grad.dot(p.frame.y) * out))
            } else {
                (rate(k(1.), k(0.))? - c, rate(k(0.), k(1.))? - c)
            };
            let l = (a * a + b * b).sqrt();
            let g = a * center.x + b * center.y + c;
            let (mx, my) = (a / l, b / l);
            let (fx, fy) = (k(center.x) - mx * (g / l), k(center.y) - my * (g / l));
            // `dir = m.perp() = (−m.y, m.x)`.
            Some((fx - my * xj, fy + mx * xj))
        }
        ClosedForm::Linear { v: (v0, v1) } => {
            let g0 = rate(xj, k(v0))?;
            let g1 = rate(xj, k(v1))?;
            Some((xj, k(v0) - g0 * (v1 - v0) / (g1 - g0)))
        }
        ClosedForm::Harmonic { half } => {
            let a = rate(xj, k(0.0))?;
            let b = rate(xj, k(FRAC_PI_2))?;
            Some((xj, Jet::atan2(-a, b) + if half { PI } else { 0.0 }))
        }
        ClosedForm::Across { minus } => {
            let g0 = rate(k(0.0), xj)?;
            let g1 = rate(k(FRAC_PI_2), xj)?;
            let g2 = rate(k(PI), xj)?;
            let c = (g0 + g2) * 0.5;
            let (a, b) = ((g0 - g2) * 0.5, g1 - c);
            let r = (a * a + b * b).sqrt();
            let (mid, off) = (Jet::atan2(b, a), (-c / r).acos());
            Some((if minus { mid - off } else { mid + off }, xj))
        }
        ClosedForm::Circle => Some((xj, ruled::circle(surface, (omega, vel))?)),
        ClosedForm::Ruling { minus } => Some((ruled::ruling(surface, (omega, vel), minus)?, xj)),
        ClosedForm::Meridian { half } => {
            let Surface::Torus(t) = surface else {
                return None;
            };
            let c = Jet3::constant;
            let w = omega.cross(c(t.frame.origin)) + vel;
            let turn = if half { PI } else { 0.0 };
            let w = if w.value() == Vec3::ZERO {
                omega.cross(c(t.frame.z))
            } else {
                w
            };
            let way = Jet::atan2(w.dot(c(t.frame.y)), w.dot(c(t.frame.x)));
            Some((way + FRAC_PI_2 + turn, xj))
        }
        ClosedForm::Parallel { half } => {
            let Surface::Torus(t) = surface else {
                return None;
            };
            let (along, bend) = whole::parallels(t, (omega, vel));
            Some((xj, Jet::atan2(along, bend) + if half { PI } else { 0.0 }))
        }
        ClosedForm::Great { .. } | ClosedForm::Round(_) | ClosedForm::Solved(_) => None,
    }
}

#[derive(Clone, Copy, Debug)]
enum Kind {
    Line,
    Linear,
    /// The branch `atan2(−a, b)`, or the one half a turn of `v` on from it.
    Harmonic {
        half: bool,
    },
    /// On a cylinder or cone whose curves run nearly along its rulings, the curve by its `v`: at
    /// each `v` the rate is `a cos u + b sin u + c`, zero at `u = atan2(b, a) ± acos(−c / √(a² +
    /// b²))`, one branch each sign.
    Across {
        minus: bool,
    },
}

/// Whether the grazing curves of face `f`, a cylinder or cone, run nearly along its rulings: over
/// the span its curve's `v` lies on the face over less than a tenth of the face's `u`.
fn steep(ctx: &Ctx, f: usize) -> bool {
    let face = &ctx.faces[f];
    let (lo, hi) = (face.dom.lo, face.dom.hi);
    let (n, m) = (16, 64);
    let mut on = 0usize;
    let (mut change, mut size) = (0.0, 0.0);
    for i in 0..=n {
        let tau = i as f64 / n as f64;
        let tw = ctx.motion.body_twist(tau);
        let rate = |u: f64, v: f64| {
            let p = face.surface.eval(u, v);
            face.surface.normal(u, v).dot(tw.at(p))
        };
        for j in 0..m {
            let u = lo.x + (hi.x - lo.x) * (j as f64 + 0.5) / m as f64;
            let (g0, g1) = (rate(u, lo.y), rate(u, hi.y));
            if g0 * g1 <= 0.0 {
                on += 1;
            }
            change += (g1 - g0).abs();
            size += g0.abs() + g1.abs();
        }
    }
    // A rate the same all along each ruling grazes along whole rulings.
    change <= 1e-9 * size || (on > 0 && (on as f64) < 0.1 * ((n + 1) * m) as f64)
}

/// The grazing curve of face `face` over the span.
pub(super) struct CharMap<'c, 'a> {
    ctx: &'c Ctx<'a>,
    face: usize,
    kind: Kind,
    centre: Vec2,
}

impl<'c, 'a> CharMap<'c, 'a> {
    /// The grazing curves of face `f`. A torus whose rate's two coefficients vanish together at
    /// some `u` and `τ`, where it grazes along a whole meridian and its curves' `v` turns once
    /// round about that place, is refused. `still` is the instant inside the span the motion holds
    /// the face in its own surface at, if there is one: past it all the face's rates change sign.
    pub(super) fn of(
        ctx: &'c Ctx<'a>,
        f: usize,
        still: Option<f64>,
    ) -> Result<Vec<CharMap<'c, 'a>>> {
        let face = &ctx.faces[f];

        let kinds = CharMap::closed_kinds(ctx, f, &face.surface);

        let maps: Vec<CharMap> = kinds
            .into_iter()
            .map(|kind| CharMap {
                ctx,
                face: f,
                kind,
                centre: (face.dom.lo + face.dom.hi) * 0.5,
            })
            .collect();
        // A sphere's two branches trace one great circle, each whole: the other's point at `u` is
        // its antipode, this one's at `u + π`, as `atan2(−y, x) = −atan2(y, x)`. The branch to
        // sweep is the one whose `v` stays a latitude, between −π/2 and π/2: the first where the
        // rate's coefficient along the axis, `z·W`, is positive, the other where negative. Where it
        // changes sign over the span, the circle runs over a pole, where the curve's `u` has no
        // value, and the sweep is refused.
        let maps = match (&face.surface, maps.first()) {
            (Surface::Sphere(_), Some(m)) => {
                let n = 32;
                let signs: Vec<bool> = (0..=n)
                    .map(|k| k as f64 / n as f64)
                    .map(|t| m.coefficients(t, 0.0).y * still.map_or(1.0, |at| t - at))
                    .filter(|b| *b != 0.0)
                    .map(|b| b > 0.0)
                    .collect();
                match signs.first() {
                    Some(&up) if signs.iter().all(|&s| s == up) => maps
                        .into_iter()
                        .filter(|m| matches!(m.kind, Kind::Harmonic { half } if half != up))
                        .collect(),
                    _ => {
                        return Err(Error::Unsupported(
                            "a sweep along a motion whose velocity changes on the body, of a \
                             sphere whose grazing circle runs over a pole within a span"
                                .into(),
                        ));
                    }
                }
            }
            _ => maps,
        };
        if let Some(m) = maps.first()
            && matches!(m.kind, Kind::Harmonic { .. })
            && m.meridian()?
        {
            return Err(Error::Unsupported(
                "a sweep along a motion whose velocity changes on the body, of a torus that grazes \
                 along a whole meridian"
                    .into(),
            ));
        }
        Ok(maps)
    }

    /// The kinds of the closed-form curves of face `f`, on `surface`.
    fn closed_kinds(ctx: &Ctx, f: usize, surface: &Surface) -> Vec<Kind> {
        match surface {
            Surface::Plane(_) => vec![Kind::Line],
            Surface::Cylinder(_) | Surface::Cone(_) if steep(ctx, f) => {
                vec![Kind::Across { minus: false }, Kind::Across { minus: true }]
            }
            Surface::Cylinder(_) | Surface::Cone(_) | Surface::Extrusion(_) => vec![Kind::Linear],
            // A sphere's rate is `n·W` for `W` its center's velocity, `cos v (e(u)·W) + sin v (z·W)`:
            // a torus's, which it is with no major radius.
            Surface::Sphere(_) | Surface::Torus(_) => vec![
                Kind::Harmonic { half: false },
                Kind::Harmonic { half: true },
            ],
            _ => Vec::new(),
        }
    }

    /// The torus rate's coefficients `(a, b)` at `u` at `tau`.
    fn coefficients(&self, tau: f64, u: f64) -> Vec2 {
        Vec2::new(
            self.rate(tau, Vec2::new(u, 0.0)),
            self.rate(tau, Vec2::new(u, FRAC_PI_2)),
        )
    }

    /// Whether the face grazes along a whole meridian over the span, at an end of it too, proved
    /// as [`funnel::meridians`] does.
    fn meridian(&self) -> Result<bool> {
        let face = &self.ctx.faces[self.face];
        let Surface::Torus(t) = &face.surface else {
            return Ok(false);
        };
        let span = (0., 1.);
        let found = funnel::meridians(
            &crate::ctx::Ctx::NONE,
            t,
            (face.dom.lo.x, face.dom.hi.x),
            self.ctx.motion,
            span,
        )?;
        Ok(!found.is_empty())
    }

    fn surface(&self) -> &Surface {
        &self.ctx.faces[self.face].surface
    }

    /// The rate the face moves outward at `uv` at `tau`.
    fn rate(&self, tau: f64, uv: Vec2) -> f64 {
        let s = self.surface();
        let p = s.eval(uv.x, uv.y);
        s.normal(uv.x, uv.y)
            .dot(self.ctx.motion.body_twist(tau).at(p))
            * self.ctx.faces[self.face].out
    }
    pub(super) fn closed_form(&self) -> ClosedForm {
        let dom = &self.ctx.faces[self.face].dom;
        match self.kind {
            Kind::Line => ClosedForm::Line {
                center: self.centre,
            },
            Kind::Linear => ClosedForm::Linear {
                v: (dom.lo.y, dom.hi.y),
            },
            Kind::Harmonic { half } => ClosedForm::Harmonic { half },
            Kind::Across { minus } => ClosedForm::Across { minus },
        }
    }
    /// The range of the coordinate the face spans.
    pub(super) fn range(&self) -> (f64, f64) {
        match self.kind {
            Kind::Line => {
                let s = 2.0 * self.ctx.size.max(1.0);
                (-s, s)
            }
            Kind::Linear | Kind::Harmonic { .. } => {
                let dom = &self.ctx.faces[self.face].dom;
                (dom.lo.x, dom.hi.x)
            }
            Kind::Across { .. } => {
                let dom = &self.ctx.faces[self.face].dom;
                (dom.lo.y, dom.hi.y)
            }
        }
    }
}
