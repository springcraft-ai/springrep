//! Tori that graze along whole circles of theirs.
//!
//! With `o` a torus's center, `z` its axis, `R` the radius of its core circle and `e(u)` the way
//! out from the axis, a body twist `(ω, V)` moves its point `(u, v)` along its normal at the rate
//! `g = a(u) cos v + b(u) sin v`, for
//!
//! `a = e(u)·W`, `b = z·W − R·e(u)·m`, `W = ω × o + V`, `m = ω × z`.
//!
//! At each instant it is zero at two places of each meridian, opposite each other round the tube,
//! which follow each other into two curves over `u` (`v = atan2(−a, b)` and that plus π), but where
//! `a` and `b` vanish together: there the whole meridian grazes.
//!
//! **Throughout.** Where `W` runs across the axis and along `m` at every instant, `a` and `b` vanish
//! together at `u = ±90°` from `W`, at every instant: `g = (e(u)·W/|W|)·(|W| cos v − R (m·W/|W|) sin
//! v)`. So it is for a torus upright in a motion that keeps the planes across its axis, as the
//! rounded corner of an upright mill along a flat path, where `m` is zero; and for a ring carried in
//! its own plane as a wheel, its center going the way that plane does. The grazing set is then two
//! whole meridians and two whole parallels, `tan v = |W|²/(R m·W)`.
//!
//! **Taken here** is a face that ends at its parallels, or short of them, as an upright mill's
//! rounded corner does: it is tangent there to a plane that does not sweep. What grazes on it is
//! the two meridians. As a curve over `u` each would jump by half a turn of `v`; as a sheet over the
//! instant and the place round the tube, [`ClosedForm::Meridian`], it is smooth.
//!
//! **Taken too** is a face with a parallel inside it, along a path that bends: the two factors are read
//! apart, as a cylinder's are ([`super::ruled`]). The meridians' and the parallels' sheets are
//! tangent where they meet. A point `p` of such a place held still leaves the face as `H(σ)`, `H′ =
//! −g` along its path, both factors of `g` pass through zero at once, and `H` goes with `σ³`: the
//! body holds `p` just before or just after, so the wall goes from the one sheet to the other not
//! there but along a crossing of the two that starts at such a place at an end of the motion, where
//! they are tangent. **Not taken** is such a face where the motion keeps the planes across the axis:
//! the parallels move each in a plane of its own, which they cover twice.
//!
//! **For an instant.** Where `a` and `b` vanish together at one place `(u*, τ*)` alone, and their
//! derivatives there by `u` and `τ` are independent, `(g_u, g_τ) = (a_u cos v + b_u sin v, a_τ cos v +
//! b_τ sin v)` is zero for no `v`: the grazing set is a smooth surface about the whole meridian. But no
//! two of `τ`, `u` and `v` are its parameters all round it. By `(τ, u)` the meridian is one place, as
//! `g_v` is nothing along it. By `(τ, v)` two opposite places fail, where `g_u = 0`; there `g_τ` has
//! opposite signs, and it is how the depth bends at those two, so one of them may always be on the
//! wall. What serves is a chart by `(s, v)`, the instant and the place along the circle solved for:
//! [`Pole`](super::Pole), which the carve route takes ([`super::exact`]). The routes that follow a
//! sheet by its instant refuse such a motion, naming it.

use std::f64::consts::{PI, TAU};

use super::ClosedForm;
use crate::{
    geom::Torus,
    math::Vec3,
    numeric::jet::{Jet, Jet3},
    sweep::solid::{
        funnel::{
            self,
            iv::{Ad, D2},
        },
        motion::{Motion, STILL},
    },
    tol,
};

type V3 = [D2; 3];

// Tilting the axis into the core plane moves a placement by at
// most twice the outer radius times the chord of the tilt. The
// two end caps meet on separate branches while every tube angle
// has |r sin(v) tan(travel/2)| < R + r cos(v).
pub(in crate::sweep::solid) fn diameter_turn(t: &Torus, motion: &Motion) -> Option<Vec3> {
    use crate::sweep::solid::{grazing::FIT, motion::ROUNDED};
    let Motion::Turn {
        origin,
        axis,
        from,
        to,
    } = *motion
    else {
        return None;
    };
    let k = axis.unit()?;
    let travel = (to - from).abs();
    let tilt = k.dot(t.frame.z);
    let flat = (k - t.frame.z * tilt).unit()?;
    (origin == t.frame.origin
        && tilt.abs() <= ROUNDED
        && 2. * (t.major + t.minor) * (flat - k).norm() <= FIT
        && travel < PI
        && t.major * (travel / 2.).cos() > t.minor + tol::LINEAR
        && motion.steady()?.at(origin) == Vec3::ZERO)
        .then_some(k)
}

// Projecting a slide onto the core plane moves every placement by
// at most the discarded axial component. Require rounding scale as
// well, and stay below the first change of topology: at every height
// the end holes must still overlap, even at the inner equator.
pub(in crate::sweep::solid) fn level_slide(t: &Torus, d: Vec3) -> bool {
    let gap = d.dot(t.frame.z).abs();
    let length = d.norm();
    gap <= crate::sweep::solid::motion::ROUNDED * length
        && gap <= crate::sweep::solid::grazing::FIT
        && length + tol::LINEAR < 2. * (t.major - t.minor)
}

// Tilting the core plane onto the plane normal to the turn axis
// displaces each core point by at most the radius times the chord
// between unit normals. Offsetting by a ball and taking the union
// of rigid images preserve that bound.
pub(in crate::sweep::solid) fn parallel_core(t: &Torus, k: Vec3) -> bool {
    let gap = (k - t.frame.z).norm().min((k + t.frame.z).norm());
    gap <= tol::ANGULAR && t.major * gap <= tol::LINEAR
}

// The meridian's radial direction is the normalized cross product
// of the core normal with the direction of the center velocity.
// For the aligned normal this product has unit length. Changing
// the normal by a chord h changes the product by at most h, and
// normalizing it costs at most another h. The axial term costs
// at most h times the tube radius.
pub(in crate::sweep::solid) fn level_turn(t: &Torus, motion: &Motion) -> Option<Vec3> {
    let Motion::Turn { axis, .. } = *motion else {
        return None;
    };
    let mut k = axis.unit()?;
    if k.dot(t.frame.z) < 0. {
        k = -k;
    }
    let h = k.dist(t.frame.z);
    (h <= tol::ANGULAR
        && h * (2. * (t.major + t.minor) + t.minor) <= crate::sweep::solid::grazing::FIT)
        .then_some(k)
}

// At fixed tube angle v the normal rate is
// (W cos v − R m sin v)·e(u) + (W·z) sin v. Even where
// a complete meridian grazes, this can have two distinct
// longitude roots throughout the finite face. Keep both;
// the trims decide which stretches contribute.
pub(super) fn across(t: &Torus, motion: &Motion, range: (f64, f64)) -> bool {
    use crate::numeric::iv::Iv;
    let Some(tw) = motion.steady() else {
        return false;
    };
    let f = &t.frame;
    let w = tw.at(f.origin);
    let m = tw.omega.cross(f.z) * t.major;
    let scale = tw.v.norm() + tw.omega.norm() * (f.origin.norm() + t.major + t.minor);
    let margin = tol::ANGULAR * scale;
    // Use this chart only near a possible common zero of a and b:
    // the radial there is perpendicular to W in the core plane.
    let Some(radial) = f.z.cross(w).unit() else {
        return false;
    };
    if (w.dot(f.z).abs() - m.dot(radial).abs()).abs() > margin
        || range.1 - range.0 >= TAU
        || t.major <= t.minor
    {
        return false;
    }
    // The test above only selects candidates. Enclose even the
    // coefficients of the harmonic with the funnel's twist bounds.
    let Some((omega, vel)) = funnel::twist2(motion, D2::var(0., 1.)) else {
        return false;
    };
    let turn = cross(&omega, &fixed(f.origin));
    let w = std::array::from_fn(|i| turn[i].add(vel[i]));
    let m = cross(&omega, &fixed(f.z));
    let [x, y] = [f.x, f.y].map(|e| (dot(&w, &fixed(e)).v, dot(&m, &fixed(e)).v.scale(t.major)));
    let z = dot(&w, &fixed(f.z)).v;
    let mut todo = vec![Iv::new(range.0, range.1).spread(tol::LINEAR / t.minor)];
    while let Some(v) = todo.pop() {
        let (s, c) = (v.sin(), v.cos());
        let coeff = |(a, b)| c.mul(a).sub(s.mul(b));
        let r = coeff(x).sqr().add(coeff(y).sqr());
        let constant = s.mul(z);
        if r.lo > constant.spread(margin).sqr().hi {
            continue;
        }
        if r.hi <= constant.sqr().lo
            || v.rad() <= tol::ANGULAR
            || !(v.lo < v.mid() && v.mid() < v.hi)
        {
            return false;
        }
        todo.extend([Iv::new(v.lo, v.mid()), Iv::new(v.mid(), v.hi)]);
    }
    true
}

fn dot(a: &V3, b: &V3) -> D2 {
    a[0].mul(b[0]).add(a[1].mul(b[1])).add(a[2].mul(b[2]))
}

fn cross(a: &V3, b: &V3) -> V3 {
    std::array::from_fn(|i| {
        let (j, k) = ((i + 1) % 3, (i + 2) % 3);
        a[j].mul(b[k]).sub(a[k].mul(b[j]))
    })
}

fn fixed(v: Vec3) -> V3 {
    [v.x, v.y, v.z].map(D2::constant)
}

/// Whether what `f` reads of the motion is nothing at every instant, to [`STILL`] of `scale`:
/// over a stretch of half width `h` about `m` by Taylor's formula, `|f(m)| + |f′(m)|h +
/// |f″(m)|h²/2 + F h³/6`, `F` a bound of `|f‴|` over it; a stretch that does not tell is halved.
/// `Some(false)` where it is more than half as much somewhere, or not told: between the two either may
/// be the answer, and without such a gap one that comes to the very limit would be halved to the end.
/// `None` where the motion has no bounds.
fn nothing(f: &dyn Fn(D2) -> Option<D2>, scale: f64) -> Option<bool> {
    let least = STILL * scale;
    let mut left = vec![(0.0, 1.0)];
    while let Some((x, y)) = left.pop() {
        let (m, h) = (0.5 * (x + y), 0.5 * (y - x));
        let (at, over) = (f(D2::var(m, m))?, f(D2::var(x, y))?);
        if at.v.mig() > 0.5 * least {
            return Some(false);
        }
        let slope = at.d.mag() * h + at.dd.mag() * h * h / 2.0 + over.ddd.mag() * h.powi(3) / 6.0;
        if at.v.mag() + slope <= least {
            continue;
        }
        // Rounding alone keeps it from being told: it is not nothing for certain.
        if !(x < m && m < y) || at.v.rad() > least {
            return Some(false);
        }
        left.extend([(m, y), (x, m)]);
    }
    Some(true)
}

/// The grazing curves of `torus`, whose face runs over `v` from `vs.0` to `vs.1`, where it grazes
/// along two whole meridians throughout `motion`: those, and the two parallels where one is inside it:
/// see the module's words.
/// `None` where that is not so, or not proved.
pub(super) fn meridians(torus: &Torus, vs: (f64, f64), motion: &Motion) -> Option<Vec<ClosedForm>> {
    if diameter_turn(torus, motion).is_some() && vs.1 - vs.0 >= TAU - tol::ANGULAR {
        return Some(vec![
            ClosedForm::Meridian { half: false },
            ClosedForm::Meridian { half: true },
            ClosedForm::Parallel { half: false },
            ClosedForm::Parallel { half: true },
        ]);
    }
    let (o, z) = (fixed(torus.frame.origin), fixed(torus.frame.z));
    // `W` and `m`.
    let read = |tau: D2| -> Option<(V3, V3)> {
        let (omega, vel) = funnel::twist2(motion, tau)?;
        let turn = cross(&omega, &o);
        let w = std::array::from_fn(|i| turn[i].add(vel[i]));
        Some((w, cross(&omega, &z)))
    };
    // How fast it moves halfway: a rate it has for certain, no bound over the motion, which may be
    // far too much and let anything pass for nothing. One too low only refuses.
    let (w, m) = read(D2::var(0.5, 0.5))?;
    let least = |v: &V3| v.iter().map(|x| x.v.mig().powi(2)).sum::<f64>().sqrt();
    let (w, m) = (least(&w), least(&m));
    let fast = w.hypot(torus.major * m);
    let up = nothing(&|t| Some(dot(&read(t)?.0, &z)), fast)?;
    let across = |t: D2| {
        let (w, m) = read(t)?;
        Some(dot(&cross(&w, &m), &z))
    };
    if !up || !nothing(&across, fast * m.max(fast / torus.major))? {
        return None;
    }
    // Along the parallel at `v` the rate is nothing throughout, for a parallel the face ends at.
    let ends = |v: f64| {
        let (s, c) = v.sin_cos();
        let along = |t: D2| {
            let (w, m) = read(t)?;
            Some(dot(&w, &w).scale(c).add(dot(&w, &m).scale(torus.major * s)))
        };
        nothing(&along, fast * fast)
    };
    if nothing(&|t| read(t).map(|(w, _)| dot(&w, &w)), fast * fast)? {
        return None;
    }
    // The two parallels stand opposite each other: where one runs along an end of the face
    // throughout, the other is known throughout too, and must not be inside.
    let inside = |v: f64| {
        let past = (v - vs.0).rem_euclid(TAU);
        past > tol::ANGULAR && past < vs.1 - vs.0 - tol::ANGULAR
    };
    let clear = [vs.0, vs.1]
        .into_iter()
        .any(|end| !inside(end) && !inside(end + PI) && ends(end) == Some(true));
    let mut out = vec![
        ClosedForm::Meridian { half: false },
        ClosedForm::Meridian { half: true },
    ];
    if !clear {
        // Where `m` is nothing the parallels cover their planes twice.
        let turning = m.max(fast / torus.major);
        let flat = matches!(motion, Motion::Slide(d) if level_slide(torus, *d))
            || matches!(motion, Motion::Turn {axis, ..} if axis.unit().is_some_and(|k| parallel_core(torus, k)))
            || motion.steady().is_some_and(|tw| {
                let z = torus.frame.z;
                tw.omega.cross(z).norm() == 0. && tw.v.dot(z) == 0.
            });
        if !flat
            && nothing(&|t| read(t).map(|(_, m)| dot(&m, &m)), turning * turning) != Some(false)
        {
            return None;
        }
        out.extend([false, true].map(|half| ClosedForm::Parallel { half }));
    }
    Some(out)
}

/// What the torus's parallels that graze under the twist `(ω, V)` are told by, where the meridians
/// `±90°` from `W` do: `|W|²` and `R·m·W`, whose ratio is the tangent of `v` on both.
pub(super) fn parallels(t: &Torus, (omega, vel): (Jet3, Jet3)) -> (Jet, Jet) {
    let k = Jet3::constant;
    let w = omega.cross(k(t.frame.origin)) + vel;
    let m = omega.cross(k(t.frame.z));
    // With a fixed centre the rate is proportional to
    // sin(v) times the radial direction dotted with m.
    if w.value() == Vec3::ZERO && m.value() != Vec3::ZERO {
        return (Jet::constant(0.), Jet::constant(1.));
    }
    (w.dot(w), m.dot(w) * t.major)
}

/// The two factors of the rate of `t` at its body point `b` under the body twist `tw`, where it is a
/// product: `r·sin(v₀ − v)` for the parallels `v₀` and `v₀ + π` that graze, and the cosine of the angle
/// the point's way out makes with `W`, zero on the two meridians that do.
pub(super) fn factors(t: &Torus, tw: (Jet3, Jet3), b: Jet3) -> (Jet, Jet) {
    let k = Jet3::constant;
    let w = tw.0.cross(k(t.frame.origin)) + tw.1;
    let w = if w.value() == Vec3::ZERO {
        tw.0.cross(k(t.frame.z))
    } else {
        w
    };
    let (d, z) = (b - k(t.frame.origin), k(t.frame.z));
    let h = d.dot(z);
    let across = d - z.scale(h);
    let rho = across.dot(across).sqrt();
    let (along, bend) = parallels(t, tw);
    let size = (along * along + bend * bend).sqrt();
    (
        ((rho + -t.major) * along - h * bend) / size,
        across.dot(w) / (rho * w.dot(w).sqrt()),
    )
}
