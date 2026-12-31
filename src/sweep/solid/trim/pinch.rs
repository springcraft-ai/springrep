use crate::{
    geom::NurbsSurface,
    math::{Vec2, Vec3},
};

/// The parameter where `n`'s derivative drops rank near `w`: where `S_u × S_v` vanishes, by
/// Newton's method on its two components across the direction the sheet moves along there.
pub(in crate::sweep::solid) fn solve(n: &NurbsSurface, mut w: Vec2) -> Option<Vec2> {
    let (_, su, sv) = n.d1(w.x, w.y);
    let e = (if su.norm2() >= sv.norm2() { su } else { sv }).unit()?;
    let p1 = e
        .cross(if e.x.abs() < 0.9 { Vec3::X } else { Vec3::Y })
        .unit()?;
    let p2 = e.cross(p1);
    let ((u0, u1), (v0, v1)) = n.domain();
    for _ in 0..40 {
        let (_, su, sv) = n.d1(w.x, w.y);
        let [_, _, _, suu, suv, svv] = n.d2(w.x, w.y);
        let c = su.cross(sv);
        let cu = suu.cross(sv) + su.cross(suv);
        let cv = suv.cross(sv) + su.cross(svv);
        let (a, b, cc, d) = (cu.dot(p1), cv.dot(p1), cu.dot(p2), cv.dot(p2));
        let det = a * d - b * cc;
        if det == 0.0 {
            return None;
        }
        let (f1, f2) = (c.dot(p1), c.dot(p2));
        let step = Vec2::new((d * f1 - b * f2) / det, (a * f2 - cc * f1) / det);
        w = Vec2::new((w.x - step.x).clamp(u0, u1), (w.y - step.y).clamp(v0, v1));
        if step.norm() <= 1e-15 * (1.0 + w.norm()) {
            break;
        }
    }
    Some(w)
}
