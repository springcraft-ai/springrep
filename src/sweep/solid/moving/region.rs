use crate::{geom::BSpline, math::Vec2, topo::pcurve::Extent};

/// How many times a surface may be fitted again over a box widened to hold its curves.
pub(in crate::sweep::solid) const AGAIN: usize = 3;

/// Widens a box of parameters to hold the parameter curve `s`, which lies in its control points' hull.
pub(in crate::sweep::solid) fn widen((lo, hi): &mut Extent, s: &BSpline) {
    for p in s.control_points() {
        let q = Vec2::new(p.x, p.y);
        (*lo, *hi) = (lo.min(q), hi.max(q));
    }
}

/// The box `wide`, which holds the box `own`, moved past each side of that by twice as far as it is.
pub(in crate::sweep::solid) fn past(own: Extent, wide: Extent) -> Extent {
    (wide.0 + (wide.0 - own.0), wide.1 + (wide.1 - own.1))
}
