/// A frame for the great circle normal to the centre velocity. Reflect its
/// pole onto minus that velocity's direction. The reflection is regular
/// wherever their sum is nonzero. Bound that sum by subdivision.
pub(super) fn great_frame(
    motion: &Motion,
    center: Point3,
    span: (f64, f64),
) -> Option<(Vec3, Vec3)> {
    // The circle's axis is perpendicular to every velocity. With
    // this pole the reflected basis turns uniformly along the path.
    if let Motion::Translate { path: crate::geom::Curve::Circle(c), .. } = motion {
        return Some((c.frame.z, c.frame.x));
    }
    let axes = [Vec3::X, Vec3::Y, Vec3::Z];
    let mut todo = vec![span];
    let mut lower = [1.; 6];
    while let Some((a, b)) = todo.pop() {
        let (w, v) = twist(motion, D::var(a, b))?;
        let speed = w.cross(D3::constant(center)).add(v).value();
        let Some(inv) = speed
            .0
            .iter()
            .fold(Iv::ZERO, |sum, x| sum.add(x.sqr()))
            .sqrt()
            .and_then(Iv::recip)
        else {
            let m = (a + b) * 0.5;
            if b - a <= tol::ANGULAR || !(a < m && m < b) {
                return None;
            }
            todo.extend([(a, m), (m, b)]);
            continue;
        };
        let dir = speed.scale(inv);
        let mut next = lower;
        for (i, x) in next.iter_mut().enumerate() {
            let dot = dir.0[i % 3].scale(if i < 3 { 1. } else { -1. });
            *x = f64::min(*x, dot.lo);
        }
        if next.iter().all(|&x| 1. + x <= tol::ANGULAR) {
            let m = (a + b) * 0.5;
            if b - a <= tol::ANGULAR || !(a < m && m < b) {
                return None;
            }
            todo.extend([(a, m), (m, b)]);
        } else {
            lower = next;
        }
    }
    let i = (0..6).max_by(|&i, &j| lower[i].total_cmp(&lower[j]))?;
    Some((
        axes[i % 3] * if i < 3 { 1. } else { -1. },
        axes[(i + 1) % 3],
    ))
}
