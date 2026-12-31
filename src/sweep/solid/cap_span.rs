/// Arc-length cover of a regular harmonic cap boundary. Each parameter
/// interval has two antipodal roots of a(x) cos θ + b(x) sin θ. Along
/// either root |θ'| = |a b' - b a'| / (a² + b²). The metric directions
/// are orthogonal. A whole grazing circle needs its own polar chart.
pub(super) fn cap_span(
    run: &Run,
    surface: &Surface,
    motion: &Motion,
    end: f64,
    lo: f64,
    hi: f64,
    side: f64,
) -> Option<Vec<Vec2>> {
    if !(lo < hi && side > 0. && bounded(motion, (end, end))) {
        return None;
    }
    let time = Iv::point(end);
    let mut pending = vec![(lo, hi)];
    let mut starts = vec![];
    while let Some((l, h)) = pending.pop() {
        run.poll().ok()?;
        let x = Iv::new(l, h);
        let (coeff, along, radius) = match surface {
            Surface::Torus(t) => (
                coefficients(t, motion, x, time),
                Iv::point(t.major).add(Iv::point(t.minor)),
                t.minor,
            ),
            Surface::Cylinder(c) => (
                cylinder_coefficients(c, motion, x, time),
                Iv::point(1.),
                c.radius,
            ),
            _ => return None,
        };
        let ([a, b], [[da, _], [db, _]]) = coeff;
        let off = a.mul(db).sub(b.mul(da)).div(a.sqr().add(b.sqr()));
        let m = x.mid();
        if !(l < m && m < h) {
            return None;
        }
        let width = Iv::point(h).sub(Iv::point(l));
        if off.is_none() && width.mul(along).hi <= tol::LINEAR {
            return None;
        }
        let length = off.and_then(|s| along.sqr().add(s.scale(radius).sqr()).sqrt());
        if length.is_none_or(|speed| speed.mul(width).hi > side) {
            pending.extend([(m, h), (l, m)]);
            continue;
        }
        let at = |angle| {
            if matches!(surface, Surface::Torus(_)) {
                Vec2::new(m, angle)
            } else {
                Vec2::new(angle, m)
            }
        };
        let value = |angle| {
            let uv = at(angle);
            rate(surface, motion, uv.x, uv.y, end)
        };
        let a = value(0.);
        let b = value(std::f64::consts::FRAC_PI_2);
        let angle = (-a).atan2(b);
        starts.extend([at(angle), at(angle + std::f64::consts::PI)]);
    }
    Some(starts)
}
