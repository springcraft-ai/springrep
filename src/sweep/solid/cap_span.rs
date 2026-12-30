pub(super) enum CapStarts {
    Points(Vec<Vec2>),
    Rulings { range: (f64, f64), depth: usize },
}

// A slide gives the same two generators at every height. Prove
// that all the subdivisions take exactly the same decisions before
// deferring their midpoints. The interval for the speed contains
// each child's interval by inclusion. Halving a width introduces
// at most one spacing at the largest endpoint in the midpoint.
fn ruling_depth(range: (f64, f64), speed: Iv, side: f64) -> Option<usize> {
    let (l, h) = range;
    let scale = l.abs().max(h.abs());
    if !(scale + scale).is_finite() {
        return None;
    }
    let spacing = scale.next_up() - scale;
    let mut width = Iv::point(h).sub(Iv::point(l));
    let mut depth = 0;
    while width.lo > spacing + spacing {
        let length = speed.mul(width);
        if length.hi <= side {
            return Some(depth);
        }
        if !length.lo.is_finite() || length.lo <= side {
            return None;
        }
        width = width.scale(0.5).add(Iv::new(-spacing, spacing));
        depth += 1;
    }
    None
}

impl CapStarts {
    pub(super) fn visit(
        self,
        surface: &Surface,
        motion: &Motion,
        end: f64,
        mut take: impl FnMut(Vec2) -> Result<()>,
    ) -> Result<()> {
        match self {
            Self::Points(points) => points.into_iter().try_for_each(take),
            Self::Rulings { range, depth } => {
                let mut todo = vec![(range, depth)];
                while let Some(((l, h), d)) = todo.pop() {
                    let m = Iv::new(l, h).mid();
                    if d > 0 {
                        todo.extend([((m, h), d - 1), ((l, m), d - 1)]);
                    } else {
                        for p in cap_pair(surface, motion, end, m) {
                            take(p)?;
                        }
                    }
                }
                Ok(())
            }
        }
    }
}

fn cap_pair(surface: &Surface, motion: &Motion, end: f64, m: f64) -> [Vec2; 2] {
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
    [at(angle), at(angle + std::f64::consts::PI)]
}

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
) -> Option<CapStarts> {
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
        if (l, h) == (lo, hi)
            && matches!((surface, motion), (Surface::Cylinder(_), Motion::Slide(_)))
            && let Some(depth) = length.and_then(|speed| ruling_depth((lo, hi), speed, side))
        {
            return Some(CapStarts::Rulings {
                range: (lo, hi),
                depth,
            });
        }
        if length.is_none_or(|speed| speed.mul(width).hi > side) {
            pending.extend([(m, h), (l, m)]);
            continue;
        }
        starts.extend(cap_pair(surface, motion, end, m));
    }
    Some(CapStarts::Points(starts))
}
