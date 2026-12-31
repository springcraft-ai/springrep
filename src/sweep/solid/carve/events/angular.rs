// Work on the real line, folding back onto the circle only after
// clipping at both finite motion ends. A span in `inside` has a
// witness at a fixed shaft section for every angle in the span.
fn insert(spans: &mut Vec<Iv>, mut x: Iv) {
    let i = spans.partition_point(|q| q.hi < x.lo);
    let mut j = i;
    while j < spans.len() && spans[j].lo <= x.hi {
        x = x.hull(spans[j]);
        j += 1;
    }
    spans.splice(i..j, [x]);
}
struct Angular {
    inside: Vec<Iv>,
    outside_bound: Vec<Iv>,
    ends: Vec<AngularEnd>,
}
#[derive(Clone, Copy, Debug)]
struct AngularEnd {
    right: bool,
    range: Iv,
    alpha: Iv,
    turn: i64,
    shaft: Iv,
    owners: [bool; 4], // shaft plane, radial level, time boundary, stationary flank
}

impl Band {
    // At fixed alpha undoing the table gives x,Y and hence r,theta.
    // The shaft angle must be between theta-x/rise+flank(d)+k*tau
    // at the two flanks. Map those angles through the actual finite
    // table rotation. No division by an assumed integral turn count.
    fn projected(
        &self,
        rho: f64,
        z: f64,
        angles: [[f64; 2]; 2],
        tol: f64,
        budget: usize,
    ) -> Option<Angular> {
        self.projected_in(Iv::new(0., TAU.next_up()), rho, z, angles, tol, budget)
    }

    // Only bounds material in this chart. A search for one owner
    // may restrict alpha; exposure still needs the entire turn.
    fn projected_in(
        &self,
        chart: Iv,
        rho: f64,
        z: f64,
        angles: [[f64; 2]; 2],
        tol: f64,
        mut budget: usize,
    ) -> Option<Angular> {
        let val = Iv::point;
        let [[a, b], [u, v]] = angles;
        if !(finite(chart)
            && chart.lo < chart.hi
            && rho > 0.
            && tol > 0.
            && a != b
            && u != v
            && [rho, z, a, b, u, v, tol].into_iter().all(f64::is_finite))
        {
            return None;
        }
        let ratio = val(v).sub(val(u)).div(val(b).sub(val(a)))?;
        if !finite(ratio) || ratio.holds_zero() {
            return None;
        }
        let period = Iv::new(TAU.next_down(), TAU.next_up());
        let allowance = val(tol).div(val(rho))?.lo;
        let radius = val(rho);
        let height = val(z);
        let mut inside = Vec::new();
        let mut outside_bound = Vec::new();
        let mut ends = Vec::new();
        let mut todo = std::collections::VecDeque::from([chart]);
        while let Some(alpha) = todo.pop_front() {
            budget = budget.checked_sub(1)?;
            let m = alpha.mid();
            let split = |q: &mut std::collections::VecDeque<Iv>| -> Option<()> {
                if !(alpha.lo < m && m < alpha.hi) {
                    return None;
                }
                q.extend([Iv::new(alpha.lo, m), Iv::new(m, alpha.hi)]);
                Some(())
            };
            let full = match self.over(radius, height, alpha, Iv::ZERO) {
                Reach::Clear => continue,
                Reach::Split => {
                    split(&mut todo)?;
                    continue;
                }
                Reach::Hits(hit) => hit,
            };
            let mid = match self.over(radius, height, val(m), Iv::ZERO) {
                Reach::Hits(hit) => Some(hit),
                _ => None,
            };
            let [l, h] = full.ends;
            // Derivative of the two untruncated table images.
            // Y'=x, x'=-Y, theta'=-(z-h)x/r². Resolve a common
            // lift before using the midpoint mean-value enclosure.
            let slopes = (|| {
                let x = radius.mul(alpha.cos());
                let y = radius.mul(alpha.sin());
                let q = y.sub(val(self.b));
                let z = height.sub(val(self.h));
                let r2 = q.sqr().add(z.sqr());
                let coarse = angle(q, z)?;
                let fine = angle(radius.mul(val(m).sin()).sub(val(self.b)), z)?;
                if coarse.sub(fine).mag() >= period.lo * 0.5 {
                    return None;
                }
                let theta = z.neg().mul(x).div(r2)?;
                let drift = q.mul(x).div(r2.sqrt()?)?.add(y.scale(self.taper));
                let rate = theta.add(y.div(val(self.rise))?);
                let mut edges = self
                    .flanks
                    .map(|[_, s]| val(1.).add(ratio.mul(rate.add(drift.scale(s)))));
                if ratio.hi < 0. {
                    edges.swap(0, 1)
                }
                edges.into_iter().all(finite).then_some(edges)
            })();
            let k = Iv::new(l.lo, h.hi).add(Iv::new(a, b)).div(period)?;
            if !finite(k) || k.mag() >= 2_f64.powi(f64::MANTISSA_DIGITS as i32 - 1) {
                return None;
            }
            let mut pending = Vec::new();
            for turn in k.lo.ceil() as i64..=k.hi.floor() as i64 {
                budget = budget.checked_sub(1)?;
                let winding = period.scale(turn as f64);
                let at = |section: Iv, hit: &Contact| {
                    let map = |w: Iv| {
                        section
                            .add(val(u))
                            .add(winding.sub(w).sub(val(a)).mul(ratio))
                    };
                    let [lo, hi] = hit.ends.map(map);
                    if ratio.hi < 0. { [lo, hi] } else { [hi, lo] }
                };
                let mut edges = at(alpha, &full);
                if let (Some(hit), Some(der)) = (&mid, slopes) {
                    let near = at(val(m), hit);
                    for j in 0..2 {
                        edges[j] = edges[j].meet(near[j].add(alpha.sub(val(m)).mul(der[j])))?;
                    }
                }
                let [left, right] = edges;
                let clip = alpha.add(Iv::new(u, v));
                if ![left, right, clip].into_iter().all(finite) {
                    return None;
                }
                let outer = Iv {
                    lo: left.lo.max(clip.lo),
                    hi: right.hi.min(clip.hi),
                };
                if outer.lo > outer.hi {
                    continue;
                }
                pending.push((outer, edges, turn));
                if let Some(hit) = &mid
                    && hit.whole
                {
                    let [p, q] = at(val(m), hit);
                    let lo = p.hi.max(val(m).add(val(u.min(v))).hi);
                    let hi = q.lo.min(val(m).add(val(u.max(v))).lo);
                    if lo <= hi {
                        insert(&mut inside, Iv { lo, hi })
                    }
                }
            }
            // Stop only with a certificate: each possible arc lies
            // within tol of an attained arc. Never fill the gap.
            if pending.iter().all(|(p, _, _)| {
                inside.iter().any(|q| {
                    val(q.lo).sub(val(p.lo)).hi <= allowance
                        && val(p.hi).sub(val(q.hi)).hi <= allowance
                })
            }) {
                for (p, edges, turn) in pending {
                    insert(&mut outside_bound, p);
                    let x = alpha.cos().scale(rho);
                    let y = alpha.sin().scale(rho).sub(val(self.b));
                    let mut r2 = y.sqr().add(height.sub(val(self.h)).sqr());
                    r2.lo = r2.lo.max(0.);
                    let d = r2.sqrt()?.sub(val(self.base)).sub(x.scale(self.taper));
                    let crosses = |q: Iv, domain: Iv| q.lo <= domain.lo || q.hi >= domain.hi;
                    for j in 0..2 {
                        let right = j == 1;
                        let stop = if right { u.max(v) } else { u.min(v) };
                        let clip = alpha.add(val(stop));
                        let edge = edges[j];
                        let combine = |x: f64, y: f64| if right { x.min(y) } else { x.max(y) };
                        let range = Iv {
                            lo: combine(clip.lo, edge.lo),
                            hi: combine(clip.hi, edge.hi),
                        };
                        let Some(range) = range.meet(p) else { continue };
                        let shaft = range.sub(alpha).sub(val(u)).div(ratio)?.add(val(a));
                        let Some(shaft) = shaft.meet(Iv::new(a, b)) else {
                            continue;
                        };
                        let owners = [
                            crosses(x, self.along),
                            crosses(d, self.across),
                            crosses(shaft, Iv::new(a, b)),
                            range.meet(edge).is_some()
                                && slopes.is_none_or(|der| der[j].holds_zero()),
                        ];
                        if owners.iter().any(|x| *x) {
                            ends.push(AngularEnd {
                                right,
                                range,
                                alpha,
                                turn,
                                shaft,
                                owners,
                            });
                        }
                    }
                }
            } else {
                split(&mut todo)?
            }
        }
        Some(Angular {
            inside,
            outside_bound,
            ends,
        })
    }
}
