//! Close rings and connect winding boundaries across periodic seams.

use super::*;

// A chord of a circular boundary can cut across a narrow annulus.
// For complete circles on a plane, test the entire inner disk against
// the outer radius. Leave room for both edge tolerances.
fn circle_border(
    ring: &[usize],
    halves: &[Half],
    pieces: &[PieceGeom],
) -> Option<(Point3, f64, f64)> {
    let &[h] = ring else { return None };
    let piece = &pieces[halves[h].curve];
    let Curve::Circle(c) = piece.curve.as_deref()? else {
        return None;
    };
    let gap = ((piece.range.1 - piece.range.0).abs() - 2. * PI).abs();
    (piece.v0 == piece.v1 && gap <= tol::ANGULAR && gap * c.radius <= FIT).then_some((
        c.frame.origin,
        c.radius,
        piece.tol,
    ))
}

impl Net<'_> {
    /// Chains the halves of each sheet into rings, and the rings into regions. Two rings that wind
    /// round a sheet's period with the wall between them are joined into one by a seam, a curve of
    /// its own that is added to the net with its halves and its edge.
    pub(super) fn regions(
        &mut self,
        halves: &mut Vec<Half>,
        pieces: &mut Vec<PieceGeom>,
    ) -> Result<Vec<Region>> {
        self.tip_arcs(halves, pieces)?;
        let mut out: Vec<Region> = Vec::new();
        for s in 0..self.sheets.len() {
            let fixed = self.fixed_arcs(s, halves, pieces)?;
            let mut left: Vec<usize> = (0..halves.len())
                .filter(|&i| halves[i].sheet == s)
                .collect();
            let mut rings: Vec<(Vec<usize>, Vec<Vec2>)> = Vec::new();
            let mut winding: Vec<Winding> = Vec::new();
            while !left.is_empty() {
                let first = left.remove(0);
                let mut ring = vec![first];
                let turn;
                {
                    let start = self.ends(&halves[first])[0];
                    loop {
                        let last = *ring.last().unwrap();
                        let v = self.ends(&halves[last])[1];
                        let end = *halves[last].pts.last().unwrap();
                        let near = |i: usize| {
                            let q = self.beside(s, halves[i].pts[0], end);
                            if fixed.contains(&v) {
                                let collapsed = |h: usize| pieces[halves[h].curve].curve.is_none();
                                if (q.x - end.x).abs() > tol::ANGULAR
                                    || collapsed(last) == collapsed(i)
                                {
                                    return false;
                                }
                            }
                            if matches!(self.sheets[s].map, SheetMap::Cap { .. })
                                && self
                                    .face_of(s)
                                    .and_then(|f| self.faces[f].ridge)
                                    .is_some_and(|tip| (tip - end.y).abs() <= tol::LINEAR)
                                && (q.x - end.x).abs() > tol::ANGULAR
                            {
                                return false;
                            }
                            // A sheet that meets itself has a corner there on either side.
                            if self.apart_round(s, q, end) {
                                return false;
                            }
                            let (Some(a), Some(b)) =
                                (self.sheets[s].generator(q), self.sheets[s].generator(end))
                            else {
                                return false;
                            };
                            // The body may touch the corner by one point of its own twice, or its place
                            // there be known no better, where an edge slides along itself.
                            let [a, b] = [a, b].map(|(tau, y)| Contact { tau, y });
                            let p = self.corners[v].p;
                            self.same(p, &a, &b) || self.at_once(p, &a, &b)
                        };
                        if v == start && near(first) {
                            let from = halves[first].pts[0];
                            turn = self.beside(s, from, end) - from;
                            break;
                        }
                        // Of the halves that leave from here the one nearest round clockwise from
                        // the way back: the wall lies between.
                        let back = halves[last].pts[halves[last].pts.len() - 2] - end;
                        let round = |i: usize| {
                            let d = halves[i].pts[1] - halves[i].pts[0];
                            let a = back.cross(d).atan2(back.dot(d));
                            if a > 0.0 {
                                std::f64::consts::TAU - a
                            } else {
                                -a
                            }
                        };
                        let next = left
                            .iter()
                            .copied()
                            .filter(|&i| self.ends(&halves[i])[0] == v && near(i))
                            .min_by(|&a, &b| round(a).total_cmp(&round(b)));
                        let Some(n) = next else {
                            let here =
                                (self.curves.iter())
                                    .filter(|c| c.ends.contains(&v))
                                    .map(|c| {
                                        let of: Vec<_> =
                                            c.beside.iter().map(|&s| self.sheet_title(s)).collect();
                                        format!(
                                            "{} between {}",
                                            self.title(c.sys),
                                            of.join(" and ")
                                        )
                                    });
                            let here: Vec<String> = here.collect();
                            return Err(unsupported(&format!(
                                "a ring on {} does not go on at {:?} after {}; there meet {}",
                                self.sheet_title(s),
                                self.corners[v].p,
                                self.title(self.curves[halves[last].curve].sys),
                                here.join(", ")
                            )));
                        };
                        let from = halves[n].pts[0];
                        let shift = self.beside(s, from, end) - from;
                        for q in &mut halves[n].pts {
                            *q = *q + shift;
                        }
                        left.retain(|&i| i != n);
                        ring.push(n);
                    }
                }
                let line: Vec<Vec2> = ring
                    .iter()
                    .flat_map(|&i| {
                        let p = &halves[i].pts;
                        p[..p.len() - 1].to_vec()
                    })
                    .collect();
                if turn == Vec2::ZERO {
                    rings.push((ring, line));
                } else {
                    winding.push(Winding { ring, line, turn });
                }
            }
            // A held sphere with only interior holes has no outer
            // trim in space. Close its chart at both occupied poles.
            if winding.is_empty()
                && !rings.is_empty()
                && rings.iter().all(|r| area(&r.1) < 0.)
                && let Some(f) = self.held_face(s)
                && self.faces[f].flow.is_some()
                && matches!(self.faces[f].surface, Surface::Sphere(_))
            {
                for sign in [-1., 1.] {
                    let from = Vec2::new(0., sign * std::f64::consts::FRAC_PI_2);
                    let turn = Vec2::new(-sign * std::f64::consts::TAU, 0.);
                    let p = self.sheets[s]
                        .point(from)
                        .ok_or_else(|| unsupported("undefined sphere pole"))?;
                    let k = self.corner(p, Vec::new(), &mut Vec::new());
                    self.pole_arc(s, k, from, turn, halves, pieces);
                    winding.push(Winding {
                        ring: vec![halves.len() - 1],
                        line: vec![from],
                        turn,
                    });
                }
            }
            for (a, b) in self.facing(s, winding, halves, pieces)? {
                let ring = self.across(s, a, b, &mut rings, halves, pieces)?;
                rings.push(ring);
            }
            // At an isolated saddle the two positive sectors on each
            // sheet meet at exactly one vertex. Splice the oriented
            // cycles there. A translation by a period leaves winding
            // unchanged, and the two winding numbers add.
            if matches!(self.sheets[s].map, SheetMap::Cap { .. }) {
                let mut splice = None;
                for i in 0..rings.len() {
                    if area(&rings[i].1) <= 0. {
                        continue;
                    }
                    for j in 0..i {
                        if area(&rings[j].1) <= 0. {
                            continue;
                        }
                        let a = &rings[i].0;
                        let b = &rings[j].0;
                        let mut shared = vec![];
                        for (u, &h) in a.iter().enumerate() {
                            let v = self.ends(&halves[h])[0];
                            for (w, &g) in b.iter().enumerate() {
                                if self.ends(&halves[g])[0] == v {
                                    shared.push((u, w, v))
                                }
                            }
                        }
                        let &[(u, w, v)] = shared.as_slice() else {
                            continue;
                        };
                        let arms = [
                            a[u],
                            a[(u + a.len() - 1) % a.len()],
                            b[w],
                            b[(w + b.len() - 1) % b.len()],
                        ];
                        let sys = self.curves[halves[arms[0]].curve].sys;
                        if !arms
                            .iter()
                            .all(|&h| self.curves[halves[h].curve].sys == sys)
                        {
                            continue;
                        }
                        if !self.exact_saddle(sys, self.corners[v].p) {
                            continue;
                        }
                        let from = halves[a[u]].pts[0];
                        let to = halves[b[w]].pts[0];
                        let shift = self.beside(s, from, to) - from;
                        if (from + shift - to).norm() > tol::ANGULAR {
                            continue;
                        }
                        if splice.is_some() {
                            return Err(unsupported("ambiguous saddle pairing"));
                        }
                        splice = Some((i, j, u, w, shift));
                    }
                }
                if let Some((i, j, u, w, shift)) = splice {
                    let (mut a, _) = rings.remove(i);
                    for &h in &a {
                        for q in &mut halves[h].pts {
                            *q = *q + shift
                        }
                    }
                    a.rotate_left(u);
                    let (b, line) = &mut rings[j];
                    b.rotate_left(w);
                    b.extend(a);
                    *line = corners_line(b, halves);
                }
            }
            let (outer, holes): (Vec<_>, Vec<_>) =
                rings.into_iter().partition(|r| area(&r.1) > 0.0);
            let base = out.len();
            for (r, l) in outer {
                out.push(Region {
                    sheet: s,
                    rings: vec![r],
                    lines: vec![l],
                });
            }
            for (r, mut l) in holes {
                let disk = matches!(
                    self.sheets[s].map,
                    SheetMap::Cap {
                        surface: Surface::Plane(_),
                        ..
                    }
                )
                .then(|| circle_border(&r, halves, pieces))
                .flatten();
                // The place of the hole, by whole periods, that a region holds.
                let Some((k, w)) = (base..out.len())
                    .flat_map(|k| {
                        let places = self.images(s, l[0], &out[k].lines[0]).into_iter();
                        places.map(move |q| (k, q))
                    })
                    .filter(|&(k, q)| {
                        if let Some((p, radius, slack)) = disk
                            && let Some((o, outer, margin)) =
                                circle_border(&out[k].rings[0], halves, pieces)
                        {
                            return p.dist(o) + radius + slack + margin < outer;
                        }
                        holds(&out[k].lines[0], q)
                    })
                    .min_by(|a, b| area(&out[a.0].lines[0]).total_cmp(&area(&out[b.0].lines[0])))
                    .map(|(k, q)| (k, q - l[0]))
                else {
                    return Err(unsupported(&format!(
                        "a hole in no region of {}",
                        self.sheet_title(s)
                    )));
                };
                for &h in &r {
                    for q in &mut halves[h].pts {
                        *q = *q + w;
                    }
                }
                for q in &mut l {
                    *q = *q + w;
                }
                out[k].rings.push(r);
                out[k].lines.push(l);
            }
        }
        Ok(out)
    }

    /// Whether two places of sheet `s` lie nearer a whole turn of its face apart than none.
    fn apart_round(&self, s: usize, p: Vec2, q: Vec2) -> bool {
        let turn = over(&self.sheets[s])
            .and_then(Over::own)
            .filter(|r| r.wraps());
        (turn.and_then(|r| r.period)).is_some_and(|x| {
            let [p, q] = [p, q].map(|q| self.sheets[s].spot(q).y);
            (p - q).abs() > 0.5 * x
        })
    }

    /// The places of sheet `s`'s parameters whole periods from `q` that lie in the box of `line`.
    fn images(&self, s: usize, q: Vec2, line: &[Vec2]) -> Vec<Vec2> {
        let (lo, hi) = span(line);
        let each = |q: f64, lo: f64, hi: f64, p: Option<f64>| -> Vec<f64> {
            let Some(p) = p else { return vec![q] };
            let first = ((lo - q) / p).ceil() as i64;
            let last = ((hi - q) / p).floor() as i64;
            (first..=last).map(|k| q + k as f64 * p).collect()
        };
        let [x, y] = self.periods(s);
        let ys = each(q.y, lo.y, hi.y, y);
        (each(q.x, lo.x, hi.x, x).into_iter())
            .flat_map(|x| ys.iter().map(move |&y| Vec2::new(x, y)))
            .collect()
    }

    /// The ways from a place of sheet `s`'s parameters to its others a period or none away.
    fn shifts(&self, s: usize) -> Vec<Vec2> {
        let mut out = vec![Vec2::ZERO];
        let [x, y] = self.periods(s);
        for d in [x.map(|p| Vec2::new(p, 0.0)), y.map(|p| Vec2::new(0.0, p))] {
            let Some(d) = d else { continue };
            for k in 0..out.len() {
                let q = out[k];
                out.extend([q + d, q - d]);
            }
        }
        out
    }

    /// The rings that wind round sheet `s`, in pairs with the wall between the two.
    ///
    /// Rings that wind once and do not cross lie one beyond the other: one lies beyond another
    /// where the way across from any place of it crosses that one an odd number of times. The wall
    /// lies on the left of each, so each that runs the one way bounds it with the next beyond
    /// that runs the other way, or, on a ball, with the pole beyond the last ([`Net::pole`]).
    fn facing(
        &mut self,
        s: usize,
        mut rings: Vec<Winding>,
        halves: &mut Vec<Half>,
        pieces: &mut Vec<PieceGeom>,
    ) -> Result<Vec<(Winding, Winding)>> {
        let name = self.sheet_title(s);
        let alone = || {
            unsupported(&format!(
                "a ring that winds round {name} with no other across the wall from it"
            ))
        };
        if rings.is_empty() {
            return Ok(Vec::new());
        }
        // The turn as the first coordinate, what is on its left as the second.
        let along_x = rings[0].turn.y == 0.0;
        let period = self.periods(s)[usize::from(!along_x)].ok_or_else(alone)?;
        let across = self.periods(s)[usize::from(along_x)];
        let other = across.unwrap_or(1.);
        let axes = |q: Vec2| if along_x { q } else { Vec2::new(q.y, -q.x) };
        let invalid = || unsupported(&format!("incompatible windings on {name}"));
        let turns = |t| -> Option<_> {
            let p = axes(t);
            Some((
                winding_index((p.x / period).round())?,
                winding_index((p.y / other).round())?,
            ))
        };
        let (m, n) = turns(rings[0].turn).ok_or_else(invalid)?;
        let (m, n) = if m < 0 { (-m, -n) } else { (m, n) };
        if m == 0
            || rings
                .iter()
                .any(|r| ![Some((m, n)), Some((-m, -n))].contains(&turns(r.turn)))
        {
            return Err(invalid());
        }
        let (u, v) = transverse(m, n).ok_or_else(invalid)?;
        // Only the ordering test needs these coordinates. Leave the
        // actual trims in the surface's own parameter chart.
        let flat = |q: Vec2| {
            let q = axes(q);
            if n == 0 {
                return q;
            }
            Vec2::new(
                v as f64 * q.x - u as f64 * q.y * period / other,
                m as f64 * q.y - n as f64 * q.x * other / period,
            )
        };
        // How many times the way across from `q` crosses ring `r` and its places periods away.
        let beyond = |q: Vec2, r: &Winding| {
            // The first of the places `q.x + k·period` at a point or past it. The ring's end is its first
            // point, a turn on: read by itself it may be told another way by rounding, as where the
            // ring starts abreast of `q`.
            let first = |p: &Vec2| (((flat(*p).x - q.x) / period).ceil() as i64, flat(*p));
            let mut at: Vec<(i64, Vec2)> = r.line.iter().map(first).collect();
            let turn = flat(r.turn);
            at.push((at[0].0 + (turn.x / period).round() as i64, at[0].1 + turn));
            let crossed = at.windows(2).map(|w| {
                // Those between the two where the side lies beyond.
                let [(i, a), (j, b)] = [w[0], w[1]];
                (i.min(j)..i.max(j))
                    .filter(|&k| {
                        let x = q.x + k as f64 * period;
                        a.y + (b.y - a.y) * (x - a.x) / (b.x - a.x) > q.y
                    })
                    .count()
            });
            crossed.sum::<usize>() % 2 == 1
        };
        // Where the way across is a period too, a ring stands at any of its places periods away. Each
        // is taken between the first ring and that one's next place beyond, and the first at that
        // next place itself where the wall lies on this side of it: so none is open.
        if let Some(p) = across {
            let (a, b) = (u as f64 * period, v as f64 * p);
            let up = if along_x {
                Vec2::new(a, b)
            } else {
                Vec2::new(-b, a)
            };
            let mut ways = Vec::new();
            for r in &rings[1..] {
                let (q, mut way) = (r.line[0], Vec2::ZERO);
                while beyond(flat(q + way), &rings[0]) {
                    if flat(q + (way + up)).y.partial_cmp(&flat(q + way).y)
                        != Some(std::cmp::Ordering::Greater)
                    {
                        return Err(invalid());
                    }
                    way = way + up;
                }
                while !beyond(flat(q + way - up), &rings[0]) {
                    if flat(q + (way - up)).y.partial_cmp(&flat(q + way).y)
                        != Some(std::cmp::Ordering::Less)
                    {
                        return Err(invalid());
                    }
                    way = way - up;
                }
                ways.push(way);
            }
            let back = flat(rings[0].turn).x < 0.0;
            ways.insert(0, if back { up } else { Vec2::ZERO });
            for (r, way) in rings.iter_mut().zip(ways) {
                for &h in &r.ring {
                    for q in &mut halves[h].pts {
                        *q = *q + way;
                    }
                }
                for q in &mut r.line {
                    *q = *q + way;
                }
            }
        }
        let rank: Vec<usize> = (rings.iter().enumerate())
            .map(|(i, r)| {
                let q = flat(r.line[0]);
                (0..rings.len())
                    .filter(|&j| j != i && !beyond(q, &rings[j]))
                    .count()
            })
            .collect();
        let mut order: Vec<usize> = (0..rings.len()).collect();
        order.sort_by_key(|&i| rank[i]);
        if order.iter().enumerate().any(|(i, &j)| rank[j] != i) {
            return Err(invalid());
        }
        let mut out = Vec::new();
        // The wall goes on past the first or the last where that is to the left of it.
        let up = |k: usize| flat(rings[k].turn).x > 0.0;
        let (below, above) = (!up(order[0]), up(order[order.len() - 1]));
        let mut taken: Vec<Option<Winding>> = rings.drain(..).map(Some).collect();
        for (open, end) in [(below, 0), (above, order.len() - 1)] {
            if !open {
                continue;
            }
            let ring = taken[order[end]].as_ref().ok_or_else(alone)?;
            let pole = self.pole(s, ring, halves, pieces).ok_or_else(alone)?;
            taken.push(Some(pole));
        }
        // The poles' places, taken last.
        let n = order.len();
        if above {
            order.push(n + usize::from(below));
        }
        if below {
            order.insert(0, n);
        }
        for two in order.chunks(2) {
            let (Some(a), Some(b)) = (
                taken[two[0]].take(),
                two.get(1).and_then(|&k| taken[k].take()),
            ) else {
                return Err(alone());
            };
            if flat(a.turn).x < 0.0 || flat(b.turn).x > 0.0 {
                return Err(alone());
            }
            out.push((a, b));
        }
        Ok(out)
    }

    /// The ring a ball's pole or a cone's tip makes on its cap `s`, across the wall from `ring`, which winds round it
    /// with nothing else beyond: a piece of no length that runs back once round the parameters along
    /// the pole. It starts abreast of the ring's corner nearest the pole. `None` where the sheet has
    /// no pole there.
    pub(super) fn pole(
        &mut self,
        s: usize,
        ring: &Winding,
        halves: &mut Vec<Half>,
        pieces: &mut Vec<PieceGeom>,
    ) -> Option<Winding> {
        let SheetMap::Cap { surface, tau, .. } = &self.sheets[s].map else {
            return None;
        };
        let v = match surface {
            Surface::Sphere(_) | Surface::Revolution(_) => {
                std::f64::consts::FRAC_PI_2.copysign(ring.turn.x)
            }
            Surface::Cone(_) => {
                let (v, end) = self.faces[self.face_of(s)?].apex?;
                if *tau != end || (v - ring.line[0].y) * ring.turn.x <= 0.0 {
                    return None;
                }
                v
            }
            _ => return None,
        };
        let corners = ring.ring.iter().map(|&h| halves[h].pts[0]);
        let near = corners.min_by(|a, b| (v - a.y).abs().total_cmp(&(v - b.y).abs()))?;
        let (from, turn) = (Vec2::new(near.x, v), -ring.turn);
        let p = self.sheets[s].point(from)?;
        let k = self.corner(p, Vec::new(), &mut Vec::new());
        self.pole_arc(s, k, from, turn, halves, pieces);
        Some(Winding {
            ring: vec![halves.len() - 1],
            line: vec![from],
            turn,
        })
    }

    /// At an exposed tip the two curves on a cap meet at one vertex
    /// but two longitudes. Join them along the collapsed boundary of
    /// the cap with the interior on the left.
    fn tip_arcs(&mut self, halves: &mut Vec<Half>, pieces: &mut Vec<PieceGeom>) -> Result<()> {
        for s in 0..self.sheets.len() {
            let sh = &self.sheets[s];
            let SheetMap::Cap { .. } = sh.map else {
                continue;
            };
            let Some(v) = self.face_of(s).and_then(|f| self.faces[f].ridge) else {
                continue;
            };
            let mut arrivals = halves
                .iter()
                .filter(|h| h.sheet == s && (h.pts.last().unwrap().y - v).abs() <= tol::LINEAR);
            let Some(arrive) = arrivals.next() else {
                continue;
            };
            let k = self.ends(arrive)[1];
            let mut departures = halves
                .iter()
                .filter(|h| h.sheet == s && self.ends(h)[0] == k);
            let leave = departures
                .next()
                .ok_or_else(|| unsupported("a cap that does not leave its tip"))?;
            if arrivals.next().is_some() || departures.next().is_some() {
                return Err(unsupported("several cap sectors at a cone tip"));
            }
            let from = *arrive.pts.last().unwrap();
            let sign = (sh.lo.y + sh.hi.y - 2.0 * v).signum();
            let angle = sign * ((leave.pts[0].x - from.x) * sign).rem_euclid(2.0 * PI);
            self.pole_arc(s, k, from, Vec2::new(angle, 0.0), halves, pieces);
        }
        Ok(())
    }

    // On a turning great circle the generator is fixed in the body.
    // At an axis hit its full time interval therefore maps to the
    // same point. Keep that interval in the trim, just as the range
    // of longitudes is retained at a cone tip.
    fn fixed_arcs(
        &mut self,
        s: usize,
        halves: &mut Vec<Half>,
        pieces: &mut Vec<PieceGeom>,
    ) -> Result<Vec<usize>> {
        let mut fixed = vec![];
        // Where a circular generator meets the axis, each side
        // ends along the whole time interval at one fixed point.
        // A secant has two such points. Pair the time lifts at
        // each separately, just as at a tangency.
        if let Some(e) = self.edge_of(s)
            && matches!(self.edges[e].curve, Curve::Circle(_))
            && let Motion::Turn { origin, axis, .. } = *self.carve.motion
            && let Some(k) = axis.unit()
        {
            let mut links = vec![];
            for a in halves.iter().filter(|a| a.sheet == s) {
                let v = self.ends(a)[1];
                if (self.corners[v].p - origin).cross(k).norm() > FIT {
                    continue;
                }
                let from = *a.pts.last().unwrap();
                let mut next = halves
                    .iter()
                    .filter(|b| b.sheet == s && self.ends(b)[0] == v);
                let (Some(b), Some(c), None) = (next.next(), next.next(), next.next()) else {
                    continue;
                };
                for h in [b, c] {
                    let to = self.beside(s, h.pts[0], from);
                    if (to.x - from.x).abs() > tol::ANGULAR && (to.y - from.y).abs() <= tol::ANGULAR
                    {
                        links.push((v, from, to - from));
                    }
                }
            }
            for (v, from, d) in links {
                fixed.push(v);
                self.pole_arc(s, v, from, d, halves, pieces);
            }
            return Ok(fixed);
        }
        let sh = &self.sheets[s];
        if !matches!(
            sh.map,
            SheetMap::Graze {
                form: ClosedForm::Great { .. },
                surface: Surface::Sphere(_),
                ..
            } | SheetMap::Graze {
                surface: Surface::Torus(_),
                form: ClosedForm::Parallel { .. },
                ..
            } | SheetMap::Graze {
                // On a tilted plane the grazing line goes through
                // the axis. The point there has every time as a
                // preimage, even when the plane is a flat end cap.
                form: ClosedForm::Line { .. },
                surface: Surface::Plane(_),
                still: None,
                ..
            } | SheetMap::Graze {
                form: ClosedForm::Ruling { .. } | ClosedForm::Across { .. },
                surface: Surface::Cylinder(_) | Surface::Cone(_),
                ..
            }
        ) {
            return Ok(fixed);
        }
        let Motion::Turn { origin, axis, .. } = sh.motion else {
            return Ok(fixed);
        };
        let Some(k) = axis.unit() else {
            return Ok(fixed);
        };
        let mut links = vec![];
        for a in halves.iter().filter(|a| a.sheet == s) {
            let v = self.ends(a)[1];
            if (self.corners[v].p - origin).cross(k).norm() > FIT {
                continue;
            }
            let from = *a.pts.last().unwrap();
            let mut next = halves
                .iter()
                .filter(|h| h.sheet == s && self.ends(h)[0] == v)
                .filter(|h| {
                    // A ruling or equator through the pivot sweeps a
                    // sector on each side. Pair edges on the same
                    // side of the collapsed orbit.
                    if !matches!(
                        sh.map,
                        SheetMap::Graze {
                            surface: Surface::Cylinder(_),
                            form: ClosedForm::Ruling { .. },
                            ..
                        } | SheetMap::Graze {
                            surface: Surface::Torus(_),
                            form: ClosedForm::Parallel { .. },
                            ..
                        }
                    ) {
                        return true;
                    }
                    let incoming = a
                        .pts
                        .iter()
                        .rev()
                        .map(|q| q.y - from.y)
                        .find(|d| d.abs() > FIT);
                    let outgoing = h
                        .pts
                        .iter()
                        .map(|q| q.y - h.pts[0].y)
                        .find(|d| d.abs() > FIT);
                    incoming.zip(outgoing).is_none_or(|(x, y)| x * y > 0.)
                });
            let Some(b) = next.next() else { continue };
            if next.next().is_some() {
                return Err(unsupported("several grazing sectors at a fixed point"));
            }
            let to = self.beside(s, b.pts[0], from);
            if (to.x - from.x).abs() > tol::ANGULAR && (to.y - from.y).abs() <= tol::ANGULAR {
                links.push((v, from, to - from));
            }
        }
        for (v, from, d) in links {
            fixed.push(v);
            self.pole_arc(s, v, from, d, halves, pieces);
        }
        Ok(fixed)
    }

    fn pole_arc(
        &mut self,
        s: usize,
        k: usize,
        from: Vec2,
        turn: Vec2,
        halves: &mut Vec<Half>,
        pieces: &mut Vec<PieceGeom>,
    ) {
        let p = self.corners[k].p;
        let node = |q: Vec2| Node { q: [q, q], p };
        let c = self.curves.len();
        self.curves.push(WallCurve {
            sys: Sys::On(
                s,
                Con::Line {
                    at: from,
                    way: turn,
                },
            ),
            nodes: vec![node(from), node(from + turn)],
            ends: [k, k],
            beside: vec![s, s],
            eased: [None; 2],
        });
        pieces.push(PieceGeom {
            curve: None,
            range: (0.0, 1.0),
            v0: k,
            v1: k,
            tol: tol::LINEAR,
        });
        halves.push(Half {
            curve: c,
            sheet: s,
            side: Some(0),
            forward: true,
            pts: vec![from, from + turn],
        });
    }

    /// The two rings `a` and `b` that wind round sheet `s`, with the wall between them, made one:
    /// joined by a seam, or, where no line runs clear from the one to the other, by several, from
    /// hole to hole of `rings` on the way, which are then no holes of their own. Of the ways
    /// across the shortest is taken (Dijkstra, "A note on two problems in connexion with graphs",
    /// Numerische Mathematik 1, 1959).
    pub(super) fn across(
        &mut self,
        s: usize,
        a: Winding,
        b: Winding,
        rings: &mut Vec<(Vec<usize>, Vec<Vec2>)>,
        halves: &mut Vec<Half>,
        pieces: &mut Vec<PieceGeom>,
    ) -> Result<(Vec<usize>, Vec<Vec2>)> {
        let mut holes: Vec<Winding> = Vec::new();
        for (ring, line) in std::mem::take(rings) {
            if area(&line) > 0.0 {
                rings.push((ring, line));
            } else {
                let turn = Vec2::ZERO;
                holes.push(Winding { ring, line, turn });
            }
        }
        // The first is `a`, the last `b`, the holes between.
        let mut all = vec![a];
        all.append(&mut holes);
        all.push(b);
        let n = all.len();
        let mut far = vec![(f64::INFINITY, 0); n];
        let mut done = vec![false; n];
        far[0].0 = 0.0;
        while let Some(k) = (0..n)
            .filter(|&k| !done[k] && far[k].0.is_finite())
            .min_by(|&i, &j| far[i].0.total_cmp(&far[j].0))
        {
            done[k] = true;
            if k == n - 1 {
                break;
            }
            for m in (0..n).filter(|&m| !done[m]).collect::<Vec<_>>() {
                if let Some(line) = self.line(s, &all[k], &all[m], halves)
                    && far[k].0 + line.long < far[m].0
                {
                    far[m] = (far[k].0 + line.long, k);
                }
            }
        }
        let name = self.sheet_title(s);
        let none = || {
            unsupported(&format!(
                "a face that winds round {name} with no line across it from corner to corner"
            ))
        };
        if !done[n - 1] {
            return Err(none());
        }
        let mut way = vec![n - 1];
        while way[way.len() - 1] != 0 {
            way.push(far[way[way.len() - 1]].1);
        }
        let mut all: Vec<Option<Winding>> = all.into_iter().map(Some).collect();
        let mut ring = all[0].take().ok_or_else(none)?;
        for &k in way.iter().rev().skip(1) {
            let next = all[k].take().ok_or_else(none)?;
            let line = self.line(s, &ring, &next, halves).ok_or_else(none)?;
            ring = self.joined(s, (ring, next), line, halves, pieces)?;
        }
        rings.extend(all.into_iter().flatten().map(|h| (h.ring, h.line)));
        Ok((ring.ring, ring.line))
    }

    /// Of each corner of `ring`, where each of its halves starts, the ways out of it along the ring and
    /// back, for [`into`] to tell what lies between them. `None` for a corner a curve is not solved up to:
    /// no seam is laid from there.
    ///
    /// The chord to a curve's next point is not the way the curve sets out. At the tip of a crease the
    /// sheet drops in rank, so that a curve may turn far in the parameters over a step that is short in
    /// space, and a line that leaves the tip beside the chord may lie between it and the curve's own way
    /// there: it sets out off the wall, and crosses the curve before the chord ends. So the step is halved
    /// toward the corner until it is as short as a corner is wide, and the line is held to every one.
    pub(super) fn fans(&self, ring: &[usize], halves: &[Half]) -> Vec<Option<Fan>> {
        let ways = |h: usize, first: bool| -> Option<Vec<Vec2>> {
            let half = &halves[h];
            let (sys, nodes) = (self.curves[half.curve].sys, &self.curves[half.curve].nodes);
            let [p, mut q] = Self::end(&half.pts, first);
            let mut out = vec![q - p];
            if self.is_seam(half.curve) {
                return Some(out);
            }
            let [corner, mut z] = Self::end(nodes, half.forward == first);
            while z.p.dist(corner.p) > SAME {
                let near = p.lerp(q, 0.5);
                let mid = (self.halfway(sys, &corner, &z))
                    .filter(|m| m.p.dist(corner.p) < z.p.dist(corner.p))?;
                let at = self.on_side(
                    &self.curves[half.curve],
                    half.side?,
                    half.sheet,
                    &mid,
                    Some(near),
                )?;
                (z, q) = (mid, self.beside(half.sheet, at, near));
                out.push(q - p);
            }
            Some(out)
        };
        (0..ring.len())
            .map(|i| {
                let before = ring[(i + ring.len() - 1) % ring.len()];
                Some([ways(ring[i], true)?, ways(before, false)?])
            })
            .collect()
    }

    /// The first of `of` and the next, or the last and the one before.
    fn end<T: Copy>(of: &[T], first: bool) -> [T; 2] {
        let n = of.len();
        if first { [0, 1] } else { [n - 1, n - 2] }.map(|k| of[k])
    }

    /// Whether the line from `p` to `q` in sheet `s`'s parameters crosses none of `sides`, the chords of
    /// the sheet's rings.
    pub(super) fn crosses_none(&self, s: usize, sides: &[[Vec2; 2]], p: Vec2, q: Vec2) -> bool {
        // A straight seam in parameter space can run back over
        // itself in space. Check where each periodic coordinate
        // first returns to its starting value. A second parameter
        // may advance there, as on a helical seam.
        let d = q - p;
        for (span, period) in [d.x, d.y].into_iter().zip(self.periods(s)) {
            if let Some(turn) = period
                && span.abs() > turn
            {
                let at = p.lerp(q, turn / span.abs());
                if self.sheets[s]
                    .point(p)
                    .zip(self.sheets[s].point(at))
                    .is_some_and(|(a, b)| a.dist(b) <= SAME)
                {
                    return false;
                }
            }
        }
        // How far to the left of a line's way another place lies, times the line's length.
        let left = |[a, b]: [Vec2; 2], c: Vec2| (b - a).cross(c - a);
        let at = |x: Vec2| self.sheets[s].point(x);
        sides.iter().all(|&[c, d]| {
            // Its places periods away whose box overlaps the line's.
            let places = self.images(s, c, &[p, q, p + (c - d), q + (c - d)]);
            places.into_iter().all(|e| {
                let w = e - c;
                let (c, d) = (c + w, d + w);
                if left([p, q], c) * left([p, q], d) > 0.0
                    || left([c, d], p) * left([c, d], q) > 0.0
                {
                    return true;
                }
                // Those that end where the line does are told by the way it sets out.
                let meets = |e: Vec2, p: Vec2| {
                    // A different lift of the same vertex can be an
                    // interior crossing of a seam longer than a period.
                    self.beside(s, e, p) == e
                        && (e - p).norm() < (q - p).norm().max((c - d).norm())
                        && at(e).zip(at(p)).is_some_and(|(e, p)| e.dist(p) <= SAME)
                };
                [c, d].iter().any(|&e| meets(e, p) || meets(e, q))
            })
        })
    }

    /// How long the line from `p` to `q` in sheet `s`'s parameters is, by its middle.
    pub(in super::super) fn long(&self, s: usize, p: Vec2, q: Vec2) -> Option<f64> {
        // A chord over more than half a turn can shrink as the arc
        // grows. Subdivide the estimate until each chord spans at most
        // half a turn in either periodic coordinate. Only ranks seams.
        let d = q - p;
        let turns = [d.x, d.y]
            .into_iter()
            .zip(self.periods(s))
            .filter_map(|(x, period)| period.map(|p| x.abs() / p))
            .fold(0.0, f64::max);
        if turns > 1.0 {
            let n = (2.0 * turns).ceil() as usize;
            let mut a = self.sheets[s].point(p)?;
            let mut length = 0.0;
            for i in 1..=n {
                let b = self.sheets[s].point(p.lerp(q, i as f64 / n as f64))?;
                length += a.dist(b);
                a = b;
            }
            return Some(length);
        }
        let [p, m, q] = [p, p.lerp(q, 0.5), q].map(|x| self.sheets[s].point(x));
        let m = m?;
        Some(p?.dist(m) + m.dist(q?))
    }

    /// The line in sheet `s`'s parameters from a corner of the ring `a` through the wall to one of `b`
    /// that crosses none of the sheet's rings, the shortest of those that end at the most tips, where a
    /// crease of the sheet with itself turns back. A crease's two runs are parted by a seam from its tip
    /// ([`Net::part_creased`]), which would run all along beside one that ends short of it.
    pub(super) fn line(
        &self,
        s: usize,
        a: &Winding,
        b: &Winding,
        halves: &[Half],
    ) -> Option<Across> {
        let shifts = self.shifts(s);
        let sides = sides(s, halves);
        let [out, back] = [a, b].map(|w| self.fans(&w.ring, halves));
        let short = |ring: &[usize], i: usize| {
            let [g, h] = [ring[i], ring[(i + ring.len() - 1) % ring.len()]];
            usize::from(g == h || halves[g].curve != halves[h].curve)
        };
        let mut best: Option<(usize, Across)> = None;
        for (i, &g) in a.ring.iter().enumerate() {
            let p = halves[g].pts[0];
            for (j, &h) in b.ring.iter().enumerate() {
                let near = self.beside(s, halves[h].pts[0], p);
                let ends = short(&a.ring, i) + short(&b.ring, j);
                for &w in &shifts {
                    let q = near + w;
                    let Some(long) = self.long(s, p, q) else {
                        continue;
                    };
                    if best.as_ref().is_none_or(|b| (ends, long) < (b.0, b.1.long))
                        && into(&out[i], q - p)
                        && into(&back[j], p - q)
                        && self.crosses_none(s, &sides, p, q)
                    {
                        let (from, to) = ((i, p), (j, q));
                        best = Some((ends, Across { long, from, to }));
                    }
                }
            }
        }
        best.map(|b| b.1)
    }

    /// The seam of sheet `s` along the line of its parameters between the two places given, at the corners
    /// given: the first of its two halves, the one that runs on from the first place.
    pub(super) fn seam(
        &mut self,
        s: usize,
        [(p, v), (q, w)]: [(Vec2, usize); 2],
        halves: &mut Vec<Half>,
        pieces: &mut Vec<PieceGeom>,
    ) -> Result<usize> {
        let node = |q: Vec2, v: usize| Node {
            q: [q, q],
            p: self.corners[v].p,
        };
        let mut nodes = vec![node(p, v), node(q, w)];
        // A seam can join two contacts of one vertex. Its chord vanishes
        // even though the intervening sheet points trace a closed curve.
        if v == w {
            let mid = p.lerp(q, 0.5);
            let point = self.sheets[s]
                .point(mid)
                .ok_or_else(|| unsupported("undefined seam midpoint"))?;

            if point.dist(nodes[0].p) <= SAME {
                return Err(unsupported("unresolved closed seam"));
            }
            nodes.insert(
                1,
                Node {
                    q: [mid, mid],
                    p: point,
                },
            );
        }
        let c = self.curves.len();
        self.curves.push(WallCurve {
            sys: Sys::On(s, Con::Line { at: p, way: q - p }),
            nodes,
            ends: [v, w],
            beside: vec![s, s],
            eased: [None; 2],
        });
        let own = &self.curves[c];
        let mut made = self.edge(own, own.ends.map(|v| self.corners[v].p))?;
        // A constant-longitude cut of a cylinder follows a ruling.
        // Bound any drift by the arc length in the lifted chart,
        // then check the fitted parameter over the entire seam.
        let ruling = match &self.sheets[s].map {
            SheetMap::Cap {
                surface: Surface::Cylinder(cylinder),
                ..
            } => (q.x - p.x).abs() * cylinder.radius <= FIT,
            map => p.x == q.x && straight_generator(map),
        };
        if ruling && let Some(line) = straight_fit(&made.0, made.2) {
            made.0 = line;
        }
        pieces.push(self.curves[c].drawn(made));
        let across: Vec<Vec2> = self.curves[c].nodes.iter().map(|n| n.q[0]).collect();
        let back = across.iter().rev().copied().collect();
        for (forward, pts) in [(true, across), (false, back)] {
            halves.push(Half {
                curve: c,
                sheet: s,
                side: Some(0),
                forward,
                pts,
            });
        }
        Ok(halves.len() - 2)
    }
}
