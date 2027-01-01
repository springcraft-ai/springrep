//! Partition folded and creased regions before fitting.

use super::*;

impl Net<'_> {
    /// How the parameters of a surface over what `line` bounds of sheet `s` lean from the sheet's own;
    /// `None` where it winds past a whole turn of the sheet however they do.
    pub(super) fn lean(&self, s: usize, line: &[Vec2]) -> Option<Lean> {
        match (&self.sheets[s].map, self.periods(s)[1]) {
            (SheetMap::Cap { .. }, _) | (_, None) => Some(Lean::default()),
            (_, Some(period)) => Lean::of(line, period),
        }
    }

    /// [`Net::lean`], but on the sheet of an edge or a grazing face that does not come round in its
    /// second parameter the lean that brings the surface's two ways nearest to square along `line`, by
    /// least squares: the `l` for which `Σ|Sₓ − l·S_y|²` is least. A thread that turns about its own
    /// axis slides its edges all but along themselves, and carries the place it grazes at on along it
    /// as fast as it turns: so the sheet's two ways run all but together and a region of it is a thin
    /// band slanted across its box; the leaning surface's do not, and its box is the band's. A region
    /// that fills its box fills less of a leaning one, which the surface has to be made up over: the
    /// lean is taken only where it leaves the box narrower. One that comes round is left to lie as it
    /// does wherever it lies within a period.
    ///
    /// A spline edge's third derivative jumps at its knots, along lines of the second parameter, which a
    /// leaning surface has no knots along: one is fitted where the jumps are within the fit, and where
    /// it does not come to be the caller goes back to [`Net::lean`].
    pub(super) fn squared(&self, s: usize, line: &[Vec2]) -> Option<Lean> {
        let sh = &self.sheets[s];
        let own = self.lean(s, line)?;
        if matches!(sh.map, SheetMap::Cap { .. }) || self.periods(s)[1].is_some() {
            return Some(own);
        }
        let (mut uv, mut vv) = (0.0, 0.0);
        for (_, u, v) in line.iter().filter_map(|&q| sh.d1(q)) {
            uv += u.dot(v);
            vv += v.dot(v);
        }
        let lean = Lean(if vv > 0.0 { uv / vv } else { 0.0 });
        Some(lean.or(own, line))
    }

    pub(super) fn winds(&self, s: usize) -> Error {
        unsupported(&format!(
            "a face on {} winds past a whole turn of it, and no line from corner to corner parts it into two that do not",
            self.sheet_title(s)
        ))
    }

    /// Whether what `line` bounds of sheet `s` winds past a whole turn of it: however its surface's
    /// parameters lean ([`Net::lean`]), or as they are where a pole's room lies in its box. The lines of a
    /// leaning surface cross the room aslant, and would have to stand as close all along it as it is
    /// narrow.
    fn wound(&self, s: usize, line: &[Vec2]) -> bool {
        self.lean(s, line).is_none_or(|lean| {
            let (lo, hi) = span(line);
            !lean.is_none() && !rooms_in(&self.sheets[s], lo, hi).is_empty()
        })
    }

    /// Parts each region that winds past a whole turn of its sheet ([`Net::wound`]) in two that do not, by a
    /// seam from one corner of its outer ring to another: the shortest that does. One that has none is
    /// left to lean where it may.
    ///
    /// Two seams that leave one tip may be one edge for a way ([`Net::as_one`]). Where the shortest seams
    /// have such ends, those are laid out that are the shortest without wherever there are any, and kept
    /// if they have fewer in all: a seam that keeps clear of one tip may leave more to be parted.
    pub(super) fn part_wound(
        &mut self,
        halves: &mut Vec<Half>,
        pieces: &mut Vec<PieceGeom>,
        regions: &mut Vec<Region>,
    ) -> Result<()> {
        let (curves, half, piece) = (self.curves.len(), halves.len(), pieces.len());
        let whole = regions.clone();
        let short = self.wound_parted(false, halves, pieces, regions)?;
        if short == 0 {
            return Ok(());
        }
        let laid = (
            self.curves.split_off(curves),
            halves.split_off(half),
            pieces.split_off(piece),
            std::mem::replace(regions, whole),
        );
        match self.wound_parted(true, halves, pieces, regions) {
            Err(Error::Canceled) => return Err(Error::Canceled),
            Ok(clear) if clear < short => return Ok(()),
            _ => {}
        }
        self.curves.truncate(curves);
        self.curves.extend(laid.0);
        halves.truncate(half);
        halves.extend(laid.1);
        pieces.truncate(piece);
        pieces.extend(laid.2);
        *regions = laid.3;
        Ok(())
    }

    /// [`Net::part_wound`] by the shortest seams, or, if so told, by the shortest of those no end of which
    /// is one edge with what leaves its corner already, where there are any. How many such ends there are.
    fn wound_parted(
        &mut self,
        clear: bool,
        halves: &mut Vec<Half>,
        pieces: &mut Vec<PieceGeom>,
        regions: &mut Vec<Region>,
    ) -> Result<usize> {
        let mut ends = 0;
        let mut k = 0;
        while k < regions.len() {
            let (s, ring) = (regions[k].sheet, regions[k].rings[0].clone());
            if !self.wound(s, &regions[k].lines[0]) {
                k += 1;
                continue;
            }
            let leans = self.lean(s, &regions[k].lines[0]).is_some();
            let chords = sides(s, halves);
            let fans = self.fans(&ring, halves);
            let n = ring.len();
            /// A seam between two corners of the ring.
            struct Seam {
                /// Whether a part has to lean yet, whether the seam has an end that runs as one
                /// edge with its neighbor, if that counts, and how long the seam is.
                key: (bool, bool, f64),
                /// How many such ends it has.
                one: usize,
                /// The corners it joins.
                at: (usize, usize),
            }
            let mut best: Option<Seam> = None;
            for i in 0..n {
                for j in i + 1..n {
                    let [p, q] = [i, j].map(|i| halves[ring[i]].pts[0]);
                    let Some(long) = self.long(s, p, q) else {
                        continue;
                    };
                    let parts = [ring[i..j].to_vec(), [&ring[j..], &ring[..i]].concat()];
                    let lines = [(&parts[0], q), (&parts[1], p)].map(|(r, end)| {
                        let mut line = corners_line(r, halves);
                        line.push(end);
                        line
                    });
                    let wound = lines.iter().any(|l| self.wound(s, l));
                    if !(wound && leans)
                        && best.as_ref().is_none_or(|b| (wound, false, long) < b.key)
                        && into(&fans[i], q - p)
                        && into(&fans[j], p - q)
                        && lines.iter().all(|l| self.lean(s, l).is_some())
                        && self.crosses_none(s, &chords, p, q)
                    {
                        let one = self.ones(s, &ring, (i, j), halves, pieces);
                        let key = (wound, clear && one > 0, long);
                        if best.as_ref().is_none_or(|b| key < b.key) {
                            best = Some(Seam {
                                key,
                                one,
                                at: (i, j),
                            });
                        }
                    }
                }
            }
            match best {
                Some(Seam {
                    one, at: (i, j), ..
                }) => {
                    ends += one;
                    self.part_along((k, i, j), halves, pieces, regions)?;
                }
                None if leans => k += 1,
                None => return Err(self.winds(s)),
            }
        }
        Ok(ends)
    }

    /// How many ends of the seam between two corners of `ring` run as one edge with a neighbor there.
    fn ones(
        &self,
        s: usize,
        ring: &[usize],
        (i, j): (usize, usize),
        halves: &[Half],
        pieces: &[PieceGeom],
    ) -> usize {
        let n = ring.len();
        let [p, q] = [i, j].map(|i| halves[ring[i]].pts[0]);
        let as_one = |&(i, way): &(usize, (Vec2, Vec2))| {
            let beside = [ring[(i + n - 1) % n], ring[i]].map(|h| &halves[h]);
            self.as_one((s, way), beside, pieces)
        };
        let ways = [(i, (p, q)), (j, (q, p))];
        ways.iter().filter(|w| as_one(w)).count()
    }

    /// Parts region `k` in two by a seam from corner `i` of its outer ring to corner `j`, past it.
    fn part_along(
        &mut self,
        (k, i, j): (usize, usize, usize),
        halves: &mut Vec<Half>,
        pieces: &mut Vec<PieceGeom>,
        regions: &mut Vec<Region>,
    ) -> Result<()> {
        let (s, ring) = (regions[k].sheet, regions[k].rings[0].clone());
        let ends = [i, j].map(|i| (halves[ring[i]].pts[0], self.ends(&halves[ring[i]])[0]));
        let on = self.seam(s, ends, halves, pieces)?;
        let mut one = ring[i..j].to_vec();
        one.push(on + 1);
        let mut other = [&ring[j..], &ring[..i]].concat();
        other.push(on);
        let made = [one, other].map(|ring| Region {
            sheet: s,
            lines: vec![corners_line(&ring, halves)],
            rings: vec![ring],
        });
        let old = std::mem::replace(&mut regions[k], made[0].clone());
        regions.push(made[1].clone());
        let last = regions.len() - 1;
        for (ring, line) in old.rings.into_iter().zip(old.lines).skip(1) {
            let to = if holds(&regions[k].lines[0], line[0]) {
                k
            } else {
                last
            };
            regions[to].rings.push(ring);
            regions[to].lines.push(line);
        }
        Ok(())
    }

    /// Parts each region that lies on both sides of one curve in two that lie on one each. The wall
    /// crosses itself along such a curve, which ends in the midst of it, at a swallowtail, and the
    /// region's ring runs along it twice, by the two ways the sheet comes to it. The curve is a crease of
    /// the solid, and with it left out the face would not close; but with one face on both its sides,
    /// which of the two ways a use of it runs is told by the sheet's parameters alone.
    ///
    /// Of the seams from corner to corner that part the two uses, the one is taken whose narrower part is
    /// the widest ([`Net::wide`]), of those that leave seams for the most of the ring's other curves with
    /// two uses, from tips of their own as far as may be ([`Net::as_one`]).
    /// Neither part's parameters may lean further than the region's own ([`Lean`]): over a narrow part of
    /// little more than a turn they lean until their two ways run all but together. A region with no
    /// such line clear from corner to corner is left whole. Where it is the ring of a hole that runs along
    /// a curve twice, the hole is opened to the outer ring first ([`Net::slit`]).
    pub(super) fn part_creased(
        &mut self,
        halves: &mut Vec<Half>,
        pieces: &mut Vec<PieceGeom>,
        regions: &mut Vec<Region>,
    ) -> Result<()> {
        let mut k = 0;
        while k < regions.len() {
            let doubled = |ring: &Vec<usize>| {
                let of = |h: &usize| halves[*h].curve;
                (ring.iter().enumerate())
                    .any(|(i, h)| !self.is_seam(of(h)) && ring[..i].iter().any(|g| of(g) == of(h)))
            };
            if let Some(m) = (1..regions[k].rings.len()).find(|&m| doubled(&regions[k].rings[m]))
                && self.slit(k, m, halves, pieces, regions)?
            {
                continue;
            }
            let (s, ring) = (regions[k].sheet, regions[k].rings[0].clone());
            let n = ring.len();
            let curve = |a: usize| halves[ring[a]].curve;
            let twice = |a: usize| {
                let b = (a + 1..n).find(|&b| curve(b) == curve(a))?;
                (!self.is_seam(curve(a))).then_some((a, b))
            };
            let twos: Vec<(usize, usize)> = (0..n).filter_map(twice).collect();
            if twos.is_empty() {
                k += 1;
                continue;
            }
            let chords = sides(s, halves);
            let fans = self.fans(&ring, halves);
            let most = self.lean(s, &regions[k].lines[0]).unwrap_or_default().0;
            let parts = |&(a, b): &(usize, usize), &(i, j): &(usize, usize)| {
                (i..j).contains(&a) != (i..j).contains(&b)
            };
            let lines = |i: usize, j: usize| {
                let [p, q] = [i, j].map(|i| halves[ring[i]].pts[0]);
                let parts = [ring[i..j].to_vec(), [&ring[j..], &ring[..i]].concat()];
                [(&parts[0], q), (&parts[1], p)].map(|(r, end)| {
                    let mut line = corners_line(r, halves);
                    line.push(end);
                    line
                })
            };
            // Every seam that parts any two uses, with two halves at least on either side of it.
            let clear = |&(i, j): &(usize, usize)| {
                let [p, q] = [i, j].map(|i| halves[ring[i]].pts[0]);
                let leans =
                    |l: &Vec<Vec2>| (self.lean(s, l)).is_some_and(|l| l.0.abs() <= most.abs());
                into(&fans[i], q - p)
                    && into(&fans[j], p - q)
                    && lines(i, j).iter().all(leans)
                    && self.crosses_none(s, &chords, p, q)
            };
            let seams: Vec<(usize, usize)> = (0..n)
                .flat_map(|i| (i + 2..n).map(move |j| (i, j)))
                .filter(|x| x.1 - x.0 <= n - 2 && twos.iter().any(|t| parts(t, x)))
                .filter(clear)
                .collect();
            // Two of them cross where the ring comes to their ends by turns.
            let crossed = |a: &(usize, usize), b: &(usize, usize)| {
                let within = |x: usize| a.0 < x && x < a.1;
                let beside = |x: usize| x < a.0 || x > a.1;
                within(b.0) && beside(b.1) || beside(b.0) && within(b.1)
            };
            // Two that leave one tip, where a curve turns back, may run as one edge from it.
            let tip = |i: usize| curve(i) == curve((i + n - 1) % n);
            let shared = |a: &(usize, usize), b: &(usize, usize)| {
                [a.0, a.1]
                    .into_iter()
                    .any(|i| tip(i) && (i == b.0 || i == b.1))
            };
            // How many of the curves with two uses are parted by one, or by another it does not cross;
            // and how many by one that leaves no tip it does.
            let left = |x: &(usize, usize)| {
                let open = |alone: bool| {
                    let beside = |y: &(usize, usize)| !crossed(x, y) && !(alone && shared(x, y));
                    let parted = |t: &(usize, usize)| {
                        parts(t, x) || seams.iter().any(|y| parts(t, y) && beside(y))
                    };
                    twos.iter().filter(|t| parted(t)).count()
                };
                (open(false), open(true))
            };
            type Key = ((usize, usize), std::cmp::Reverse<usize>, f64);
            let mut best: Option<(Key, usize, usize)> = None;
            for t in &twos {
                for x in seams.iter().filter(|x| parts(t, x)) {
                    let [a, b] = lines(x.0, x.1).map(|l| self.wide(s, &l));
                    let one = self.ones(s, &ring, *x, halves, pieces);
                    let key = (left(x), std::cmp::Reverse(one), a.min(b));
                    if best.is_none_or(|b| key > b.0) {
                        best = Some((key, x.0, x.1));
                    }
                }
                if best.is_some() {
                    break;
                }
            }
            match best {
                Some((_, i, j)) => self.part_along((k, i, j), halves, pieces, regions)?,
                None => k += 1,
            }
        }
        Ok(())
    }

    /// How wide what `line` bounds of sheet `s` is: twice its area over the length of its border, which
    /// is how far apart the sides of a long strip are. The area is read in strips of the parameters from
    /// each of the line's points to the next, by the middle of each: near enough to choose a seam by.
    pub(super) fn wide(&self, s: usize, line: &[Vec2]) -> f64 {
        let sheet = &self.sheets[s];
        let mut levels = Vec::from_iter(line.iter().map(|q| q.y));
        levels.sort_by(f64::total_cmp);
        let mut area = 0.0;
        for w in levels.windows(2).filter(|w| w[0] < w[1]) {
            let y = 0.5 * (w[0] + w[1]);
            let mut xs = Vec::from_iter(ring_sides(line).filter_map(|(a, b)| met(a, b, y)));
            xs.sort_by(f64::total_cmp);
            for x in xs.as_chunks::<2>().0 {
                let across = (sheet.d1(Vec2::new(0.5 * (x[0] + x[1]), y)))
                    .map_or(0.0, |(_, a, b)| a.cross(b).norm());
                area += across * (x[1] - x[0]) * (w[1] - w[0]);
            }
        }
        let long: f64 = ring_sides(line)
            .filter_map(|(a, b)| self.long(s, a, b))
            .sum();
        2.0 * area / long
    }

    /// Makes hole `m` of region `k` part of its outer ring, by the shortest seam from the one to the
    /// other; whether there is a line for it.
    fn slit(
        &mut self,
        k: usize,
        m: usize,
        halves: &mut Vec<Half>,
        pieces: &mut Vec<PieceGeom>,
        regions: &mut [Region],
    ) -> Result<bool> {
        let r = &regions[k];
        let s = r.sheet;
        let [a, b] = [0, m].map(|i| Winding {
            ring: r.rings[i].clone(),
            line: r.lines[i].clone(),
            turn: Vec2::ZERO,
        });
        let Some(line) = self.line(s, &a, &b, halves) else {
            return Ok(false);
        };
        let one = self.joined(s, (a, b), line, halves, pieces)?;
        let r = &mut regions[k];
        (r.rings[0], r.lines[0]) = (one.ring, one.line);
        r.rings.remove(m);
        r.lines.remove(m);
        Ok(true)
    }

    /// Parts each region that goes more than half way round a pole's room ([`Over`]) by seams from corner
    /// to corner, as far as there are any that bring it less far round.
    ///
    /// The grazing curves turn round the tube with the way round a pole. One that goes no more than half
    /// way round lies beside the pole; one that goes farther has it in its box, and a surface over the
    /// box needs the lines the turn asks for on every side of the pole across all of it.
    pub(super) fn part_round(
        &mut self,
        halves: &mut Vec<Half>,
        pieces: &mut Vec<PieceGeom>,
        regions: &mut Vec<Region>,
    ) -> Result<()> {
        let mut k = 0;
        while k < regions.len() {
            if !self.less_round(k, halves, pieces, regions)? {
                k += 1;
            }
        }
        Ok(())
    }

    /// Parts region `k` in two as [`Net::part_round`] says; whether it did. Of the seams the one is taken
    /// whose two parts go the least far round a room, by the greater of the two; all that go no more than
    /// half way are as good, and of those the one is taken with the fewest ends that run as one edge with a
    /// curve that leaves the tip they do ([`Net::as_one`]), each of which would leave a short edge there,
    /// and then the shortest. A hole about a room is opened to the outer ring first.
    fn less_round(
        &mut self,
        k: usize,
        halves: &mut Vec<Half>,
        pieces: &mut Vec<PieceGeom>,
        regions: &mut Vec<Region>,
    ) -> Result<bool> {
        let s = regions[k].sheet;
        // The middle of each room in the box, and half its sides.
        let (lo, hi) = span(&regions[k].lines[0]);
        let rooms = rooms_in(&self.sheets[s], lo, hi);
        if rooms.is_empty() {
            return Ok(false);
        }
        let about = |l: &Vec<Vec2>| rooms.iter().any(|r| holds(l, r.0));
        while let Some(m) = (1..regions[k].rings.len()).find(|&m| about(&regions[k].lines[m])) {
            if !self.slit(k, m, halves, pieces, regions)? {
                return Ok(false);
            }
        }
        // How far the ring goes round the room it goes the farthest round.
        let round = |line: &[Vec2]| {
            let far = |&(at, half): &(Vec2, Vec2)| {
                let way = |q: Vec2| Vec2::new((q.x - at.x) / half.x, (q.y - at.y) / half.y);
                let (mut turn, mut lo, mut hi) = (0.0f64, 0.0f64, 0.0f64);
                for w in line.windows(2) {
                    let (a, b) = (way(w[0]), way(w[1]));
                    turn += a.cross(b).atan2(a.dot(b));
                    (lo, hi) = (lo.min(turn), hi.max(turn));
                }
                hi - lo
            };
            rooms.iter().map(far).fold(0.0, f64::max)
        };
        let ring = regions[k].rings[0].clone();
        let whole = round(&corners_line(&ring, halves));
        if whole <= PI {
            return Ok(false);
        }
        let chords = sides(s, halves);
        let fans = self.fans(&ring, halves);
        let n = ring.len();
        type Key = (f64, usize, f64);
        let mut best: Option<(Key, usize, usize)> = None;
        for i in 0..n {
            // Two halves at least on either side of the seam.
            for j in (i + 2..n).filter(|j| j - i <= n - 2) {
                let [p, q] = [i, j].map(|i| halves[ring[i]].pts[0]);
                let parts = [ring[i..j].to_vec(), [&ring[j..], &ring[..i]].concat()];
                let lines = [(&parts[0], q), (&parts[1], p)].map(|(r, end)| {
                    let mut line = corners_line(r, halves);
                    line.push(end);
                    line
                });
                let far = lines.iter().map(|l| round(l)).fold(0.0, f64::max);
                // All that go half way or less are as good.
                let far = far.max(PI);
                if far < whole
                    && best.is_none_or(|b| far <= b.0.0)
                    && into(&fans[i], q - p)
                    && into(&fans[j], p - q)
                    && lines.iter().all(|l| self.lean(s, l).is_some())
                    && self.crosses_none(s, &chords, p, q)
                {
                    let Some(long) = self.long(s, p, q) else {
                        continue;
                    };
                    let key = (far, self.ones(s, &ring, (i, j), halves, pieces), long);
                    if best.is_none_or(|b| key < b.0) {
                        best = Some((key, i, j));
                    }
                }
            }
        }
        let Some((_, i, j)) = best else {
            return Ok(false);
        };
        self.part_along((k, i, j), halves, pieces, regions)?;
        Ok(true)
    }

    /// Two rings of sheet `s` made one along a seam, run both ways: `line`.
    pub(super) fn joined(
        &mut self,
        s: usize,
        (a, b): (Winding, Winding),
        line: Across,
        halves: &mut Vec<Half>,
        pieces: &mut Vec<PieceGeom>,
    ) -> Result<Winding> {
        let ((i, p), (j, q)) = (line.from, line.to);
        let ends = [
            self.ends(&halves[a.ring[i]])[0],
            self.ends(&halves[b.ring[j]])[0],
        ];
        let first = self.seam(s, [(p, ends[0]), (q, ends[1])], halves, pieces)?;
        for x in &mut halves[first].pts {
            *x = *x + a.turn;
        }
        // Once round the one ring from its corner, across, once round the other, and back.
        let mut ring = Vec::new();
        for (w, k, from, seam) in [(&a, i, p, first), (&b, j, q + a.turn, first + 1)] {
            let mut end = from;
            for n in 0..w.ring.len() {
                let h = w.ring[(k + n) % w.ring.len()];
                let shift = self.beside(s, halves[h].pts[0], end) - halves[h].pts[0];
                for q in &mut halves[h].pts {
                    *q = *q + shift;
                }
                end = halves[h].pts[halves[h].pts.len() - 1];
                ring.push(h);
            }
            ring.push(seam);
        }
        let line = (ring.iter())
            .flat_map(|&h| halves[h].pts[..halves[h].pts.len() - 1].iter().copied())
            .collect();
        let turn = a.turn + b.turn;
        Ok(Winding { ring, line, turn })
    }
}
