//! Verify the assembled boundary against occupancy computed from the motion.
//! A cell proved wholly inside or outside has a ball about its center, its own half
//! diagonal `r` in radius, that no wall enters; so the solid's boundary must stay out of that
//! ball, with the center on the right side of it. Where that holds for every such cell, the solid
//! and the sweep differ inside wall cells alone.
//!
//! In a wall cell the reach at the center says more than the side. A center the body reaches `D`
//! deep, `D > 0`, has a ball of radius `D` about it inside the sweep. A center outside has the
//! sweep just `−D` away, the least distance the body comes within over the motion. And a wall
//! point lies on the sweep's boundary, on the sheet its label names.
//!
//! At a wall point the face must be on the label's sheet, or beside one that is: this is only a
//! check of the labels, as two sheets that both pass within the tolerance of a point are one wall
//! there.
//!
//! A wall point is one the body holds no deeper than the tolerance at any instant. Beside a sharp edge
//! of the body it may lie farther than that from the sweep's boundary, and the point its label's sheet
//! has there is asked in its place.
//!
//! What is left unseen is a piece of a wall cell that holds neither its center nor its wall point
//! and comes no nearer the center than the wall does: nothing smaller than the stated resolution
//! is promised to be there, or to be told from its surroundings.

use super::walk::{Net, SAME, unsupported};
use super::{Label, Outcome, shared, tracks::Track};
use crate::sweep::{Motion, solid::trim::Body};
use crate::{
    Result,
    math::{Aabb, Point3},
    numeric::iv::{Iv, Iv3},
    tol,
    topo::Brep,
};

pub(super) mod hull;

/// What the witness found.
#[derive(Clone, Copy, Debug, Default)]
pub(crate) struct Witness {
    /// A place where the solid and the carve disagree, and what about.
    pub first: Option<(Point3, &'static str)>,
    /// Wall points not on a face of their label's sheet.
    pub off_sheet: usize,
    /// Wall cells with no wall point: only their centers are asked.
    pub blind: usize,
    /// Apparent wall points proved interior by another pose or by two complementary half balls.
    pub misled: usize,
    /// Cells wholly inside or outside: off are those the solid's boundary enters or stands on the
    /// wrong side of.
    pub settled: Asked,
    /// Wall cells by their centers: off are those nearer the boundary than their depth allows, on
    /// its wrong side, or, outside, not as far as the body stays away.
    pub centers: Asked,
    /// Wall points: off are those off the boundary.
    pub points: Asked,
    /// Points read of the body's edges narrower than the cells: off are those out of the solid, and
    /// those on the wall that are not on its boundary.
    pub tracks: Asked,
}

impl Witness {
    fn against(&mut self, p: Point3, what: &'static str) {
        self.first.get_or_insert((p, what));
    }

    /// An error naming the place of a disagreement, if there is one.
    pub(crate) fn verdict(&self) -> Result<()> {
        match self.first {
            None => Ok(()),
            Some((p, what)) => Err(unsupported(&format!(
                "the solid built disagrees with the carve: {what} at {p:?} ({} of {} settled cells, {} of {} wall cells' centers, {} and {} of {} wall points, {} of {} points of narrow edges); a smaller resolution may tell its features apart",
                self.settled.off,
                self.settled.all,
                self.centers.off,
                self.centers.all,
                self.points.off,
                self.off_sheet,
                self.points.all,
                self.tracks.off,
                self.tracks.all
            ))),
        }
    }
}

/// How places of one kind stand to the solid.
#[derive(Clone, Copy, Debug, Default)]
pub(crate) struct Asked {
    pub all: usize,
    pub off: usize,
    /// The most any stands off what it should, where that is read.
    pub worst: f64,
}

/// What one wall cell says of the solid: how far its center's depth is off, and what its wall point
/// is found to be with how far that lies from the boundary, where it has one.
struct Cell {
    center: f64,
    point: Option<(Point, f64)>,
}

/// What one place the witness asks of says: a settled cell whether the solid's boundary enters it
/// or stands on its wrong side, a wall cell as [`Cell`] has it, a point of a narrow edge how far it
/// stands off what it should.
enum Said {
    Settled(bool),
    Wall(Result<Cell>),
    Track(f64),
}

#[derive(Clone, Copy, PartialEq)]
enum Point {
    On,
    Misled,
    MissingInterior,
    OffWall,
    OffSheet,
}

fn chunk(
    net: &Net,
    body: &Body,
    out: &Outcome,
    labels: &[Label],
    tracks: &[Track],
) -> Result<Witness> {
    let mut w = Witness::default();
    let entered = |net: &Net, body: &Body, i: usize| -> bool {
        let (level, ijk, removed) = out.settled[i];
        let (c, r) = net.carve.cell(level, ijk);
        let d = body.nearest_within(c, r).0;
        (if removed { d } else { -d }) < r - tol::LINEAR
    };
    let walled = |net: &Net, body: &Body, i: usize| -> Result<Cell> {
        let (f, l) = (&out.fine[i], &labels[i]);
        let r = net.carve.cell(f.level, f.ijk).1;
        // The reach read at the center: a depth the body does reach, so where it is more than
        // zero the solid must be as deep there or deeper; where less, just as far.
        // Its runs hold every instant the reach is no less than `−r`, so farther out than that no
        // reach is known but that it is farther.
        let d = body.nearest_within(f.center, 3.0 * r).0.max(-r);
        let amiss = |top: f64| {
            if top > 0.0 {
                top - d
            } else {
                (top.max(-r) - d).abs()
            }
        };
        let mut center = amiss(l.top);
        if center > SAME && l.top <= 0.0 && d > l.top {
            // A label climbs to one top of each of its runs, and may have missed a higher one.
            center = amiss(net.carve.deepest(net.run, f, r, d - SAME)?);
        }
        let Some(p) = l.wall else {
            return Ok(Cell {
                center,
                point: None,
            });
        };
        // Zero depth at each separate pose need not imply a wall
        // on the turn axis. Check the whole guaranteed interior
        // ball against the result, including the sign of its depth.
        if let Some(depth) = net.axis_depth(p.p, r) {
            let actual = body.nearest_within(p.p, depth).0;
            let missing = (depth - actual).max(0.);
            let verdict = if missing > tol::LINEAR {
                Point::MissingInterior
            } else {
                Point::Misled
            };
            return Ok(Cell {
                center,
                point: Some((verdict, missing)),
            });
        }
        let (d, named) = body.wall_distance(p.p, r, tol::LINEAR);

        // The point is where the body's depth is nothing to within the tolerance. Beside a sharp edge of
        // the body the sweep may hold such a point deeper than that, by as much as the wedge is
        // sharp: the wall is then where the label's own sheet has it, in the same cell.
        let on_sheet = || -> Result<bool> {
            let at = net.place(&p).and_then(|(s, q)| net.sheets[s].point(q));
            let Some(at) = at.filter(|at| at.dist(p.p) <= r) else {
                return Ok(false);
            };
            Ok(body.nearest_within(at, r).0.abs() <= SAME && net.prior_buried(at)?.is_none())
        };
        let point = if named && (d <= SAME || on_sheet()?) {
            Point::On
        } else if net.prior_buried(p.p)?.is_some() {
            // A slide misled by a missed top ends inside the sweep: its point is no wall point.
            Point::Misled
        } else if d > SAME {
            Point::OffWall
        } else {
            Point::OffSheet
        };
        let point = Some((point, d));
        Ok(Cell { center, point })
    };
    // The points of narrow edges: the body holds each at its instant, so the solid has to; and it
    // ends at one on the wall.
    let tracked = |body: &Body, i: usize| -> f64 {
        let d = body.nearest_within(tracks[i].at.p, SAME).0;
        if tracks[i].shown { d.abs() } else { -d }
    };
    // The three kinds of places in one pass, in this order: each thread makes its carve, its net
    // and its reader of the solid once, and its reader keeps what it found of the solid for every
    // place it takes. What each place says is its own, so it is the same however they are dealt.
    let (settled, walls) = (out.settled.len(), labels.len());

    let (mut bad, mut cells, mut off) = (Vec::new(), Vec::new(), Vec::new());
    for i in 0..settled + walls + tracks.len() {
        net.run.poll()?;
        let s = if i < settled {
            Said::Settled(entered(net, body, i))
        } else if i < settled + walls {
            Said::Wall(walled(net, body, i - settled))
        } else {
            Said::Track(tracked(body, i - settled - walls))
        };
        match s {
            Said::Settled(x) => bad.push(x),
            Said::Wall(x) => cells.push(x),
            Said::Track(x) => off.push(x),
        }
    }
    w.settled.all = bad.len();
    for (&(level, ijk, removed), _) in out.settled.iter().zip(bad).filter(|x| x.1) {
        w.settled.off += 1;
        w.against(
            net.carve.cell(level, ijk).0,
            if removed {
                "a cell the body fills is not wholly in it"
            } else {
                "a cell the body never enters is not wholly out of it"
            },
        );
    }
    for ((f, l), cell) in out.fine.iter().zip(labels).zip(cells) {
        let cell: Cell = cell?;
        w.centers.all += 1;
        w.centers.worst = w.centers.worst.max(cell.center);
        if cell.center > SAME {
            w.centers.off += 1;
            w.against(
                f.center,
                "a wall cell's center is not as deep in it as in the sweep",
            );
        }
        let (Some(p), Some((point, d))) = (l.wall, cell.point) else {
            w.blind += 1;
            continue;
        };
        w.points.all += 1;
        if point == Point::Misled {
            w.misled += 1;
            continue;
        }
        w.points.worst = w.points.worst.max(d);
        if point == Point::MissingInterior {
            w.points.off += 1;
            w.against(
                p.p,
                "the result fails to contain a ball swept around the turn axis",
            );
        } else if point == Point::OffWall {
            w.points.off += 1;
            w.against(p.p, "a wall point is not on its boundary");
        } else if point == Point::OffSheet {
            w.off_sheet += 1;
            w.against(p.p, "a wall point is on no face of its own sheet");
        }
    }
    // On what sheet a point of a narrow edge is is not asked: two may both pass within the tolerance
    // of it, and a feature the solid lacks has a point farther than that from its boundary, or it is
    // none.
    for (t, off) in tracks.iter().zip(off) {
        w.tracks.all += 1;
        w.tracks.worst = w.tracks.worst.max(off);
        if off > SAME {
            w.tracks.off += 1;
            w.against(
                t.at.p,
                "a point of an edge narrower than the cells is not on its boundary",
            );
        }
    }
    Ok(w)
}
// Use the lower median span for the background grid: splitting off
// a short trim should refine its neighbourhood, not every wall.
// Within the requested depth each shorter edge needs two cell
// diagonals across its span everywhere it travels. A verified
// convex slide can request just the background depth (see hull).
struct Resolution {
    background: usize,
    edges: Vec<TrimBounds>,
}

struct TrimBounds {
    level: usize,
    bounds: Aabb,
    slack: f64,
    pieces: Vec<Aabb>,
    orbits: Vec<Iv3>,
}

// Coordinates constant throughout the motion, evaluated on a whole
// box with outward rounding. A slide preserves the cross product
// with its direction. A turn preserves height and squared radius
// (both scaled by the axis length, so normalization is unnecessary).
fn orbit_bounds(motion: &Motion, bb: &Aabb, pad: f64) -> Option<Iv3> {
    let p = Iv3(std::array::from_fn(|i| {
        Iv::new(bb.min[i], bb.max[i]).add(Iv::new(-pad, pad))
    }));
    match *motion {
        Motion::Slide(d) => Some(p.cross(Iv3::point(d))),
        Motion::Turn { origin, axis, .. } => {
            let arm = p.sub(Iv3::point(origin));
            let k = Iv3::point(axis);
            let [x, y, z] = arm.cross(k).0.map(Iv::sqr);
            Some(Iv3([arm.dot(k), x.add(y).add(z), Iv::ZERO]))
        }
        _ => None,
    }
}

impl Resolution {
    fn new(body: &Brep, carve: &super::Carve, depth: usize) -> Self {
        let mut spans: Vec<_> = super::tracks::spans(body).collect();
        spans.sort_unstable_by(|a, b| a.1.total_cmp(&b.1));
        let level = |span| depth.min(carve.depth_for(span / (2. * 3f64.sqrt())));
        let background = spans
            .get(spans.len().saturating_sub(1) / 2)
            .map_or(depth, |e| level(e.1));
        let edges = spans
            .into_iter()
            .take_while(|e| level(e.1) > background)
            .map(|(id, span)| {
                let edge = body.edge(id);
                let (a, b) = edge.range;
                let curve = edge.curve.as_ref().unwrap();
                let level = level(span);
                let bounds = curve.bbox(a, b);
                // A diagonal trim can occupy only a small part of its
                // box. Enclose consecutive parameter intervals, including
                // interior extrema. The target cell radius is between
                // one eighth and one quarter of the span unless depth
                // caps refinement, so this needs at most eight boxes.
                let radius = carve.cell(level, [0; 3]).1;
                let count = (span / radius).ceil() as usize;
                let pieces: Vec<_> = if matches!(
                    curve,
                    crate::geom::Curve::Line(_) | crate::geom::Curve::Circle(_)
                ) {
                    let mut start = a;
                    (1..=count)
                        .map(|i| {
                            let end = if i == count {
                                b
                            } else {
                                a + (b - a) * (i as f64 / count as f64)
                            };
                            let piece = curve.bbox(start, end);
                            start = end;
                            piece
                        })
                        .collect()
                } else {
                    vec![bounds]
                };
                let slack = body.edge_tolerance(id);
                let orbits = pieces
                    .iter()
                    .filter_map(|b| orbit_bounds(carve.motion, b, slack + tol::LINEAR))
                    .collect();
                TrimBounds {
                    level,
                    bounds,
                    slack,
                    pieces,
                    orbits,
                }
            })
            .collect();
        Self { background, edges }
    }

    // A moving edge meeting the cell puts its centre within r of
    // the body at that instant, so the instant belongs to a kept
    // run. Pull the centre back at each read. Until halfway to the
    // next read it can move by at most speed times half the gap.
    // Only omit children when every such ball misses every trim
    // that still calls for finer cells.
    fn leaf(
        &self,
        carve: &super::Carve,
        level: usize,
        c: Point3,
        r: f64,
        runs: &[super::Run],
    ) -> bool {
        if level < self.background {
            return false;
        }
        if self.edges.first().is_none_or(|e| level >= e.level) {
            return true;
        }
        // Use the cell itself, including its boundary. A trim entering
        // it at any instant must overlap in every invariant coordinate.
        // Overlap alone says nothing about the finite travel: keep the
        // original run and speed test for every remaining candidate.
        let half = (carve.size / (1u64 << level) as f64) * 0.5;
        let cell = Aabb { min: c, max: c };
        if let Some(zone) = orbit_bounds(carve.motion, &cell, half)
            && !self
                .edges
                .iter()
                .take_while(|e| level < e.level)
                .any(|edge| {
                    edge.orbits.iter().any(|b| {
                        zone.0
                            .iter()
                            .zip(b.0)
                            .all(|(x, y)| x.lo <= y.hi && y.lo <= x.hi)
                    })
                })
        {
            return true;
        }
        for run in runs {
            let speed = carve.speed_over(c, (run.a, run.b));
            let mut prev = run.a;
            for (i, &(t, _)) in run.reads.iter().enumerate() {
                let next = run.reads.get(i + 1).map_or(run.b, |p| p.0);
                let reach = r + speed * 0.5 * (t - prev).max(next - t);
                prev = t;
                let p = carve.pose(t).inverse().point(c);
                for edge in &self.edges {
                    if level >= edge.level {
                        break;
                    }
                    let bb = &edge.bounds;
                    let d = reach + edge.slack;
                    if !(p.x + d < bb.min.x
                        || p.x - d > bb.max.x
                        || p.y + d < bb.min.y
                        || p.y - d > bb.max.y
                        || p.z + d < bb.min.z
                        || p.z - d > bb.max.z)
                        && edge
                            .pieces
                            .iter()
                            .any(|piece| crate::mesh::bvh::point_gap(piece, p) <= d * super::RAISED)
                    {
                        return false;
                    }
                }
            }
        }
        true
    }
}

// Discard a subtree only after its verdict. Keep counts by level
// so that the volume bracket is independent of worker order.
#[derive(Default)]
struct Checked {
    cells: Witness,
    removed: Vec<usize>,
    walls: Vec<usize>,
}
impl Checked {
    fn add(&mut self, other: Self) {
        let w = &mut self.cells;
        let a = other.cells;
        w.first = w.first.or(a.first);
        w.blind += a.blind;
        w.misled += a.misled;
        w.off_sheet += a.off_sheet;
        for (into, from) in [
            (&mut w.settled, a.settled),
            (&mut w.centers, a.centers),
            (&mut w.points, a.points),
            (&mut w.tracks, a.tracks),
        ] {
            into.all += from.all;
            into.off += from.off;
            into.worst = into.worst.max(from.worst);
        }
        self.removed
            .resize(self.removed.len().max(other.removed.len()), 0);
        for (n, k) in self.removed.iter_mut().zip(other.removed) {
            *n += k
        }
        self.walls
            .resize(self.walls.len().max(other.walls.len()), 0);
        for (n, k) in self.walls.iter_mut().zip(other.walls) {
            *n += k;
        }
    }
    fn read(net: &Net, body: &Body, out: Outcome, tracks: &[Track]) -> Result<Self> {
        let mut removed = vec![0; out.levels.len()];
        for &(level, _, yes) in &out.settled {
            removed[level] += usize::from(yes)
        }
        let mut labels = Vec::with_capacity(out.fine.len());
        let mut walls = vec![0; out.levels.len()];
        for f in &out.fine {
            net.run.poll()?;
            walls[f.level] += 1;
            let radius = out.radius * (1u64 << (out.levels.len() - 1 - f.level)) as f64;
            labels.push(super::build::label(net.carve, f, radius));
        }
        let cells = chunk(net, body, &out, &labels, tracks)?;
        assert_eq!(cells.settled.all, out.settled.len());
        assert_eq!(cells.centers.all, out.fine.len());
        assert_eq!(cells.tracks.all, tracks.len());
        cells.verdict()?;
        Ok(Self {
            cells,
            removed,
            walls,
        })
    }
    fn branch(
        net: &Net,
        body: &Body,
        from: usize,
        depth: usize,
        capacity: usize,
        cells: super::Cells,
        resolution: &Resolution,
    ) -> Result<Self> {
        net.run.poll()?;
        let mut out = net.carve.empty(depth);
        let room = super::Room::new(depth, capacity + 1);
        let mut to = from + 1;
        let mut worst = cells.len();
        while to <= depth && worst <= capacity / 8 {
            worst *= 8;
            to += 1;
        }
        let rest = net.carve.descend_until(
            cells,
            from,
            to,
            (depth, &room),
            &mut out,
            |l, c, r, runs| resolution.leaf(net.carve, l, c, r, runs),
        );
        if room.is_full() {
            return Err(super::build::too_many());
        }
        let mut acc = Self::read(net, body, out, &[])?;
        for group in rest.chunks(super::SHARE.min(capacity)) {
            acc.add(Self::branch(
                net,
                body,
                to,
                depth,
                capacity,
                group.to_vec(),
                resolution,
            )?);
        }
        Ok(acc)
    }
}
pub(super) fn streamed(
    net: &Net,
    of: (&Brep, &Motion),
    solid: &Brep,
    tracks: &[Track],
) -> Result<(Witness, f64, f64, f64)> {
    let carve = net.carve;
    let depth = carve.depth_for(net.side);
    let mut out = carve.empty(depth);
    let mut side = out.side;
    let resolution = Resolution::new(of.0, carve, depth);
    let workers = std::thread::available_parallelism().map_or(1, |n| n.get());
    let capacity = (super::MOST - 1) / workers;
    if capacity < super::SHARE {
        return Err(super::build::too_many());
    }
    let room = super::Room::new(depth, super::MOST);
    let mut cells = vec![([0, 0, 0], vec![carve.span])];
    let mut level = 0;
    while level <= depth && !cells.is_empty() && cells.len() < super::SHARE * workers {
        // At the first possible leaf level a small grid can finish
        // entirely on the calling thread. Share it now if there is
        // already a subtree for every worker.
        if level >= resolution.background && cells.len() >= workers && workers > 1 {
            break;
        }
        net.run.poll()?;
        cells = carve.descend_until(
            cells,
            level,
            level + 1,
            (depth, &room),
            &mut out,
            |l, c, r, runs| resolution.leaf(carve, l, c, r, runs),
        );
        if room.is_full() {
            return Err(super::build::too_many());
        }
        level += 1;
    }
    let lost = || unsupported("a solid whose depth is not read");
    let read = Body::readers(solid).ok_or_else(lost)?;
    let mut checked = Checked::read(net, &read().ok_or_else(lost)?, out, tracks)?;

    let parts = shared::each_of(1, net, of, cells.len(), &read, &|own, body, i| {
        Checked::branch(
            own,
            body,
            level,
            depth,
            capacity,
            vec![cells[i].clone()],
            &resolution,
        )
    })?;
    if parts.len() != cells.len() {
        return Err(unsupported("missing witness subtree"));
    }
    for part in parts {
        checked.add(part?)
    }
    let mut removed = 0.;
    for (level, n) in checked.removed.into_iter().enumerate() {
        let volume = (carve.size / (1u64 << level) as f64).powi(3);
        for _ in 0..n {
            removed += volume;
        }
    }
    let mut wall = 0.;
    for (level, n) in checked.walls.into_iter().enumerate() {
        if n != 0 {
            let width = carve.size / (1u64 << level) as f64;
            side = side.max(width);
            wall += n as f64 * width.powi(3);
        }
    }

    Ok((checked.cells, side, removed, wall))
}

#[test]
fn cancellation_interrupts_a_batch_of_settled_cells() {
    use crate::{Error, ctx::Ctx, math::Vec3, sweep::solid::moving::all_sheets};

    let body = super::tests::cube();
    let motion = Motion::Slide(Vec3::X);
    let carve = super::Carve::new(&body, &motion).unwrap();
    let sheets = all_sheets(&body, &motion).unwrap().unwrap();
    let run = Ctx::canceling_at(2);
    let net = Net::new(&run, &carve, &body, sheets, carve.size).unwrap();
    let reader = Body::readers(&body).unwrap()().unwrap();
    let mut out = carve.empty(1);
    out.settled = vec![(1, [0, 0, 0], false), (1, [1, 0, 0], false)];
    assert!(matches!(
        chunk(&net, &reader, &out, &[], &[]),
        Err(Error::Canceled)
    ));
}
