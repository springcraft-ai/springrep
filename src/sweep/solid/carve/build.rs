//! The solid a carve's wall bounds: each region its curves cut from an exact sheet a face on the
//! surface fitted to the sheet over the sheet's own parameters, each curve an edge fitted once
//! through exact points and shared by the two faces beside it, each corner a vertex solved on all
//! the sheets that meet there (see [`super::walk`]).
//!
//! What tells that no curve was missed. Two neighboring cells whose labels name two sheets have a
//! curve between them, or are the two sides of a wedge or a sliver thinner than they. A pair is met
//! where a curve followed between the same two sheets, or a corner, is within its reach, four half
//! diagonals of a cell; for any other a curve is looked for from its own two contacts. Where none is
//! found the pair is not taken on trust, however near other curves pass: it is held against the regions
//! the curves close, each gone on over from the pair's point toward where the other sheet comes
//! ([`Net::parted_by_regions`]). A region that a missed curve should have ended goes on over it into the
//! body, or to places its sheet does not bound, and a place that far past the curve shows it. If that
//! were left out, or were wrong, the solid that could pass is one whose face runs on past an edge into
//! the sweep, or lacks a pocket or a boss whose curves all hang together and on no other, for else a ring
//! would not close; and of these only one the witness does not see, no cell's center or wall point
//! lying where the two differ.
//!
//! Left unproved, in one sentence: that no curve is missed which, all its length, runs within a met
//! pair's reach of a corner or of another curve between the same two sheets, or past which no way gone
//! from the pairs of cells beside it comes to a place more than [`SAME`] deep in the body.

use std::{
    cell::OnceCell,
    collections::BTreeSet,
    f64::consts::PI,
    rc::Rc,
    sync::{Mutex, MutexGuard, PoisonError},
    time::Instant,
};

use super::{
    Carve, Fine, Label, MOST, Outcome, WallPoint, shared,
    thin::Built,
    tracks::Track,
    turn,
    walk::{
        Con, Contact, HALVINGS, Net, Node, SAME, Sys, Unmet, Vertex, WallCurve, lengths, reach_of,
        unsupported,
    },
    witness::{Witness, witness},
};
use crate::{
    Error, Result,
    boolean::{
        domain::{Trim, UvMap},
        sew::{self, OutFace, PieceGeom},
    },
    ctx::Ctx as Run,
    geom::{BSpline, Curve, Cylinder, Extrusion, FirstForm, Revolution, Surface},
    hash::HashMap,
    math::{Frame, Point3, Vec2, Vec3},
    measure,
    sweep::{
        Motion,
        solid::{
            grazing::FIT,
            moving::{self, ClosedForm, ruled},
            sheet::Steady,
            trim::sheets::{ExactSheet, Over, Owner, SheetMap},
        },
    },
    threads, tol,
    topo::{
        Brep, FaceId, FaceName,
        pcurve::{Extent, LEAST, SPLINE_FIT, extent, fit_spline_beside, fit_spline_within},
    },
};

/// From an instant and a generator parameter to the surface's own
/// coordinates. In particular the instant stays lifted across a seam.
#[derive(Clone, Copy)]
enum Chart {
    Fit(Lean),
    Zone {
        travel: f64,
        center: Vec3,
        x: Vec3,
        y: Vec3,
    },
    Generator {
        origin: Vec2,
        time: Vec2,
        across: Vec2,
    },
}

impl Chart {
    fn to(self, q: Vec2) -> Vec2 {
        match self {
            Self::Fit(l) => l.to(q),
            Self::Zone {
                travel,
                center,
                x,
                y,
            } => {
                let (sin, cos) = q.y.sin_cos();
                let d = center + x * cos + y * sin;
                Vec2::new(travel * q.x + d.y.atan2(d.x), d.z.atan2(d.x.hypot(d.y)))
            }
            Self::Generator {
                origin,
                time,
                across,
            } => origin + time * q.x + across * q.y,
        }
    }

    // For a straight rail the second coordinate of the helical
    // surface is affine in the edge parameter. Its columns follow
    // the two endpoints within SCREW_FIT, hence so does every
    // convex combination. Keep the generator for orbit intersections.
    fn screw_line(sh: &ExactSheet, lo: Vec2, hi: Vec2) -> Option<(Surface, Self)> {
        let SheetMap::Edge {
            curve: curve @ Curve::Line(l),
        } = &sh.map
        else {
            return None;
        };
        let steady = Steady::of(&sh.motion)?;
        let Steady::Screw { screw, .. } = &steady else {
            return None;
        };
        let range = (sh.lo.y, sh.hi.y);
        if l.dir.cross(screw.axis).norm() <= tol::ANGULAR
            || range.0 >= range.1
            || lo.x < 0.
            || hi.x > 1.
            || lo.y < range.0
            || hi.y > range.1
        {
            return None;
        }
        let curve = curve.transformed(&steady.pose0());
        let sheet = steady.sheet(&curve, range, range).ok()?;
        if !sheet.affine || !matches!(&sheet.surface,Surface::Nurbs(n) if n.swept().is_some()) {
            return None;
        }
        Some((
            sheet.surface,
            Self::Generator {
                origin: sheet.origin,
                time: sheet.along * steady.span(),
                across: sheet.across,
            },
        ))
    }

    fn edge(sh: &ExactSheet) -> Option<(Surface, Self)> {
        let SheetMap::Edge { curve } = &sh.map else {
            return None;
        };
        let steady = Steady::of(&sh.motion)?;
        if let Steady::Screw { screw, .. } = &steady
            && !matches!(curve, Curve::Line(l) if l.dir.cross(screw.axis) == Vec3::ZERO)
        {
            return None;
        }
        let span = steady.span();
        let range = (sh.lo.y, sh.hi.y);
        // Test incidence in the source frame: the initial turn
        // preserves it but can round a zero dot product away.
        let simple = match (&steady, curve) {
            (Steady::Slide { .. }, Curve::Line(_)) => true,
            (Steady::Slide { by }, Curve::Circle(c)) => c.frame.z.cross(*by) == Vec3::ZERO,
            (Steady::Turn { axis, .. }, Curve::Line(l)) => l.dir.cross(*axis) == Vec3::ZERO,
            (Steady::Turn { origin, axis, .. }, Curve::Circle(c)) => {
                let arm = c.frame.origin - *origin;
                c.frame.z.dot(*axis) == 0.
                    && c.frame.z.dot(arm) == 0.
                    && arm.cross(*axis).norm2() >= c.radius * c.radius
            }
            (Steady::Screw { .. }, _) => true,
            _ => false,
        };
        let curve = curve.transformed(&steady.pose0());
        if simple {
            let sheet = steady.sheet(&curve, range, range).ok()?;
            if sheet.affine && !matches!(sheet.surface, Surface::Nurbs(_)) {
                return Some((
                    sheet.surface,
                    Self::Generator {
                        origin: sheet.origin,
                        time: sheet.along * span,
                        across: sheet.across,
                    },
                ));
            }
        }
        let (surface, time, across) = match steady {
            Steady::Slide { by } => (
                Surface::Extrusion(Box::new(Extrusion {
                    curve,
                    dir: by.unit()?,
                })),
                Vec2::new(0.0, span),
                Vec2::new(1.0, 0.0),
            ),
            Steady::Turn { origin, axis, .. } => (
                Surface::Revolution(Box::new(Revolution {
                    curve,
                    origin,
                    axis,
                })),
                Vec2::new(span, 0.0),
                Vec2::new(0.0, 1.0),
            ),
            Steady::Screw { .. } => return None,
        };
        Some((
            surface,
            Self::Generator {
                origin: Vec2::ZERO,
                time,
                across,
            },
        ))
    }
}

/// What a sweep by carving found on the way, for a test to check or print.
#[derive(Default)]
pub(super) struct Report {
    /// The cells' side.
    pub(super) side: f64,
    /// The wall cells left, and those proved inside or outside.
    pub(super) cells: (usize, usize),
    /// Seconds: the carve and its labels, the cells parted further, the curves, the surfaces' and curves' fits, the assembly.
    pub(super) seconds: [f64; 5],
    /// The volume the carve proves inside, and that of the cells that hold the wall.
    pub(super) removed: f64,
    pub(super) wall: f64,
    /// Why each round of cells but the last led to no solid, with how many wall cells it had.
    pub(super) rounds: Vec<(usize, String)>,
    pub(super) search: Search,
    pub(super) corners: Corners,
    pub(super) labels: Placed,
    /// The two corners each curve ends at.
    pub(super) ends: Vec<[usize; 2]>,
    /// The names of the faces' sheets and of the curves' equations, in the order found.
    pub(super) faces: Vec<String>,
    pub(super) curves: Vec<String>,
    /// The faces' rings beyond one each.
    pub(super) holes: usize,
    /// How the solid stands against the carve, and the seconds that took.
    pub(super) witness: Witness,
    pub(super) witnessed: f64,
    /// The title of a curve to leave out with all joined to it, as if none of them had been found.
    #[cfg(test)]
    pub(super) lose: Option<String>,
    /// Of each face of the solid, the sheets it is of, and of each the first of the charts of the one
    /// grazing set it is a chart of: itself, where it is of none.
    #[cfg(test)]
    pub(super) sheets: Vec<(FaceId, Vec<[usize; 2]>)>,
}

/// Where the corners stand.
#[derive(Default)]
pub(super) struct Corners {
    pub(super) count: usize,
    /// The fewest curve ends at one, leaving out a closed curve's own vertex, where a grazing
    /// sheet's own crossing runs out, and a vertex of the body where only two of its edges meet:
    /// there an edge goes on as another, and so does its curve.
    pub(super) least_ends: usize,
    /// The farthest one's point on any of its sheets lies from it.
    pub(super) apart: f64,
}

impl Report {
    /// Tells of the carve `out`: its cells, and the bracket they prove on the sweep's volume.
    fn carved(&mut self, out: &Outcome) {
        (self.side, self.removed, self.wall) = (out.side, out.removed_volume, out.wall_volume);
        self.cells = (out.fine.len(), out.settled.len());
    }
}

/// Where the labels lie among the faces' regions.
#[derive(Default)]
pub(super) struct Placed {
    /// Those in a region of their own sheet, and those in none, farther from every curve than a
    /// cell's reach.
    pub(super) inside: usize,
    pub(super) astray: usize,
}

/// One way along a curve in a sheet's parameters, the wall on its left.
pub(super) struct Half {
    pub curve: usize,
    pub sheet: usize,
    /// Which of its curve's two sides it is; `None` where the sheet is none of the curve's own, and
    /// only within the tolerance of it ([`super::thin`]).
    pub side: Option<usize>,
    pub forward: bool,
    pub pts: Vec<Vec2>,
}

/// How the curves were looked for.
#[derive(Default)]
pub(super) struct Search {
    /// Pairs of neighboring cells of two sheets no followed curve passed near when they were
    /// come to, and how many of them led to none.
    pub(super) tried: usize,
    pub(super) open: usize,
    /// How many times the reach was read at a point.
    pub(super) reaches: usize,
    /// Interior contact boxes left undecided, including time endpoints.
    pub(super) unresolved: usize,
}

/// The sides of a ring: each of its points with the next, the last with the first.
fn ring_sides(ring: &[Vec2]) -> impl Iterator<Item = (Vec2, Vec2)> {
    let next = ring.iter().skip(1).chain(ring.first());
    ring.iter().copied().zip(next.copied())
}

fn area(ring: &[Vec2]) -> f64 {
    0.5 * ring_sides(ring).map(|(a, b)| a.cross(b)).sum::<f64>()
}

/// Where the side from `a` to `b` meets the line of second parameter `y`, if its ends lie either side
/// of that line.
fn met(a: Vec2, b: Vec2, y: f64) -> Option<f64> {
    ((a.y > y) != (b.y > y)).then(|| a.x + (y - a.y) * (b.x - a.x) / (b.y - a.y))
}

fn holds(ring: &[Vec2], q: Vec2) -> bool {
    // The sides a ray from it along the first parameter crosses.
    let crossed = ring_sides(ring).filter(|&(a, b)| met(a, b, q.y).is_some_and(|x| q.x < x));
    crossed.count() % 2 == 1
}

/// The box of `pts`.
fn span<'a>(pts: impl IntoIterator<Item = &'a Vec2>) -> (Vec2, Vec2) {
    let none = Vec2::new(f64::INFINITY, f64::INFINITY);
    pts.into_iter()
        .fold((none, -none), |(lo, hi), &q| (lo.min(q), hi.max(q)))
}

/// The chords of the halves on sheet `s`.
fn sides(s: usize, halves: &[Half]) -> Vec<[Vec2; 2]> {
    (halves.iter().filter(|h| h.sheet == s))
        .flat_map(|h| h.pts.windows(2).map(|w| [w[0], w[1]]))
        .collect()
}

/// Of a corner of a ring, the ways from it to the points of the half that leaves it and of the one that
/// comes to it, nearer and nearer: see [`Net::fans`].
type Fan = [Vec<Vec2>; 2];

type Assembly<'a> = (Brep, Net<'a>, HashMap<FaceId, Vec<usize>>);

/// Whether the way `d` out of a corner runs into the wall: round from the way out along the ring to the
/// way back, however near the corner the two are read. Not known of a corner without its ways.
fn into(fan: &Option<Fan>, d: Vec2) -> bool {
    let Some([out, back]) = fan else {
        return false;
    };
    let round = |out: Vec2, x: Vec2| {
        let t = out.cross(x).atan2(out.dot(x));
        if t < 0.0 {
            t + std::f64::consts::TAU
        } else {
            t
        }
    };
    let last = |ways: &[Vec2], k: usize| ways[k.min(ways.len() - 1)];
    (0..out.len().max(back.len())).all(|k| {
        let (out, back) = (last(out, k), last(back, k));
        let t = round(out, d);
        t > 0.0 && t < round(out, back)
    })
}

/// The points of `ring`'s halves, one after another, each corner once.
pub(super) fn corners_line(ring: &[usize], halves: &[Half]) -> Vec<Vec2> {
    let pts = |&h: &usize| halves[h].pts[..halves[h].pts.len() - 1].to_vec();
    ring.iter().flat_map(pts).collect()
}

/// A line across a face from one of its rings to another: how long it is, and the half curve of
/// each at whose start it ends, by its place in the ring, with the place itself.
struct Across {
    long: f64,
    from: (usize, Vec2),
    to: (usize, Vec2),
}

/// A ring on a sheet that may wind round a period of its parameters: its half curves, its points,
/// and the way from its start to its end.
struct Winding {
    ring: Vec<usize>,
    line: Vec<Vec2>,
    turn: Vec2,
}

/// Complete a primitive winding (m,n) to an oriented basis of the period
/// lattice. Extended Euclid gives m*v - n*u = 1. Thus translating by
/// (u,v) reaches the very next copy of the ring, skipping no band.
fn transverse(m: i64, n: i64) -> Option<(i64, i64)> {
    // The last quotient can negate the most negative input.
    let (mut a, mut b) = (i128::from(m), i128::from(n));
    let (mut x, mut y) = ((1, 0), (0, 1));
    while b != 0 {
        let q = a / b;
        (a, b) = (b, a % b);
        (x, y) = (y, (x.0 - q * y.0, x.1 - q * y.1));
    }
    if a.abs() != 1 {
        return None;
    }
    Some(((-a * x.1).try_into().ok()?, (a * x.0).try_into().ok()?))
}

// Adjacent period indices must still be distinguishable in the chart.
fn winding_index(x: f64) -> Option<i64> {
    (x.abs() < (1_u64 << f64::MANTISSA_DIGITS) as f64).then_some(x as i64)
}

/// A face to be: its sheet, its rings of half curves, the outer first.
#[derive(Clone)]
pub(super) struct Region {
    sheet: usize,
    pub rings: Vec<Vec<usize>>,
    pub lines: Vec<Vec<Vec2>>,
}

impl Region {
    fn has(&self, q: Vec2) -> bool {
        holds(&self.lines[0], q) && !self.lines[1..].iter().any(|l| holds(l, q))
    }

    /// Whether the straight way from `a` to `b` crosses one of its rings.
    fn crossed(&self, a: Vec2, b: Vec2) -> bool {
        let d = b - a;
        self.lines.iter().any(|line| {
            ring_sides(line).any(|(p, q)| {
                let (p, q) = (p - a, q - a);
                // Whether the ends of each stand on two sides of the other's line.
                let parted = |x: f64, y: f64| (x > 0.0) != (y > 0.0);
                parted(d.cross(p), d.cross(q)) && parted((q - p).cross(-p), (q - p).cross(d - p))
            })
        })
    }
}

/// Consecutive chords of the fitted region, with the range of heights
/// over each half in a balanced tree. Keep them in traversal order.
struct FitBorder {
    sides: Vec<(Vec2, Vec2)>,
    heights: Vec<(f64, f64)>,
}

impl FitBorder {
    fn new(sides: Vec<(Vec2, Vec2)>) -> Self {
        fn span(sides: &[(Vec2, Vec2)], heights: &mut [(f64, f64)]) -> (f64, f64) {
            if let [(a, b)] = sides {
                return if a.y.is_finite() && b.y.is_finite() {
                    (a.y.min(b.y), a.y.max(b.y))
                } else {
                    (f64::NEG_INFINITY, f64::INFINITY)
                };
            }
            let mid = sides.len() / 2;
            let (a, b) = sides.split_at(mid);
            let (left, right) = heights[1..].split_at_mut(mid - 1);
            let (l, h) = span(a, left);
            let (r, s) = span(b, right);
            heights[0] = (l.min(r), h.max(s));
            heights[0]
        }
        let mut heights = vec![(0., 0.); sides.len().saturating_sub(1)];
        if !sides.is_empty() {
            span(&sides, &mut heights);
        }
        Self { sides, heights }
    }

    /// Whether some of the region lies in the box `h` either way about `q`.
    fn enters(&self, q: Vec2, h: Vec2) -> bool {
        let mut inside = false;
        Self::visit(&self.sides, &self.heights, q, h, &mut inside) || inside
    }

    fn visit(
        sides: &[(Vec2, Vec2)],
        heights: &[(f64, f64)],
        q: Vec2,
        h: Vec2,
        inside: &mut bool,
    ) -> bool {
        if let Some(&(lo, hi)) = heights.first() {
            let (lo, hi) = (lo - q.y, hi - q.y);
            // A group wholly above or below cannot cross the horizontal
            // ray. Require its gap to exceed its own height too: in the
            // clip below, even after rounding, both numerators then
            // exceed the denominator in magnitude and have the same sign.
            if lo.max(-hi) - h.y > hi - lo {
                return false;
            }
            let mid = sides.len() / 2;
            return Self::visit(&sides[..mid], &heights[1..mid], q, h, inside)
                || Self::visit(&sides[mid..], &heights[mid..], q, h, inside);
        }
        for &(a, b) in sides {
            let (a, b) = (a - q, b - q);
            if (a.y > 0.0) != (b.y > 0.0) && a.x - a.y * (b.x - a.x) / (b.y - a.y) > 0.0 {
                *inside = !*inside;
            }
            // The chord, cut to the box: its share that is within each way's sides.
            let (mut from, mut to) = (0.0f64, 1.0f64);
            for (a, b, h) in [(a.x, b.x, h.x), (a.y, b.y, h.y)] {
                if a == b {
                    if a.abs() > h {
                        to = -1.0;
                    }
                    continue;
                }
                let (s, t) = ((-h - a) / (b - a), (h - a) / (b - a));
                (from, to) = (from.max(s.min(t)), to.min(s.max(t)));
            }
            if from <= to {
                return true;
            }
        }
        false
    }
}

include!("corner_fit.rs");
include!("smooth_vertex.rs");

impl WallCurve {
    /// The edge of what [`Net::edge`] made of it, whose points it takes.
    pub(super) fn drawn(&mut self, (curve, nodes, length): (Curve, Vec<Node>, f64)) -> PieceGeom {
        self.nodes = nodes;
        PieceGeom {
            curve: Some(Rc::new(curve)),
            range: (0.0, length),
            v0: self.ends[0],
            v1: self.ends[1],
            tol: tol::LINEAR,
        }
    }
}

/// What was solved between two of a curve's points in a row: its point halfway, and those halfway from
/// each to that. They are the same in every round that leaves the two in a row.
#[derive(Default)]
struct Step {
    middle: OnceCell<Option<Node>>,
    quarters: [OnceCell<Option<Node>>; 2],
}

impl Step {
    fn middle(&self, solve: impl FnOnce() -> Option<Node>) -> Option<Node> {
        *self.middle.get_or_init(solve)
    }

    /// The steps either side of the middle, whose own middles are the quarters.
    fn halves(self) -> [Step; 2] {
        self.quarters.map(|middle| Step {
            middle,
            ..Step::default()
        })
    }
}

impl Net<'_> {
    pub(super) fn home(&self, s: usize) -> usize {
        self.charts[s].map_or(s, |(h, _, _)| h)
    }

    pub(super) fn in_home(&self, s: usize, q: Vec2) -> Vec2 {
        self.charts[s].map_or(q, |(_, shift, scale)| shift + Vec2::new(q.x, q.y * scale))
    }

    pub(super) fn common_charts(&mut self) {
        let rise = match self.carve.motion {
            Motion::Turn { .. } => 0.0,
            Motion::Screw { screw, from, to } => screw.rise * (to - from),
            _ => return,
        };
        // Along a line parallel to the axis the velocity and the two
        // plane normals are constant in body coordinates. One local
        // test therefore covers the entire open strip.
        let strip = |net: &Self, s: usize| {
            if let Some(f) = net.face_of(s) {
                let sh = &net.sheets[s];
                let Surface::Cylinder(c) = &net.faces[f].surface else {
                    return false;
                };
                // A circular end or a parallel straight trim cannot
                // cut the generator in the open axial interval.
                return net.faces[f]
                    .edges
                    .iter()
                    .all(|&e| match &net.edges[e].curve {
                        Curve::Line(l) => l.dir.cross(c.frame.z) == Vec3::ZERO,
                        Curve::Circle(r) => {
                            let y = (r.frame.origin - c.frame.origin).dot(c.frame.z);
                            r.frame.z.cross(c.frame.z) == Vec3::ZERO
                                && ((y - sh.lo.y).abs() <= FIT || (y - sh.hi.y).abs() <= FIT)
                        }
                        _ => false,
                    })
                    && net.local(s, (sh.lo + sh.hi) * 0.5);
            }
            let Some(e) = net.edge_of(s) else {
                return false;
            };
            let sh = &net.sheets[s];
            net.edges[e]
                .faces
                .iter()
                .all(|&f| matches!(net.faces[f].surface, Surface::Plane(_)))
                && net.local(s, (sh.lo + sh.hi) * 0.5)
        };
        let mut homes = std::collections::BTreeMap::<u64, Vec<usize>>::new();
        for (s, sh) in self.sheets.iter().enumerate() {
            let Some((c, angle, l)) = Self::axial(sh) else {
                continue;
            };
            if !strip(self, s) {
                continue;
            }
            // Equal radii can round apart in an inclined frame. Search
            // positive radii in bit order, allowing for the subtraction,
            // cross product and norm on each of the two arms.
            let round = (16. * f64::EPSILON * (l.origin - c.frame.origin).norm()).min(FIT);
            let lo = (c.radius - round).max(0.).to_bits();
            let hi = (c.radius + round).to_bits();
            for &h in homes.range(lo..=hi).flat_map(|(_, ids)| ids) {
                if self.extra.contains_key(&h) {
                    continue;
                }
                let other = &self.sheets[h];
                let Some((d, _, m)) = Self::axial(other) else {
                    continue;
                };
                if !Self::compatible_strips(sh, other, &c.frame, l.origin, m.origin) {
                    continue;
                }
                let phase = c.frame.x.dot(d.frame.y).atan2(c.frame.x.dot(d.frame.x)) / angle;
                if phase.abs() >= 1.0 {
                    continue;
                }
                // At the same angle the home strip has travelled
                // `phase` further in time. Subtract that extra rise
                // before projecting onto its axial parameter.
                let delta = l.origin - m.origin - c.frame.z * (phase * rise);
                let shift = Vec2::new(phase, delta.dot(m.dir) / m.dir.dot(m.dir));
                let scale = l.dir.dot(m.dir) / m.dir.dot(m.dir);
                // At equal heights the two smooth ends can continue on
                // the same grazing surface. Splitting only the cylinder
                // there would start a crossing between tangent neighbours.
                // Keep their own charts unless the end orbits are distinct.
                if self.face_of(s).is_some()
                    && [sh.lo.y, sh.hi.y].into_iter().any(|y| {
                        let at = shift.y + scale * y;
                        [other.lo.y, other.hi.y]
                            .into_iter()
                            .any(|v| (at - v).abs() * m.dir.norm() <= SAME + 2. * round)
                    })
                {
                    continue;
                }
                // At a fixed time the difference of the two maps is
                // affine along the strip. Advancing both times applies
                // the same isometry, so the two ends bound it throughout.
                if (c.radius != d.radius || self.face_of(s).is_some())
                    && ![sh.lo.y, sh.hi.y].into_iter().all(|y| {
                        let q = Vec2::new(0., y);
                        sh.point(q)
                            .zip(other.point(shift + Vec2::new(0., scale * y)))
                            .is_some_and(|(p, r)| p.dist(r) <= round)
                    })
                {
                    continue;
                }
                let mut extra = None;
                if (1.0 + phase.abs()) * angle.abs() >= 2.0 * PI {
                    // In the unrolled chart, one turn shifts the
                    // generator height by minus the pitch. When all
                    // strips together occupy less than one pitch, no
                    // other lift of a point belongs to the chart.
                    if rise == 0. || angle.abs() < 2. * PI {
                        continue;
                    }
                    let (mut lo, mut hi) = (other.lo.y, other.hi.y);
                    for (i, chart) in self.charts[..s].iter().enumerate() {
                        if chart.is_some_and(|(owner, _, _)| owner == h) {
                            let member = &self.sheets[i];
                            for q in [member.lo, member.hi] {
                                let y = self.in_home(i, q).y;
                                lo = lo.min(y);
                                hi = hi.max(y);
                            }
                        }
                    }
                    for y in [sh.lo.y, sh.hi.y] {
                        let at = shift.y + scale * y;
                        lo = lo.min(at);
                        hi = hi.max(at);
                    }
                    if (hi - lo) * m.dir.norm() + SAME >= rise.abs() * (2. * PI / angle.abs()) {
                        // Two strips shorter than a pitch can meet on
                        // at most two adjacent lifts. Require positive
                        // overlap with both and no other members.
                        let dt = -(2. * PI / angle.abs()).copysign(phase);
                        let dy = -dt * rise * c.frame.z.dot(m.dir) / m.dir.dot(m.dir);
                        let y0 = shift.y + scale * sh.lo.y;
                        let y1 = shift.y + scale * sh.hi.y;
                        let overlaps = |d: f64| {
                            other.hi.y.min(y0.max(y1) + d) - other.lo.y.max(y0.min(y1) + d) > SAME
                        };
                        if self.edge_of(s).is_none()
                            || self.charts.iter().flatten().any(|x| x.0 == h)
                            || (phase + dt).abs() >= 1.
                            || (other.hi.y - other.lo.y).max((y1 - y0).abs()) + SAME >= dy.abs()
                            || !overlaps(0.)
                            || !overlaps(dy)
                        {
                            continue;
                        }
                        extra = Some(Vec2::new(dt, dy));
                    }
                }
                let q = (sh.lo + sh.hi) * 0.5;
                let at = (other.lo + other.hi) * 0.5;
                let Some((a, b)) = self.outward(s, q).zip(self.outward(h, at)) else {
                    continue;
                };
                // Compare normal senses in the radial frames. The
                // midpoints can be more than a quarter turn apart.
                let radial =
                    |sh: &ExactSheet, q: Vec2, frame: &Frame| sh.point(q).map(|p| p - frame.origin);
                let Some((u, v)) = radial(sh, q, &c.frame).zip(radial(other, at, &d.frame)) else {
                    continue;
                };
                if a.dot(u) * b.dot(v) <= 0.0 {
                    continue;
                }
                self.charts[s] = Some((h, shift, scale));
                if let Some(delta) = extra {
                    self.extra.insert(h, delta);
                    self.extra.insert(s, -delta);
                }
                break;
            }
            if self.charts[s].is_none() {
                homes.entry(c.radius.to_bits()).or_default().push(s);
            }
        }
    }

    /// The outward normal of the wall at sheet `s`'s point `q`: square to the sheet, to the side
    /// the body's own normals there point.
    fn outward(&self, s: usize, q: Vec2) -> Option<Vec3> {
        let sh = &self.sheets[s];
        let (tau, y) = sh.generator(q)?;
        if let SheetMap::Cap {
            surface: Surface::Cylinder(c),
            out,
            ..
        } = &sh.map
            && self.face_of(s).is_none()
        {
            let r = y - c.frame.origin;
            return Some(
                sh.motion
                    .rate(tau)
                    .0
                    .vector((r - c.frame.z * r.dot(c.frame.z)).unit()? * *out),
            );
        }
        if self.plane_owner(s)
            && let SheetMap::Cap {
                surface: Surface::Sphere(ball),
                out,
                ..
            } = &sh.map
        {
            return Some(
                sh.motion
                    .rate(tau)
                    .0
                    .vector((y - ball.frame.origin).unit()? * *out),
            );
        }
        if self.plane_owner(s)
            && let SheetMap::Cap {
                surface: Surface::Plane(p),
                out,
                ..
            } = &sh.map
        {
            return Some(sh.motion.rate(tau).0.vector(p.frame.z * *out));
        }
        let n = match (self.face_of(s), self.edge_of(s)) {
            (Some(f), _) => self.normal(f, y),
            (_, Some(e)) => {
                // Square to the edge and to the point's velocity through the body's frame, on
                // the side the two faces' normals span.
                let ed = &self.edges[e];
                let (_, t) = ed.curve.d1(q.y);
                let n = t.cross(sh.motion.body_twist(tau).at(y));
                let out = self.normal(ed.faces[0], y) + self.normal(ed.faces[1], y);
                if n.dot(out) < 0.0 { -n } else { n }
            }
            _ => return None,
        };
        Some(sh.motion.rate(tau).0.vector(n))
    }

    /// Whether the wall points `walls`, of neighboring cells on two sheets with no curve found between
    /// them, are told apart by `regions`: whether each region, gone on over from its own point toward
    /// the other sheet, comes to an end or stays on the wall.
    ///
    /// A curve that parts the two sheets within `reach` of the points and was missed is on the ring of
    /// no region. The region of either point then goes on over it, to places of its sheet that the
    /// body holds, or that are none of what the sheet may bound. So from each point two ways are gone
    /// in its sheet's parameters, `reach` long at the least: toward the other point, and toward the
    /// line the two walls' tangent planes meet in, past it by as much as it is off. Where the way
    /// crosses a ring the region ends on a curve that was followed, before it comes to another; where
    /// it does not, its end is a place of the region, and must be on the wall. On a correct wall every
    /// place of a region is, however the way was chosen: so this refuses no such wall, be the two
    /// points the sides of a thin wedge, or of a sliver narrower than the cells. A way is at least as long
    /// as the missed curve may be off, and no more than twice that, for past the curve it is to end in
    /// what lies beside it: one longer may come out of the body again, or cross another curve first,
    /// and say nothing. The ring along a bend, half of whose ways are cut to that, comes out the same
    /// at once, twice and 16 times.
    ///
    /// A point the body holds is no wall point, as a slide misled by a missed top may end at one: its
    /// pair says nothing, and the witness counts it. What is left unproved the module's words say.
    ///
    /// Each wall point comes with [`Net::stands`]' answer.
    fn parted_by_regions(
        &self,
        walls: [(&WallPoint, Stands); 2],
        reach: f64,
        (curves, halves, regions): (&[WallCurve], &[Half], &[Region]),
    ) -> Result<bool> {
        let read = |w: &WallPoint| {
            let (s, q) = self.place(w)?;
            let (_, u, v) = self.sheets[s].d1(q)?;
            Some((s, q, [u, v], u.cross(v).unit()?))
        };
        if walls.iter().any(|w| w.1 == Stands::Held) {
            return Ok(true);
        }
        for [(x, stands), (y, _)] in [walls, [walls[1], walls[0]]] {
            // On a curve that was followed its region ends at the point itself.
            if stands == Stands::OnCurve {
                continue;
            }
            let Some((s, q, [u, v], n)) = read(x) else {
                return Ok(false);
            };
            let bowed;
            let (r, q) = match self.region_at(s, q, regions) {
                Some((r, q)) => (&regions[r], q),
                None => match self.bowed_at(s, q, (curves, halves, regions)) {
                    Some((r, q)) => {
                        bowed = r;
                        (&bowed, q)
                    }
                    None => return Ok(false),
                },
            };
            let d = y.p - x.p;
            // In the plane of the one, square to the line both hold: as far as the other plane is.
            let line = read(y).map_or(Vec3::ZERO, |(.., o)| {
                let m = o - n * n.dot(o);
                m * (d.dot(o) / m.dot(m))
            });
            for (way, far) in [(d - n * n.dot(d), 1.0), (line, 2.0)] {
                let long = way.norm() * far;
                let Some(way) = way.unit().filter(|_| long.is_finite()) else {
                    continue;
                };
                let way = way * long.clamp(reach, 2.0 * reach);
                let form = FirstForm::of(u, v);
                let to = q + form.raised(u.dot(way), v.dot(way)) / form.det();
                if r.crossed(q, to) {
                    continue;
                }
                let Some(at) = self.region_point(s, to) else {
                    return Ok(false);
                };
                if self.buried(at)?.is_some() {
                    return Ok(false);
                }
            }
        }
        Ok(true)
    }

    /// Where the wall point `w` stands, by the body and the curves followed.
    fn stands(&self, w: &WallPoint, curves: &[WallCurve]) -> Result<Stands> {
        Ok(if self.buried(w.p)?.is_some() {
            Stands::Held
        } else if (curves.iter()).any(|c| self.on_nodes(c.sys, &c.nodes, w.p).is_some()) {
            Stands::OnCurve
        } else {
            Stands::Clear
        })
    }

    /// The region of sheet `s` that holds its place `q`, and the place, by whole periods, it holds it at.
    fn region_at(&self, s: usize, q: Vec2, regions: &[Region]) -> Option<(usize, Vec2)> {
        (regions.iter().enumerate())
            .filter(|(_, r)| r.sheet == s)
            .find_map(|(k, r)| {
                let mut places = self.images(s, q, &r.lines[0]).into_iter();
                Some((k, places.find(|&q| r.has(q))?))
            })
    }

    /// [`Net::region_at`] of a place no region holds by its chords, but one does by its curves: beside
    /// the place its ring is drawn through more of its curve's points. A step's curve bows out from its
    /// chord, by more than the tolerance, and a place between the two is as good as any.
    fn bowed_at(
        &self,
        s: usize,
        q: Vec2,
        (curves, halves, regions): (&[WallCurve], &[Half], &[Region]),
    ) -> Option<(Region, Vec2)> {
        (regions.iter().filter(|r| r.sheet == s)).find_map(|r| {
            let mut places = self.images(s, q, &r.lines[0]).into_iter();
            places.find_map(|q| {
                let r = self.bowed(r, q, (curves, halves))?;
                r.has(q).then_some((r, q))
            })
        })
    }

    /// Region `r` with exact points of its curve put in on the step of its rings nearest `q`, each
    /// abreast of `q` on the chord nearest it by then, until one lies within [`SAME`] of its chord.
    fn bowed(
        &self,
        r: &Region,
        q: Vec2,
        (curves, halves): (&[WallCurve], &[Half]),
    ) -> Option<Region> {
        let (_, u, v) = self.sheets[r.sheet].d1(q)?;
        let long = |d: Vec2| u * d.x + v * d.y;
        // Of a chord, how far it is from `q`, and the share of it that is abreast.
        let off = |a: Vec2, b: Vec2| {
            let (d, e) = (long(b - a), long(q - a));
            let share = (e.dot(d) / d.dot(d)).clamp(0.0, 1.0);
            ((e - d * share).norm(), share)
        };
        let mut near: Option<(f64, [usize; 4])> = None;
        for (i, ring) in r.rings.iter().enumerate() {
            let mut at = 0;
            for &h in ring {
                for (k, w) in halves[h].pts.windows(2).enumerate() {
                    let d = off(w[0], w[1]).0;
                    if near.is_none_or(|n| d < n.0) {
                        near = Some((d, [i, at, h, k]));
                    }
                    at += 1;
                }
            }
        }
        let [i, mut at, h, k] = near?.1;
        let (half, mut out) = (&halves[h], r.clone());
        let c = &curves[half.curve];
        let node = |k: usize| {
            let last = half.pts.len() - 1;
            c.nodes[if half.forward { k } else { last - k }]
        };
        let mut ends = [k, k + 1].map(|k| (half.pts[k], node(k)));
        for _ in 0..HALVINGS {
            let [(a, y), (b, z)] = ends;
            let share = off(a, b).1;
            if share <= 0.0 || share >= 1.0 {
                break;
            }
            let on = a.lerp(b, share);
            let q = [0, 1].map(|i| y.q[i].lerp(z.q[i], share));
            let m = self.onto(c.sys, q, &[])?;
            let sides = (0..2).filter(|&x| {
                !matches!(c.sys, Sys::Cross(..))
                    || c.beside[x] == r.sheet
                    || self.angular_strip(r.sheet) == Some(self.home(c.beside[x]))
            });
            let own = sides
                .filter_map(|x| self.on_side(c, x, r.sheet, &m, Some(on)))
                .map(|p| self.beside(r.sheet, p, on))
                .min_by(|a, b| {
                    let far = |p: &Vec2| long(*p - on).norm();
                    far(a).total_cmp(&far(b))
                })?;
            at += 1;
            out.lines[i].insert(at, own);
            if off(a, own).0 <= off(own, b).0 {
                ends[1] = (own, m);
                at -= 1;
            } else {
                ends[0] = (own, m);
            }
            if long(own - on).norm() <= SAME {
                break;
            }
        }
        Some(out)
    }

    /// The parameters of `z` on one side of the curve, sought from `near`.
    /// At a cycle seam the sheet identifies the opposite end unless both
    /// sides use the same sheet. Only then does the second use decide.
    pub(super) fn on_side(
        &self,
        curve: &WallCurve,
        side: usize,
        sheet: usize,
        z: &Node,
        near: Option<Vec2>,
    ) -> Option<Vec2> {
        let sys = curve.sys;
        if (self.plane_owner(sheet) || self.angular_strip(sheet).is_some())
            && let SheetMap::Cap { surface, tau, .. } = &self.sheets[sheet].map
        {
            let q = surface.project(self.carve.pose(*tau).inverse().point(z.p));
            return Some(self.beside(sheet, q, near.unwrap_or(Vec2::ZERO)));
        }
        match sys {
            Sys::Cross(..) => Some(z.q[side]),
            // For edge strips `flanks` puts the opposite time second.
            // Closing a narrow tip replaces a neighbour but preserves
            // the surviving half's side. Keep its original time lift.
            // Distinct grazing strips put the partner first instead.
            Sys::On(s, Con::Tau(end))
                if self.cycle.is_some()
                    && (s != sheet
                        || (side == 1
                            && (self.edge_of(s).is_some()
                                || curve.beside.as_slice() == [s, s])))
                    && matches!(
                        (&self.sheets[s].map, &self.sheets[sheet].map),
                        (SheetMap::Graze { .. }, SheetMap::Graze { .. })
                            | (SheetMap::Edge { .. }, SheetMap::Edge { .. })
                    ) =>
            {
                self.across_cycle(sheet, z.p, end, near)
            }
            Sys::On(s, _) if s == sheet => {
                let far = self.far_side(sys, z.q[0]).filter(|_| side == 1);
                // Its angle about the pole is told but for whole turns.
                let far = far.map(|q| near.map_or(q, |near| self.beside(s, q, near)));
                Some(far.unwrap_or(z.q[0]))
            }
            Sys::On(s, Con::Tau(_))
                if self
                    .face_of(s)
                    .is_some_and(|f| self.faces[f].ridge.is_some())
                    && matches!(self.sheets[sheet].map, SheetMap::Cap { .. }) =>
            {
                // At the tip the point has no longitude. The incident
                // grazing chart retains the limiting longitude.
                let q = self.sheets[s].face_uv(z.q[0])?;
                Some(near.map_or(q, |n| self.beside(sheet, q, n)))
            }
            Sys::On(s, _) => {
                let (tau, y) = self.sheets[s].generator(z.q[0])?;
                self.inverse(sheet, tau, y, near)
            }
        }
    }

    /// The parameters on `sheet` of curve `c`'s points, one of its two sides.
    fn along(&self, c: usize, side: usize, sheet: usize) -> Option<Vec<Vec2>> {
        let cv = &self.curves[c];
        let mut out: Vec<Vec2> = Vec::new();
        for z in &cv.nodes {
            out.push(self.on_side(cv, side, sheet, z, out.last().copied())?);
        }
        Some(out)
    }

    /// Whether the wall on the sheet at `side` of curve `c`, of the two in `flanks`, lies on the left of
    /// the curve as its points run, at the middle of its step `k`.
    fn wall_left(&self, c: usize, flanks: &[usize], side: usize, k: usize) -> Option<bool> {
        let (sheet, other) = (flanks[side], flanks[1 - side]);
        let sys = self.curves[c].sys;
        let (a, b) = (&self.curves[c].nodes[k], &self.curves[c].nodes[k + 1]);
        let z = self.onto(
            sys,
            [a.q[0].lerp(b.q[0], 0.5), a.q[1].lerp(b.q[1], 0.5)],
            &[],
        )?;
        let (mut r, x) = self.tangent(sys, &z)?;
        if x.dot(b.p - a.p) < 0.0 {
            r = r.map(|r| -r);
        }
        if self.plane_owner(sheet)
            && let Sys::On(s, _) = sys
        {
            let Surface::Torus(t) = &self.faces[self.face_of(s)?].surface else {
                return None;
            };
            let (tau, y) = self.sheets[s].generator(z.q[0])?;
            let center = t.frame.origin;
            let u = y - center;
            let mut inward = self
                .carve
                .pose(tau)
                .vector(t.frame.z * u.dot(t.frame.z) - u);
            if let Sys::On(_, Con::Tau(end)) = sys
                && u.dot(self.carve.motion.steady()?.at(center)) * (2. * end - 1.) < 0.
            {
                inward = -inward
            }
            let q = self.sheets[sheet].map.clone();
            let SheetMap::Cap { surface, tau, .. } = q else {
                return None;
            };
            let (_, a, b) =
                self.sheets[sheet].d1(surface.project(self.carve.pose(tau).inverse().point(z.p)))?;
            let forward = if x.dot(self.curves[c].nodes[k + 1].p - self.curves[c].nodes[k].p) > 0. {
                x
            } else {
                -x
            };
            let dot = a.cross(b).cross(forward).dot(inward);
            return (dot != 0.).then_some(dot > 0.);
        }
        if let Sys::On(s, Con::Par(_)) = sys
            && matches!(
                self.sheets[s].map,
                SheetMap::Graze {
                    form: ClosedForm::Meridian { .. },
                    ..
                }
            )
            && matches!(
                self.sheets[other].map,
                SheetMap::Graze {
                    form: ClosedForm::Meridian { .. },
                    ..
                }
            )
        {
            let (t, y) = self.sheets[s].generator(z.q[0])?;
            return self.crease_left(sheet, other, y, t, r[0].x);
        }
        if self.plane_owner(other)
            && let Sys::On(_, Con::Par(v)) = sys
        {
            return Some(-v.sin() * r[0].x > 0.);
        }
        if let (Some(f), Sys::On(..)) = (self.held_face(sheet), sys) {
            // What the held face covers lies to the side its own border's inside does.
            let c = self.contacts(sys, &z)?[0];
            let (tau, y) = (c.tau, c.y);
            let sh = &self.sheets[sheet];
            let (_, u, v) = sh.d1(self.inverse(sheet, tau, y, None)?)?;
            let x = if x.dot(b.p - a.p) < 0.0 { -x } else { x };
            // Left of `x` as the sheet's parameters run.
            let left = u.cross(v).cross(x);
            let f = self.covers(f, y).unwrap_or(f);
            let d = left.dot(sh.motion.rate(tau).0.vector(self.inward(f, y)));
            return (d != 0.0).then_some(d > 0.0);
        }
        if self.cycle.is_some()
            && let Sys::On(s, Con::Tau(end)) = sys
            && (sheet != s || (side == 1 && other == s))
            && matches!(
                (&self.sheets[s].map, &self.sheets[sheet].map),
                (SheetMap::Graze { .. }, SheetMap::Graze { .. })
                    | (SheetMap::Edge { .. }, SheetMap::Edge { .. })
            )
        {
            let q = self.across_cycle(sheet, z.p, end, None)?;
            let (_, _, v) = self.sheets[sheet].d1(q)?;
            let dot = v.dot(b.p - a.p) * (0.5 - end);
            return (dot != 0.).then_some(dot > 0.);
        }
        // The curve's way, and the way to its left, in the sheet's parameters.
        let (q, way) = match sys {
            Sys::Cross(..) => (z.q[side], r[side]),
            Sys::On(s, _) => {
                let (tau, y) = self.sheets[s].generator(z.q[0])?;
                let far = self.far_side(sys, z.q[0]).filter(|_| side == 1);
                let own = s == sheet && far.is_none();
                let q = match far {
                    Some(q) => q,
                    None if own => z.q[0],
                    None => self.inverse(sheet, tau, y, None)?,
                };
                let (g, h) = (self.sheets[s].generator_jet(z.q[0])?, r[0]);
                if own {
                    (q, h)
                } else {
                    // The body point's and the instant's way along the curve, read on the sheet.
                    let dy = g.1.d1(0) * h.x + g.1.d1(1) * h.y;
                    let dt = g.0.grad()[0] * h.x + g.0.grad()[1] * h.y;
                    let (t2, y2) = self.sheets[sheet].generator_jet(q)?;
                    let (u, v) = (y2.d1(0), y2.d1(1));
                    let (tu, tv) = (t2.grad()[0], t2.grad()[1]);
                    // Least squares over the instant and the body point together.
                    let (uu, uv, vv) = (u.dot(u) + tu * tu, u.dot(v) + tu * tv, v.dot(v) + tv * tv);
                    let (du, dv) = (u.dot(dy) + tu * dt, v.dot(dy) + tv * dt);
                    let det = uu * vv - uv * uv;
                    (
                        q,
                        Vec2::new((vv * du - uv * dv) / det, (uu * dv - uv * du) / det),
                    )
                }
            }
        };
        let left = Vec2::new(-way.y, way.x);
        let sh = &self.sheets[sheet];
        let (_, y) = sh.generator(q)?;
        let g = sh.generator_jet(q)?.1;
        let dy = g.d1(0) * left.x + g.d1(1) * left.y;
        let v = match sys {
            // Out of the other sheet's solid.
            Sys::Cross(..) => {
                let (_, u, v) = sh.d1(q)?;
                (u * left.x + v * left.y).dot(self.outward(other, z.q[1 - side])?)
            }
            Sys::On(s, on) => match (&sh.map, on) {
                // On the side of the instant a face beside it is held where the rates differ in sign.
                (SheetMap::Edge { .. }, Con::Tau(at))
                    if at > 0. && at < 1. && self.stood(self.edge_of(sheet)?, at).is_some() =>
                {
                    let e = self.edge_of(sheet)?;
                    let f = self.stood(e, at)?;
                    let rate = |f: usize| Some(self.con(sheet, q, Con::Rate(f))?.0);
                    let g = self.other(e, f);
                    -sh.instant(q)?.1.dot(left) * rate(f)? * rate(g)? * self.sense(g, at)
                }
                // Into the motion from its end.
                (
                    SheetMap::Edge { .. } | SheetMap::Graze { .. },
                    Con::Tau(end) | Con::CapBranch(end, _),
                ) => sh.instant(q)?.1.dot(left) * (0.5 - end),
                // Into what the sheet is the chart of from a side of it, the one beyond's too.
                (SheetMap::Graze { .. }, Con::Cut(_, _, more)) => {
                    let first = sheet == s && !(side == 1 && self.meets_itself(sys));
                    let into = if first == more { -1.0 } else { 1.0 };
                    self.con(sheet, q, on)?.1.dot(left) * into
                }
                // Along the edge from its corner.
                // Par belongs to the source edge, not to this grazing
                // circle. The left displacement in body space enters
                // the spherical corner iff it enters both trims.
                (
                    SheetMap::Graze {
                        surface: Surface::Sphere(_),
                        ..
                    },
                    Con::Par(_),
                ) if self.edge_of(s).is_some() && self.held_face(other).is_some() => {
                    let f = self.face_of(sheet)?;
                    let vertex = self.corner_at(s, on)?;
                    let mut sides = self.verts[vertex]
                        .edges
                        .iter()
                        .copied()
                        .filter(|&e| self.edges[e].faces.contains(&f))
                        .map(|e| self.into(f, e, y).dot(dy));
                    let (a, b) = (sides.next()?, sides.next()?);
                    let same_side = a * b > 0.;
                    if sides.next().is_some() || !same_side {
                        return None;
                    }
                    a
                }
                // At the end of a grazing ruling, Par is the angle
                // of the rim. The barrel's coordinate is height.
                (
                    SheetMap::Graze {
                        surface: Surface::Cylinder(_),
                        ..
                    },
                    Con::Par(_),
                ) if self.edge_of(s).is_some() && self.held_face(other).is_some() => {
                    left.y * (sh.lo.y + sh.hi.y - 2.0 * q.y)
                }
                (SheetMap::Graze { .. }, Con::Par(v)) => left.y * (sh.lo.y + sh.hi.y - 2.0 * v),
                (_, Con::Par(_)) => {
                    let e = &self.edges[self.edge_of(sheet)?];
                    left.y * (0.5 * (e.range.0 + e.range.1) - q.y)
                }
                // Where the edge's two faces' rates differ in sign.
                (
                    SheetMap::Edge {
                        curve: Curve::Circle(c),
                    },
                    Con::Rate(_) | Con::Part(..),
                ) if self.zone_axis(sheet).is_some() => {
                    // At an extremum of height its second derivative
                    // determines the side on which height increases.
                    (c.frame.origin - y).dot(self.zone_axis(sheet)?) * left.y
                }
                (SheetMap::Edge { .. }, Con::Rate(f) | Con::Part(f, _)) => {
                    let e = self.edge_of(sheet)?;
                    let (_, slope) = self.con(sheet, q, Con::Rate(f))?;
                    let g = self.other(e, f);
                    let (other, second) = self.con(sheet, q, Con::Rate(g))?;
                    // A partition can end a straight edge at its
                    // radial minimum. Both plane rates then vanish.
                    // They are affine along the edge, so opposite
                    // slopes give a flank on its finite side alone.
                    let (a, b) = self.edges[e].range;
                    if other == 0.
                        && (q.y == a || q.y == b)
                        && matches!(sh.motion, Motion::Turn { .. })
                        && matches!(
                            sh.map,
                            SheetMap::Edge {
                                curve: Curve::Line(_)
                            }
                        )
                        && [f, g]
                            .into_iter()
                            .all(|i| matches!(self.faces[i].surface, Surface::Plane(_)))
                        && slope.y * second.y < 0.
                    {
                        left.y * (0.5 * (a + b) - q.y)
                    } else {
                        -slope.dot(left) * other * self.sense(f, q.x) * self.sense(g, q.x)
                    }
                }
                // Into the face from its edge.
                (SheetMap::Cap { .. }, Con::Tau(_)) if self.edge_of(s).is_some() => {
                    dy.dot(self.into(self.face_of(sheet)?, self.edge_of(s)?, y))
                }
                // A grazing line on a trim can leave the adjacent
                // face as the cap. Its interior is across the trim,
                // independent of the slope of its own normal rate.
                (SheetMap::Cap { .. }, Con::Tau(_)) if self.face_of(s) != self.face_of(sheet) => {
                    let f = self.face_of(sheet)?;
                    let g = self.face_of(s)?;
                    let mut edges = self.faces[f]
                        .edges
                        .iter()
                        .copied()
                        .filter(|&e| self.other(e, f) == g && self.on_edge(e, y));
                    let e = edges.next()?;
                    if edges.next().is_some() {
                        return None;
                    }
                    dy.dot(self.into(f, e, y))
                }
                (SheetMap::Graze { .. }, Con::Rate(_) | Con::Part(..)) => {
                    dy.dot(self.into(self.face_of(sheet)?, self.edge_of(s)?, y))
                }
                // Where the motion leaves the face behind.
                (SheetMap::Cap { tau, .. }, Con::Tau(_) | Con::CapBranch(..)) => {
                    let f = self.face_of(sheet)?;
                    let (_, slope) = self.con(sheet, q, Con::Rate(f))?;
                    slope.dot(left) * self.leaves(f, *tau)
                }
                _ => return None,
            },
        };
        (v != 0.0 && v.is_finite()).then_some(v > 0.0)
    }

    /// Every curve's two halves, each on one of the sheets beside it with the wall on its left.
    fn halves(&self) -> Result<Vec<Half>> {
        let mut out = Vec::new();
        for (c, cv) in self.curves.iter().enumerate() {
            let lost = |why: &str| unsupported(&format!("the curve {}: {why}", self.title(cv.sys)));
            let (k, _) = self
                .middle(cv.sys, &cv.nodes)
                .ok_or_else(|| lost("no middle"))?;
            let flanks = &cv.beside;
            if flanks.len() != 2 {
                return Err(lost("it does not part two sheets"));
            }
            for side in 0..2 {
                let s = flanks[side];
                let left = self
                    .wall_left(c, flanks, side, k)
                    .ok_or_else(|| lost("no side of it is the wall's"))?;
                let mut pts = self
                    .along(c, side, s)
                    .ok_or_else(|| lost("not on its own sheet"))?;
                let left = if let Some(zone) = self.partial_zone(s) {
                    let forward = zone.forward(pts[k].lerp(pts[k + 1], 0.5));
                    for q in &mut pts {
                        *q = zone.lift(*q);
                    }
                    left == (forward || matches!(cv.sys, Sys::On(_, Con::Part(..) | Con::Rate(_))))
                } else if let Some((_, _, scale)) = self.charts[s] {
                    for q in &mut pts {
                        *q = self.in_home(s, *q);
                    }
                    left == (scale > 0.0)
                } else {
                    left
                };
                if !left {
                    pts.reverse();
                }
                out.push(Half {
                    curve: c,
                    sheet: self.home(s),
                    side: Some(side),
                    forward: left,
                    pts,
                });
            }
        }
        Ok(out)
    }

    // Two overlapping lifts cover a whole longitude. Change from
    // (time, generator parameter) to (angle, height) after tracing,
    // so that the shared cylinder has its ordinary angular period.
    pub(super) fn periodic_strips(&mut self, halves: &mut [Half]) -> Result<()> {
        if self.extra.is_empty() {
            return Ok(());
        }
        for h in 0..self.sheets.len() {
            if !self.extra.contains_key(&h) || self.home(h) != h {
                continue;
            }
            let mut sh = self.sheets[h].clone();
            let Some((c, angle, line)) = Self::axial(&sh) else {
                return Err(unsupported("missing axial strip"));
            };
            let Motion::Screw { screw, from, to } = sh.motion else {
                return Err(unsupported("missing strip pitch"));
            };
            let rise = screw.rise * (to - from);
            let height = (line.origin - c.frame.origin).dot(c.frame.z);
            let scale = line.dir.dot(c.frame.z);
            let q = (sh.lo + sh.hi) * 0.5;
            let pose = sh.motion.rate(q.x).0;
            let arm = pose.vector(line.origin - c.frame.origin);
            let out = self
                .outward(h, q)
                .ok_or_else(|| unsupported("no strip normal"))?
                .dot(arm)
                .signum();
            let uv = |q: Vec2| Vec2::new(angle * q.x, height + rise * q.x + scale * q.y);
            let mut bounds: Option<(Vec2, Vec2)> = None;
            for half in halves.iter_mut().filter(|a| a.sheet == h) {
                for q in &mut half.pts {
                    *q = uv(*q);
                    let (lo, hi) = bounds.get_or_insert((*q, *q));
                    *lo = Vec2::new(lo.x.min(q.x), lo.y.min(q.y));
                    *hi = Vec2::new(hi.x.max(q.x), hi.y.max(q.y));
                }
                if angle * scale < 0. {
                    half.pts.reverse();
                    half.forward = !half.forward;
                }
                half.sheet = self.sheets.len();
            }
            let Some(span) = bounds else { continue };
            (sh.lo, sh.hi) = span;
            sh.map = SheetMap::Cap {
                surface: Surface::Cylinder(c),
                tau: 0.,
                out,
            };
            self.assembly_sheet(h, sh);
        }
        Ok(())
    }

    /// Whether curve `c` is a seam, which parts a region from itself ([`Net::joined`]).
    pub(super) fn is_seam(&self, c: usize) -> bool {
        let curve = &self.curves[c];
        matches!(curve.sys, Sys::On(_, Con::Line { .. }))
            || (self.cycle.is_some()
                && matches!(self.carve.motion,Motion::Turn{from,to,..} if (to-from).abs()==std::f64::consts::TAU)
                && matches!(curve.sys, Sys::On(s,Con::Tau(0.)) if curve.beside.as_slice()==[s,s]))
    }

    /// The corners a half starts and ends at.
    pub(super) fn ends(&self, h: &Half) -> [usize; 2] {
        let e = self.curves[h.curve].ends;
        if h.forward { e } else { [e[1], e[0]] }
    }

    /// Chains the halves of each sheet into rings, and the rings into regions. Two rings that wind
    /// round a sheet's period with the wall between them are joined into one by a seam, a curve of
    /// its own that is added to the net with its halves and its edge.
    fn regions(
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
                // The place of the hole, by whole periods, that a region holds.
                let Some((k, w)) = (base..out.len())
                    .flat_map(|k| {
                        let places = self.images(s, l[0], &out[k].lines[0]).into_iter();
                        places.map(move |q| (k, q))
                    })
                    .filter(|&(k, q)| holds(&out[k].lines[0], q))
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
    fn pole(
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
        // At a tangency with the axis the two sides of a circular
        // generator meet only at the fixed point. Each side ends
        // along the whole time interval there, in opposite senses.
        if let Some(e) = self.edge_of(s)
            && let Some(p) = self.fixed_rim(e)
        {
            let mut links = vec![];
            for a in halves.iter().filter(|a| a.sheet == s) {
                let v = self.ends(a)[1];
                if self.corners[v].p.dist(p) > FIT {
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
                .filter(|h| h.sheet == s && self.ends(h)[0] == v);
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
    fn across(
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
    fn fans(&self, ring: &[usize], halves: &[Half]) -> Vec<Option<Fan>> {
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
    fn crosses_none(&self, s: usize, sides: &[[Vec2; 2]], p: Vec2, q: Vec2) -> bool {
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
    pub(super) fn long(&self, s: usize, p: Vec2, q: Vec2) -> Option<f64> {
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
    fn line(&self, s: usize, a: &Winding, b: &Winding, halves: &[Half]) -> Option<Across> {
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
    fn seam(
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
        let made = self.edge(own, own.ends.map(|v| self.corners[v].p))?;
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

    /// How the parameters of a surface over what `line` bounds of sheet `s` lean from the sheet's own;
    /// `None` where it winds past a whole turn of the sheet however they do.
    fn lean(&self, s: usize, line: &[Vec2]) -> Option<Lean> {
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
    fn squared(&self, s: usize, line: &[Vec2]) -> Option<Lean> {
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

    fn winds(&self, s: usize) -> Error {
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
    fn part_wound(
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
    fn part_creased(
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
    fn wide(&self, s: usize, line: &[Vec2]) -> f64 {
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
    fn part_round(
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
    fn joined(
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

    /// The curve's point the middle of the parameters at two of its points leads to.
    pub(super) fn halfway(&self, sys: Sys, a: &Node, b: &Node) -> Option<Node> {
        if let Some(mid) = self.join_mid(sys, a, b) {
            return mid;
        }
        self.onto(
            sys,
            [a.q[0].lerp(b.q[0], 0.5), a.q[1].lerp(b.q[1], 0.5)],
            &[],
        )
    }

    /// The edge of curve `c`: the interpolant through its exact points, with the exact point put
    /// in at the middle of each span whose curve strays from it by more than [`FIT`], until none
    /// does; with the curve's own points, which grow with it, and its length. `ends` are the places
    /// of its two corners. Another curve may have solved a corner, and stand off this one there as
    /// far as the body's own edges stand off its faces: the curve is moved to it by what is missing
    /// at each end, less and less toward the other, as one moved at its end alone has a kink there
    /// that no points put in fit. An end that is eased is moved over its own stretch alone, by the cubic
    /// that is level at both ends of it.
    pub(super) fn edge(&self, c: &WallCurve, ends: [Point3; 2]) -> Result<(Curve, Vec<Node>, f64)> {
        self.edge_with_parameters(c, ends, &mut Vec::new())
    }
    // At fixed time the grazing set on a moving sphere is the great
    // circle normal to the centre velocity. Its second coordinate is
    // already a lifted angle. Keep the lift, including long arcs.
    fn great_arc(
        &self,
        sys: Sys,
        nodes: &[Node],
        ends: [Point3; 2],
    ) -> Option<(Curve, Vec<f64>, f64)> {
        let Sys::On(s, Con::Tau(t)) = sys else {
            return None;
        };
        let sh = &self.sheets[s];
        let SheetMap::Graze {
            surface: Surface::Sphere(ball),
            form: ClosedForm::Great { .. },
            ..
        } = &sh.map
        else {
            return None;
        };
        let start = nodes.first()?.q[0].y;
        let delta = nodes.last()?.q[0].y - start;
        // Subtracting two lifted angles can round a complete turn
        // past 2π. Only close at the same vertex and within the
        // angular and arc-length budgets.
        let mut span = delta.abs();
        if ends[0] == ends[1] {
            let error = (span - 2. * PI).abs();
            if error > tol::ANGULAR || error * ball.radius > FIT {
                return None;
            }
            span = 2. * PI;
        }
        if span == 0. || span > 2. * PI {
            return None;
        }
        let center = sh.motion.rate(t).0.point(ball.frame.origin);
        let (p, _, v) = sh.d1(Vec2::new(t, start))?;
        let radial = p - center;
        let frame = Frame::new(center, radial.cross(v) * delta.signum(), radial).ok()?;
        let curve = Curve::Circle(crate::geom::Circle {
            frame,
            radius: ball.radius,
        });
        let mut angles = Vec::with_capacity(nodes.len());
        for (i, n) in nodes.iter().enumerate() {
            let a = if i + 1 == nodes.len() {
                span
            } else {
                (n.q[0].y - start) * delta.signum()
            };
            if angles.last().is_some_and(|&prev| a <= prev) || curve.eval(a).dist(n.p) > FIT {
                return None;
            }
            angles.push(a);
        }
        if curve.eval(0.).dist(ends[0]) > FIT || curve.eval(span).dist(ends[1]) > FIT {
            return None;
        }
        Some((curve, angles, span))
    }

    // A fixed material point turns at constant angular speed. Read
    // its angle from time so that neither a long arc nor a closing
    // arc loses its lift. On a circular rim the arc length bounds
    // the displacement from the prescribed endpoint at every time.
    fn vertex_arc(
        &self,
        sys: Sys,
        nodes: &[Node],
        ends: [Point3; 2],
    ) -> Option<(Curve, Vec<f64>, f64)> {
        let Sys::On(s, Con::Par(v)) = sys else {
            return None;
        };
        let sh = &self.sheets[s];
        let SheetMap::Edge { curve } = &sh.map else {
            return None;
        };
        let Motion::Turn {
            origin,
            axis,
            from,
            to,
        } = sh.motion
        else {
            return None;
        };
        let start = nodes.first()?.q[0].x;
        let delta = (nodes.last()?.q[0].x - start) * (to - from);
        let k = axis.unit()? * delta.signum();
        let p = sh.point(Vec2::new(start, v))?;
        let center = origin + k * k.dot(p - origin);
        let radius = p.dist(center);
        let span = delta.abs();
        if span > 2. * PI || radius * span <= tol::LINEAR {
            return None;
        }
        let arc = Curve::Circle(crate::geom::Circle {
            frame: Frame::new(center, k, p - center).ok()?,
            radius,
        });
        let mut angles = Vec::with_capacity(nodes.len());
        for n in nodes {
            let q = n.q[0];
            if q.y != v && !matches!(curve, Curve::Circle(c) if (q.y-v).abs()*c.radius <= FIT) {
                return None;
            }
            let a = (q.x - start) * (to - from) * delta.signum();
            if angles.last().is_some_and(|&prev| a <= prev) || arc.eval(a).dist(n.p) > FIT {
                return None;
            }
            angles.push(a);
        }
        if arc.eval(0.).dist(ends[0]) > FIT || arc.eval(span).dist(ends[1]) > FIT {
            return None;
        }
        Some((arc, angles, span))
    }

    // During translation the normal rate on an edge depends only
    // on the edge parameter. An isolated zero travels on a line,
    // as does a fixed vertex. Keep the lift: on a circular edge the
    // arc length bounds the displacement from the first generator.
    fn slide_line(
        &self,
        sys: Sys,
        nodes: &[Node],
        ends: [Point3; 2],
    ) -> Option<(Curve, Vec<f64>, f64)> {
        let Sys::On(s, Con::Rate(_) | Con::Par(_)) = sys else {
            return None;
        };
        let sh = &self.sheets[s];
        let (Motion::Slide(d), SheetMap::Edge { curve }) = (&sh.motion, &sh.map) else {
            return None;
        };
        let a = nodes.first()?.q[0];
        let delta = nodes.last()?.q[0].x - a.x;
        let speed = d.norm();
        let span = delta.abs() * speed;
        if span <= tol::LINEAR {
            return None;
        }
        let line = Curve::Line(crate::geom::Line {
            origin: sh.point(a)?,
            dir: d.unit()? * delta.signum(),
        });
        let mut times = Vec::with_capacity(nodes.len());
        for n in nodes {
            let q = n.q[0];
            if q.y != a.y
                && !matches!(curve, Curve::Circle(c) if (q.y - a.y).abs() * c.radius <= FIT)
            {
                return None;
            }
            let t = (q.x - a.x) * delta.signum() * speed;
            if times.last().is_some_and(|&prev| t <= prev) || line.eval(t).dist(n.p) > FIT {
                return None;
            }
            times.push(t);
        }
        if line.eval(0.).dist(ends[0]) > FIT || line.eval(span).dist(ends[1]) > FIT {
            return None;
        }
        Some((line, times, span))
    }

    pub(super) fn edge_with_parameters(
        &self,
        c: &WallCurve,
        ends: [Point3; 2],
        params: &mut Vec<f64>,
    ) -> Result<(Curve, Vec<Node>, f64)> {
        let sys = c.sys;
        let mut nodes = c.nodes.clone();
        if let Sys::On(s, Con::Par(_)) = sys
            && self.edge_of(s).is_some()
        {
            // A vertex trajectory has one free coordinate: time.
            // At a shared end recover it along that trajectory, keeping
            // the source vertex fixed on every incident sheet.
            let sh = &self.sheets[s];
            for (k, p) in [0, nodes.len() - 1].into_iter().zip(ends) {
                let z = nodes[k];
                if !(FIT..=SAME).contains(&z.p.dist(p)) {
                    continue;
                }
                let mut q = z.q[0];
                let Some((x, v, _)) = sh.d1(q) else { continue };
                q.x += (p - x).dot(v) / v.norm2();
                if !(0.0..=1.0).contains(&q.x) {
                    continue;
                }
                if let Some(next) = self.node(sys, [q, q])
                    && next.p.dist(p) <= FIT
                    && let Some(old) = self.contacts(sys, &z)
                    && let Some(new) = self.contacts(sys, &next)
                    && self.at_once(p, &old[0], &new[0])
                {
                    nodes[k] = next;
                }
            }
        }
        // A shared vertex can be more accurate than the last step of a
        // nearly tangent crossing. Keep the vertex fixed and recover its
        // coordinates on both sheets before interpolating the edge.
        if matches!(sys, Sys::Cross(..)) {
            for (k, p) in [0, nodes.len() - 1].into_iter().zip(ends) {
                let z = nodes[k];
                if let Some(next) = self.at_vertex(sys, z, p)? {
                    nodes[k] = next;
                }
            }
        }
        // A step can land exactly on the solved endpoint. There is
        // only one interpolation condition there. Retain coincident
        // positions with different contact parameters or seam lifts.
        nodes.dedup_by(|a, b| a.p == b.p && a.q == b.q);
        if nodes.len() < 2 {
            return Err(unsupported("a curve with no distinct contact samples"));
        }
        let exact = |nodes: &[Node]| {
            self.great_arc(sys, nodes, ends)
                .or_else(|| self.vertex_arc(sys, nodes, ends))
                .or_else(|| self.slide_line(sys, nodes, ends))
        };
        if let Some((curve, mut values, span)) = exact(&nodes) {
            // Supply the face drawings with at least their usual
            // number of points, without interpolating a spatial spline.
            while nodes.len() <= LEAST {
                let mut more = vec![nodes[0]];
                for (pair, interval) in nodes.windows(2).zip(values.windows(2)) {
                    let q = pair[0].q[0].lerp(pair[1].q[0], 0.5);
                    // A step can stop one representable instant short
                    // of the end. Its rounded midpoint may repeat a
                    // time or an arc length. Keep both contacts and
                    // refine the other intervals instead.
                    let speed = match (&curve, self.carve.motion, sys) {
                        (Curve::Line(_), Motion::Slide(d), _) => Some(d.norm()),
                        (
                            Curve::Circle(_),
                            Motion::Turn { from, to, .. },
                            Sys::On(_, Con::Par(_)),
                        ) => Some((to - from).abs()),
                        _ => None,
                    };
                    if let Some(speed) = speed {
                        let t = (q.x - nodes[0].q[0].x).abs() * speed;
                        if !(interval[0] < t && t < interval[1]) {
                            more.push(pair[1]);
                            continue;
                        }
                    }
                    more.push(
                        self.node(sys, [q, q])
                            .ok_or_else(|| unsupported("a missing point on an exact edge"))?,
                    );
                    more.push(pair[1]);
                }
                if more.len() == nodes.len() {
                    return Err(unsupported("no distinct midpoint on an exact edge"));
                }
                nodes = more;
                values = exact(&nodes)
                    .ok_or_else(|| unsupported("an exact edge lost its parameter"))?
                    .1;
            }
            *params = values;
            nodes[0].p = ends[0];
            nodes.last_mut().unwrap().p = ends[1];
            return Ok((curve, nodes, span));
        }
        let mut steps: Vec<Step> = nodes[1..].iter().map(|_| Step::default()).collect();
        let off = [ends[0] - nodes[0].p, ends[1] - nodes[nodes.len() - 1].p];
        // Each round halves a span at least, and one as short as a corner is wide is not halved: a
        // halved span makes the ones beside it stray, so that the rounds may run along the curve.
        loop {
            self.run.poll()?;
            let ts = lengths(&nodes);
            let whole = ts[ts.len() - 1];
            let share = |k: usize, t: f64| match c.eased[k] {
                Some(over) => {
                    let x = (t / over.min(whole)).min(1.0);
                    (1.0 - x) * (1.0 - x) * (1.0 + 2.0 * x)
                }
                None => 1.0 - t / whole,
            };
            let moved = |p: Point3, t: f64| p + off[0] * share(0, t) + off[1] * share(1, whole - t);
            let mut at: Vec<Point3> = nodes.iter().zip(&ts).map(|(x, &t)| moved(x.p, t)).collect();
            (at[0], at[nodes.len() - 1]) = (ends[0], ends[1]);
            let spline = BSpline::interpolate_at(&at, &ts)?;
            let spline = Curve::BSpline(spline);
            let mut next = vec![nodes[0]];
            let mut after = Vec::with_capacity(steps.len());
            for (k, (step, w)) in steps.into_iter().zip(nodes.windows(2)).enumerate() {
                let (a, b) = (w[0], w[1]);
                let mid = step.middle(|| self.halfway(sys, &a, &b)).ok_or_else(|| {
                    unsupported(&format!(
                        "the middle of step {k} of {} of {} is not solved, {:e} long, from {:?} to {:?}",
                        nodes.len() - 1,
                        self.title(sys),
                        a.p.dist(b.p),
                        a.q,
                        b.q
                    ))
                })?;
                // At the quarters too, as the edge's place in its faces is fitted: where the
                // contacts run into one the curve's points crowd to that end of the step.
                let holds = |p: &Node| {
                    let p = moved(p.p, spline.project(p.p, ts[k], ts[k + 1]));
                    spline.eval(spline.project(p, ts[k], ts[k + 1])).dist(p) <= FIT
                };
                let quarter = |k: usize, a: &Node, b: &Node| {
                    (*step.quarters[k].get_or_init(|| self.halfway(sys, a, b)))
                        .is_some_and(|p| holds(&p))
                };
                if holds(&mid) && quarter(0, &a, &mid) && quarter(1, &mid, &b) {
                    after.push(step);
                } else {
                    if a.p.dist(b.p) <= SAME {
                        return Err(Error::Numerical(format!(
                            "the fit of {} did not reach its tolerance at {:?}",
                            self.title(sys),
                            a.p
                        )));
                    }
                    next.push(mid);
                    after.extend(step.halves());
                }
                next.push(b);
            }
            steps = after;
            if next.len() == nodes.len() {
                // Exact points enough that a face's drawing of the edge guesses none between
                // them: near a swallowtail a guess comes down on another of the sheet's folds.
                *params = ts;
                while nodes.len() <= LEAST {
                    let mut times = vec![params[0]];
                    let mut more = vec![nodes[0]];
                    let mut after = Vec::with_capacity(2 * steps.len());
                    for (j, (w, step)) in nodes.windows(2).zip(steps).enumerate() {
                        match step.middle(|| self.halfway(sys, &w[0], &w[1])) {
                            Some(mid) => {
                                let t = spline.project(mid.p, params[j], params[j + 1]);
                                times.push(t);
                                more.push(mid);
                                after.extend(step.halves());
                            }
                            None => after.push(step),
                        }
                        times.push(params[j + 1]);
                        more.push(w[1]);
                    }
                    steps = after;
                    if more.len() == nodes.len() {
                        break;
                    }
                    *params = times;
                    nodes = more;
                }
                nodes[0].p = ends[0];
                nodes.last_mut().unwrap().p = ends[1];
                return Ok((spline, nodes, whole));
            }
            nodes = next;
        }
    }

    // For a steady twist the normal rate along a torus meridian
    // is a cos(v) + b sin(v). Its sine coefficient is the axial
    // speed of the centre plus the axial speed due to rotation at
    // the major circle. If the former dominates everywhere, neither
    // angular root can meet the other anywhere in a full turn.
    fn regular_meridians(sh: &ExactSheet) -> bool {
        // An oval sheet is admitted only for a steady twist with
        // one simple latitude root at every longitude. Uniqueness
        // makes that root periodic, including across a lifted trim.
        if matches!(
            sh.map,
            SheetMap::Graze {
                form: ClosedForm::Oval,
                still: None,
                over: None,
                ..
            }
        ) {
            return true;
        }
        let SheetMap::Graze {
            surface: Surface::Torus(t),
            form: ClosedForm::Harmonic { .. },
            still: None,
            over: None,
            ..
        } = &sh.map
        else {
            return false;
        };
        let Some(tw) = sh.motion.steady() else {
            return false;
        };
        let z = t.frame.z;
        let v = tw.at(t.frame.origin);
        v.dot(z).abs()
            > t.major * tw.omega.cross(z).norm()
                + tol::ANGULAR * (v.norm() + t.major * tw.omega.norm())
    }

    /// The surface fitted to sheet `s` over its parameters from `lo` to `hi`, through its drops in
    /// rank `drops`: a spline edge's keeps the edge's own knots, where the spline's higher
    /// derivatives jump. Its places are read on the threads of `hands` free at each round.
    fn fitted(laid: &Laid, size: f64, drops: &[Vec2], hands: &threads::Budget) -> Result<Surface> {
        let (sh, lean) = (laid.sh, laid.lean);
        let border = FitBorder::new(
            laid.r
                .lines
                .iter()
                .flat_map(|l| ring_sides(l))
                .map(|(a, b)| (lean.to(a), lean.to(b)))
                .collect(),
        );
        let (lo, hi) = laid.leant();
        let drops = &drops.iter().map(|&q| lean.to(q)).collect::<Vec<_>>()[..];
        if let SheetMap::Edge { curve } = &sh.map
            && lean.is_none()
        {
            let pose = |tau: f64| sh.motion.rate(tau).0;
            let made = match (curve.spline(), curve) {
                (Some(c), _) => moving::fit::carried(c, &pose, lo, hi, drops, drops)?,
                (None, Curve::Nurbs(c)) => {
                    moving::fit::carried_rational(c, &pose, lo, hi, drops, drops)?
                }
                _ => None,
            };
            if let Some(surface) = made {
                return Ok(surface);
            }
        }
        // A solved curve's sheet is only its face's as far as the face goes: past it the fit runs
        // through whatever is there, unchecked. The border itself is checked where the curves
        // along it are drawn on the surface.
        // Off the region the sheet may run off, or end: only what comes near it is held to the map.
        let care = |q: Vec2, h: Vec2| border.enters(q, h);
        // An envelope's normal is its face's, so its rank drops where one factor is nothing: along
        // a curve, its fold, which the fit's own is held to at the corners. A moving edge's drops at
        // places alone, which the fit's are held to.
        let (own, folds) = match sh.map {
            SheetMap::Graze { .. } => (&[][..], drops),
            _ => (drops, &[][..]),
        };
        // The map takes most of the time, so many places are read on many threads: those of the
        // operation's that no other face's fit is on.
        let many =
            |qs: &[Vec2]| threads::map_within(hands, qs.len(), |i| laid.point(lean.from(qs[i])));
        let map = |q: Vec2| laid.point(lean.from(q));
        let jumps = sh.jumps();
        let slides = |q: Vec2| sh.slides(lean.from(q), jumps?);
        if let SheetMap::Graze {
            surface: Surface::Sphere(ball),
            form: ClosedForm::Great { .. },
            ..
        } = &sh.map
            && drops.is_empty()
            && laid.whole
        {
            let error = (hi.y - lo.y - std::f64::consts::TAU).abs();
            if error <= tol::ANGULAR && error * ball.radius <= FIT {
                // The shear adds a function of time alone to the
                // angle. At fixed time its angular derivative is one.
                let tangent = |x| sh.d1(lean.from(Vec2::new(x, lo.y))).map(|(_, _, d)| d);
                return moving::fit::with_seam(
                    &map,
                    &many,
                    lo,
                    hi,
                    size,
                    &care,
                    drops,
                    own,
                    folds,
                    &slides,
                    Some(&tangent),
                );
            }
        }
        moving::fit::surface_by(&map, &many, lo, hi, size, &care, drops, own, folds, &slides)
    }

    // For grazing strips we also use radial support to identify
    // contacts on the common border. Certify equal source radii and
    // equal distances of the axes, independently of the fitted frame.
    fn compatible_strips(
        a: &ExactSheet,
        b: &ExactSheet,
        frame: &Frame,
        p: Point3,
        q: Point3,
    ) -> bool {
        use crate::mesh::zero_products;
        let cylinder = |s: &ExactSheet| match &s.map {
            SheetMap::Graze {
                surface: Surface::Cylinder(c),
                ..
            } => Some((c.frame.origin, c.radius)),
            _ => None,
        };
        let ((u, r), (v, s)) = match (cylinder(a), cylinder(b)) {
            (None, None) => return true,
            (Some(x), Some(y)) => (x, y),
            _ => return false,
        };
        let o = frame.origin;
        let (x, y, k) = (u - o, v - o, frame.z);
        let exact = |u: Point3, d: Vec3| {
            [(u.x, o.x, d.x), (u.y, o.y, d.y), (u.z, o.z, d.z)]
                .into_iter()
                .all(|(a, b, c)| zero_products(&[(a, 1.), (-b, 1.), (-c, 1.)]))
        };
        r == s
            && exact(u, x)
            && exact(v, y)
            && (p - u).dot(x - k * x.dot(k)) > 0.
            && (q - v).dot(y - k * y.dot(k)) > 0.
            && zero_products(&[
                (x.x, k.x),
                (x.y, k.y),
                (x.z, k.z),
                (-y.x, k.x),
                (-y.y, k.y),
                (-y.z, k.z),
            ])
            && zero_products(&[
                (x.x, x.x),
                (x.y, x.y),
                (x.z, x.z),
                (-y.x, y.x),
                (-y.y, y.y),
                (-y.z, y.z),
            ])
    }

    /// Compare radii and phase differences in the body frame. Applying
    /// the same initial rotation to both can round equal radii apart.
    fn axial(sh: &ExactSheet) -> Option<(Cylinder, f64, crate::geom::Line)> {
        let (origin, axis, angle) = match sh.motion {
            Motion::Turn {
                origin,
                axis,
                from,
                to,
            } => (origin, axis, to - from),
            Motion::Screw { screw, from, to } => {
                (screw.origin, screw.axis, screw.sign * (to - from))
            }
            _ => return None,
        };
        let axis = axis.unit()?;
        let line = match &sh.map {
            SheetMap::Edge {
                curve: Curve::Line(line),
            } => line.clone(),
            SheetMap::Graze {
                surface: Surface::Cylinder(c),
                form: ClosedForm::Across { .. },
                still: None,
                over: None,
                ..
            } if c.frame.z.cross(axis) == Vec3::ZERO && angle.abs() < 2. * PI => {
                crate::geom::Line {
                    origin: sh.generator(Vec2::ZERO)?.1,
                    dir: c.frame.z,
                }
            }
            _ => return None,
        };
        if line.dir.cross(axis) != Vec3::ZERO {
            return None;
        }
        let d = line.origin - origin;
        let radius = d.cross(axis).norm();
        if radius <= tol::LINEAR {
            return None;
        }
        let frame = Frame::new(origin, axis, d).ok()?;
        Some((Cylinder { frame, radius }, angle, line))
    }

    /// The surface of the face on region `r` of the sheet `sh`, called `title`, and how its parameters lean from the
    /// sheet's: `own` as the region needs, or squared to its border. With `over` it is fitted over those
    /// of its parameters too, which lean as said there. It is fitted on the threads of `hands`.
    fn surface(
        (sh, title, partial_zone): (&ExactSheet, &str, bool),
        r: &Region,
        halves: &[Half],
        size: f64,
        [own, squared]: [Lean; 2],
        over: Option<(Extent, Lean)>,
        hands: &threads::Budget,
    ) -> Result<(Surface, Chart)> {
        if let SheetMap::Cap { surface, tau, .. } = &sh.map {
            return Ok((
                surface.transformed(&sh.motion.rate(*tau).0),
                Chart::Fit(squared),
            ));
        }
        if let SheetMap::Graze {
            form: ClosedForm::Meridian { half },
            surface: Surface::Torus(t),
            ..
        } = &sh.map
            && let Some(tw) = sh.motion.steady()
            && tw.omega.norm() > 0.
            && matches!(sh.motion, crate::sweep::Motion::Turn { .. })
        {
            let k = tw.omega.unit().unwrap();
            let v = tw.at(t.frame.origin);
            let arm = v.cross(k) * (1. / tw.omega.norm());
            if arm.cross(t.frame.z) == Vec3::ZERO && arm.dot(t.frame.z) > t.minor {
                let z = k * if *half { -1. } else { 1. };
                let pose = sh.motion.rate(0.).0;
                let origin = t.frame.origin - arm + z * t.major;
                let frame = Frame::new(pose.point(origin), pose.vector(z), pose.vector(arm))?;
                return Ok((
                    Surface::Torus(crate::geom::Torus {
                        frame,
                        major: arm.norm(),
                        minor: t.minor,
                    }),
                    Chart::Generator {
                        origin: Vec2::new(0., PI / 2.),
                        time: Vec2::new(tw.omega.dot(z), 0.),
                        across: Vec2::new(0., -1.),
                    },
                ));
            }
        }
        if let SheetMap::Edge {
            curve: Curve::Circle(c),
        } = &sh.map
            && let Motion::Turn {
                origin,
                axis,
                from,
                to,
            } = sh.motion
            && ((to - from).abs() == std::f64::consts::TAU || partial_zone)
            && let Some(k) = axis.unit()
        {
            let arm = c.frame.origin - origin;
            let radial = arm - k * k.dot(arm);
            // The intersection of the rim and turn axes is at
            // constant distance from the entire rim. Keep longitude
            // single-valued relative to the rotating centre.
            let n = c.frame.z;
            let d = k.cross(n);
            let in_plane =
                |v: Vec3| crate::mesh::zero_products(&[(d.x, v.x), (d.y, v.y), (d.z, v.z)]);
            if radial.dot(n) != 0.
                && [arm, k, n].into_iter().all(in_plane)
                && radial.norm() > c.radius * k.dot(n).abs()
            {
                let distance = radial.norm();
                let axial = radial.norm2() / radial.dot(n);
                let hub = c.frame.origin - n * axial;
                let frame = Frame::new(hub, k, sh.motion.rate(0.).0.vector(radial))?;
                let tangent = k.cross(radial) / distance;
                let project = |a: Vec3| {
                    Vec3::new(a.dot(radial / distance), a.dot(tangent), a.dot(k)) * c.radius
                };
                return Ok((
                    Surface::Sphere(crate::geom::Sphere {
                        frame,
                        radius: axial.hypot(c.radius),
                    }),
                    Chart::Zone {
                        travel: to - from,
                        center: Vec3::new(distance, 0., axial * n.dot(k)),
                        x: project(c.frame.x),
                        y: project(c.frame.y),
                    },
                ));
            }
        }
        // For perpendicular axes k and a, the normal rate per radian
        // factors as (a·(center-origin)+v) n·(k × a). Away from the
        // zero section the two grazing normals are k and -k.
        if let SheetMap::Graze {
            surface: Surface::Cylinder(c),
            form: ClosedForm::Across { .. } | ClosedForm::Ruling { .. },
            still: None,
            ..
        } = &sh.map
            && let Motion::Turn {
                origin,
                axis,
                from,
                to,
            } = sh.motion
            && from != to
            && let Some(k) = axis.unit()
            && c.frame.z.dot(k) == 0.
        {
            let axial = (c.frame.origin - origin).dot(c.frame.z);
            if axial + sh.lo.y > tol::LINEAR || axial + sh.hi.y < -tol::LINEAR {
                let q = sh.lo.lerp(sh.hi, 0.5);
                let (p, u, v) = sh
                    .d1(q)
                    .ok_or_else(|| unsupported("undefined transverse ruling"))?;
                let n = if u.cross(v).dot(k) > 0. { k } else { -k };
                let frame = Frame::new(p, n, v)?;
                return Ok((
                    Surface::Plane(crate::geom::Plane { frame }),
                    Chart::Fit(squared),
                ));
            }
        }
        if let Some(made) = Chart::sliding_circle(sh) {
            return Ok(made);
        }
        if let Some(made) = Chart::meridian(sh) {
            return Ok(made);
        }
        if let Some(made) = Chart::great_turn(sh) {
            return Ok(made);
        }
        // A line normal to the turn axis stays at one height.
        // At its nearest point to the axis the two derivatives of
        // the revolution are parallel. When that point ends the
        // generator, use the plane's regular chart all the way to
        // the limiting circle. On either side the radius is monotone.
        if let SheetMap::Edge {
            curve: Curve::Line(l),
        } = &sh.map
            && let Motion::Turn { origin, axis, .. } = sh.motion
            && let Some(k) = axis.unit()
            && crate::mesh::zero_products(&[(l.dir.x, k.x), (l.dir.y, k.y), (l.dir.z, k.z)])
        {
            let foot = (origin - l.origin).dot(l.dir) / l.dir.norm2();
            if (foot - sh.lo.y).abs().min((foot - sh.hi.y).abs()) * l.dir.norm() <= FIT
                && let Some((p, u, v)) = sh.d1(sh.lo.lerp(sh.hi, 0.5))
                && u.cross(v).dot(k) != 0.
            {
                let n = if u.cross(v).dot(k) > 0. { k } else { -k };
                let frame = Frame::new(p, n, v)?;
                return Ok((
                    Surface::Plane(crate::geom::Plane { frame }),
                    Chart::Fit(squared),
                ));
            }
        }
        if let Some(made) = Chart::edge(sh) {
            return Ok(made);
        }
        let pts = (r.rings.iter().flatten()).flat_map(|&h| &halves[h].pts);
        let seed = r.lines.first().and_then(|line| line.first());
        let (lo, hi) = span(pts.chain(seed));
        if let Some(made) = Chart::axial_ruling(sh, lo.y, hi.y) {
            return Ok(made);
        }
        if let Some(made) = Chart::screw_line(sh, lo, hi) {
            return Ok(made);
        }
        if let Some(made) = Chart::inclined_plane(sh, lo.y, hi.y) {
            return Ok(made);
        }
        // Where the sheet drops in rank at a corner, a pinch, the fit holds the corner and drops
        // there too. The fit is held to the sheet either way: one named here only makes it finer
        // beside the corner.
        let drops: Vec<Vec2> = r
            .rings
            .iter()
            .flatten()
            .map(|&h| halves[h].pts[0])
            .filter(|&q| {
                sh.d1(q).is_some_and(|(_, u, v)| {
                    u.cross(v).norm() <= tol::ANGULAR * u.norm() * v.norm()
                })
            })
            .collect();
        // A regular meridian sheet repeats after one longitude
        // turn. Keep the trim's lift but fit an entire period without
        // shearing it in time. A spline over the measured seam width
        // would wrap by that width instead of the generator's period.
        let period = std::f64::consts::TAU;
        if drops.is_empty()
            && over.is_none()
            && hi.y - lo.y >= period
            && Self::regular_meridians(sh)
        {
            // Use the same knots for every lift of the boundary.
            let lo = Vec2::new(lo.x, 0.);
            let end = Vec2::new(hi.x, period);
            let laid = Laid::new(sh, r, (lo, end), (Lean::default(), true), None);
            let map = |q| laid.point(q);
            let many = |qs: &[Vec2]| threads::map_within(hands, qs.len(), |i| map(qs[i]));
            let surface = moving::fit::surface_by(
                &map,
                &many,
                lo,
                end,
                size,
                &|_, _| true,
                &[],
                &[],
                &[],
                &|_| None,
            )?;
            if surface.v_period().is_none() {
                return Err(unsupported("a grazing sheet that does not close"));
            }
            return Ok((surface, Chart::Fit(Lean::default())));
        }
        // Off the face the series that go on from different places on its border differ, and where they
        // part by more than the fit is close there no fit is found. The sheet's own points there may
        // leave the face's by another fold, and are taken last.
        let tries = [(squared, false), (own, false), (squared, true), (own, true)];
        let mut made = Err(Error::Canceled);
        for (k, &by) in tries.iter().enumerate() {
            if k % 2 == 1 && squared == own || by.1 && !solved(sh) {
                continue;
            }
            if over.is_some_and(|(_, lean)| lean != by.0) {
                continue;
            }
            let laid = Laid::new(sh, r, (lo, hi), by, over.map(|x| x.0));
            made = Net::fitted(&laid, size, &drops, hands).map(|s| (s, Chart::Fit(by.0)));
            if !matches!(made, Err(Error::Numerical(_))) {
                break;
            }
        }
        made.map_err(|e| match e {
            Error::Canceled => e,
            e => unsupported(&format!(
                "{title} over its region from {lo:?} to {hi:?}: {e}"
            )),
        })
    }

    /// The surface of region `r`, made of its sheet, how it leans, and where on it the curves round the
    /// region run, ring by ring: all of them within its parameters, past which it is no surface.
    ///
    /// The surface is `made` over the box of the points the curves were followed by. A curve that turns back
    /// between two of them runs past the box there. Drawn on the surface, whose polynomials go on past its
    /// side, it tells how far: the surface is then made `again` over the box widened to where the curves
    /// were drawn, and by as much again, as they move with the surface.
    fn drawn_in(
        &self,
        r: &Region,
        halves: &[Half],
        pieces: &[PieceGeom],
        made: (Surface, Chart),
        again: impl Fn((Extent, Lean)) -> Result<(Surface, Chart)>,
    ) -> Result<(Surface, Chart, Vec<UvMap>)> {
        let (mut surface, mut lean) = made;
        let mut tries = moving::region::AGAIN;
        loop {
            self.run.poll()?;
            let own = matches!(lean, Chart::Generator { .. } | Chart::Zone { .. })
                || matches!(surface, Surface::Nurbs(_))
                || matches!(self.sheets[r.sheet].map, SheetMap::Cap { .. });
            let drawn = own && !matches!(surface, Surface::Plane(_));
            let within = extent(&surface);
            let mut maps = Vec::new();
            let mut wide = within;
            for &h in r.rings.iter().flatten() {
                let (half, pg) = (&halves[h], &pieces[halves[h].curve]);
                let mut pts: Vec<Vec2> = half.pts.iter().map(|&q| lean.to(q)).collect();
                if !half.forward {
                    pts.reverse();
                }
                let Some(curve) = &pg.curve else {
                    // A pole.
                    maps.push(UvMap::Affine {
                        origin: pts[0],
                        dir: pts[pts.len() - 1] - pts[0],
                    });
                    continue;
                };
                if !drawn {
                    maps.push(UvMap::Projected);
                    continue;
                }
                let inside = within
                    .and_then(|x| fit_spline_within(&surface, curve, pg.range, &pts, ASIDE, x));
                if let Some(sp) = inside {
                    maps.push(UvMap::Spline(Rc::new(sp)));
                    continue;
                }
                let Some(sp) = fit_spline_beside(&surface, curve, pg.range, &pts, ASIDE) else {
                    return Err(unsupported(&format!(
                        "the curve {} is not drawn on {} within the tolerance",
                        self.title(self.curves[half.curve].sys),
                        self.sheet_title(r.sheet)
                    )));
                };
                if let Some(x) = &mut wide {
                    moving::region::widen(x, &sp);
                }
                maps.push(UvMap::Spline(Rc::new(sp)));
            }
            let (Some(from), Some(to)) = (within, wide) else {
                return Ok((surface, lean, maps));
            };
            if from == to {
                return Ok((surface, lean, maps));
            }

            if tries == 0 {
                return Err(unsupported(&format!(
                    "{} has a curve its surface is not fitted to hold",
                    self.sheet_title(r.sheet)
                )));
            }
            tries -= 1;
            let Chart::Fit(by) = lean else {
                return Err(unsupported("a bounded generator surface"));
            };
            (surface, lean) = again((moving::region::past(from, to), by))?;
        }
    }

    /// Faces on the regions, edges on the curves, sewn.
    fn solid(
        &self,
        halves: &[Half],
        regions: &[Region],
        pieces: &[PieceGeom],
        size: f64,
        name: &str,
    ) -> Result<(Vec<OutFace>, Vec<Point3>)> {
        let pool: Vec<Point3> = self.corners.iter().map(|v| v.p).collect();
        let mut out = Vec::new();
        let leans: Vec<[Lean; 2]> = (regions.iter())
            .map(|r| {
                let wound = || self.winds(r.sheet);
                let own = self.lean(r.sheet, &r.lines[0]).ok_or_else(wound)?;
                Ok([own, self.squared(r.sheet, &r.lines[0]).ok_or_else(wound)?])
            })
            .collect::<Result<_>>()?;
        let titles: Vec<String> = (0..self.sheets.len())
            .map(|s| self.sheet_title(s))
            .collect();
        let (sheets, run) = (&self.sheets, self.run);
        let zones: Vec<_> = (0..sheets.len())
            .map(|s| self.partial_zone(s).is_some())
            .collect();
        // The machine's threads, shared by the faces' fits and the places each reads, for this
        // solid alone: a fit takes those free at each of its rounds, so the fits started together
        // do not ask for them over again, and one left to run alone takes those the others are done
        // with.
        let hands = threads::Budget::new();
        // Each face's surface by itself, on whichever thread is free.
        let made = threads::map_within(&hands, regions.len(), |k| {
            run.poll()?;
            let r = &regions[k];
            Net::surface(
                (&sheets[r.sheet], &titles[r.sheet], zones[r.sheet]),
                r,
                halves,
                size,
                leans[k],
                None,
                &hands,
            )
        });
        for (k, (r, made)) in regions.iter().zip(made).enumerate() {
            // Each face carries its region's number as its name until it is assembled, which may
            // reorder and merge the faces.
            let names: BTreeSet<FaceName> = [FaceName::new(name, k.to_string())].into();
            let sh = &self.sheets[r.sheet];
            let (surface, lean, drawn) = self.drawn_in(r, halves, pieces, made?, |over| {
                let named = (&sheets[r.sheet], &titles[r.sheet][..], zones[r.sheet]);
                Net::surface(named, r, halves, size, leans[k], Some(over), &hands)
            })?;
            let mut drawn = drawn.into_iter();
            let fitted = matches!(surface, Surface::Nurbs(_));
            // Whether the sheet's own normal points out: read where it is steadiest.
            let (_, at, up) = r
                .rings
                .iter()
                .flatten()
                .flat_map(|&h| &halves[h].pts)
                .filter_map(|&q| {
                    let (_, u, v) = sh.d1(q)?;
                    let d = u.cross(v).dot(self.outward(r.sheet, q)?);
                    Some((d.abs(), q, d > 0.0))
                })
                .max_by(|a, b| a.0.total_cmp(&b.0))
                .ok_or_else(|| unsupported("a region with no normal"))?;
            // A fitted sheet's parameters are the sheet's own, and so are a cap's, which is the
            // face's surface moved. A plane reads its own pcurves exactly from its edges.
            let own = matches!(lean, Chart::Generator { .. } | Chart::Zone { .. })
                || fitted
                || matches!(sh.map, SheetMap::Cap { .. });
            let uv_of = |q: Vec2| -> Vec2 {
                if own {
                    lean.to(q)
                } else {
                    surface.project(sh.point(q).unwrap_or(Point3::ZERO))
                }
            };
            let mut loops = Vec::new();
            for ring in &r.rings {
                let mut trims = Vec::new();
                for &h in ring {
                    let half = &halves[h];
                    let pg = &pieces[half.curve];
                    let [v0, v1] = self.ends(half);
                    let map = drawn.next().expect("one for each side of the region");
                    // A stationary point spans a time interval in
                    // the tracing chart. A plane has a unique UV at
                    // that vertex: the adjacent trims meet directly.
                    if pg.curve.is_none() && v0 == v1 && matches!(surface, Surface::Plane(_)) {
                        continue;
                    }

                    let (t0, t1) = if half.forward {
                        pg.range
                    } else {
                        (pg.range.1, pg.range.0)
                    };
                    trims.push(Trim {
                        piece: half.curve,
                        forward: half.forward,
                        curve: pg.curve.clone(),
                        pole: pool[v0],
                        t0,
                        t1,
                        map,
                        uv0: uv_of(half.pts[0]),
                        uv1: uv_of(*half.pts.last().unwrap()),
                        v0,
                        v1,
                    });
                }
                if !up {
                    trims.reverse();
                    for t in &mut trims {
                        *t = t.reversed();
                    }
                }
                loops.push(trims);
            }
            let uv = uv_of(at);
            let outward = self.outward(r.sheet, at).unwrap();
            out.push(OutFace {
                reversed: surface.normal(uv.x, uv.y).dot(outward) < 0.0,
                surface,
                names,
                loops,
                memo: None,
                side: None,
            });
        }
        Ok((out, pool))
    }
}

/// The volume `body` sweeps as `motion` carries it, its topology told by a carve in cells no larger
/// than `sizes.0`, parted further down to `sizes.1` only where their labels differ or are missing
/// ([`Carve::refine`]), and its geometry by the exact sheets; `rep` is told what was found.
///
/// Nothing smaller than the cells is promised: a pocket, a hole's opening or a sliver that fits
/// in cells without a wall point or a center of its own may be missing. Everywhere else the solid
/// is held against the carve ([`super::witness`]), and one that disagrees with it is refused,
/// naming the place, as is all that is out of the method's reach ([`Error::Unsupported`]).
#[cfg(test)]
pub(crate) fn sweep_between(
    body: &Brep,
    motion: &Motion,
    sizes: (f64, f64),
    name: &str,
    rep: &mut Report,
) -> Result<Brep> {
    moved(&Run::NONE, body, motion, &mut |stock| {
        let cut = stock.cut(sizes, rep)?.ok_or_else(too_many)?;
        let plan = stock.plan(&cut, &[], rep).map_err(Refusal::error)?;
        stock.build(plan, &cut, name, rep).map_err(Refusal::error)
    })
}

/// What `make` makes of `body` made ready to be built as `motion` carries it.
pub(super) fn moved<T>(
    run: &Run,
    body: &Brep,
    motion: &Motion,
    make: &mut dyn FnMut(&Stock) -> Result<T>,
) -> Result<T> {
    let parted = turn::parted(body)?;
    let turned = moving::ball_turned(parted.as_ref().unwrap_or(body), motion);
    let body = turned.as_ref().or(parted.as_ref()).unwrap_or(body);
    let carve = Carve::new(body, motion)
        .ok_or_else(|| unsupported("a body whose depth is not read or a motion without bounds"))?;
    run.poll()?;
    let sheets = moving::all_sheets(body, motion)?
        .ok_or_else(|| unsupported("a face held in its own surface for an instant, of a kind or at a time that is not read"))?;
    run.poll()?;
    make(&Stock {
        run,
        carve: &carve,
        body,
        sheets,
        tracks: Vec::new(),
    })
}

impl Stock<'_> {
    /// The same with more of its sheets parted ([`moving::parted_sheets`]), where any are.
    pub(super) fn parted(&self) -> Result<Option<Self>> {
        let sheets = moving::parted_sheets(self.body, self.carve.motion)?;
        Ok(sheets.map(|sheets| Stock {
            sheets,
            ..self.clone()
        }))
    }
}

/// Why no solid came of a carve.
pub(super) enum Refusal {
    /// Its curves and faces do not account for all its cells say: smaller cells may.
    Cells(Error),
    /// The solid built of them disagrees with some of its cells: smaller cells everywhere may tell
    /// what it lacks.
    Solid(Error),
    /// Something else, which the cells' size may or may not have to do with.
    Shape(Error),
}

impl Refusal {
    pub(super) fn error(self) -> Error {
        let (Refusal::Cells(e) | Refusal::Solid(e) | Refusal::Shape(e)) = self;
        e
    }
}

impl From<Error> for Refusal {
    fn from(e: Error) -> Refusal {
        Refusal::Shape(e)
    }
}

/// A body moving, its carve and its exact sheets.
#[derive(Clone)]
pub(super) struct Stock<'a> {
    pub run: &'a Run,
    pub carve: &'a Carve<'a>,
    pub body: &'a Brep,
    pub sheets: Vec<ExactSheet>,
    /// What is read of the edges narrower than the cells are sized for.
    pub tracks: Vec<Track>,
}

/// A carve's cells and their labels.
pub(super) struct Cut {
    out: Outcome,
    labels: Vec<Label>,
}

impl Cut {
    /// How many wall cells it is parted into.
    pub(super) fn cells(&self) -> usize {
        self.out.fine.len()
    }
}

/// How far a surface's second parameter leans on its first, `(x, y + l·x)` for the sheet's own `(x, y)`.
///
/// Over a box wider than a period a surface covers points twice, once off its face, and the parameters
/// of a point are not told from it. A region that runs round as it goes along, a slanted band, may
/// be less than a turn wide all the same, across the band.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub(super) struct Lean(f64);

impl Lean {
    /// The lean of the region whose outer ring is `line` on a sheet that comes round in `y` after `period`:
    /// none where that lies within one period, else what brings it within the least width. `None`
    /// where that is more than a period.
    ///
    /// The width is the most of `y + l·x` less its least, convex in `l` and straight between those at
    /// which two corners of the points' convex hull are level: so it is least where a side of the hull is.
    pub(super) fn of(line: &[Vec2], period: f64) -> Option<Lean> {
        let most = period * (1.0 + tol::ANGULAR);
        if Lean(0.0).wide(line) <= most {
            return Some(Lean(0.0));
        }
        // The hull's two chains (Andrew, "Another efficient algorithm for convex hulls in two
        // dimensions", Information Processing Letters 9, 1979).
        let mut pts = line.to_vec();
        pts.sort_by(|a, b| (a.x.total_cmp(&b.x)).then_with(|| a.y.total_cmp(&b.y)));
        let chain = |side: f64| {
            let mut out: Vec<Vec2> = Vec::new();
            for &q in &pts {
                while let [.., a, b] = out[..]
                    && side * (b - a).cross(q - b) <= 0.0
                {
                    out.pop();
                }
                out.push(q);
            }
            out
        };
        let chains = [chain(1.0), chain(-1.0)];
        let hull = chains.concat();
        (chains.iter())
            .flat_map(|c| c.windows(2))
            .filter(|w| w[1].x > w[0].x)
            .map(|w| Lean((w[0].y - w[1].y) / (w[1].x - w[0].x)))
            .map(|lean| (lean.wide(&hull), lean))
            .min_by(|a, b| a.0.total_cmp(&b.0))
            .filter(|&(w, _)| w <= most)
            .map(|(_, lean)| lean)
    }

    /// How wide `pts` are over the second parameter, leaning so.
    fn wide(self, pts: &[Vec2]) -> f64 {
        let ys = || pts.iter().map(|&q| self.to(q).y);
        ys().fold(f64::NEG_INFINITY, f64::max) - ys().fold(f64::INFINITY, f64::min)
    }

    /// This lean where `line`, leaning so, is narrower than it is by `other`, and that else.
    pub(super) fn or(self, other: Lean, line: &[Vec2]) -> Lean {
        if self.wide(line) < other.wide(line) {
            self
        } else {
            other
        }
    }

    fn is_none(self) -> bool {
        self.0 == 0.0
    }

    /// The surface's parameters for the sheet's own `q`.
    pub(super) fn to(self, q: Vec2) -> Vec2 {
        Vec2::new(q.x, q.y + self.0 * q.x)
    }

    /// The sheet's own for the surface's `q`.
    fn from(self, q: Vec2) -> Vec2 {
        Vec2::new(q.x, q.y - self.0 * q.x)
    }
}

/// Where a wall point stands ([`Net::stands`]).
#[derive(Clone, Copy, PartialEq, Eq)]
enum Stands {
    /// The body holds it, so it is on no wall.
    Held,
    /// On a curve that was followed.
    OnCurve,
    /// On the wall and off every curve.
    Clear,
}

/// A region's sheet, laid out over the box of the region's parameters for a surface to be fitted to
/// it, and past the sheet's own end where that runs into the box off the region.
struct Laid<'a> {
    sh: &'a ExactSheet,
    r: &'a Region,
    lo: Vec2,
    hi: Vec2,
    /// How the parameters of the surface lean from the sheet's own, which `lo` and `hi` are of.
    lean: Lean,
    /// The parameters of the surface it is laid out over besides the region's.
    over: Option<Extent>,
    /// [`Laid::is_whole`].
    whole: bool,
    /// Whether the sheet's own points are taken past its face as far as it has any, and not as far as
    /// the face alone.
    onward: bool,
    left: Mutex<Leaves>,
}

impl<'a> Laid<'a> {
    fn new(
        sh: &'a ExactSheet,
        r: &'a Region,
        (lo, hi): (Vec2, Vec2),
        (lean, onward): (Lean, bool),
        over: Option<Extent>,
    ) -> Laid<'a> {
        let mut laid = Laid {
            sh,
            r,
            lo,
            hi,
            lean,
            over,
            whole: false,
            onward,
            left: Mutex::default(),
        };
        laid.whole = laid.is_whole();
        laid
    }

    /// The box of the region's points in the surface's parameters, and of [`Laid::over`].
    fn leant(&self) -> Extent {
        let ys = || (self.r.lines.iter().flatten()).map(|&q| self.lean.to(q).y);
        let (lo, hi) = if self.lean.is_none() {
            (self.lo, self.hi)
        } else {
            (
                Vec2::new(self.lo.x, ys().fold(f64::INFINITY, f64::min)),
                Vec2::new(self.hi.x, ys().fold(f64::NEG_INFINITY, f64::max)),
            )
        };
        self.over
            .map_or((lo, hi), |(least, most)| (lo.min(least), hi.max(most)))
    }

    /// The places the sheet is known to leave its face at.
    fn known(&self) -> MutexGuard<'_, Leaves> {
        self.left.lock().unwrap_or_else(PoisonError::into_inner)
    }

    /// Whether the surface runs through the sheet's own point at `q`.
    fn holds(&self, q: Vec2) -> bool {
        if let Some((b, Surface::Cylinder(_) | Surface::Cone(_))) = self.sh.solved()
            && b.steep
            && b.along < 2
        {
            return self.sh.solved_jet(q).is_some_and(|at| {
                b.steep_here(&at) && (self.onward || b.reaches(at.map(|j| j.value())))
            });
        }
        on_own_face(self.sh, q) || self.onward && self.sh.point(q).is_some()
    }

    fn point(&self, q: Vec2) -> Point3 {
        let own = (self.whole || self.holds(q)).then(|| self.sh.fit_point(q));
        (own.flatten())
            .or_else(|| self.in_room(q))
            .or_else(|| self.beyond(q))
            .unwrap_or_else(|| self.beside_ring(q))
    }

    /// Whether the sheet has a point all over the box the surface is fitted over, by those of an even
    /// grid: where it has not, it folds or ends in the box, off the region, and a surface fitted to it
    /// there goes on as [`Laid::beyond`] says.
    fn is_whole(&self) -> bool {
        let (lo, hi) = self.leant();
        let at = |i: usize, j: usize| {
            let share = |k: usize| k as f64 / LEAST as f64;
            self.lean.from(Vec2::new(
                lo.x + (hi.x - lo.x) * share(i),
                lo.y + (hi.y - lo.y) * share(j),
            ))
        };
        if let Some((b, Surface::Cylinder(_) | Surface::Cone(_))) = self.sh.solved()
            && b.steep
            && b.along < 2
        {
            return false;
        }
        // Past the side of a room the sheet has points, but no surface runs through them.
        rooms_in(self.sh, self.lo, self.hi).is_empty()
            && (0..=LEAST).all(|i| (0..=LEAST).all(|j| self.sh.point(at(i, j)).is_some()))
    }

    /// Where a fitted surface runs at `q` in a pole's room, which the sheet lies about: as
    /// [`Laid::beyond`], but by the series from abreast of `q` on each of the room's four sides, all of
    /// which the sheet has points on, whichever the region comes to.
    fn in_room(&self, q: Vec2) -> Option<Point3> {
        let own = q;
        let q = self.sh.spot(q);
        let (_, room) = over(self.sh)?.without().find(|(_, r)| r.holds(q))?;
        let long = room.hi - room.lo;
        let up = room.beside(q.y);
        let mut near = Vec::new();
        for (by, _, at) in room.sides() {
            let at = if by == 0 {
                Vec2::new(at, q.y)
            } else {
                Vec2::new(q.x, at - up)
            };
            let d = q - at;
            let from = self.sh.at_spot(at, own);
            near.push((from, own - from, (d.x / long.x).hypot(d.y / long.y)));
        }
        self.blend(near.into_iter().map(|(at, d, far)| {
            let at = self.lean.to(at);
            (at, self.lean.to(at + d) - self.lean.to(at), far)
        }))
    }

    /// Where a fitted surface runs at `q`, off the face the sheet is of, so that it runs on
    /// smoothly from the sheet: by the sheet's own Taylor series to the third order from where the
    /// lines of the surface's two parameters through `q` leave the face, either way along each
    /// ([`Laid::left`]). One line alone may run all but along the region's border, or lose it beside
    /// a corner and find another far off. A series is out by the fourth power of how far it is from:
    /// each counts by one power more of how near, so that one from far off moves the point by less
    /// than the nearest is out, and by less and less toward the border.
    fn beyond(&self, q: Vec2) -> Option<Point3> {
        let (lo, hi) = self.leant();
        let wide = hi - lo;
        // Leant back and forth a line along the box's own side comes out past it by rounding.
        let q = self.lean.to(q);
        let q = Vec2::new(q.x, q.y.clamp(lo.y, hi.y));
        let ways = [(true, false), (true, true), (false, false), (false, true)];
        self.blend(ways.into_iter().filter_map(|(along_x, forward)| {
            let at = self.left(q, along_x, forward)?;
            let d = q - at;
            Some((at, d, (d.x / wide.x).hypot(d.y / wide.y)))
        }))
    }

    /// The mean of the series from each of some places to one ([`Laid::series`]), each told with the way
    /// from it and how far that is, by one power more of how near than each is out by.
    fn blend(&self, from: impl Iterator<Item = (Vec2, Vec2, f64)>) -> Option<Point3> {
        let (mut sum, mut all) = (Vec3::ZERO, 0.0);
        for (at, d, far) in from {
            let Some(p) = self.series(at, d) else {
                continue;
            };
            if far == 0.0 {
                return Some(p);
            }
            let share = far.powi(-5);
            sum += p * share;
            all += share;
        }
        (all > 0.0).then(|| sum * (1.0 / all))
    }

    /// The last place that is the face's on the way to `q` along a line of one of the surface's
    /// parameters, both in those, from the region's border there the nearest on the one side.
    fn left(&self, q: Vec2, along_x: bool, forward: bool) -> Option<Vec2> {
        // The line's own parameter, and the other, which it keeps.
        let split = |p: Vec2| if along_x { (p.x, p.y) } else { (p.y, p.x) };
        let (end, keeps) = split(q);
        let place = |t: f64| {
            if along_x {
                Vec2::new(t, keeps)
            } else {
                Vec2::new(keeps, t)
            }
        };
        // A chord on the line but for rounding, as one along the box's side, is on it.
        let (lo, hi) = self.leant();
        let slack = tol::ANGULAR * split(hi - lo).1;
        let off = |x: f64| {
            if (x - keeps).abs() <= slack {
                0.0
            } else {
                x - keeps
            }
        };
        let mut near: Option<f64> = None;
        for line in &self.r.lines {
            for (k, a) in line.iter().enumerate() {
                let b = line[(k + 1) % line.len()];
                let [(s, a), (t, b)] = [*a, b].map(|p| split(self.lean.to(p)));
                let (a, b) = (off(a), off(b));
                if a * b > 0.0 {
                    continue;
                }
                let t = if a == b {
                    end.clamp(s.min(t), s.max(t))
                } else {
                    s - (t - s) * a / (b - a)
                };
                let on = if forward { t <= end } else { t > end };
                if on && near.is_none_or(|n| (t - end).abs() < (n - end).abs()) {
                    near = Some(t);
                }
            }
        }
        let from = near?;
        let key = (keeps.to_bits(), from.to_bits(), along_x, forward);
        let to = |end: f64| {
            let holds = |t: f64| self.holds(self.lean.from(place(t)));
            let (mut a, mut b) = (from, end);
            // A border of the region that is the face's own may read as within it by rounding.
            while holds(a) {
                let m = 0.5 * (a + b);
                if m == a || m == b {
                    break;
                }
                if holds(m) { a = m } else { b = m }
            }
            a
        };
        // Looked for on the way to the box's own side, the same whichever place on the line asks first;
        // and where that is past `q`, as where the face goes on again there, to `q` itself.
        let kept = self.known().get(&key).copied();
        let at = kept.unwrap_or_else(|| {
            let side = split(if forward { hi } else { lo }).0;
            let at = to(side);
            self.known().insert(key, at);
            at
        });
        let past = if forward { at > end } else { at < end };
        Some(place(if past { to(end) } else { at }))
    }

    /// The sheet's Taylor series to the third order from `at`, taken to `d` from there, in the surface's
    /// parameters. It runs away where its later terms overtake its first, so it is slowed to a stop
    /// before: with `a`, `b` and `c` how long its three terms are, by `(1 + (b²/a² + c/a)²)^¼`, which
    /// leaves it as it is to the fourth order. A stop at a length of another kind bends the surface
    /// beside the region's border more than the sheet itself does, and the fit then follows that.
    fn series(&self, at: Vec2, d: Vec2) -> Option<Point3> {
        let lean = self.lean;
        let p = self.sh.jet(lean.from(at))?;
        let d = lean.from(d);
        let over = [1.0, 1.0, 2.0, 6.0];
        let term = |n: u8| {
            let mut sum = Vec3::ZERO;
            for i in 0..=n {
                let by = [i, n - i, 0];
                let along = d.x.powi(i.into()) * d.y.powi((n - i).into());
                let along = along / (over[usize::from(i)] * over[usize::from(n - i)]);
                sum += Vec3::new(p.x.d(by), p.y.d(by), p.z.d(by)) * along;
            }
            sum
        };
        let terms = [1, 2, 3].map(term);
        let [a, b, c] = terms.map(|t| t.norm());
        if a == 0.0 {
            return Some(p.value());
        }
        let slow = 1.0 / (1.0 + (b * b / (a * a) + c / a).powi(2)).sqrt().sqrt();
        let [a, b, c] = terms;
        Some(p.value() + ((c * slow + b) * slow + a) * slow)
    }

    /// Off the sheet, the face's point at `q`'s two coordinates, with the one solved for of the
    /// region's border's point nearest.
    fn beside_ring(&self, q: Vec2) -> Point3 {
        let sh = self.sh;
        let d = self.hi - self.lo;
        let far = |a: &Vec2| {
            let off = *a - q;
            (off.x / d.x).hypot(off.y / d.y)
        };
        let near = (self.r.lines.iter().flatten()).min_by(|a, b| far(a).total_cmp(&far(b)));
        let at = |near: Vec2| {
            let (b, surface) = sh.solved()?;
            let [u, v, tau] = b.at(sh.solved_jet(near)?[b.along].value(), [q.x, q.y]);
            Some(sh.motion.rate(tau).0.point(surface.eval(u, v)))
        };
        near.and_then(|&n| at(n)).unwrap_or(Point3::ZERO)
    }
}

/// Where lines of a surface's parameters leave the sheet's face ([`Laid::left`]), by the bits of the
/// parameter each keeps and of where it is in the region last, whether it runs along the instants,
/// and whether forward.
type Leaves = HashMap<(u64, u64, bool, bool), f64>;

/// The part of its face's grazing set the sheet is the chart of, where it is not all.
fn over(sh: &ExactSheet) -> Option<&Over> {
    match &sh.map {
        SheetMap::Graze { over, .. } => over.as_ref(),
        _ => None,
    }
}

/// The middles, and half the sides, of the boxes in the parameters of the sheet about each room left out
/// of it, of those that come into the box from `lo` to `hi`.
///
/// About a pole the room is no box: its angles lie between two of its corners', as it does not hold the
/// pole, and it lies no nearer the pole than its sides do; and it is left out of either branch.
fn rooms_in(sh: &ExactSheet, lo: Vec2, hi: Vec2) -> Vec<(Vec2, Vec2)> {
    let mut out = Vec::new();
    let mut add = |a: Vec2, b: Vec2, period: Option<f64>| {
        let first = period.map_or(0.0, |p| ((lo.y - b.y) / p).ceil());
        for k in 0.. {
            let up = Vec2::new(0.0, period.map_or(0.0, |p| p * (first + f64::from(k))));
            let (a, b) = (a + up, b + up);
            if a.y >= hi.y || k > 0 && period.is_none() {
                break;
            }
            if a.x < hi.x && lo.x < b.x && lo.y < b.y {
                out.push((a.lerp(b, 0.5), (b - a) * 0.5));
            }
        }
    };
    let Some(over) = over(sh) else {
        return Vec::new();
    };
    for (_, r) in over.without() {
        if sh.round().is_none() {
            add(r.lo, r.hi, r.period);
            continue;
        }
        let up = over
            .own()
            .map_or(0.0, |t| t.beside(0.5 * (r.lo.y + r.hi.y)));
        let (a, c) = (
            Vec2::new(r.lo.x, r.lo.y + up),
            Vec2::new(r.hi.x, r.hi.y + up),
        );
        let ring = [a, Vec2::new(c.x, a.y), c, Vec2::new(a.x, c.y)];
        for side in [1.0, -1.0] {
            let from = sh.at_spot(ring[0], Vec2::new(side, 0.0));
            let at = |p: Vec2| sh.at_spot(p, Vec2::new(side, from.y));
            let (mut least, mut most) = span(&ring.map(at));
            // The place of each side nearest the pole, by its way from there as the chart takes it.
            for (p, q) in ring_sides(&ring) {
                let [y, z] = [p, q].map(|p| {
                    let q = at(p);
                    Vec2::new(-q.y.sin(), q.y.cos()) * q.x
                });
                let d = z - y;
                let near = (y + d * (-y.dot(d) / d.dot(d)).clamp(0.0, 1.0)).norm();
                (least.x, most.x) = (least.x.min(side * near), most.x.max(side * near));
            }
            add(least, most, Some(std::f64::consts::TAU));
        }
    }
    out
}

/// Whether the sheet is solved for a parameter of its face's, and may run on past the face.
fn solved(sh: &ExactSheet) -> bool {
    sh.solved().is_some()
}

/// Whether the sheet's point at `q` is one of its own face's, on a sheet that runs on past it over
/// the parameter it is solved for; over the other it runs where the face does.
fn on_own_face(sh: &ExactSheet, q: Vec2) -> bool {
    match &sh.map {
        SheetMap::Graze {
            form: ClosedForm::Solved(b),
            ..
        } => (sh.solved_jet(q)).is_some_and(|at| b.reaches(at.map(|x| x.value()))),
        SheetMap::Graze {
            over: Some(over), ..
        } => {
            let at = sh.spot(q);
            over.without().all(|(_, r)| !r.holds(at))
        }
        _ => true,
    }
}

/// How far a curve may stand off a sheet it is drawn on, as a body's own edge does off its faces: its
/// drawing is then within `tol::LINEAR` of it.
pub(super) const ASIDE: f64 = tol::LINEAR - SPLINE_FIT;

/// The curves, corners and regions a carve's labels lead to.
pub(super) struct Plan<'a> {
    net: Net<'a>,
    pieces: Vec<PieceGeom>,
    halves: Vec<Half>,
    regions: Vec<Region>,
    /// The curves as they were followed.
    kept: Vec<(WallCurve, [Vertex; 2])>,
}

/// A region's ring: for each curve round it, its corners and the sheets it parts.
type Ring = Vec<[Vec<usize>; 2]>;

/// What a plan is made of, whatever order it was found in: see [`Plan::shape`].
#[derive(PartialEq)]
pub(super) struct Made {
    /// Each curve's corners and the two sheets it parts.
    curves: Vec<[Vec<usize>; 2]>,
    /// Each region's sheet, and the curves round each of its rings.
    regions: Vec<(usize, Vec<Ring>)>,
}

impl Plan<'_> {
    /// How many curves run twice along one region's outer ring, seams aside: before the regions are
    /// parted there, and after.
    #[cfg(test)]
    pub(super) fn creases(mut self) -> Result<[usize; 2]> {
        let count = |net: &Net, halves: &[Half], regions: &[Region]| {
            let twice = |r: &Region| {
                let of = |i: usize| halves[r.rings[0][i]].curve;
                (0..r.rings[0].len())
                    .filter(|&i| !net.is_seam(of(i)) && (0..i).any(|j| of(j) == of(i)))
                    .count()
            };
            regions.iter().map(twice).sum()
        };
        let before = count(&self.net, &self.halves, &self.regions);
        (self.net).part_creased(&mut self.halves, &mut self.pieces, &mut self.regions)?;
        Ok([before, count(&self.net, &self.halves, &self.regions)])
    }

    /// The curves, as they were followed, for a plan from cells half as wide.
    pub(super) fn kept(self) -> Vec<(WallCurve, [Vertex; 2])> {
        self.kept
    }

    /// The sheets with the rooms about their poles as the curves ask for ([`Net::roomed`]).
    pub(super) fn roomed(&self) -> Option<Vec<ExactSheet>> {
        self.net.roomed()
    }

    /// The corners where curves meet; a closed curve's own vertex, wherever it was come to first,
    /// is none.
    pub(super) fn corners(&self) -> Vec<Point3> {
        let mut used = vec![false; self.net.corners.len()];
        for c in &self.net.curves {
            for v in c.ends {
                used[v] = true;
            }
        }
        (self.net.corners.iter())
            .zip(used)
            .filter_map(|(v, used)| (used && !v.contacts.is_empty()).then_some(v.p))
            .collect()
    }

    /// The curves by their ends among `corners` and the sheets they part, and the regions by their
    /// sheets and the curves of each ring, sorted. `None` where a curve ends at none of `corners`.
    pub(super) fn made(&self, corners: &[Point3]) -> Option<Made> {
        let mut keys = Vec::new();
        for c in &self.net.curves {
            let mut ends = Vec::new();
            for v in c.ends {
                let v = &self.net.corners[v];
                if !v.contacts.is_empty() {
                    ends.push(corners.iter().position(|p| p.dist(v.p) <= SAME)?);
                }
            }
            ends.sort_unstable();
            let mut beside = c.beside.clone();
            beside.sort_unstable();
            keys.push([ends, beside]);
        }
        let mut regions: Vec<_> = (self.regions.iter())
            .map(|r| {
                let mut rings: Vec<Vec<_>> = (r.rings.iter())
                    .map(|ring| {
                        let mut ring: Vec<_> = (ring.iter())
                            .filter(|&&h| !self.net.is_seam(self.halves[h].curve))
                            .map(|&h| keys[self.halves[h].curve].clone())
                            .collect();
                        ring.sort_unstable();
                        ring
                    })
                    .collect();
                rings.sort_unstable();
                (r.sheet, rings)
            })
            .collect();
        regions.sort_unstable();
        let mut k = 0;
        keys.retain(|_| {
            k += 1;
            !self.net.is_seam(k - 1)
        });
        keys.sort_unstable();
        Some(Made {
            curves: keys,
            regions,
        })
    }
}

/// The label of `f`, a wall cell of half diagonal `r`: a slide that settles where the reach jumps
/// is no wall point.
pub(super) fn label(carve: &Carve, f: &Fine, r: f64) -> Label {
    let mut l = carve.label(f, r);
    l.wall = l.wall.filter(|w| w.off.abs() <= tol::LINEAR);
    l
}

/// Why a carve is given up that would come to more cells than one may.
pub(super) fn too_many() -> Error {
    unsupported(&format!("{MOST} wall cells or more"))
}

/// Seconds since `clock`, which starts again.
fn lap(clock: &mut Instant) -> f64 {
    std::mem::replace(clock, Instant::now())
        .elapsed()
        .as_secs_f64()
}

impl<'a> Stock<'a> {
    /// What the walls of the sweep are known to do that is not built, whatever the cells: `None` where
    /// there is no such thing.
    pub(super) fn known(&self) -> Option<String> {
        if let Some((f, ..)) = self.folded() {
            return Some(format!(
                "the rulings of {f:?} that graze are folded all along the motion on a circle of it, and bound the solid twice"
            ));
        }
        // A rigid motion moves no point of a box farther than one of its corners.
        let b = crate::measure::bbox(self.body);
        let [start, end] = [0.0, 1.0].map(|t| self.carve.pose(t));
        let back = (0..8).all(|k| {
            let of = |bit: usize, a: f64, b: f64| if k & bit == 0 { a } else { b };
            let p = Point3::new(
                of(1, b.min.x, b.max.x),
                of(2, b.min.y, b.max.y),
                of(4, b.min.z, b.max.z),
            );
            start.point(p).dist(end.point(p)) <= tol::LINEAR
        });
        back.then(|| {
            "the motion ends where it starts, and the first and last places of each face are one"
                .into()
        })
    }

    /// A face whose rulings that graze are folded all along the motion on a circle inside it, with a
    /// point of that circle's plane and its normal, on the body.
    pub(super) fn folded(&self) -> Option<(FaceId, Point3, Vec3)> {
        self.folded_where(|_, _, _| true)
    }

    // Under a steady twist the grazing rulings are fixed on the
    // cylinder. A fold in the supporting surface calls for a cut
    // only where a ruling meets the stationary circle inside the
    // trimmed face. Along a trim the adjacent face owns the join.
    pub(super) fn interior_fold(&self) -> Option<(FaceId, Point3, Vec3)> {
        if self.carve.motion.steady().is_none() {
            return self.folded();
        }
        self.folded_where(|f, at, r| {
            self.sheets.iter().any(|s| {
                if !matches!(s.owner,Owner::Face(id) if id==f)
                    || !matches!(
                        s.map,
                        SheetMap::Graze {
                            form: ClosedForm::Ruling { .. },
                            ..
                        }
                    )
                {
                    return false;
                }
                let Some(uv) = s.face_uv(Vec2::new(0., at)) else {
                    return false;
                };
                let (inside, clear) = self.carve.parts.within_clear(f, uv);
                // A linear displacement of one tolerance along either
                // coordinate takes at most max(e, e/r) in the chart.
                inside && clear > tol::LINEAR.max(tol::LINEAR / r)
            })
        })
    }

    fn folded_where(
        &self,
        accept: impl Fn(FaceId, f64, f64) -> bool,
    ) -> Option<(FaceId, Point3, Vec3)> {
        let motion = self.carve.motion;
        // The rulings either side of the circle that stands still lie in one plane, and there both
        // reach the same places at two instants ([`ruled::folds`]).
        let circle = |s: &&ExactSheet| {
            let SheetMap::Graze { form, .. } = &s.map else {
                return false;
            };
            matches!(form, ClosedForm::Circle)
        };
        for s in self.sheets.iter().filter(circle) {
            let Owner::Face(f) = s.owner else { continue };
            let surface = &self.body.face(f).surface;
            let (lo, hi) = crate::measure::face_uv_bounds(self.body, f);
            let at = ruled::stands(motion, surface, 2.0 * self.carve.rho);
            let Some(at) = at.filter(|at| lo.y < at - tol::LINEAR && at + tol::LINEAR < hi.y)
            else {
                continue;
            };
            if let Surface::Cylinder(c) = surface
                && ruled::folds(motion, surface)
                && accept(f, at, c.radius)
            {
                return Some((f, c.frame.origin + c.frame.z * at, c.frame.z));
            }
        }
        None
    }

    /// The carve in cells no larger than `coarse`, parted down to `finest` where their labels
    /// differ or are missing; `None` where that comes to [`MOST`] wall cells or more.
    pub(super) fn cut(
        &self,
        (coarse, finest): (f64, f64),
        rep: &mut Report,
    ) -> Result<Option<Cut>> {
        let mut clock = Instant::now();
        let made = shared::carve_labeled(
            self.run,
            (self.body, self.carve.motion),
            self.carve,
            (coarse, MOST),
            &label,
        )?;
        rep.seconds[0] += lap(&mut clock);
        let Some((out, labels)) = made else {
            return Ok(None);
        };
        self.part(Cut { out, labels }, finest, rep)
    }

    /// `cut` parted further, down to `finest`, where its labels differ or are missing;
    /// `None` as for [`Stock::cut`].
    pub(super) fn part(&self, cut: Cut, finest: f64, rep: &mut Report) -> Result<Option<Cut>> {
        if finest >= cut.out.side {
            return Ok(Some(cut));
        }
        let mut clock = Instant::now();
        let net = self.net(finest)?;
        let Cut { out, labels } = cut;
        let of = (self.body, self.carve.motion);
        let name = |net: &Net, l: Label| {
            let name = |w: WallPoint| (w.kind, w.part, net.place(&w).map(|x| x.0));
            (l, l.wall.map(name))
        };
        let named = shared::each(&net, of, labels.len(), &|| Some(()), &|net, (), i| {
            name(net, labels[i])
        })?;
        let parted = self
            .carve
            .refine(out, named, (finest, MOST), &mut |cells| {
                shared::each(&net, of, cells.len(), &|| Some(()), &|net, (), i| {
                    let made = |f: &Fine, r: f64| name(net, label(net.carve, f, r));
                    net.carve.parted(&cells[i], &made)
                })
            })?;
        rep.seconds[1] += lap(&mut clock);
        let Some((out, named)) = parted else {
            return Ok(None);
        };
        let labels = named.into_iter().map(|x| x.0).collect();
        Ok(Some(Cut { out, labels }))
    }

    pub(super) fn net(&self, side: f64) -> Result<Net<'a>> {
        Net::new(self.run, self.carve, self.body, self.sheets.clone(), side)
    }

    /// Follows the wall's curves from the labels of `cut`, and closes them into regions that hold
    /// every label; `before` are those a plan from cells twice as wide followed.
    pub(super) fn plan(
        &self,
        cut: &Cut,
        before: &[(WallCurve, [Vertex; 2])],
        rep: &mut Report,
    ) -> std::result::Result<Plan<'a>, Refusal> {
        let Cut { out, labels } = cut;
        let mut clock = Instant::now();
        let mut net = self.net(out.side)?;
        let carve = self.carve;
        rep.carved(out);
        rep.corners.apart = 0.0;
        let walls: Vec<Option<WallPoint>> = labels.iter().map(|l| l.wall).collect();
        let of = (self.body, self.carve.motion);
        let followed: Result<_> = shared::crewed(&mut net, of, |net, crew| {
            net.follow((out, &walls), &self.tracks, before, crew)
        });
        rep.search.reaches = net.reaches.get();
        rep.search.unresolved = net.unresolved;
        rep.curves = net.curves.iter().map(|c| net.title(c.sys)).collect();
        rep.ends = net.curves.iter().map(|c| c.ends).collect();
        rep.corners.count = net.corners.len();
        rep.seconds[2] += lap(&mut clock);
        let (tried, mut open) = followed?;
        #[cfg(test)]
        if let Some(lost) = &rep.lose {
            net.lose(lost, (out, &walls), &mut open);
        }
        let kept = net.kept();
        (rep.search.tried, rep.search.open) = (tried, open.len());
        let gap = |net: &Net, open: &[Unmet]| {
            let of = |i: usize| walls[i].and_then(|w| Some((net.place(&w)?.0, w.p)));
            let (Some((a, p)), Some((b, q))) = (of(open[0].cells[0]), of(open[0].cells[1])) else {
                return Refusal::Cells(unsupported("a wall point on no sheet"));
            };
            Refusal::Cells(unsupported(&format!(
                "{} pairs of neighboring cells on two sheets have no curve found between them, the first {} at {p:?} and {} at {q:?}; a smaller resolution may tell them apart",
                open.len(),
                net.sheet_title(a),
                net.sheet_title(b)
            )))
        };
        let Plan {
            net,
            pieces,
            halves,
            regions,
            ..
        } = self.close_curves(net, rep, |net, e| {
            if e != Error::Canceled && open.iter().any(|u| u.lone) {
                open.retain(|u| u.lone);
                return gap(net, &open);
            }
            Refusal::from(e)
        })?;
        (rep.labels.inside, rep.labels.astray) = (0, 0);
        let mut astray = None;
        for (w, f) in walls.iter().zip(&out.fine) {
            let Some(w) = w else { continue };
            // Beside a curve a wall point may be read as of the sheet across it: as near as the curve
            // is looked for between two cells as wide. Any other that lies in no region is refused.
            let r = carve.cell(f.level, f.ijk).1;
            let reach = reach_of(r, r);
            let Some((s, q)) = net.place(w) else { continue };
            if net.region_at(s, q, &regions).is_some() {
                rep.labels.inside += 1;
            } else if !net.followed(None, w.p, reach) {
                rep.labels.astray += 1;
                astray.get_or_insert((s, q, w.p));
            }
        }
        let curves = &net.curves;
        // Two that no curve was found between must be told apart by the regions; else one is missing.
        // A cell has many neighbors, and where its wall point stands is told once for all of them.
        let cells: BTreeSet<usize> = open.iter().flat_map(|u| u.cells).collect();
        let cells = Vec::from_iter(cells);
        let stood = shared::each(&net, of, cells.len(), &|| Some(()), &|net, (), k| {
            (walls[cells[k]].as_ref())
                .map(|w| Ok((w, net.stands(w, curves)?)))
                .transpose()
        })?;
        let stood: Vec<_> = stood.into_iter().collect::<Result<_>>()?;
        let told = shared::each(&net, of, open.len(), &|| Some(()), &|net, (), k| {
            let at = |i: usize| cells.binary_search(&i).ok().and_then(|k| stood[k]);
            match open[k].cells.map(at) {
                [Some(a), Some(b)] => {
                    net.parted_by_regions([a, b], open[k].reach, (curves, &halves, &regions))
                }
                _ => Ok(false),
            }
        })?;
        let mut lacking = Vec::new();
        for (u, told) in open.into_iter().zip(told) {
            if !told? {
                lacking.push(u);
            }
        }
        open = lacking;
        rep.search.open = open.len();
        if !open.is_empty() {
            return Err(gap(&net, &open));
        }
        if let Some((s, q, p)) = astray {
            return Err(Refusal::Cells(unsupported(&format!(
                "{} wall points of the carve lie in no face found, the first on {} at {q:?}, {p:?}; a smaller resolution may tell them apart",
                rep.labels.astray,
                net.sheet_title(s)
            ))));
        }
        rep.seconds[3] += lap(&mut clock);
        Ok(Plan {
            net,
            pieces,
            halves,
            regions,
            kept,
        })
    }

    fn close_curves(
        &self,
        mut net: Net<'a>,
        rep: &mut Report,
        on_error: impl FnOnce(&Net, Error) -> Refusal,
    ) -> std::result::Result<Plan<'a>, Refusal> {
        if let Err(e) = net.align_smooth_vertices() {
            return Err(on_error(&net, e));
        }
        let mut ends = vec![0; net.corners.len()];
        for e in net.curves.iter().flat_map(|c| c.ends) {
            ends[e] += 1;
        }
        // A closed curve's own vertex has no contacts of its own.
        // At a swallowtail, in the midst of a grazing face, one curve ends alone; where a cap's crossing
        // with its own grazing sheet comes into the end of the motion, it goes on as that sheet's end.
        let mut slit = vec![false; ends.len()];
        for c in &net.curves {
            let grazes = |s: &usize| matches!(net.sheets[*s].map, SheetMap::Graze { .. });
            if net.sheets_of(c.sys).iter().any(grazes) {
                for (v, z) in [
                    (c.ends[0], &c.nodes[0]),
                    (c.ends[1], &c.nodes[c.nodes.len() - 1]),
                ] {
                    slit[v] |= net.one_contact(c.sys, z);
                }
            }
        }
        let joint = |v: usize| {
            slit[v]
                || net.corners[v].contacts.is_empty()
                || net.corners[v].contacts.iter().any(|c| {
                    net.verts
                        .iter()
                        .any(|w| w.edges.len() == 2 && w.p.dist(c.y) <= SAME)
                })
        };
        rep.corners.least_ends = (0..ends.len())
            .filter(|&v| !joint(v))
            .map(|v| ends[v])
            .min()
            .unwrap_or(0);
        // Each curve's end on each of its sheets, against its corner.
        for c in &net.curves {
            for (v, z) in [
                (c.ends[0], c.nodes[0]),
                (c.ends[1], *c.nodes.last().unwrap()),
            ] {
                for (&s, q) in net.sheets_of(c.sys).iter().zip(z.q) {
                    let p = net.sheets[s]
                        .point(q)
                        .map_or(f64::INFINITY, |p| p.dist(net.corners[v].p));
                    rep.corners.apart = rep.corners.apart.max(p);
                }
            }
        }
        let (curves, corners) = (&net.curves, &net.corners);
        let made = shared::each_of(
            1,
            &net,
            (self.body, self.carve.motion),
            curves.len(),
            &|| Some(()),
            &|net, (), c| net.edge(&curves[c], curves[c].ends.map(|v| corners[v].p)),
        )?;
        let mut pieces = Vec::new();
        for (c, made) in net.curves.iter_mut().zip(made) {
            pieces.push(c.drawn(made?));
        }
        let found = net.halves().and_then(|mut halves| {
            net.periodic_strips(&mut halves)?;
            let regions = net.regions(&mut halves, &mut pieces)?;
            Ok((halves, regions))
        });
        let (halves, regions) = found.map_err(|e| on_error(&net, e))?;
        rep.faces = regions
            .iter()
            .map(|r| format!("{} rings {}", net.sheet_title(r.sheet), r.rings.len()))
            .collect();
        rep.holes = regions.iter().map(|r| r.rings.len() - 1).sum();
        Ok(Plan {
            net,
            pieces,
            halves,
            regions,
            kept: vec![],
        })
    }

    /// Holds `solid`, built otherwise than from this carve, against a carve in cells of `side`: cell
    /// by cell, and its volume in the bracket the cells prove, to what the tolerance over its faces
    /// comes to.
    pub(super) fn hold(&self, solid: &Brep, side: f64, rep: &mut Report) -> Result<()> {
        let clock = Instant::now();
        let (w, actual, removed, wall) = super::witness::streamed(
            &self.net(side)?,
            (self.body, self.carve.motion),
            solid,
            &self.tracks,
        )?;
        rep.witness = w;
        rep.cells = (w.centers.all, w.settled.all);
        rep.side = actual;
        rep.removed = removed;
        rep.wall = wall;
        rep.witnessed += clock.elapsed().as_secs_f64();

        rep.witness.verdict()?;
        let (v, slack) = (measure::volume(solid), tol::LINEAR * measure::area(solid));

        let (least, most) = (rep.removed, rep.removed + rep.wall);
        if !(least - slack..=most + slack).contains(&v) {
            return Err(unsupported(&format!(
                "the solid's volume {v} is not in the bracket {least} to {most} of its carve"
            )));
        }
        Ok(())
    }

    /// The solid of `plan`, held against `cut`, the carve it was made from.
    pub(super) fn build(
        &self,
        plan: Plan<'a>,
        cut: &Cut,
        name: &str,
        rep: &mut Report,
    ) -> std::result::Result<Brep, Refusal> {
        let (solid, net, drawn) = self.assemble(plan, name, rep)?;
        let mut clock = Instant::now();
        rep.witness = witness(
            &net,
            (self.body, self.carve.motion),
            (&cut.out, &cut.labels),
            (&self.tracks, &solid),
            Some(&drawn),
        )?;
        rep.witnessed += lap(&mut clock);
        rep.witness.verdict().map_err(Refusal::Solid)?;
        Ok(solid)
    }

    fn assemble(
        &self,
        plan: Plan<'a>,
        name: &str,
        rep: &mut Report,
    ) -> std::result::Result<Assembly<'a>, Refusal> {
        let Plan {
            mut net,
            mut pieces,
            mut halves,
            mut regions,
            ..
        } = plan;
        let mut clock = Instant::now();
        net.part_wound(&mut halves, &mut pieces, &mut regions)?;
        net.part_creased(&mut halves, &mut pieces, &mut regions)?;
        net.part_round(&mut halves, &mut pieces, &mut regions)?;
        // After the seams: one may leave a corner tangent to a curve there, too.
        net.thinned(&mut Built {
            halves: &mut halves,
            pieces: &mut pieces,
            regions: &mut regions,
        })?;
        let (mut faces, pool) =
            net.solid(&halves, &regions, &pieces, 2.0 * self.carve.rho, name)?;
        through_saddles(&net, &mut faces, &mut pieces)?;

        rep.seconds[3] += lap(&mut clock);
        let vtol = vec![tol::LINEAR; pool.len()];
        let mut solid = sew::assemble_in(self.run, faces, &pool, &vtol, &pieces)?;
        let mut drawn: HashMap<FaceId, Vec<usize>> = HashMap::default();
        let ids: Vec<FaceId> = solid.face_ids().collect();
        for id in ids {
            let on: Vec<_> = (0..regions.len())
                .filter(|&k| {
                    solid
                        .face(id)
                        .names
                        .contains(&FaceName::new(name, k.to_string()))
                })
                .map(|k| regions[k].sheet)
                .collect();
            // Sewing can join regions. Replace their temporary numbers
            // with the union of the contributing faces' names. Only a
            // surface traced by a moving curve gets the sweep's side name.
            let mut names = BTreeSet::new();
            for &s in &on {
                let sh = &net.sheets[s];
                if let (Owner::Face(f), SheetMap::Cap { .. }) = (sh.owner, &sh.map) {
                    names.extend(self.body.face(f).names.iter().cloned());
                } else {
                    names.insert(FaceName::new(name, FaceName::SIDE));
                }
            }
            drawn.insert(id, on);
            solid.set_face_names(id, names);
        }
        #[cfg(test)]
        {
            let first = |s: usize| (0..s).find(|&a| net.one_set(a, s)).unwrap_or(s);
            rep.sheets = (drawn.iter())
                .map(|(&f, on)| (f, on.iter().map(|&s| [s, first(s)]).collect()))
                .collect();
        }
        rep.seconds[4] += lap(&mut clock);
        Ok((solid, net, drawn))
    }
}

impl<'a> Stock<'a> {
    // The sheets may come from a body with the same sweep, but
    // the independent occupancy check always uses the original
    // stock and its own edge span.
    pub(super) fn build_from_events(
        &self,
        (original, witness_side): (&Stock<'_>, f64),
        name: &str,
        events: &[(f64, Point3)],
        pairs: &[[(f64, Point3); 2]],
        side: f64,
        rep: &mut Report,
    ) -> std::result::Result<Brep, Refusal> {
        let mut clock = Instant::now();
        let solid = {
            let traced = |stock: &Stock<'a>| -> Result<Net<'a>> {
                let mut net = stock.net(side)?;
                shared::crewed(&mut net, (stock.body, stock.carve.motion), |net, crew| {
                    net.start_events(events, pairs, crew)?;
                    net.finish_events(&stock.tracks, crew)
                })?;
                Ok(net)
            };
            let mut net = traced(self)?;
            let changed = net.roomed();
            let moved = changed.map(|sheets| Stock {
                sheets,
                ..self.clone()
            });
            let stock = moved.as_ref().unwrap_or(self);
            if moved.is_some() {
                net = traced(stock)?;
            }
            rep.search.unresolved = net.unresolved;
            net.plane_owners()?;
            net.union_orbits()?;
            net.ensure_exposed()?;
            rep.seconds[2] = lap(&mut clock);
            rep.curves = net.curves.iter().map(|c| net.title(c.sys)).collect();
            let plan = stock.close_curves(net, rep, |_, e| Refusal::from(e))?;
            rep.seconds[3] += lap(&mut clock);
            stock.assemble(plan, name, rep)?.0
        };
        original.hold(&solid, witness_side, rep)?;

        Ok(solid)
    }
}
impl Chart {
    // A sphere grazes a slide on the great circle normal to it.
    // On an axially sliding torus n·v is proportional to sin(latitude),
    // so both solutions are circles with longitude as their parameter.
    fn sliding_circle(sh: &ExactSheet) -> Option<(Surface, Self)> {
        let Motion::Slide(by) = sh.motion else {
            return None;
        };
        let (frame, radius) = match &sh.map {
            SheetMap::Graze {
                surface: Surface::Sphere(ball),
                form: ClosedForm::Great { .. },
                ..
            } => {
                let center = ball.frame.origin;
                (
                    Frame::new(center, by, sh.point(Vec2::ZERO)? - center).ok()?,
                    ball.radius,
                )
            }
            SheetMap::Graze {
                surface: Surface::Torus(t),
                form: ClosedForm::Harmonic { half },
                out,
                ..
            } if by.cross(t.frame.z) == Vec3::ZERO && by.dot(t.frame.z) != 0. => {
                let outer = (by.dot(t.frame.z) * out > 0.) != *half;
                (
                    t.frame,
                    if outer {
                        t.major + t.minor
                    } else {
                        t.major - t.minor
                    },
                )
            }
            _ => return None,
        };
        if radius <= tol::LINEAR {
            return None;
        }
        Some((
            Surface::Cylinder(Cylinder { frame, radius }),
            Self::Generator {
                origin: Vec2::ZERO,
                time: Vec2::new(0., by.dot(frame.z)),
                across: Vec2::new(1., 0.),
            },
        ))
    }

    // The great circle is normal to the sphere centre's velocity.
    // In the body's frame its basis is fixed throughout a turn. For
    // positive travel the velocity crossed with the outward radial
    // direction points down the axis, reversing the meridian angle.
    fn great_turn(sh: &ExactSheet) -> Option<(Surface, Self)> {
        let Motion::Turn {
            origin,
            axis,
            from,
            to,
        } = sh.motion
        else {
            return None;
        };
        let axis = axis.unit()?;
        let travel = to - from;
        let pose = sh.motion.rate(0.).0;
        let (center, minor, normal) = match &sh.map {
            SheetMap::Graze {
                surface: Surface::Sphere(ball),
                form: ClosedForm::Great { .. },
                ..
            } => (pose.point(ball.frame.origin), ball.radius, None),
            // For perpendicular axes the cylinder's rate has the
            // factor a·(base-origin)+v. Its zero section is the circle
            // in the meridian plane through the rotation axis.
            SheetMap::Graze {
                surface: Surface::Cylinder(c),
                form: ClosedForm::Circle,
                still: None,
                over: None,
                ..
            } if c.frame.z.dot(axis) == 0. => {
                let a = c.frame.z;
                let base = c.frame.origin;
                (
                    pose.point(base - a * (base - origin).dot(a)),
                    c.radius,
                    Some(pose.vector(a)),
                )
            }
            _ => return None,
        };
        let arm = center - origin;
        let hub = origin + axis * axis.dot(arm);
        let major = arm.cross(axis).norm();
        // A pierced sphere uses only the outer sheet, bounded at
        // both axis hits by the collapsed time arcs.
        let pierced = normal.is_none() && major > tol::LINEAR && minor - major > tol::LINEAR;
        if (!pierced && major <= minor + tol::LINEAR) || travel == 0. {
            return None;
        }
        let frame = Frame::new(hub, axis, center - hub).ok()?;
        let ray = sh.point(Vec2::ZERO)? - center;
        let start = ray.dot(frame.z).atan2(ray.dot(frame.x));
        let sense = normal.map_or(-travel.signum(), |a| a.dot(frame.x.cross(axis)).signum());
        Some((
            Surface::Torus(crate::geom::Torus {
                frame,
                major,
                minor,
            }),
            Self::Generator {
                origin: Vec2::new(0., start),
                time: Vec2::new(travel, 0.),
                across: Vec2::new(0., sense),
            },
        ))
    }

    // For a plane with normal n the turn's grazing equation is
    // (n × axis)·(p-origin) = 0. Its line lies in a meridian, so
    // the signed radius and height are affine along the generator.
    // On one side of the apex this gives the cone's own parameters.
    fn inclined_plane(sh: &ExactSheet, lo: f64, hi: f64) -> Option<(Surface, Self)> {
        let Motion::Turn {
            origin,
            axis,
            from,
            to,
        } = sh.motion
        else {
            return None;
        };
        let axis = axis.unit()?;
        let ruling = match &sh.map {
            SheetMap::Graze {
                surface: Surface::Plane(p),
                form: ClosedForm::Line { .. },
                still: None,
                ..
            } if axis.dot(p.frame.z) != 0. && axis.cross(p.frame.z) != Vec3::ZERO => false,
            // Under steady rotation the factored ruling has constant
            // longitude. A cone generator is affine in slant length,
            // so the same endpoint bound applies up to an axis hit.
            SheetMap::Graze {
                surface: Surface::Cone(_),
                form: ClosedForm::Ruling { .. },
                still: None,
                ..
            } => true,
            // With parallel axes the turn velocity along each cone
            // generator changes only in the azimuthal direction. Its
            // normal rate is independent of slant length, so either
            // angular root selects a fixed generator as well.
            SheetMap::Graze {
                surface: Surface::Cone(c),
                form: ClosedForm::Across { .. },
                still: None,
                over: None,
                ..
            } if c.frame.z.cross(axis) == Vec3::ZERO => true,
            _ => return None,
        };
        let mid = 0.5 * (lo + hi);
        let (at, _, dir) = sh.d1(Vec2::new(0., mid))?;
        let center = origin + axis * (at - origin).dot(axis);
        let frame = Frame::new(center, axis, at - center).ok()?;
        let radius = (at - center).norm();
        let dr = dir.dot(frame.x);
        let dh = dir.dot(frame.z);
        let speed = dr.hypot(dh).copysign(dh);
        let least = radius - (hi - lo) * 0.5 * dr.abs();
        if dh == 0.
            || dr == 0.
            || radius <= tol::LINEAR
            || if ruling {
                least < -FIT
            } else {
                least <= tol::LINEAR
            }
        {
            return None;
        }
        let surface = Surface::Cone(crate::geom::Cone {
            frame,
            radius,
            half_angle: (dr / speed).atan2(dh / speed),
        });
        let chart = Self::Generator {
            origin: Vec2::new(0., -mid * speed),
            time: Vec2::new(to - from, 0.),
            across: Vec2::new(0., speed),
        };
        // The difference of the two generator lines is affine too;
        // the larger endpoint error bounds it under every rotation.
        for y in [lo, hi] {
            let q = Vec2::new(0., y);
            let uv = chart.to(q);
            if surface.eval(uv.x, uv.y).dist(sh.point(q)?) > FIT {
                return None;
            }
        }
        Some((surface, chart))
    }

    // A plane parallel to the turn axis grazes on its projection of
    // the axis. On a parallel cylinder both the normal and the turn
    // velocity are constant along a ruling, so each angular root is
    // independent of height. In both cases the ruling sweeps a cylinder.
    // Screw rise is tangent to the ruling, changing only its height.
    fn axial_ruling(sh: &ExactSheet, lo: f64, hi: f64) -> Option<(Surface, Self)> {
        let (origin, axis, time) = match sh.motion {
            Motion::Turn {
                origin,
                axis,
                from,
                to,
            } => (origin, axis, Vec2::new(to - from, 0.)),
            Motion::Screw { screw, from, to } => (
                screw.origin,
                screw.axis,
                Vec2::new(screw.sign, screw.rise) * (to - from),
            ),
            _ => return None,
        };
        let screw = matches!(sh.motion, Motion::Screw { .. });
        let bounded = match &sh.map {
            SheetMap::Graze {
                form: ClosedForm::Line { .. },
                surface: Surface::Plane(p),
                still: None,
                ..
            } if p.frame.z.dot(axis).abs() <= if screw { tol::ANGULAR } else { 0. } => screw,
            SheetMap::Graze {
                form: ClosedForm::Across { .. },
                surface: Surface::Cylinder(c),
                still: None,
                over: None,
                ..
            } if c.frame.z.cross(axis) == Vec3::ZERO => false,
            _ => return None,
        };
        let axis = axis.unit()?;
        let (at, _, along) = sh.d1(Vec2::ZERO)?;
        let skew = along.cross(axis);
        if along.dot(axis) == 0.
            || (skew != Vec3::ZERO && (!bounded || skew.norm() > tol::ANGULAR * along.norm()))
        {
            return None;
        }
        let arm = at - origin;
        let radius = arm.cross(axis).norm();
        if radius <= tol::LINEAR {
            return None;
        }
        let frame = Frame::new(origin, axis, arm).ok()?;
        let surface = Surface::Cylinder(Cylinder { frame, radius });
        let chart = Self::Generator {
            origin: Vec2::new(0., arm.dot(axis)),
            time,
            across: Vec2::new(0., along.dot(axis)),
        };
        // Under steady motion the plane's grazing line is fixed in body
        // coordinates. At time zero its difference from the axial line
        // is affine, so the endpoint errors bound the whole generator.
        // The same screw carries both lines at every subsequent instant.
        if bounded {
            for y in [lo.min(sh.lo.y), hi.max(sh.hi.y)] {
                let q = Vec2::new(0., y);
                let uv = chart.to(q);
                let error = surface.eval(uv.x, uv.y).dist(sh.point(q)?);
                if !error.is_finite() || error > FIT {
                    return None;
                }
            }
        }
        Some((surface, chart))
    }

    // A meridian is a circle with radial and axial basis vectors.
    // Its plane is perpendicular to the core velocity. A slide extrudes
    // that circle along its normal. Under a parallel-axis rotation its
    // center goes around the axis in the radial plane of the circle.
    fn meridian(sh: &ExactSheet) -> Option<(Surface, Self)> {
        let SheetMap::Graze {
            form: ClosedForm::Meridian { half },
            surface: Surface::Torus(t),
            ..
        } = &sh.map
        else {
            return None;
        };
        let tw = sh.motion.steady()?;
        let axis = t.frame.z;
        if tw.omega.cross(axis) != Vec3::ZERO || tw.v.dot(axis) != 0. {
            return None;
        }
        let v = tw.at(t.frame.origin);
        let radial = axis.cross(v).unit()? * if *half { -1. } else { 1. };
        let center = t.frame.origin + radial * t.major;
        let pose = sh.motion.rate(0.).0;
        let x = pose.vector(radial);
        let z = pose.vector(axis);
        let p = pose.point(center);
        if tw.omega == Vec3::ZERO {
            let frame = Frame::new(p, x.cross(z), x).ok()?;
            return Some((
                Surface::Cylinder(Cylinder {
                    frame,
                    radius: t.minor,
                }),
                Self::Generator {
                    origin: Vec2::ZERO,
                    time: Vec2::new(0., pose.vector(v).dot(frame.z)),
                    across: Vec2::new(1., 0.),
                },
            ));
        }
        let rate = tw.omega.dot(axis);
        let arm = pose.vector(tw.at(center).cross(axis)) * (1. / rate);
        let major = arm.norm();
        if major <= t.minor + tol::LINEAR {
            return None;
        }
        let frame = Frame::new(p - arm, z, arm).ok()?;
        let flip = x.dot(arm) < 0.;
        Some((
            Surface::Torus(crate::geom::Torus {
                frame,
                major,
                minor: t.minor,
            }),
            Self::Generator {
                origin: Vec2::new(0., if flip { PI } else { 0. }),
                time: Vec2::new(rate, 0.),
                across: Vec2::new(0., if flip { -1. } else { 1. }),
            },
        ))
    }
}

// A crossing splits the tracing graph into four arms. Once both
// surfaces agree on the two continuations, each pair is one trim
// with an interior knot at the crossing. Keep the two fits intact.
fn through_saddles(net: &Net, faces: &mut [OutFace], pieces: &mut Vec<PieceGeom>) -> Result<()> {
    fn join(a: &BSpline, b: &BSpline, forward: [bool; 2], scale: f64) -> Result<BSpline> {
        let d = a.degree();
        if b.degree() != d {
            return Err(unsupported("different degrees at saddle"));
        }
        let mut ctrl = Vec::new();
        let mut knots = Vec::new();
        for (i, (s, f)) in [a, b].into_iter().zip(forward).enumerate() {
            let mut pts = s.control_points().to_vec();
            let mut ts = s.knots().to_vec();
            if s.is_periodic()
                || ts[..=d].iter().any(|&t| t != ts[0])
                || ts[pts.len()..].iter().any(|&t| t != ts[pts.len()])
            {
                return Err(unsupported("unclamped saddle branch"));
            }
            if !f {
                pts.reverse();
                ts.reverse()
            }
            let origin = if i == 0 { ts[ts.len() - 1] } else { ts[0] };
            for t in &mut ts {
                *t = if f { *t - origin } else { origin - *t }
            }
            if i == 0 {
                ts.pop();
            } else {
                if pts[0].dist(*ctrl.last().unwrap()) * scale > FIT {
                    return Err(unsupported("separate saddle lifts"));
                }
                pts.remove(0);
                ts.drain(..=d);
            }
            ctrl.extend(pts);
            knots.extend(ts);
        }
        BSpline::new(d, knots, ctrl)
    }
    for v in 0..net.corners.len() {
        let arms: Vec<_> = net.curves.iter().filter(|c| c.ends.contains(&v)).collect();
        if arms.len() != 4 {
            continue;
        }
        let sys = arms[0].sys;
        if !arms.iter().all(|c| c.sys == sys && c.ends[0] != c.ends[1])
            || !net.exact_saddle(sys, net.corners[v].p)
        {
            continue;
        }
        let mut pairs = Vec::new();
        for (i, face) in faces.iter().enumerate() {
            for ring in &face.loops {
                for (a, b) in ring.iter().zip(ring.iter().cycle().skip(1)) {
                    if a.v1 == v {
                        pairs.push((i, a.piece, b.piece))
                    }
                }
            }
        }
        if pairs.len() != 4
            || !pairs
                .iter()
                .all(|&(i, a, b)| pairs.iter().any(|&(j, c, d)| i != j && a == d && b == c))
        {
            continue;
        }
        for &(_, x, y) in &pairs {
            if x >= y {
                continue;
            }
            let mut shared = None;
            for face in faces.iter_mut() {
                for ring in &mut face.loops {
                    let Some(k) = ring
                        .iter()
                        .position(|t| t.v1 == v && (t.piece == x || t.piece == y))
                    else {
                        continue;
                    };
                    ring.rotate_left(k);
                    let mut a = ring.remove(0);
                    let mut b = ring.remove(0);
                    let rev = a.piece == y;
                    if rev {
                        (a, b) = (b.reversed(), a.reversed())
                    }
                    if (a.piece, b.piece) != (x, y) || a.v1 != v || b.v0 != v {
                        return Err(unsupported("unpaired saddle arms"));
                    }
                    let forward = [a.forward, b.forward];
                    let (UvMap::Spline(u), UvMap::Spline(w)) = (&a.map, &b.map) else {
                        return Err(unsupported("no saddle parameters"));
                    };
                    let Surface::Torus(t) = &face.surface else {
                        return Err(unsupported("unknown saddle metric"));
                    };
                    let uv = join(u, w, forward, t.major + t.minor)?;
                    let id = if let Some(id) = shared {
                        id
                    } else {
                        let (Some(Curve::BSpline(c)), Some(Curve::BSpline(d))) =
                            (a.curve.as_deref(), b.curve.as_deref())
                        else {
                            return Err(unsupported("no saddle splines"));
                        };
                        let sp = join(c, d, forward, 1.)?;
                        let mut pts = sp.control_points().to_vec();
                        let i = c.control_points().len() - 1;
                        let common = net.corners[v].p;
                        if pts[i].dist(common) > FIT
                            || d.eval(if forward[1] {
                                d.domain().0
                            } else {
                                d.domain().1
                            })
                            .dist(common)
                                > FIT
                        {
                            return Err(unsupported("separate saddle points"));
                        }
                        pts[i] = common;
                        let sp = BSpline::new(sp.degree(), sp.knots().to_vec(), pts)?;
                        let id = pieces.len();
                        pieces.push(PieceGeom {
                            range: sp.domain(),
                            curve: Some(Rc::new(Curve::BSpline(sp))),
                            v0: a.v0,
                            v1: b.v1,
                            tol: tol::LINEAR,
                        });
                        shared = Some(id);
                        id
                    };
                    let pg = &pieces[id];
                    if uv.domain() != pg.range || (a.v0, b.v1) != (pg.v0, pg.v1) {
                        return Err(unsupported("saddle parameter mismatch"));
                    }
                    let trim = Trim {
                        piece: id,
                        forward: true,
                        curve: pg.curve.clone(),
                        pole: a.pole,
                        t0: pg.range.0,
                        t1: pg.range.1,
                        map: UvMap::Spline(Rc::new(uv)),
                        uv0: a.uv0,
                        uv1: b.uv1,
                        v0: a.v0,
                        v1: b.v1,
                    };
                    ring.push(if rev { trim.reversed() } else { trim });
                }
            }
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    include!("corner_test.rs");

    #[test]
    fn fitting_visits_the_same_boxes_with_or_without_height_bounds() {
        let ring = |n, radius| {
            (0..n)
                .map(|i| {
                    let t = 2. * PI * f64::from(i) / f64::from(n);
                    Vec2::new(t.cos(), t.sin()) * radius
                })
                .collect::<Vec<_>>()
        };
        let rings = [ring(63, 2.), ring(16, 1.)];
        let border = FitBorder::new(rings.iter().flat_map(|l| ring_sides(l)).collect());
        let compare = |p, h| {
            let mut inside = false;
            let all = FitBorder::visit(&border.sides, &[], p, h, &mut inside) || inside;
            assert_eq!(border.enters(p, h), all, "{p:?} {h:?}");
        };
        for i in -20..=20 {
            for j in -20..=20 {
                for h in [Vec2::ZERO, Vec2::new(0.12, 0.17), Vec2::new(1., 0.)] {
                    compare(Vec2::new(f64::from(i), f64::from(j)) * 0.125, h);
                }
            }
        }
        for &p in rings.iter().flatten() {
            for y in [p.y.next_down(), p.y, p.y.next_up()] {
                compare(Vec2::new(p.x, y), Vec2::ZERO);
                compare(Vec2::new(p.x, y + 1.), Vec2::new(0., 1.));
            }
        }
    }

    #[test]
    fn winding_indices_need_distinct_neighbours() {
        let limit = (1_u64 << f64::MANTISSA_DIGITS) as f64;
        for sign in [-1., 1.] {
            assert_eq!(winding_index(sign * limit), None);
            assert_eq!(
                winding_index(sign * (limit - 1.)),
                Some((sign * (limit - 1.)) as i64)
            );
        }
        assert_eq!(winding_index(f64::NAN), None);
        assert_eq!(transverse(i64::MIN, 0), None);
        for (m, n) in [(i64::MIN, -1), (-1, i64::MIN), (i64::MAX, i64::MIN)] {
            let (u, v) = transverse(m, n).unwrap();
            assert_eq!(
                i128::from(m) * i128::from(v) - i128::from(n) * i128::from(u),
                1
            );
        }
    }

    #[test]
    fn crossing_one_period_band_keeps_every_lattice_point() {
        for (m, n) in [(1, 0), (0, 1), (1, -1), (2, 3), (-5, 3), (-3, -7)] {
            let (u, v) = transverse(m, n).unwrap();
            assert_eq!(m * v - n * u, 1);
            for (x, y) in [(1, 0), (0, 1), (-3, 5)] {
                let (i, j) = (v * x - u * y, m * y - n * x);
                assert_eq!((m * i + u * j, n * i + v * j), (x, y));
            }
        }
        for (m, n) in [(0, 0), (2, 0), (2, -4), (-6, -9)] {
            assert_eq!(transverse(m, n), None);
        }
    }

    #[test]
    fn sliding_grazing_circles_keep_their_cylinders_and_longitudes() {
        let frame = Frame::new(Vec3::new(1., 0., 2.), Vec3::new(1., 1., 1.), Vec3::X).unwrap();
        let ball = crate::primitive::sphere(&frame, 1., "ball").unwrap();
        let ring = crate::primitive::torus(&frame, 3., 1., "ring").unwrap();
        for (body, by, want) in [
            (&ball, Vec3::new(3., -2., 4.), 1),
            (&ring, frame.z * 5., 2),
            (&ring, Vec3::X, 0),
        ] {
            for way in [by, -by] {
                let mut count = 0;
                for sh in moving::all_sheets(body, &Motion::Slide(way))
                    .unwrap()
                    .unwrap()
                {
                    let Some((surface, chart)) = Chart::sliding_circle(&sh) else {
                        continue;
                    };
                    assert!(matches!(surface, Surface::Cylinder(_)));
                    for time in [0., 0.5, 1.] {
                        for angle in [-PI, 0., PI / 2., PI, 2. * PI] {
                            let q = Vec2::new(time, angle);
                            let uv = chart.to(q);
                            assert_eq!(uv.x, angle);
                            assert!(surface.eval(uv.x, uv.y).dist(sh.point(q).unwrap()) <= FIT);
                        }
                    }
                    count += 1;
                }
                assert_eq!(count, want);
            }
        }
    }

    #[test]
    fn a_grazing_rings_sloping_trim_keeps_the_generators_period() {
        let frame = Frame::WORLD.translated(Vec3::X * 3.);
        let ring = crate::primitive::torus(&frame, 1., 0.25, "ring").unwrap();
        let motion = Motion::Screw {
            screw: crate::sweep::Helix {
                origin: Vec3::ZERO,
                axis: Vec3::Z,
                rise: 1.,
                sign: 1.,
            },
            from: 0.,
            to: 0.5,
        };
        let period = 2. * PI;
        let slope = 0.25;
        let start = -period - slope;
        let pts = vec![
            Vec2::new(0., start),
            Vec2::new(1., start + slope),
            Vec2::new(1., start + period + slope),
            Vec2::new(0., start + period),
        ];
        let lean = Lean::of(&pts, period).unwrap();
        let r = Region {
            sheet: 0,
            rings: vec![vec![0]],
            lines: vec![pts.clone()],
        };
        let halves = [Half {
            curve: 0,
            sheet: 0,
            side: Some(0),
            forward: true,
            pts,
        }];
        let mut count = 0;
        for sh in moving::all_sheets(&ring, &motion).unwrap().unwrap() {
            if !matches!(
                sh.map,
                SheetMap::Graze {
                    form: ClosedForm::Harmonic { .. },
                    ..
                }
            ) {
                continue;
            }
            let (surface, chart) = Net::surface(
                (&sh, "ring", false),
                &r,
                &halves,
                8.,
                [lean; 2],
                None,
                &threads::Budget::new(),
            )
            .unwrap();
            assert_eq!(surface.v_period(), Some(period));
            let Surface::Nurbs(n) = &surface else {
                panic!("expected a periodic spline")
            };
            assert_eq!(n.domain().1, (0., period));
            let mut level = sh.clone();
            level.motion = Motion::Turn {
                origin: Vec3::ZERO,
                axis: Vec3::Z,
                from: 0.,
                to: 0.5,
            };
            assert!(!Net::regular_meridians(&level));
            for t in [0., 0.3, 1.] {
                for y in [-period, 0., period, period + slope * t] {
                    let q = Vec2::new(t, y);
                    assert_eq!(chart.to(q), q);
                    assert!(surface.eval(t, y).dist(sh.point(q).unwrap()) <= FIT);
                }
            }
            count += 1;
        }
        assert_eq!(count, 2);
    }

    #[test]
    fn a_screwed_axial_ruling_rises_with_the_turn() {
        let frame = Frame::WORLD.translated(Vec3::X * 4.);
        let body = crate::primitive::cylinder(&frame, 1., 2., "drum").unwrap();
        for sign in [-1., 1.] {
            let motion = Motion::Screw {
                screw: crate::sweep::Helix {
                    origin: Vec3::ZERO,
                    axis: Vec3::Z,
                    rise: 0.5,
                    sign,
                },
                from: 1.,
                to: -2.,
            };
            let mut count = 0;
            for sh in moving::all_sheets(&body, &motion).unwrap().unwrap() {
                let Some((surface, chart)) = Chart::axial_ruling(&sh, sh.lo.y, sh.hi.y) else {
                    continue;
                };
                for q in [sh.lo, sh.hi, (sh.lo + sh.hi) * 0.5] {
                    let uv = chart.to(q);
                    assert!(surface.eval(uv.x, uv.y).dist(sh.point(q).unwrap()) <= FIT);
                }
                count += 1;
            }
            assert_eq!(count, 2);
        }
    }

    #[test]
    fn an_almost_axial_screw_ruling_needs_a_bound_over_its_full_length() {
        let slope = tol::ANGULAR / 2.;
        let frame = Frame::new(Vec3::X * 4., Vec3::X + Vec3::Z * slope, Vec3::Y).unwrap();
        let body = crate::primitive::block(&frame, Vec3::new(1., 1., 1.), "box").unwrap();
        let motion = Motion::Screw {
            screw: crate::sweep::Helix {
                origin: Vec3::ZERO,
                axis: Vec3::Z,
                rise: 0.5,
                sign: 1.,
            },
            from: 0.,
            to: 2.,
        };
        let mut checked = 0;
        for sh in moving::all_sheets(&body, &motion).unwrap().unwrap() {
            if let SheetMap::Graze {
                surface: Surface::Plane(p),
                ..
            } = &sh.map
                && p.frame.z.x.abs() > 0.5
                && Chart::axial_ruling(&sh, -1., 1.).is_some()
            {
                let far = 2. * FIT / slope;
                assert!(Chart::axial_ruling(&sh, -far, far).is_none());
                checked += 1;
            }
        }
        assert!(checked > 0);
    }

    #[test]
    fn an_inclined_plane_grazes_on_one_nappe_in_either_direction() {
        let frame = Frame::new(Vec3::X * 10., Vec3::X + Vec3::Z, Vec3::Y).unwrap();
        let body = crate::primitive::block(&frame, Vec3::new(2., 3., 4.), "box").unwrap();
        for travel in [1.2, -1.2] {
            let motion = Motion::Turn {
                origin: Vec3::ZERO,
                axis: Vec3::Z,
                from: 0.3,
                to: 0.3 + travel,
            };
            let mut count = 0;
            for sh in moving::all_sheets(&body, &motion).unwrap().unwrap() {
                let Some((surface, chart)) = Chart::inclined_plane(&sh, -1., 1.) else {
                    continue;
                };
                assert!(matches!(surface, Surface::Cone(_)));
                for t in [0., 0.5, 1.] {
                    for y in [-1., 0., 1.] {
                        let q = Vec2::new(t, y);
                        let uv = chart.to(q);
                        assert!(surface.eval(uv.x, uv.y).dist(sh.point(q).unwrap()) <= FIT);
                    }
                }
                assert!(Chart::inclined_plane(&sh, -100., 100.).is_none());
                count += 1;
            }
            assert!(count > 0);
        }
    }

    #[test]
    fn a_cylinder_section_turns_on_a_torus_in_either_orientation() {
        let origin = Vec3::new(1., -2., 3.);
        let center = origin + 3. * Vec3::X + 2. * Vec3::Z;
        for a in [Vec3::Y, -Vec3::Y] {
            let frame = Frame::new(center - a, a, Vec3::Z).unwrap();
            let body = crate::primitive::cylinder(&frame, 0.5, 2., "drum").unwrap();
            for travel in [1.2, -1.2] {
                let motion = Motion::Turn {
                    origin,
                    axis: Vec3::Z,
                    from: 0.3,
                    to: 0.3 + travel,
                };
                let mut found = 0;
                for sh in moving::all_sheets(&body, &motion).unwrap().unwrap() {
                    let Some((surface, chart)) = Chart::great_turn(&sh) else {
                        continue;
                    };
                    found += 1;
                    let Surface::Torus(t) = &surface else {
                        panic!("expected a torus")
                    };
                    assert!((t.major - 3.).abs() <= FIT);
                    assert_eq!(t.minor, 0.5);
                    for time in [0., 0.3, 0.5, 1.] {
                        for angle in [0., 0.7, PI / 2., PI, 1.5 * PI, 2. * PI] {
                            let q = Vec2::new(time, angle);
                            let uv = chart.to(q);
                            let p = surface.eval(uv.x, uv.y);
                            assert!(p.dist(sh.point(q).unwrap()) <= FIT);
                            let expected = motion.rate(time).0.point(
                                center + 0.5 * (frame.x * angle.cos() + frame.y * angle.sin()),
                            );
                            assert!(p.dist(expected) <= FIT);
                        }
                    }
                }
                assert_eq!(found, 1);
            }
        }
    }

    #[test]
    fn a_turned_great_circle_keeps_its_meridian_in_both_directions() {
        let origin = Vec3::new(1., -2., 3.);
        let axis = Vec3::new(0., 0.6, 0.8);
        let center = origin + 2. * axis + 3. * Vec3::X;
        let body = crate::primitive::sphere(&Frame::WORLD.translated(center), 1., "ball").unwrap();
        for travel in [2. * PI, -2. * PI] {
            let motion = Motion::Turn {
                origin,
                axis,
                from: -1.,
                to: travel - 1.,
            };
            let mut found = false;
            for sh in moving::all_sheets(&body, &motion).unwrap().unwrap() {
                let Some((surface, chart)) = Chart::great_turn(&sh) else {
                    continue;
                };
                found = true;
                let Surface::Torus(t) = &surface else {
                    panic!("expected a torus")
                };
                assert!((t.major - 3.).abs() <= tol::LINEAR);
                assert_eq!(t.minor, 1.);
                assert!((chart.to(sh.hi).x - chart.to(sh.lo).x - travel).abs() <= tol::ANGULAR);
                for time in [0., 0.3, 0.5, 1.] {
                    for angle in [0., PI / 2., PI, 1.5 * PI] {
                        let q = Vec2::new(time, angle);
                        let uv = chart.to(q);
                        assert!(surface.eval(uv.x, uv.y).dist(sh.point(q).unwrap()) <= FIT);
                    }
                }
            }
            assert!(found);
        }
    }

    #[test]
    fn a_screwed_line_keeps_its_finite_generator_in_both_directions() {
        let frame = crate::math::Frame::WORLD.translated(Vec3::X * 2.);
        let body = crate::primitive::block(&frame, Vec3::new(3., 2., 1.), "bar").unwrap();
        for (from, to) in [(-1., 3.), (3., -1.)] {
            let motion = Motion::Screw {
                screw: crate::sweep::Helix {
                    origin: Vec3::ZERO,
                    axis: Vec3::Z,
                    rise: 0.5,
                    sign: -1.,
                },
                from,
                to,
            };
            let mut count = 0;
            for sh in moving::all_sheets(&body, &motion).unwrap().unwrap() {
                let Some((surface, chart)) = Chart::screw_line(&sh, sh.lo, sh.hi) else {
                    continue;
                };
                let Surface::Nurbs(n) = &surface else {
                    panic!()
                };
                let swept = n.swept().unwrap();
                for t in [0., 0.3, 0.5, 1.] {
                    for v in [0., 0.5, 1.] {
                        let q = Vec2::new(t, sh.lo.y + (sh.hi.y - sh.lo.y) * v);
                        let uv = chart.to(q);
                        let p = sh.point(q).unwrap();
                        let carried = swept.motion.pose(uv.x).point(swept.generator.eval(uv.y));
                        assert!(p.dist(carried) <= FIT);
                        assert!(p.dist(surface.eval(uv.x, uv.y)) <= FIT);
                    }
                }
                count += 1;
            }
            assert_eq!(count, 8);
        }
    }

    #[test]
    fn the_cylinder_of_an_axial_edge_keeps_every_turn_of_a_reversed_screw() {
        let frame = crate::math::Frame::WORLD.translated(Vec3::X * 2.0);
        let body = crate::primitive::block(&frame, Vec3::new(1.0, 1.0, 1.0), "box").unwrap();
        let motion = Motion::Screw {
            screw: crate::sweep::Helix {
                origin: Vec3::ZERO,
                axis: Vec3::Z,
                rise: 0.5,
                sign: -1.0,
            },
            from: PI,
            to: -3.0 * PI,
        };
        let mut count = 0;
        for sh in moving::all_sheets(&body, &motion).unwrap().unwrap() {
            let Some((surface, chart)) = Chart::edge(&sh) else {
                continue;
            };
            assert!(matches!(surface, Surface::Cylinder(_)));
            let start = chart.to(sh.lo);
            let end = chart.to(Vec2::new(1.0, sh.lo.y));
            assert!((end.x - start.x - 4.0 * PI).abs() <= tol::ANGULAR);
            assert!((end.y - start.y + 2.0 * PI).abs() <= tol::LINEAR);
            for q in [sh.lo, sh.hi, (sh.lo + sh.hi) * 0.5] {
                let uv = chart.to(q);
                assert!(surface.eval(uv.x, uv.y).dist(sh.point(q).unwrap()) <= tol::LINEAR);
            }
            count += 1;
        }
        assert_eq!(count, 4);
    }

    // The two runs of a crease leave its tip up and down the second parameter and bend away from the
    // wall, on the left of the one that comes and the one that goes: x = y² with the wall where x is less.
    // The line that leaves the tip along x = −y/10, y < 0, lies on the wall's side of the chord down to
    // (1, −1), and sets out on the other side of the curve.
    #[test]
    fn a_line_beside_the_chord_of_a_curve_that_turns_sets_out_off_the_wall() {
        let ways = |sign: f64| -> Vec<Vec2> {
            let ys = (0..20).map(|k| sign * 0.5f64.powi(k));
            ys.map(|y| Vec2::new(y * y, y)).collect()
        };
        let whole = [ways(1.0), ways(-1.0)];
        let chords = whole.clone().map(|w| w[..1].to_vec());
        let (aslant, clear) = (Vec2::new(0.1, -1.0), Vec2::new(-0.1, -1.0));
        assert!(into(&Some(chords), aslant));
        let whole = Some(whole);
        assert!(!into(&whole, aslant));
        assert!(into(&whole, clear));
        assert!(!into(&None, clear));
    }
}
