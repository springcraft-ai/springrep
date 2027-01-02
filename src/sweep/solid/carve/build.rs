//! Assemble the exposed boundary from traced contacts. Each curve is fitted
//! once for both adjacent regions. A separate search against the original
//! motion checks the sewn solid, including its volume bracket.

mod curves;
mod orientation;
mod partition;
mod rings;
mod strips;
mod surfaces;

use std::{
    cell::OnceCell,
    collections::BTreeSet,
    f64::consts::PI,
    rc::Rc,
    sync::{Mutex, MutexGuard, PoisonError},
    time::Instant,
};

use super::{
    Carve, Fine, Label, MOST, shared,
    thin::Built,
    tracks::Track,
    turn,
    walk::{Con, Contact, Net, Node, SAME, Sys, TurnPlane, WallCurve, lengths, unsupported},
    witness::Witness,
};
use crate::{
    Error, Result,
    boolean::{
        domain::{Trim, UvMap},
        sew::{self, OutFace, PieceGeom},
    },
    ctx::Ctx as Run,
    geom::{BSpline, Curve, Cylinder, Extrusion, Revolution, Surface},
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
        // Normalising the motion axis can spoil exact parallelism
        // with the source line. Check the whole finite ruling before
        // selecting a cylinder in that case.
        if !simple && let Some(made) = Self::axial_ruling(sh, range.0, range.1, TurnPlane::Other) {
            return Some(made);
        }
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
    /// The largest wall cell's side.
    pub(super) side: f64,
    /// The wall cells left, and those proved inside or outside.
    pub(super) cells: (usize, usize),
    /// Seconds: tracing, fitting, assembly.
    pub(super) seconds: [f64; 3],
    /// The volume the carve proves inside, and that of the cells that hold the wall.
    pub(super) removed: f64,
    pub(super) wall: f64,
    pub(super) corners: Corners,
    pub(super) unresolved: usize,
    /// The two corners each curve ends at.
    #[cfg(test)]
    pub(super) ends: Vec<[usize; 2]>,
    /// The names of the faces' sheets and of the curves' equations, in the order found.
    pub(super) faces: Vec<String>,
    pub(super) curves: Vec<String>,
    /// The faces' rings beyond one each.
    pub(super) holes: usize,
    /// How the solid stands against the carve, and the seconds that took.
    pub(super) witness: Witness,
    pub(super) witnessed: f64,
    /// Of each face of the solid, the sheets it is of, and of each the first of the charts of the one
    /// grazing set it is a chart of: itself, where it is of none.
    #[cfg(test)]
    pub(super) sheets: Vec<(FaceId, Vec<[usize; 2]>)>,
}

/// Where the corners stand.
#[derive(Default)]
pub(super) struct Corners {
    #[cfg(test)]
    pub(super) count: usize,
    /// The fewest curve ends at one, leaving out a closed curve's own vertex, where a grazing
    /// sheet's own crossing runs out, and a vertex of the body where only two of its edges meet:
    /// there an edge goes on as another, and so does its curve.
    pub(super) least_ends: usize,
    /// The farthest one's point on any of its sheets lies from it.
    pub(super) apart: f64,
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

// At fixed time the material line and the planar characteristic
// are both affine in the second parameter. The cut can occur as
// a traced time boundary or as a seam added when closing a ring.
fn straight_generator(map: &SheetMap) -> bool {
    matches!(
        map,
        SheetMap::Edge {
            curve: Curve::Line(_),
        } | SheetMap::Graze {
            surface: Surface::Plane(_),
            form: ClosedForm::Line { .. },
            still: None,
            ..
        }
    )
}

// Keep the fitted parameter of a straight trace, including after a
// corner adjustment, only if the line agrees over the whole interval.
fn straight_fit(curve: &Curve, length: f64) -> Option<Curve> {
    let Curve::BSpline(s) = curve else {
        return None;
    };
    let origin = s.control_points()[0];
    let dir = (*s.control_points().last()? - origin).unit()?;
    let line = Curve::Line(crate::geom::Line { origin, dir });
    // In the same basis the line's controls are its values at the
    // Greville abscissae. The difference lies in the convex hull of
    // the control differences, since the basis is a partition of unity.
    let p = s.degree();
    let agrees = s.control_points().iter().enumerate().all(|(i, q)| {
        let t = s.knots()[i + 1..=i + p].iter().sum::<f64>() / p as f64;
        line.eval(t).dist(*q) <= FIT
    });
    (agrees && line.eval(length).dist(*s.control_points().last()?) <= FIT).then_some(line)
}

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
        let named: Vec<_> = (0..sheets.len())
            .map(|s| {
                let plane = self
                    .face_of(s)
                    .map_or(TurnPlane::Other, |f| self.faces[f].turn_plane);
                (
                    &sheets[s],
                    titles[s].as_str(),
                    self.partial_zone(s).is_some(),
                    plane,
                )
            })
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
            Net::surface(named[r.sheet], r, halves, size, leans[k], None, &hands)
        });
        for (k, (r, made)) in regions.iter().zip(made).enumerate() {
            // Each face carries its region's number as its name until it is assembled, which may
            // reorder and merge the faces.
            let names: BTreeSet<FaceName> = [FaceName::new(name, k.to_string())].into();
            let sh = &self.sheets[r.sheet];
            let (surface, lean, drawn) = self.drawn_in(r, halves, pieces, made?, |over| {
                Net::surface(
                    named[r.sheet],
                    r,
                    halves,
                    size,
                    leans[k],
                    Some(over),
                    &hands,
                )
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

/// Regions closed by the traced curves and their shared corners.
pub(super) struct Plan<'a> {
    net: Net<'a>,
    pieces: Vec<PieceGeom>,
    halves: Vec<Half>,
    regions: Vec<Region>,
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

    pub(super) fn net(&self, side: f64) -> Result<Net<'a>> {
        Net::new(self.run, self.carve, self.body, self.sheets.clone(), side)
    }

    fn close_curves(&self, mut net: Net<'a>, rep: &mut Report) -> Result<Plan<'a>> {
        net.align_smooth_vertices()?;
        #[cfg(test)]
        {
            rep.corners.count = net.corners.len();
            rep.ends = net.curves.iter().map(|c| c.ends).collect();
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
        let (curves, corners) = (&net.curves, &net.corners);
        let made = shared::each_of(
            1,
            &net,
            (self.body, self.carve.motion),
            curves.len(),
            &|| Some(()),
            &|net, (), c| net.edge(&curves[c], curves[c].ends.map(|v| corners[v].p)),
        )?;
        let slide = matches!(self.carve.motion, Motion::Slide(_));
        let polyhedron = slide
            && net
                .faces
                .iter()
                .all(|f| matches!(f.surface, Surface::Plane(_)))
            && net.edges.iter().all(|e| matches!(e.curve, Curve::Line(_)));
        let mut pieces = Vec::new();
        for (c, made) in net.curves.iter_mut().zip(made) {
            let (mut curve, nodes, length) = made?;
            // At fixed time a straight source edge stays straight.
            // A translating cylinder grazes along rulings and the
            // isolated intersections of a grazing great circle with
            // a material circle travel with the translation.
            let straight = polyhedron
                || match c.sys {
                    Sys::On(s, Con::Tau(_)) => {
                        straight_generator(&net.sheets[s].map)
                            || slide
                                && matches!(
                                    net.sheets[s].map,
                                    SheetMap::Graze {
                                        surface: Surface::Cylinder(_),
                                        ..
                                    }
                                )
                    }
                    Sys::On(s, Con::Side(e)) => match net.sheets[s].map {
                        SheetMap::Cap { .. } => matches!(net.edges[e].curve, Curve::Line(_)),
                        SheetMap::Graze {
                            surface: Surface::Sphere(_),
                            ..
                        } => matches!((&self.carve.motion, &net.edges[e].curve),
                            (Motion::Slide(d), Curve::Circle(r)) if d.cross(r.frame.z) != Vec3::ZERO),
                        _ => false,
                    },
                    _ => false,
                };
            if straight && let Some(line) = straight_fit(&curve, length) {
                curve = line;
            }
            pieces.push(c.drawn((curve, nodes, length)));
        }
        // Check the parameters used to draw each face. At a shared
        // vertex `edge` can recover both feet of a tangent crossing.
        // Evaluate the sheets themselves: the node's spatial point
        // has already been set to the corner.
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
        let found = net.halves().and_then(|mut halves| {
            net.spherical_strips(&mut halves)?;
            net.periodic_strips(&mut halves)?;
            let regions = net.regions(&mut halves, &mut pieces)?;
            Ok((halves, regions))
        });
        let (halves, regions) = found?;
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

    fn assemble(&self, plan: Plan<'a>, name: &str, rep: &mut Report) -> Result<Brep> {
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

        rep.seconds[1] += lap(&mut clock);
        let vtol = vec![tol::LINEAR; pool.len()];
        let mut solid = sew::assemble_in(self.run, faces, &pool, &vtol, &pieces)?;
        #[cfg(test)]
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
                if let (Owner::Face(f), SheetMap::Cap { .. }) = (sh.owner, &sh.map)
                    && !(net.full_cycle() && net.plane_owner(s))
                {
                    names.extend(self.body.face(f).names.iter().cloned());
                } else {
                    names.insert(FaceName::new(name, FaceName::SIDE));
                }
            }
            #[cfg(test)]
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
        rep.seconds[2] += lap(&mut clock);
        Ok(solid)
    }
}

impl<'a> Stock<'a> {
    /// Reuse the held cap's entire chart seam, with its original pole
    /// parameters and names. The changed domain must get a fresh memo.
    fn sew_cap(&self, id: FaceId, chart: usize) -> Result<Brep> {
        let body = self.body;
        let face = body.face(id);
        let mut trims = crate::boolean::face_domain(body, id)
            .loops
            .swap_remove(chart);
        let mut pieces = Vec::new();
        let mut ids = HashMap::default();
        for (trim, &co) in trims.iter_mut().zip(&body.lp(face.loops[chart]).coedges) {
            let e = body.coedge(co).edge;
            trim.piece = *ids.entry(e).or_insert_with(|| {
                let edge = body.edge(e);
                pieces.push(PieceGeom {
                    curve: trim.curve.clone(),
                    range: edge.range,
                    v0: edge.start.index(),
                    v1: edge.end.index(),
                    tol: body.edge_tolerance(e),
                });
                pieces.len() - 1
            });
        }
        let out = OutFace {
            surface: face.surface.clone(),
            reversed: face.reversed,
            names: face.names.clone(),
            loops: vec![trims],
            memo: None,
            side: None,
        };
        let (pool, vtol): (Vec<_>, Vec<_>) = body
            .vertex_ids()
            .map(|v| (body.vertex(v).point, body.vertex_tolerance(v)))
            .unzip();
        sew::assemble_in(self.run, vec![out], &pool, &vtol, &pieces)
    }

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
    ) -> Result<Brep> {
        let mut clock = Instant::now();
        let slide = super::witness::hull::Slide::new(
            original.run,
            original.body,
            original.carve.motion,
            witness_side,
        );
        self.run.poll()?;
        let solid = {
            let traced = |stock: &Stock<'a>| -> Result<Net<'a>> {
                let mut net = stock.net(slide.as_ref().map_or(side, |s| s.step))?;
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
            rep.unresolved = net.unresolved;
            net.plane_owners()?;
            net.union_orbits()?;
            rep.seconds[0] = lap(&mut clock);
            if net.curves.is_empty() && net.whole_caps {
                // No contact divides any cap. Keep the complete
                // incident loops and names, including chart seams.
                stock.body.clone()
            } else if net.curves.is_empty()
                && let Some((id, chart)) = net.covered_cap
            {
                stock.sew_cap(id, chart)?
            } else {
                net.ensure_exposed()?;
                rep.curves = net.curves.iter().map(|c| net.title(c.sys)).collect();
                let plan = stock.close_curves(net, rep)?;
                rep.seconds[1] += lap(&mut clock);
                stock.assemble(plan, name, rep)?
            }
        };
        // Only a proof covering the entire continuous motion permits
        // the background carve here. Always check the original stock.
        let witness_side = if let Some(slide) = slide {
            let confirmed = slide.covers(original.run, &solid);
            original.run.poll()?;
            if !confirmed {
                return Err(unsupported(
                    "the endpoint hull does not confirm the traced slide",
                ));
            }
            slide.step
        } else {
            witness_side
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
        // At path angle theta, reflecting the circle's first vector
        // as in `great_frame` gives cos(theta) along the radius and
        // sign(travel) sin(theta) along the axis. The characteristic
        // parameter subtracts from theta in this meridian.
        if let Motion::Translate {
            path: Curve::Circle(c),
            range: (a, b),
        } = &sh.motion
            && let SheetMap::Graze {
                surface: Surface::Sphere(ball),
                form: ClosedForm::Great { pole, first },
                ..
            } = &sh.map
            && *pole == c.frame.z
            && *first == c.frame.x
            && c.radius > ball.radius + tol::LINEAR
            && a != b
        {
            let (sin, cos) = a.sin_cos();
            let ray = c.frame.x * cos + c.frame.y * sin;
            let frame = Frame::new(ball.frame.origin - ray * c.radius, c.frame.z, ray).ok()?;
            let travel = b - a;
            return Some((
                Surface::Torus(crate::geom::Torus {
                    frame,
                    major: c.radius,
                    minor: ball.radius,
                }),
                Self::Generator {
                    origin: Vec2::new(0., travel.signum() * a),
                    time: Vec2::new(travel, travel.abs()),
                    across: Vec2::new(0., -travel.signum()),
                },
            ));
        }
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
            } if c.frame.z.dot(axis).abs() <= crate::sweep::solid::motion::ROUNDED => {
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
        if let SheetMap::Graze {
            surface: Surface::Cylinder(c),
            ..
        } = &sh.map
        {
            // The grazing circle is fixed in body coordinates. Bound
            // its discrepancy from the proposed meridian by the centre
            // error plus the errors in the two harmonic coefficients.
            // The same rigid turn transports both circles at all times.
            let actual = pose.point(c.frame.origin + c.frame.z * sh.face_uv(Vec2::ZERO)?.y);
            let (sin, cos) = start.sin_cos();
            let x = frame.x * cos + frame.z * sin;
            let y = (frame.z * cos - frame.x * sin) * sense;
            let error = actual.dist(frame.origin + frame.x * major)
                + minor * (pose.vector(c.frame.x).dist(x) + pose.vector(c.frame.y).dist(y));
            if !error.is_finite() || error > FIT {
                return None;
            }
        }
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
    fn axial_ruling(
        sh: &ExactSheet,
        lo: f64,
        hi: f64,
        plane: TurnPlane,
    ) -> Option<(Surface, Self)> {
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
            SheetMap::Edge {
                curve: Curve::Line(l),
            } if !screw
                && l.dir.cross(axis) == Vec3::ZERO
                && l.dir.cross(axis.unit()?).norm()
                    <= crate::sweep::solid::motion::ROUNDED * l.dir.norm() =>
            {
                true
            }
            SheetMap::Graze {
                form: ClosedForm::Line { .. },
                surface: Surface::Plane(p),
                still: None,
                ..
            } if plane == TurnPlane::Axial
                || screw && p.frame.z.dot(axis).abs() <= tol::ANGULAR =>
            {
                true
            }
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
        // Under steady motion the edge or grazing line is fixed in body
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
        let aligned = moving::level_turn(t, &sh.motion);
        let axis = aligned.unwrap_or(t.frame.z);
        // Use the same level test as the traced meridians. The
        // cylinder's time coordinate below projects out precisely
        // the axial displacement bounded by level_slide.
        if aligned.is_none()
            && (tw.omega.cross(axis) != Vec3::ZERO
                || (tw.v.dot(axis) != 0.
                    && !matches!(sh.motion, Motion::Slide(d) if moving::level_slide(t, d))))
        {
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
                (&sh, "ring", false, TurnPlane::Other),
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
    fn a_translated_spheres_grazing_circle_turns_on_a_torus() {
        let center = Vec3::new(1., 2., 3.);
        let ball = crate::primitive::sphere(&Frame::WORLD.translated(center), 1., "ball").unwrap();
        for range in [(0.3, 1.2), (1.2, 0.3)] {
            let motion = Motion::Translate {
                path: Curve::Circle(crate::geom::Circle {
                    frame: Frame::new(Vec3::X, Vec3::Y, Vec3::X).unwrap(),
                    radius: 5.,
                }),
                range,
            };
            let sheets = moving::all_sheets(&ball, &motion).unwrap().unwrap();
            let (sh, (surface, chart)) = sheets
                .iter()
                .find_map(|sh| Some((sh, Chart::great_turn(sh)?)))
                .unwrap();
            assert!(matches!(surface, Surface::Torus(_)));
            for t in [0., 0.3, 0.5, 1.] {
                let at = motion.rate(t).0.point(center);
                for angle in [0., 1., 3., 5.] {
                    let q = Vec2::new(t, angle);
                    let uv = chart.to(q);
                    let p = surface.eval(uv.x, uv.y);
                    assert!(p.dist(sh.point(q).unwrap()) <= FIT);
                    assert!((p.dist(at) - 1.).abs() <= FIT);
                }
            }
        }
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
                let Some((surface, chart)) =
                    Chart::axial_ruling(&sh, sh.lo.y, sh.hi.y, TurnPlane::Other)
                else {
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
                && Chart::axial_ruling(&sh, -1., 1., TurnPlane::Other).is_some()
            {
                let far = 2. * FIT / slope;
                assert!(Chart::axial_ruling(&sh, -far, far, TurnPlane::Other).is_none());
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
