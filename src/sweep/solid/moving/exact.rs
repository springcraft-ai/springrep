//! The exact sheets a moving body's swept solid is bounded by, each kept as its own map rather than
//! a fitted surface: a face's grazing curve carried over the motion, an edge carried over it, and
//! each face where the body stands at the motion's two ends ([`ExactSheet`]).

use super::super::trim::sheets::{
    ExactSheet, Owner, SheetMap,
    spline::{self, Boxes},
};
use super::charmap::{CharMap, ClosedForm};
use super::{
    Ctx, Span,
    funnel::{self, Charted},
    held, pole, ruled, stills, whole,
};
use crate::{
    Error, Result,
    ctx::Ctx as Run,
    geom::{Curve, Surface},
    math::Vec2,
    sweep::solid::motion::Motion,
    topo::{Brep, FaceId},
};

// The immutable data each chart reads. The trim domain's lazy
// projections stay with the caller.
struct Patch<'a> {
    id: FaceId,
    surface: &'a Surface,
    out: f64,
    still: bool,
    lo: Vec2,
    hi: Vec2,
}

/// The exact sheets of `body` carried by `motion` over the whole of it: for each face its grazing
/// curves, in closed form or solved in the boxes they are proved in, and its places at the two
/// ends; for each edge its path. A face the motion holds in its own surface throughout has one
/// place, the start's: its surface stands there at every instant. `None` where a face's curves are
/// not read.
pub(in crate::sweep::solid) fn all_sheets(
    body: &Brep,
    motion: &Motion,
) -> Result<Option<Vec<ExactSheet>>> {
    sheets(body, motion, true, false, usize::MAX)
}

#[cfg(test)]
pub(in crate::sweep::solid) fn serial_sheets(
    body: &Brep,
    motion: &Motion,
) -> Result<Option<Vec<ExactSheet>>> {
    sheets(body, motion, true, false, 1)
}

/// [`all_sheets`], those too parted at the knots of their faces ([`spline::breaks`]) that are graphs along
/// one parameter of the whole face; `None` where that parts none. Whole, such a sheet has fewer sides, and
/// is fitted where what its derivatives jump at a knot is little.
pub(in crate::sweep::solid) fn parted_sheets(
    body: &Brep,
    motion: &Motion,
) -> Result<Option<Vec<ExactSheet>>> {
    let parted = |s: &ExactSheet| {
        let of = s.solved();
        of.is_some_and(|(b, _)| !b.steep && b.sides().next().is_some())
    };
    Ok(sheets(body, motion, true, true, 1)?.filter(|s| s.iter().any(parted)))
}

/// The grazing sheets of a spline face, or an extrusion's, solved in the boxes of its funnel; `None`
/// for a face whose curves are read in closed form. An extrusion's curves have one as graphs over
/// its curve's parameter, but one that runs along the rulings is no such graph for long, and its
/// sheet runs off to infinity beside it: it is read over the rulings wherever the funnel is proved
/// a graph over them first.
///
/// Where the funnel is no graph along either parameter, a sheet is all that hangs together of where the
/// rate is steepest along one of `u`, `v` and `τ`, rising or falling: on each such part the grazing set
/// is a graph of that one over the other two, and across a side of it, where two of the slopes are as
/// steep, another goes on. Another also goes on across a knot of the face at which a graph's derivatives
/// jump ([`spline::breaks`]), and of a graph along one parameter too where `parted` says so.
fn solved(
    face: &Patch,
    motion: &Motion,
    span: (f64, f64),
    parted: bool,
) -> Result<Option<Vec<ExactSheet>>> {
    let ruled = match face.surface {
        Surface::Extrusion(_) | Surface::Cone(_) | Surface::Cylinder(_) => true,
        Surface::Nurbs(_) => false,
        _ => return Ok(None),
    };
    let uv = (face.lo, face.hi);
    let charted = funnel::charted(&Run::NONE, face.surface, uv, motion, span);
    let (steep, funnel) = match charted {
        Ok(Charted::Along(1, _)) if ruled => return Ok(None),
        // Where the angular derivative is nonzero at every zero,
        // the two harmonic branches already describe the graph.
        // Splitting their boxes at longitude zero creates a spurious end.
        Ok(Charted::Along(0, _))
            if matches!(face.surface, Surface::Cone(_) | Surface::Cylinder(_)) =>
        {
            return Ok(Some(
                [false, true]
                    .map(|minus| ExactSheet {
                        owner: Owner::Face(face.id),
                        map: SheetMap::Graze {
                            surface: face.surface.clone(),
                            out: face.out,
                            form: ClosedForm::Across { minus },
                            still: None,
                            over: None,
                        },
                        lo: Vec2::new(span.0, uv.0.y),
                        hi: Vec2::new(span.1, uv.1.y),
                        motion: motion.clone(),
                    })
                    .to_vec(),
            ));
        }
        Ok(Charted::Along(_, funnel)) => (false, funnel),
        Ok(Charted::Steepest(funnel)) => (true, funnel),
        Err(Error::Unsupported(_)) if ruled => return Ok(None),
        Err(Error::Unsupported(why)) => {
            return Err(Error::Unsupported(format!(
                "a sweep along a motion whose velocity changes on the body, of a {} face: {why}",
                face.surface.kind()
            )));
        }
        Err(e) => return Err(e),
    };
    let share = funnel::shares(uv, span);
    let mut out = Vec::new();
    let sheet = |surface: Surface, boxes: std::sync::Arc<Boxes>| {
        let at = |end: [f64; 3]| boxes.place(Vec2::new(end[0], end[1]), end[2]);
        ExactSheet {
            owner: Owner::Face(face.id),
            lo: at(boxes.lo),
            hi: at(boxes.hi),
            map: SheetMap::Graze {
                surface,
                out: face.out,
                form: ClosedForm::Solved(boxes),
                still: None,
                over: None,
            },
            motion: motion.clone(),
        }
    };
    if matches!(face.surface, Surface::Cone(_) | Surface::Cylinder(_)) {
        let ends = ([uv.0.x, uv.0.y, span.0], [uv.1.x, uv.1.y, span.1]);
        // The seam of a face that goes the whole way round is no end of its grazing set.
        let turn = spline::whole_turn(face.surface, uv.0.x, uv.1.x);
        for along in 0..3 {
            for rising in [false, true] {
                let of = |own| {
                    funnel
                        .sheets
                        .iter()
                        .filter(|s| (s.along, s.rising, s.steepest) == (along, rising, own))
                        .map(|s| (s.lo, s.hi))
                        .collect()
                };
                if steep && along < 2 {
                    if let Some(b) = Boxes::branch(along, rising, of(true), ends, share, turn) {
                        out.push(sheet(face.surface.clone(), b));
                    }
                    continue;
                }
                let parts = Boxes::parted(
                    along,
                    rising,
                    (of(true), of(false)),
                    ends,
                    (steep, share),
                    [[None; 2]; 2],
                    turn.map(spline::Seam::Periodic),
                );
                out.extend(parts.into_iter().map(|b| sheet(face.surface.clone(), b)));
            }
        }

        return Ok(Some(out));
    }
    let form = funnel::spline_form(face.surface, uv);
    let form = match (face.surface, &form) {
        (_, Some(s)) => s,
        (Surface::Nurbs(s), None) => &**s,
        _ => return Ok(None),
    };
    for (along, rising) in [0, 1, 2].into_iter().flat_map(|k| [(k, true), (k, false)]) {
        let [us, vs] = spline::breaks(form, along, (steep || parted, steep), uv).map(|knots| {
            let ends = std::iter::once(None).chain(knots.iter().map(|&t| Some(t)));
            let tops = knots.iter().map(|&t| Some(t)).chain([None]);
            ends.zip(tops).map(|(a, b)| [a, b]).collect::<Vec<_>>()
        });
        for (u, v) in us.iter().flat_map(|&u| vs.iter().map(move |&v| (u, v))) {
            let low = Vec2::new(u[0].unwrap_or(uv.0.x), v[0].unwrap_or(uv.0.y));
            let high = Vec2::new(u[1].unwrap_or(uv.1.x), v[1].unwrap_or(uv.1.y));
            // A search's boxes each lie in one of the surface's polynomial pieces.
            let within = |s: &funnel::Sheet| {
                let end = |a: Option<f64>, of: &dyn Fn(f64) -> bool| a.is_none_or(of);
                end(u[0], &|t| s.lo[0] >= t)
                    && end(u[1], &|t| s.hi[0] <= t)
                    && end(v[0], &|t| s.lo[1] >= t)
                    && end(v[1], &|t| s.hi[1] <= t)
            };
            let of = |own: bool| {
                let kept = (funnel.sheets.iter())
                    .filter(|s| (s.along, s.rising, s.steepest) == (along, rising, own));
                let kept = kept.filter(|s| within(s));
                kept.map(|s| (s.lo, s.hi)).collect()
            };
            let mut ends = ([low.x, low.y, span.0], [high.x, high.y, span.1]);
            let sets = (of(true), of(false));
            let seam = if along == 1
                && u == [None; 2]
                && v == [None; 2]
                && spline::tube(form, low.y, high.y)
            {
                (ends.0[1], ends.1[1]) = form.domain().1;
                Some(spline::Seam::Tube)
            } else {
                (along == 0 && spline::closed_rows(form, low.x, high.x))
                    .then_some(spline::Seam::Clamped)
            };
            let parts = Boxes::parted(along, rising, sets, ends, (steep, share), [u, v], seam);
            if parts.is_empty() {
                continue;
            }
            let surface = if u.iter().chain(&v).all(Option::is_none) {
                face.surface.clone()
            } else {
                Surface::Nurbs(Box::new(form.segment((low.x, high.x), (low.y, high.y))?))
            };
            out.extend(parts.into_iter().map(|b| sheet(surface.clone(), b)));
        }
    }
    Ok(Some(out))
}

/// The charts of the grazing curves of a cylinder's or a torus's face whole circles of which graze at
/// instants apart ([`pole`]); none where none do. A cylinder of which that is not told is read over its
/// circles as before.
fn round(face: &Patch, motion: &Motion) -> Result<Option<Vec<pole::Chart>>> {
    let (lo, hi) = (face.lo, face.hi);
    if ruled::paired(face.surface, motion, (lo.y, hi.y))
        || matches!(face.surface,Surface::Torus(t) if whole::across(t,motion,(lo.y,hi.y)))
    {
        return Ok(Some(
            [false, true]
                .into_iter()
                .map(|minus| {
                    (
                        ClosedForm::Across { minus },
                        None,
                        (Vec2::new(0.0, lo.y), Vec2::new(1.0, hi.y)),
                    )
                })
                .collect(),
        ));
    }
    match face.surface {
        s @ Surface::Torus(_) => pole::charts(s, face.out, (lo.x, hi.x), motion),
        s @ Surface::Cylinder(_) => match pole::charts(s, face.out, (lo.y, hi.y), motion) {
            Err(Error::Unsupported(_)) => Ok(None),
            told => told,
        },
        _ => Ok(None),
    }
}

fn sheets(
    body: &Brep,
    motion: &Motion,
    all: bool,
    parted: bool,
    most: usize,
) -> Result<Option<Vec<ExactSheet>>> {
    let sampled = stills(body, motion);
    if !all && !sampled.is_empty() {
        return Ok(None);
    }
    let span = Span {
        at: (0.0, 1.0),
        held: (false, false),
    };
    let ctx = Ctx::uncut(body, motion, span);
    let size = ctx.size;
    let patches: Vec<_> = ctx
        .faces
        .iter()
        .map(|face| Patch {
            id: face.id,
            surface: &face.surface,
            out: face.out,
            still: face.still,
            lo: face.dom.lo,
            hi: face.dom.hi,
        })
        .collect();
    let charts = |face: &Patch| -> Result<_> {
        let mut out = Vec::new();
        for tau in [0.0, 1.0] {
            if all && face.still && tau == 1.0 {
                continue;
            }
            out.push(ExactSheet {
                owner: Owner::Face(face.id),
                map: SheetMap::Cap {
                    surface: face.surface.clone(),
                    out: face.out,
                    tau,
                },
                lo: face.lo,
                hi: face.hi,
                motion: motion.clone(),
            });
        }
        if face.still {
            return Ok(Some((out, None)));
        }
        if all
            && let Surface::Revolution(r) = face.surface
            && let Curve::Ellipse(e) = &r.curve
            && r.origin == e.frame.origin
            && r.axis == e.frame.y
            && let Some(tw) = motion.steady()
            && face.lo.y >= -std::f64::consts::FRAC_PI_2 - crate::tol::ANGULAR
            && face.hi.y <= std::f64::consts::FRAC_PI_2 + crate::tol::ANGULAR
        {
            // One root per longitude if the axial speed dominates
            // the sine coefficient even at its largest magnitude.
            let h = (e.major - e.minor * e.minor / e.major).abs() * tw.omega.cross(r.axis).norm();
            if tw.at(r.origin).dot(r.axis).abs()
                > h + crate::tol::ANGULAR
                    * (tw.v.norm() + tw.omega.norm() * (r.origin.norm() + e.major))
            {
                out.push(ExactSheet {
                    owner: Owner::Face(face.id),
                    map: SheetMap::Graze {
                        surface: face.surface.clone(),
                        out: face.out,
                        form: ClosedForm::Oval,
                        still: None,
                        over: None,
                    },
                    lo: Vec2::new(0., face.lo.x),
                    hi: Vec2::new(1., face.hi.x),
                    motion: motion.clone(),
                });
                return Ok(Some((out, None)));
            }
        }
        let still = match all.then(|| motion.stands(face.surface, size)).flatten() {
            // One held at an end of the motion, or more than once, is not read.
            Some(at) => match at[..] {
                [] => None,
                [t] if (t > 0.0 && t < 1.0) || matches!(face.surface, Surface::Plane(_)) => Some(t),
                _ => return Ok(None),
            },
            None if all
                && (!matches!(face.surface, Surface::Nurbs(_) | Surface::Extrusion(_))
                    || (sampled.iter()).any(|&t| held(body, motion, size, face.id, t))) =>
            {
                return Ok(None);
            }
            None => None,
        };
        if let Some(tau) = still.filter(|&t| t > 0. && t < 1.) {
            out.push(ExactSheet {
                owner: Owner::Face(face.id),
                map: SheetMap::Cap {
                    surface: face.surface.clone(),
                    out: face.out,
                    tau,
                },
                lo: face.lo,
                hi: face.hi,
                motion: motion.clone(),
            });
        }
        if all
            && !matches!(face.surface, Surface::Cone(_) | Surface::Cylinder(_))
            && let Some(solved) = solved(face, motion, span.at, parted)?
        {
            out.extend(solved);
            return Ok(Some((out, None)));
        }
        if all && still.is_none() && ruled::apart(motion, face.surface, size) {
            let (lo, hi) = (face.lo, face.hi);
            for (form, range) in [
                (ClosedForm::Circle, (lo.x, hi.x)),
                (ClosedForm::Ruling { minus: false }, (lo.y, hi.y)),
                (ClosedForm::Ruling { minus: true }, (lo.y, hi.y)),
            ] {
                out.push(ExactSheet {
                    owner: Owner::Face(face.id),
                    map: SheetMap::Graze {
                        surface: face.surface.clone(),
                        out: face.out,
                        form,
                        still,
                        over: None,
                    },
                    lo: Vec2::new(span.at.0, range.0),
                    hi: Vec2::new(span.at.1, range.1),
                    motion: motion.clone(),
                });
            }
            return Ok(Some((out, None)));
        }
        if all
            && still.is_none()
            && let Surface::Torus(t) = face.surface
            && let Some(forms) = whole::meridians(t, (face.lo.y, face.hi.y), motion)
        {
            let range = (face.lo.y, face.hi.y);
            out.extend(forms.into_iter().map(|form| ExactSheet {
                owner: Owner::Face(face.id),
                map: SheetMap::Graze {
                    surface: face.surface.clone(),
                    out: face.out,
                    form,
                    still,
                    over: None,
                },
                lo: Vec2::new(span.at.0, range.0),
                hi: Vec2::new(span.at.1, range.1),
                motion: motion.clone(),
            }));
            return Ok(Some((out, None)));
        }
        if all
            && still.is_none()
            && let Some(charts) = round(face, motion)?
        {
            out.extend(charts.into_iter().map(|(form, over, (lo, hi))| ExactSheet {
                owner: Owner::Face(face.id),
                map: SheetMap::Graze {
                    surface: face.surface.clone(),
                    out: face.out,
                    form,
                    still,
                    over,
                },
                lo,
                hi,
                motion: motion.clone(),
            }));
            return Ok(Some((out, None)));
        }
        if all
            && still.is_none()
            && matches!(face.surface, Surface::Cone(_) | Surface::Cylinder(_))
            && let Some(charts) = solved(face, motion, span.at, parted)?
        {
            out.extend(charts);
            return Ok(Some((out, None)));
        }
        if all
            && still.is_none()
            && let Surface::Sphere(ball) = face.surface
        {
            let (pole, first) = funnel::great_frame(motion, ball.frame.origin, span.at)
                .ok_or_else(|| {
                    Error::Unsupported("a sphere whose velocity has no regular frame".into())
                })?;
            out.push(ExactSheet {
                owner: Owner::Face(face.id),
                map: SheetMap::Graze {
                    surface: face.surface.clone(),
                    out: face.out,
                    form: ClosedForm::Great { pole, first },
                    still,
                    over: None,
                },
                lo: Vec2::new(span.at.0, 0.),
                hi: Vec2::new(span.at.1, std::f64::consts::TAU),
                motion: motion.clone(),
            });
            return Ok(Some((out, None)));
        }
        Ok(Some((out, Some(still))))
    };
    // Consume errors and requests for a characteristic map in face order.
    let workers = most.min(patches.len() / super::super::carve::SHARE);
    let mut ready = if workers > 1 {
        crate::threads::map(workers, patches.len(), |f| charts(&patches[f]))
    } else {
        Vec::new()
    }
    .into_iter();
    let mut out = Vec::new();
    for (f, face) in patches.iter().enumerate() {
        let Some((own, pending)) = ready.next().unwrap_or_else(|| charts(face))? else {
            return Ok(None);
        };
        out.extend(own);
        let Some(still) = pending else { continue };
        for map in CharMap::of(&ctx, f, still)? {
            if map.held_ends() {
                return Ok(None);
            }
            let Some(form) = map.closed_form() else {
                continue;
            };
            let range = match form {
                // The line's place `x` runs from its point nearest the face's middle, so no point
                // of the face lies farther along it than the farthest corner of the face's box.
                ClosedForm::Line { center } => {
                    let (lo, hi) = (face.lo, face.hi);
                    let reach = [lo, hi, Vec2::new(lo.x, hi.y), Vec2::new(hi.x, lo.y)]
                        .iter()
                        .map(|c| (*c - center).norm())
                        .fold(0.0, f64::max);
                    (-reach, reach)
                }
                _ => map.range(),
            };
            out.push(ExactSheet {
                owner: Owner::Face(face.id),
                map: SheetMap::Graze {
                    surface: face.surface.clone(),
                    out: face.out,
                    form,
                    still,
                    over: None,
                },
                lo: Vec2::new(span.at.0, range.0),
                hi: Vec2::new(span.at.1, range.1),
                motion: motion.clone(),
            });
        }
    }
    for edge in &ctx.edges {
        if !all && !matches!(edge.curve, Curve::Line(_) | Curve::Circle(_)) {
            continue;
        }
        let (t0, t1) = (
            edge.range.0.min(edge.range.1),
            edge.range.0.max(edge.range.1),
        );
        out.push(ExactSheet {
            owner: Owner::Edge(edge.id),
            map: SheetMap::Edge {
                curve: edge.curve.clone(),
            },
            lo: Vec2::new(span.at.0, t0),
            hi: Vec2::new(span.at.1, t1),
            motion: motion.clone(),
        });
    }
    Ok(Some(out))
}
