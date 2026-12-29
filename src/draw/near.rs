//! Which strokes of a drawing come near each other.

use super::Box2;
use crate::{
    math::{Aabb, Point3, Vec2},
    mesh::bvh::Bvh,
};

/// The strokes of a drawing by their boxes.
pub(super) struct NearStrokes<'a> {
    boxes: &'a [Option<Box2>],
    /// Over the boxes of the strokes `boxed`, flat in the plane of the drawing.
    tree: Bvh,
    boxed: Vec<usize>,
    /// The strokes without a box, which may be anywhere.
    unbounded: Vec<usize>,
}

impl<'a> NearStrokes<'a> {
    pub(super) fn new(boxes: &'a [Option<Box2>]) -> Self {
        let (boxed, unbounded) = (0..boxes.len()).partition(|&i| boxes[i].is_some());
        Self {
            boxes,
            tree: Bvh::of_boxes(boxes.iter().flatten().map(flat_box).collect()),
            boxed,
            unbounded,
        }
    }

    /// Sets `out` to the strokes other than `i` whose boxes meet its box, or that have none, in
    /// order: all others if it has none.
    pub(super) fn of(&self, i: usize, out: &mut Vec<usize>) {
        match &self.boxes[i] {
            Some(own) => {
                self.tree.query(&flat_box(own), out);
                for k in &mut *out {
                    *k = self.boxed[*k];
                }
                out.extend(&self.unbounded);
                out.sort_unstable();
            }
            None => {
                out.clear();
                out.extend(0..self.boxes.len());
            }
        }
        out.retain(|&j| j != i);
    }
}

fn flat_box(b: &Box2) -> Aabb {
    let [min, max] = [b.min, b.max].map(|q| Point3::new(q.x, q.y, 0.0));
    Aabb { min, max }
}

/// Calls `visit(i, j)` once for every unordered pair `i < j` whose boxes meet, or where at least
/// one stroke has no box.
pub(super) fn for_each_pair<E>(
    boxes: &[Option<Box2>],
    mut visit: impl FnMut(usize, usize) -> Result<(), E>,
) -> Result<(), E> {
    let mut entries: Vec<(Box2, usize)> = Vec::with_capacity(boxes.len());
    let mut unbounded: Vec<usize> = Vec::new();
    let mut whole = Box2::EMPTY;
    let (mut sum_dx, mut sum_dy) = (0.0, 0.0);
    for (i, b) in boxes.iter().enumerate() {
        match *b {
            Some(bb) => {
                whole.add(bb.min);
                whole.add(bb.max);
                sum_dx += bb.max.x - bb.min.x;
                sum_dy += bb.max.y - bb.min.y;
                entries.push((bb, i));
            }
            None => unbounded.push(i),
        }
    }
    let span_x = whole.max.x - whole.min.x;
    let span_y = whole.max.y - whole.min.y;
    // Sweep along whichever axis has narrower boxes relative to the scene's span.
    if sum_dy * span_x < sum_dx * span_y {
        for (b, _) in &mut entries {
            *b = Box2 {
                min: Vec2::new(b.min.y, b.min.x),
                max: Vec2::new(b.max.y, b.max.x),
            };
        }
    }
    entries.sort_unstable_by(|a, b| a.0.min.x.total_cmp(&b.0.min.x));
    for a in 0..entries.len() {
        let (ba, ia) = entries[a];
        for &(bb, ib) in &entries[a + 1..] {
            if bb.min.x > ba.max.x {
                break;
            }
            if ba.min.y <= bb.max.y && bb.min.y <= ba.max.y {
                let (i, j) = if ia < ib { (ia, ib) } else { (ib, ia) };
                visit(i, j)?;
            }
        }
    }
    for &u in &unbounded {
        for &(_, b) in &entries {
            let (i, j) = if u < b { (u, b) } else { (b, u) };
            visit(i, j)?;
        }
    }
    for a in 0..unbounded.len() {
        let ia = unbounded[a];
        for &ib in &unbounded[a + 1..] {
            visit(ia, ib)?;
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn found(boxes: &[Option<Box2>]) -> Vec<Vec<usize>> {
        let near = NearStrokes::new(boxes);
        let mut out = Vec::new();
        let of = |i| {
            near.of(i, &mut out);
            out.clone()
        };
        (0..boxes.len()).map(of).collect()
    }

    fn pairs(boxes: &[Option<Box2>]) -> Vec<(usize, usize)> {
        let mut out = Vec::new();
        let Ok(()) = for_each_pair::<std::convert::Infallible>(boxes, |i, j| {
            assert!(i < j);
            out.push((i, j));
            Ok(())
        });
        out.sort_unstable();
        out
    }

    #[test]
    fn the_strokes_found_are_those_that_trying_every_pair_finds() {
        // Squares of side 1.5 at the points of a grid, so that each meets its eight neighbors,
        // among bars across all of it and strokes that may be anywhere.
        let square = |k: usize| {
            let min = Vec2::new((k % 20) as f64, (k / 20) as f64);
            let side = Vec2::new(1.5, 1.5);
            Some(Box2 {
                min,
                max: min + side,
            })
        };
        let mut boxes: Vec<_> = (0..400).map(square).collect();
        boxes[57] = None;
        boxes[211] = Some(Box2 {
            min: Vec2::new(-5.0, 7.75),
            max: Vec2::new(30.0, 7.75),
        });
        boxes[399] = None;
        let meet = |a: Box2, b: Box2| {
            let apart = |a: Box2, b: Box2| a.max.x < b.min.x || a.max.y < b.min.y;
            !apart(a, b) && !apart(b, a)
        };
        let every = |i: usize| -> Vec<usize> {
            let near = |j: &usize| boxes[i].zip(boxes[*j]).is_none_or(|(a, b)| meet(a, b));
            (0..400).filter(|j| *j != i).filter(near).collect()
        };
        let mut expected_pairs = Vec::new();
        for (i, near) in found(&boxes).into_iter().enumerate() {
            let want = every(i);
            assert_eq!(near, want, "stroke {i}");
            expected_pairs.extend(want.into_iter().filter(|&j| j > i).map(|j| (i, j)));
        }
        assert_eq!(pairs(&boxes), expected_pairs);
    }

    #[test]
    fn a_drawing_of_no_stroke_or_only_unbounded_ones_is_searched_too() {
        assert!(found(&[]).is_empty());
        assert!(pairs(&[]).is_empty());
        assert_eq!(found(&[None, None, None]), [[1, 2], [0, 2], [0, 1]]);
        assert_eq!(pairs(&[None, None, None]), [(0, 1), (0, 2), (1, 2)]);
    }

    #[test]
    fn for_each_pair_sweeps_the_narrower_axis() {
        // Wide horizontal bars stacked in y with strictly decreasing min.x so sweeping x visits
        // pairs in descending order while sweeping y visits them in ascending order.
        let strip: Vec<_> = (0..60)
            .map(|k| {
                Some(Box2 {
                    min: Vec2::new(10.0 - 0.01 * k as f64, k as f64),
                    max: Vec2::new(100.0, k as f64 + 1.25),
                })
            })
            .collect();
        let mut seen = Vec::new();
        let Ok(()) = for_each_pair::<std::convert::Infallible>(&strip, |i, j| {
            seen.push((i, j));
            Ok(())
        });
        let want: Vec<_> = (0..59).map(|k| (k, k + 1)).collect();
        assert_eq!(seen, want);
    }
}
