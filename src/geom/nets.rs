//! Bézier nets of a polynomial patch's derivatives: their largest points bound the derivatives
//! over the patch (the convex hull property).

use crate::{geom::Bezier, math::Vec3};

/// The net of `∂ᵢ_u ∂ⱼ_v` of a polynomial patch, per unit of the surface's parameters: its steps
/// scaled by the degree over the patch's side, `i` times across u and `j` times across v.
pub(crate) fn partial(b: &Bezier, i: usize, j: usize) -> (usize, usize, Vec<Vec3>) {
    let (mut rows, mut cols) = b.shape();
    let mut net: Vec<Vec3> = b
        .points()
        .iter()
        .map(|q| Vec3::new(q[0] / q[3], q[1] / q[3], q[2] / q[3]))
        .collect();
    let (lu, lv) = (b.hi.x - b.lo.x, b.hi.y - b.lo.y);
    for _ in 0..i {
        if rows < 2 {
            return (0, 0, Vec::new());
        }
        let f = (rows - 1) as f64 / lu;
        net = (0..rows - 1)
            .flat_map(|r| (0..cols).map(move |c| (r, c)))
            .map(|(r, c)| (net[(r + 1) * cols + c] - net[r * cols + c]) * f)
            .collect();
        rows -= 1;
    }
    for _ in 0..j {
        if cols < 2 {
            return (0, 0, Vec::new());
        }
        let f = (cols - 1) as f64 / lv;
        net = (0..rows)
            .flat_map(|r| (0..cols - 1).map(move |c| (r, c)))
            .map(|(r, c)| (net[r * cols + c + 1] - net[r * cols + c]) * f)
            .collect();
        cols -= 1;
    }
    (rows, cols, net)
}
