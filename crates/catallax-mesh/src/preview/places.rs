//! One point for all the corners of a body that are at one place.
//!
//! Two boundaries of a face that touch, such as a hole that reaches the edge of its
//! wall, each have a corner there. Files give the two one corner or a corner each, and
//! a corner each says no more than that the boundaries are two. A face has one place for
//! both, so the drawing has one point for them, in every face that comes there.
use std::collections::BTreeMap;

use catallax_numbers::Refusal;

use super::imported::push;
use crate::{PreviewMesh, PreviewOptions};

type P = [f64; 3];

/// The corners made so far, by where they are.
pub(super) struct Places {
    low: P,
    /// How near two corners are at one place. A face is triangulated on a grid of some
    /// 2^44 lines across it, and corners nearer than a few of them can fall on one.
    near: f64,
    cells: BTreeMap<[i64; 3], Vec<usize>>,
}

impl Places {
    /// For the corners of one body.
    pub(super) fn of(corners: impl Iterator<Item = P>) -> Self {
        let mut ends = [[f64::INFINITY; 3], [f64::NEG_INFINITY; 3]];
        for corner in corners {
            for axis in 0..3 {
                ends[0][axis] = ends[0][axis].min(corner[axis]);
                ends[1][axis] = ends[1][axis].max(corner[axis]);
            }
        }
        let [low, high] = ends;
        let long = (0..3).fold(0.0f64, |long, axis| long.max(high[axis] - low[axis]));
        Self {
            low,
            near: libm::ldexp(long, -42).max(f64::MIN_POSITIVE),
            cells: BTreeMap::new(),
        }
    }

    /// The point of the mesh for a corner: that of another at its place, or a new one.
    pub(super) fn corner(
        &mut self,
        at: P,
        mesh: &mut PreviewMesh<String, String>,
        options: &PreviewOptions,
    ) -> Result<usize, Refusal> {
        #[expect(clippy::cast_possible_truncation)]
        let cell: [i64; 3] =
            std::array::from_fn(|axis| ((at[axis] - self.low[axis]) / self.near).floor() as i64);
        for beside in 0..27 {
            let by = [beside / 9 - 1, beside / 3 % 3 - 1, beside % 3 - 1];
            let cell: [i64; 3] = std::array::from_fn(|axis| cell[axis].saturating_add(by[axis]));
            let known = self.cells.get(&cell).into_iter().flatten().copied();
            let mut known = known.filter(|&known| {
                let known = mesh.positions[known];
                (0..3).all(|axis| (known[axis] - at[axis]).abs() <= self.near)
            });
            if let Some(known) = known.next() {
                return Ok(known);
            }
        }
        let made = push(mesh, at, options)?;
        self.cells.entry(cell).or_default().push(made);
        Ok(made)
    }
}
