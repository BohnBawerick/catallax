//! Lines across a chart where its surface turns sharply.
//!
//! A file can have one surface with corners in it: a profile of straight pieces
//! turned about an axis, or a spline patch folded at a knot. A triangle that lies
//! across such a line cuts the corner off. A finer one does too, and is off the
//! surface by more than the chord target until it is about as small as that itself,
//! all along the line. No point beside the line cures it, only points on it.
//!
//! So the line is made of sides of triangles. Each is a constraint of the
//! triangulation: in a chart that is far longer one way than the other, the nearest
//! points would else be joined across the line however dense it is. A modeller cuts
//! such a surface into faces there (OpenCASCADE's `ShapeUpgrade`, "divide
//! continuity"); a drawing needs only the sides.
use spade::{Triangulation, handles::FixedVertexHandle};

use super::imported::{Cdt, on_trim};

type Uv = [f64; 2];

/// One line, at a place along one axis of the chart.
pub(super) struct Crease {
    pub axis: usize,
    pub at: f64,
    /// Its points in the triangulation, in order along it.
    points: Vec<(f64, FixedVertexHandle)>,
}

/// Makes the way between two points a side for good, if no trim is between them.
/// Whether it was a side before, or is none now.
fn join(cdt: &mut Cdt, [a, b]: [FixedVertexHandle; 2]) -> bool {
    let side = cdt.get_edge_from_neighbors(a, b);
    let [is_side, held] = [
        side.is_some(),
        side.is_some_and(|side| side.is_constraint_edge()),
    ];
    if held || !cdt.can_add_constraint(a, b) {
        return true;
    }
    cdt.add_constraint(a, b);
    is_side
}

impl Crease {
    /// The line with the points the face's boundary has on it.
    pub(super) fn new(axis: usize, at: f64, cdt: &mut Cdt) -> Self {
        let mut points: Vec<(f64, FixedVertexHandle)> = cdt
            .vertices()
            .filter(|vertex| vertex.data().uv[axis] - at == 0.0)
            .map(|vertex| (vertex.data().uv[1 - axis], vertex.fix()))
            .collect();
        points.sort_by(|a, b| a.0.total_cmp(&b.0));
        for pair in points.windows(2) {
            join(cdt, [pair[0].1, pair[1].1]);
        }
        Self { axis, at, points }
    }

    /// Whether a place is on the line.
    fn has(&self, uv: Uv) -> bool {
        uv[self.axis] - self.at == 0.0
    }

    /// Whether a trim runs along the line at a place on it. The face has that side
    /// already, to its rounding.
    pub(super) fn trimmed(&self, uv: Uv, cdt: &Cdt) -> bool {
        let next = self.next(uv);
        self.has(uv)
            && next > 0
            && next < self.points.len()
            && cdt
                .get_edge_from_neighbors(self.points[next - 1].1, self.points[next].1)
                .is_some_and(|side| on_trim(&side))
    }

    fn next(&self, uv: Uv) -> usize {
        self.points
            .partition_point(|(along, _)| *along < uv[1 - self.axis])
    }

    /// Joins a new point to those beside it, if it is on the line. Whether no triangle
    /// changed by that.
    pub(super) fn take(&mut self, vertex: FixedVertexHandle, cdt: &mut Cdt) -> bool {
        let uv = cdt.vertex(vertex).data().uv;
        if !self.has(uv) {
            return true;
        }
        let mut same = true;
        let next = self.next(uv);
        let before = next.checked_sub(1).map(|before| self.points[before].1);
        let after = self.points.get(next).map(|(_, after)| *after);
        for other in before.into_iter().chain(after) {
            if other != vertex {
                same &= join(cdt, [vertex, other]);
            }
        }
        self.points.insert(next, (uv[1 - self.axis], vertex));
        same
    }
}
