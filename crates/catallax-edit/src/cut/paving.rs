//! The corners of a cut: which points are one corner, and which corner stands
//! on which edge.
//!
//! The cut of two solids and the cut of many faces along each other find their
//! corners the same way. A point that comes within reach of a corner is that
//! corner, and the corner's tolerance grows to cover it. Two corners that turn
//! out to be one are joined: the earlier one stands for both. This file holds
//! that rule once.

use super::boolean::JOIN;
use crate::geom::{V, dist};
use crate::solid::Vertex;

/// The corners found so far.
pub(crate) struct Paving {
    /// Every corner, in the order it was made. One that was joined to an
    /// earlier corner stays in the list.
    pub vertices: Vec<Vertex>,
    /// The corner each stands for: itself, until it is joined to an earlier one.
    stands: Vec<usize>,
}

impl Paving {
    /// The corners a cut starts from, each standing for itself.
    pub fn of(vertices: Vec<Vertex>) -> Self {
        Self {
            stands: (0..vertices.len()).collect(),
            vertices,
        }
    }

    /// The corner that stands for a corner.
    pub fn stand(&self, mut v: usize) -> usize {
        while self.stands[v] != v {
            v = self.stands[v];
        }
        v
    }

    /// Makes one corner of two: the earlier one, with a tolerance that
    /// covers the other.
    pub fn join(&mut self, a: usize, b: usize) {
        let (a, b) = (self.stand(a), self.stand(b));
        if a == b {
            return;
        }
        let (keep, gone) = (a.min(b), a.max(b));
        let gap = dist(self.vertices[keep].p, self.vertices[gone].p);
        self.widen(keep, gap + self.vertices[gone].tol);
        self.stands[gone] = keep;
    }

    /// Grows a corner's tolerance to cover a distance.
    pub fn widen(&mut self, v: usize, gap: f64) {
        self.vertices[v].tol = self.vertices[v].tol.max(gap);
    }

    /// The corner at a point: the nearest standing one within reach, widened
    /// to cover the point, or a new one.
    pub fn vertex_at(&mut self, p: V, tol: f64) -> usize {
        let mut best: Option<(f64, usize)> = None;
        for (i, v) in self.vertices.iter().enumerate() {
            if self.stands[i] != i {
                continue;
            }
            let reach = JOIN + tol + v.tol;
            // A corner further off along x alone is out of reach.
            if (v.p[0] - p[0]).abs() > reach {
                continue;
            }
            let gap = dist(v.p, p);
            if gap <= reach && best.is_none_or(|b| gap < b.0) {
                best = Some((gap, i));
            }
        }
        if let Some((gap, v)) = best {
            self.widen(v, gap);
            return v;
        }
        self.vertices.push(Vertex { p, tol });
        self.stands.push(self.vertices.len() - 1);
        self.vertices.len() - 1
    }

    /// Puts a corner on an edge, unless it is on it already. `on` holds the
    /// edge's corners by parameter, and `at` gives the edge's point at `t`.
    pub fn pave(&mut self, on: &mut Vec<(f64, usize)>, t: f64, v: usize, at: impl FnOnce() -> V) {
        let v = self.stand(v);
        if on.iter().any(|(_, w)| self.stand(*w) == v) {
            return;
        }
        let gap = dist(at(), self.vertices[v].p);
        self.widen(v, gap);
        on.push((t, v));
    }
}
