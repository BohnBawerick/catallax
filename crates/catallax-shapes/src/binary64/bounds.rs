//! Boxes along the axes.

use super::vector::{V, distance as dist, length as norm};

/// An axis-aligned box.
#[derive(Clone, Copy, Debug)]
pub struct Bounds {
    /// The corner with the least coordinates.
    pub low: V,
    /// The corner with the greatest coordinates.
    pub high: V,
}
impl Bounds {
    /// The box that holds nothing, from which boxes are grown.
    pub const EMPTY: Self = Self {
        low: [f64::INFINITY; 3],
        high: [f64::NEG_INFINITY; 3],
    };
    /// Grows the box to hold a point.
    pub fn take(&mut self, p: V) {
        for i in 0..3 {
            self.low[i] = self.low[i].min(p[i]);
            self.high[i] = self.high[i].max(p[i]);
        }
    }
    /// Grows the box to hold another box.
    pub fn join(&mut self, other: &Self) {
        if other.low[0] <= other.high[0] {
            self.take(other.low);
            self.take(other.high);
        }
    }
    /// The box widened by a distance on every side.
    pub fn grown(mut self, by: f64) -> Self {
        for i in 0..3 {
            self.low[i] -= by;
            self.high[i] += by;
        }
        self
    }
    /// Whether two boxes have a point in common.
    pub fn meets(&self, other: &Self) -> bool {
        (0..3).all(|i| self.low[i] <= other.high[i] && other.low[i] <= self.high[i])
    }
    /// The part that two boxes have in common.
    pub fn overlap(&self, other: &Self) -> Self {
        Self {
            low: std::array::from_fn(|i| self.low[i].max(other.low[i])),
            high: std::array::from_fn(|i| self.high[i].min(other.high[i])),
        }
    }
    /// The eight corners of the box.
    pub fn corners(&self) -> [V; 8] {
        std::array::from_fn(|i| {
            std::array::from_fn(|k| {
                if i >> k & 1 == 1 {
                    self.high[k]
                } else {
                    self.low[k]
                }
            })
        })
    }
    /// How far a point is from the box: nothing inside it.
    pub fn away(&self, p: V) -> f64 {
        norm(std::array::from_fn(|i| {
            (self.low[i] - p[i]).max(p[i] - self.high[i]).max(0.0)
        }))
    }
    /// Whether the point is inside the box or on it.
    pub fn holds(&self, p: V) -> bool {
        (0..3).all(|i| p[i] >= self.low[i] && p[i] <= self.high[i])
    }
    /// The length of the diagonal, and zero for an empty box.
    pub fn size(&self) -> f64 {
        if self.low[0] > self.high[0] {
            0.0
        } else {
            dist(self.low, self.high)
        }
    }
    /// The parameters of a line inside the box.
    pub fn clip(&self, origin: V, dir: V) -> Option<[f64; 2]> {
        let mut range = [f64::NEG_INFINITY, f64::INFINITY];
        for i in 0..3 {
            if dir[i].abs() < 1e-14 {
                if origin[i] < self.low[i] || origin[i] > self.high[i] {
                    return None;
                }
                continue;
            }
            let a = (self.low[i] - origin[i]) / dir[i];
            let b = (self.high[i] - origin[i]) / dir[i];
            range[0] = range[0].max(a.min(b));
            range[1] = range[1].min(a.max(b));
        }
        (range[0] <= range[1]).then_some(range)
    }
}
