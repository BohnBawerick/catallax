//! Hardware interval hulls of a patch's control net. A positive-weight patch
//! lies in the hull of every part of its net, so a point or a line clear of
//! each part's hull misses the patch. These exclusions only skip exact
//! solves; nothing here claims a meeting, and no work is charged.

use super::RationalPatch;
use crate::{Point3, Vector3};
use catallax_numbers::Interval;

/// Halving depths. Each level halves only the parts that still meet the
/// target, alternating the parameter axis.
const POINT_DEPTH: u32 = 10;
const LINE_DEPTH: u32 = 8;

/// Homogeneous controls `(x w, y w, z w, w)` of a one-span patch in
/// outward-rounded intervals, stored as the carrier stores its controls.
#[derive(Clone, Debug)]
pub(super) struct Net {
    controls: Vec<[Interval; 4]>,
    count: [usize; 2],
}

fn half(a: [Interval; 4], b: [Interval; 4]) -> [Interval; 4] {
    let half = Interval::point(0.5).expect("finite");
    std::array::from_fn(|i| (a[i] + b[i]) * half)
}

/// The quotient by a strictly positive interval, rounded outward.
fn over(value: Interval, weight: Interval) -> Option<Interval> {
    if weight.lo().is_nan() || weight.lo() <= 0.0 {
        return None;
    }
    let quotients = [
        value.lo() / weight.lo(),
        value.lo() / weight.hi(),
        value.hi() / weight.lo(),
        value.hi() / weight.hi(),
    ];
    let lo = quotients.iter().copied().fold(f64::INFINITY, f64::min);
    let hi = quotients.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    Interval::new(lo.next_down(), hi.next_up())
}

impl Net {
    /// The net of a patch of one span with finite controls and strictly
    /// positive weights.
    pub(super) fn of(patch: &RationalPatch) -> Option<Self> {
        let carrier = patch.carrier();
        let count = carrier.control_count();
        let degrees = carrier.degrees();
        if count[0] != degrees[0] + 1 || count[1] != degrees[1] + 1 {
            return None;
        }
        let mut controls = Vec::with_capacity(count[0] * count[1]);
        for (point, weight) in carrier.controls().iter().zip(carrier.weights()) {
            let w = weight.approx();
            if !w.is_finite() || w.lo().is_nan() || w.lo() <= 0.0 {
                return None;
            }
            let [x, y, z] = [&point.x, &point.y, &point.z].map(|value| value.approx());
            if ![x, y, z].iter().all(Interval::is_finite) {
                return None;
            }
            controls.push([x * w, y * w, z * w, w]);
        }
        Some(Self { controls, count })
    }

    /// The two halves of the net at the middle of one parameter.
    fn halves(&self, axis: usize) -> [Self; 2] {
        let [nu, nv] = self.count;
        let (lines, length) = if axis == 0 { (nv, nu) } else { (nu, nv) };
        let at = |line: usize, k: usize| {
            if axis == 0 {
                k * nv + line
            } else {
                line * nv + k
            }
        };
        let mut lower = self.controls.clone();
        let mut upper = self.controls.clone();
        for line in 0..lines {
            let mut row: Vec<[Interval; 4]> =
                (0..length).map(|k| self.controls[at(line, k)]).collect();
            for level in 0..length {
                lower[at(line, level)] = row[0];
                upper[at(line, length - 1 - level)] = row[length - 1 - level];
                for k in 0..length - 1 - level {
                    row[k] = half(row[k], row[k + 1]);
                }
            }
        }
        [
            Self {
                controls: lower,
                count: self.count,
            },
            Self {
                controls: upper,
                count: self.count,
            },
        ]
    }

    /// The box of the affine controls, which holds the part of the patch.
    fn bounds(&self) -> Option<[Interval; 3]> {
        let mut bounds: Option<[Interval; 3]> = None;
        for control in &self.controls {
            let point = [
                over(control[0], control[3])?,
                over(control[1], control[3])?,
                over(control[2], control[3])?,
            ];
            bounds = Some(match bounds {
                None => point,
                Some(old) => std::array::from_fn(|i| old[i].hull(&point[i])),
            });
        }
        bounds
    }

    fn misses_box(&self, target: &[Interval; 3], depth: u32) -> bool {
        let Some(bounds) = self.bounds() else {
            return false;
        };
        if (0..3).any(|i| bounds[i].hi() < target[i].lo() || target[i].hi() < bounds[i].lo()) {
            return true;
        }
        depth > 0
            && self
                .halves((depth % 2) as usize)
                .iter()
                .all(|part| part.misses_box(target, depth - 1))
    }

    /// Whether every control has one strict sign of some form that vanishes
    /// on the line, given by its coefficients on `(x w, y w, z w, w)`.
    fn misses_forms(&self, forms: &[[Interval; 4]], depth: u32) -> bool {
        let side = |form: &[Interval; 4]| {
            let mut sign = None;
            for control in &self.controls {
                let value = (0..4)
                    .map(|i| control[i] * form[i])
                    .reduce(|a, b| a + b)
                    .expect("four terms");
                let next = if value.lo() > 0.0 {
                    1
                } else if value.hi() < 0.0 {
                    -1
                } else {
                    return false;
                };
                if *sign.get_or_insert(next) != next {
                    return false;
                }
            }
            true
        };
        forms.iter().any(side)
            || (depth > 0
                && self
                    .halves((depth % 2) as usize)
                    .iter()
                    .all(|part| part.misses_forms(forms, depth - 1)))
    }
}

impl RationalPatch {
    fn hull(&self) -> Option<&Net> {
        self.data.hull.get_or_init(|| Net::of(self)).as_ref()
    }

    /// Whether the hardware hulls of the control net, halved where they still
    /// meet the point's box, prove the point off the patch. `false` proves
    /// nothing.
    pub fn excludes_point(&self, point: &Point3) -> bool {
        let target = [&point.x, &point.y, &point.z].map(|value| value.approx());
        self.hull()
            .is_some_and(|net| net.misses_box(&target, POINT_DEPTH))
    }

    /// Whether the hardware hulls of the control net prove that the line
    /// through `origin` along `direction` misses the patch. `false` proves
    /// nothing.
    pub fn excludes_line(&self, origin: &Point3, direction: &Vector3) -> bool {
        let Some(net) = self.hull() else {
            return false;
        };
        let o = [&origin.x, &origin.y, &origin.z].map(|value| value.approx());
        let d = [&direction.x, &direction.y, &direction.z].map(|value| value.approx());
        // A pivot axis along which the direction is strictly nonzero.
        let Some(pivot) = (0..3)
            .filter(|&axis| !d[axis].contains_zero())
            .max_by(|&a, &b| d[a].mid().abs().total_cmp(&d[b].mid().abs()))
        else {
            return false;
        };
        let zero = Interval::point(0.0).expect("finite");
        // On the line, (x_k - o_k) d_p = (x_p - o_p) d_k for each other axis
        // k; in homogeneous terms X_k d_p - X_p d_k - w (o_k d_p - o_p d_k).
        let forms: Vec<[Interval; 4]> = (0..3)
            .filter(|&axis| axis != pivot)
            .map(|axis| {
                let mut form = [zero; 4];
                form[axis] = d[pivot];
                form[pivot] = -d[axis];
                form[3] = -(o[axis] * d[pivot] - o[pivot] * d[axis]);
                form
            })
            .collect();
        net.misses_forms(&forms, LINE_DEPTH)
    }
}
