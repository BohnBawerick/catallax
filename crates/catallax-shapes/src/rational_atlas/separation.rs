//! Separation of exact rational patches, proved from the hulls of their nets.
//!
//! A rational Bezier patch with positive weights lies in the convex hull of
//! its control points. Two hulls are apart when their boxes are, or when the
//! projections of their control points on some direction do not overlap.
//! Pairs that are not yet apart are halved by de Casteljau on the
//! homogeneous controls, which keeps that property on each half. Only
//! separation is proved; a pair that stays close is left undecided.
//!
//! The nets start from each control's cached double enclosure and are
//! carried in hardware intervals rounded outward, so the proof makes no
//! decision and charges one deadline check per pair it visits.

use super::RationalAtlas;
use crate::{BSplineCurve, PatchSectionBranch, RationalPatch};
use catallax_numbers::{Decider, Interval, Real, Refusal};

const MAX_PAIRS: usize = 1 << 16;
const MAX_DEPTH: usize = 20;

/// One rational Bezier patch's homogeneous controls in intervals, axis 1
/// fastest.
#[derive(Clone)]
pub(crate) struct Net {
    degree: [usize; 2],
    points: Vec<[Interval; 4]>,
}

struct Hull {
    points: Vec<[Interval; 3]>,
    bounds: [[f64; 2]; 3],
    normal: [Interval; 3],
}

impl Net {
    /// Encloses a homogeneous Bezier net of `degree`, `(x w, y w, z w, w)`
    /// per control, axis 1 fastest.
    pub(crate) fn enclose(degree: [usize; 2], controls: &[[Real; 4]]) -> Self {
        let points = controls
            .iter()
            .map(|control| control.each_ref().map(Real::approx))
            .collect();
        Self { degree, points }
    }

    /// The net of one single-span chart, from its stored controls.
    fn chart(patch: &RationalPatch) -> Option<Self> {
        let carrier = patch.carrier();
        let degree = carrier.degrees();
        if carrier.control_count() != degree.map(|d| d + 1) {
            return None;
        }
        let points = carrier
            .controls()
            .iter()
            .zip(carrier.weights())
            .map(|(control, weight)| {
                let weight = weight.approx();
                [
                    control.x.approx() * weight,
                    control.y.approx() * weight,
                    control.z.approx() * weight,
                    weight,
                ]
            })
            .collect();
        Some(Self { degree, points })
    }

    fn index(&self, i: usize, j: usize) -> usize {
        i * (self.degree[1] + 1) + j
    }

    fn halves(&self, axis: usize) -> [Self; 2] {
        let n = self.degree[axis];
        let mut low = self.points.clone();
        let mut high = self.points.clone();
        let half = Interval::point(0.5).expect("finite");
        for line in 0..=self.degree[1 - axis] {
            let index = |k: usize| {
                if axis == 0 {
                    self.index(k, line)
                } else {
                    self.index(line, k)
                }
            };
            let mut work: Vec<[Interval; 4]> = (0..=n).map(|k| self.points[index(k)]).collect();
            low[index(0)] = work[0];
            high[index(n)] = work[n];
            for round in 1..=n {
                for k in 0..=n - round {
                    work[k] = std::array::from_fn(|c| (work[k][c] + work[k + 1][c]) * half);
                }
                low[index(round)] = work[0];
                high[index(n - round)] = work[n - round];
            }
        }
        [low, high].map(|points| Self {
            degree: self.degree,
            points,
        })
    }

    fn hull(&self) -> Option<Hull> {
        let mut points = Vec::with_capacity(self.points.len());
        for h in &self.points {
            if h[3].lo().is_nan() || h[3].lo() <= 0.0 || !h.iter().all(Interval::is_finite) {
                return None;
            }
            points.push([h[0] / h[3], h[1] / h[3], h[2] / h[3]]);
        }
        let bounds = std::array::from_fn(|axis| {
            [
                points
                    .iter()
                    .map(|p| p[axis].lo())
                    .fold(f64::INFINITY, f64::min),
                points
                    .iter()
                    .map(|p| p[axis].hi())
                    .fold(f64::NEG_INFINITY, f64::max),
            ]
        });
        // Any fixed direction is sound; the cross product of the diagonals'
        // middles roughly follows the patch normal.
        let [m, n] = self.degree;
        let along = |a: usize, b: usize| -> [f64; 3] {
            std::array::from_fn(|c| points[b][c].mid() - points[a][c].mid())
        };
        let u = along(self.index(0, 0), self.index(m, n));
        let v = along(self.index(m, 0), self.index(0, n));
        let [x, y, z] = [
            u[1] * v[2] - u[2] * v[1],
            u[2] * v[0] - u[0] * v[2],
            u[0] * v[1] - u[1] * v[0],
        ]
        .map(|c| Interval::point(if c.is_finite() { c } else { 0.0 }));
        Some(Hull {
            points,
            bounds,
            normal: [x?, y?, z?],
        })
    }

    fn extent(hull: &Hull) -> f64 {
        hull.bounds
            .iter()
            .map(|[lo, hi]| hi - lo)
            .fold(0.0, f64::max)
    }
}

fn apart(a: &Hull, b: &Hull) -> bool {
    if (0..3)
        .any(|axis| a.bounds[axis][1] < b.bounds[axis][0] || b.bounds[axis][1] < a.bounds[axis][0])
    {
        return true;
    }
    [&a.normal, &b.normal].into_iter().any(|direction| {
        let project = |points: &[[Interval; 3]]| -> [f64; 2] {
            let values: Vec<Interval> = points
                .iter()
                .map(|p| p[0] * direction[0] + p[1] * direction[1] + p[2] * direction[2])
                .collect();
            [
                values
                    .iter()
                    .map(Interval::lo)
                    .fold(f64::INFINITY, f64::min),
                values
                    .iter()
                    .map(Interval::hi)
                    .fold(f64::NEG_INFINITY, f64::max),
            ]
        };
        let [alo, ahi] = project(&a.points);
        let [blo, bhi] = project(&b.points);
        ahi < blo || bhi < alo
    })
}

/// Whether every patch of `first` is proved apart from every patch of
/// `second`. `false` means only that no separation was proved.
pub(crate) fn nets_apart(
    first: &[Net],
    second: &[Net],
    dec: &mut Decider,
) -> Result<bool, Refusal> {
    let mut pending: Vec<(Net, Net, usize)> = Vec::new();
    for a in first {
        for b in second {
            pending.push((a.clone(), b.clone(), 0));
        }
    }
    let mut visited = 0;
    while let Some((a, b, depth)) = pending.pop() {
        dec.check_deadline()?;
        visited += 1;
        if visited > MAX_PAIRS || depth > MAX_DEPTH {
            return Ok(false);
        }
        let (Some(ha), Some(hb)) = (a.hull(), b.hull()) else {
            return Ok(false);
        };
        if apart(&ha, &hb) {
            continue;
        }
        // Halve the larger hull along its longer parameter direction.
        let (larger, smaller, first_is_larger) = if Net::extent(&ha) >= Net::extent(&hb) {
            (a, b, true)
        } else {
            (b, a, false)
        };
        let axis = usize::from(larger.degree[1] > larger.degree[0] || depth % 2 == 1);
        let axis = if larger.degree[axis] == 0 {
            1 - axis
        } else {
            axis
        };
        for part in larger.halves(axis) {
            if first_is_larger {
                pending.push((part, smaller.clone(), depth + 1));
            } else {
                pending.push((smaller.clone(), part, depth + 1));
            }
        }
    }
    Ok(true)
}

impl RationalAtlas {
    fn nets(&self) -> Option<Vec<Net>> {
        self.charts()
            .iter()
            .map(|chart| Net::chart(chart.patch()))
            .collect()
    }

    /// Whether no point of this atlas is a point of `other`, proved from the
    /// convex hulls of their chart nets, halved where they stay close.
    /// `false` means only that no separation was proved.
    pub fn proves_apart_from(&self, other: &Self, dec: &mut Decider) -> Result<bool, Refusal> {
        let (Some(first), Some(second)) = (self.nets(), other.nets()) else {
            return Ok(false);
        };
        nets_apart(&first, &second, dec)
    }

    /// Whether no point of `curve` lies on this atlas, proved from the hulls
    /// of the curve's Bezier spans against the chart nets, halved where they
    /// stay close. `false` means only that no separation was proved.
    pub fn proves_apart_from_curve(
        &self,
        curve: &BSplineCurve,
        dec: &mut Decider,
    ) -> Result<bool, Refusal> {
        let Some(second) = self.nets() else {
            return Ok(false);
        };
        let mut first = Vec::new();
        for (span, _) in curve.spans() {
            let controls = curve.span_bezier_controls(span, dec)?;
            first.push(Net::enclose([controls.len() - 1, 0], &controls));
        }
        nets_apart(&first, &second, dec)
    }
}

impl PatchSectionBranch {
    /// Whether no point of this branch lies on `atlas`, proved from the
    /// hulls of the branch's cells, each its chart restricted to the cell,
    /// against the atlas's chart nets. `false` means only that no separation
    /// was proved.
    pub fn proves_apart_from_atlas(
        &self,
        atlas: &RationalAtlas,
        dec: &mut Decider,
    ) -> Result<bool, Refusal> {
        let Some(second) = atlas.nets() else {
            return Ok(false);
        };
        let first: Vec<Net> = self
            .cell_nets(dec)?
            .into_iter()
            .map(|(degree, controls)| Net::enclose(degree, &controls))
            .collect();
        nets_apart(&first, &second, dec)
    }
}
