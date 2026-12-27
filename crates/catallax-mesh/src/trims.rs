//! What a face's border needs of its shared edges.
//!
//! A face is triangulated between the polylines of its edges. They stand for
//! the exact border when one can be moved onto the other without passing over a
//! sample of any edge. Moving each chord straight onto its curve does that when
//! no other sample lies within the chord's deviation and no two chords meet.
//! Where that fails, or where a chord lies too far off the surface for the
//! facets beside it to face as they must, the face asks for the chord to be
//! split. The body then samples that edge again for both its faces.
//!
//! This ends for every valid face. Edges of a valid face keep a distance from
//! each other away from their common ends, while each split leaves a quarter of
//! the chord's deviation, so after finitely many splits no deviation reaches
//! another edge. A facet beside a chord turns from the surface by about the
//! chord's deviation over the facet's height, plus the turn of the surface over
//! the facet. A face asks for a split only while the first of these alone could
//! take the allowance, and puts a point nearer to the chord otherwise.

use std::{
    cell::{Cell, RefCell},
    collections::{BTreeMap, BTreeSet},
};

use catallax_numbers::{Decider, Refusal};
use catallax_shapes::Surface;
use catallax_topology::{EdgeId, FaceId, Loop, Model};

use crate::{
    chart::Chart,
    edges::{Boundaries, Owners},
};

/// Chords one face asks to have split before it is built again.
#[derive(Default)]
pub(crate) struct Wishes<'a> {
    owners: Option<&'a Owners>,
    chords: RefCell<BTreeSet<[usize; 2]>>,
    /// The chords bound no region on the side the edges say.
    tangled: Cell<bool>,
}

impl<'a> Wishes<'a> {
    pub(crate) fn new(owners: &'a Owners) -> Self {
        Self {
            owners: Some(owners),
            ..Self::default()
        }
    }

    /// Asks for a chord to be split. False when its edge cannot be sampled
    /// more finely, such as a straight one.
    pub(crate) fn split(&self, a: usize, b: usize) -> bool {
        let pair = [a.min(b), a.max(b)];
        let owned = self.owners.is_some_and(|owners| owners.contains_key(&pair));
        if owned {
            self.chords.borrow_mut().insert(pair);
        }
        owned
    }

    pub(crate) fn tangle(&self) {
        self.tangled.set(true);
    }

    /// The chords to split. A tangled face names every chord that another
    /// sample of its border may lie behind.
    pub(crate) fn take(
        &self,
        model: &Model,
        face: FaceId,
        boundaries: &Boundaries,
        dec: &mut Decider,
    ) -> Result<BTreeSet<[usize; 2]>, Refusal> {
        let mut chords = self.chords.take();
        if self.tangled.take() {
            chords.extend(near_chords(model, face, boundaries, dec)?);
        }
        Ok(chords)
    }
}

fn chords(model: &Model, face: FaceId, boundaries: &Boundaries) -> Vec<[usize; 2]> {
    let mut chords = Vec::new();
    for &boundary in &model.face(face).loops {
        if let Loop::Coedges(uses) = model.loop_(boundary) {
            for &coedge in uses {
                let edge = &boundaries.mesh.edges[boundaries.edges[&model.coedge(coedge).edge]];
                chords.extend(edge.vertices.windows(2).map(|ends| [ends[0], ends[1]]));
            }
        }
    }
    chords
}

fn near_chords(
    model: &Model,
    face: FaceId,
    boundaries: &Boundaries,
    dec: &mut Decider,
) -> Result<Vec<[usize; 2]>, Refusal> {
    let positions = &boundaries.mesh.positions;
    let chords = chords(model, face, boundaries);
    let mut samples: Vec<usize> = chords.iter().flatten().copied().collect();
    samples.sort_unstable();
    samples.dedup();
    samples.sort_by(|&a, &b| positions[a][0].total_cmp(&positions[b][0]));
    let mut near = Vec::new();
    for [a, b] in chords {
        let pair = [a.min(b), a.max(b)];
        let Some(&(_, reach)) = boundaries.owners.get(&pair) else {
            continue;
        };
        let ends = [positions[a], positions[b]];
        let low = ends[0][0].min(ends[1][0]) - reach;
        let high = ends[0][0].max(ends[1][0]) + reach;
        let first = samples.partition_point(|&sample| positions[sample][0] < low);
        for &sample in &samples[first..] {
            dec.charge_traversal(1)?;
            if positions[sample][0] > high {
                break;
            }
            if sample != a && sample != b && off_segment(positions[sample], ends) <= reach {
                near.push(pair);
                break;
            }
        }
    }
    Ok(near)
}

fn off_segment(p: [f64; 3], [a, b]: [[f64; 3]; 2]) -> f64 {
    let along: [f64; 3] = std::array::from_fn(|i| b[i] - a[i]);
    let from: [f64; 3] = std::array::from_fn(|i| p[i] - a[i]);
    let dot = |u: [f64; 3], v: [f64; 3]| u[0] * v[0] + u[1] * v[1] + u[2] * v[2];
    let length = dot(along, along);
    let t = if length > 0.0 {
        (dot(from, along) / length).clamp(0.0, 1.0)
    } else {
        0.0
    };
    let off: [f64; 3] = std::array::from_fn(|i| from[i] - t * along[i]);
    libm::sqrt(dot(off, off))
}

/// Gives the samples of an edge that runs along a chart line one value of the
/// parameter it keeps.
///
/// The samples are rounded points, and projecting them back scatters that
/// parameter by the rounding. A straight border then turns by a last digit at
/// every sample, which leaves slivers between it and its own chords that hold
/// no point of the chart. Values that differ by no more than the rounding of
/// the points say nothing of the edge, so the whole run takes one of them. Each
/// sample's distance from the surface is still measured where it is placed.
pub(crate) fn settle(model: &Model, face: FaceId, chart: &mut Chart, boundaries: &Boundaries) {
    chart.settled.clear();
    if chart.spline().is_some() || matches!(chart.surface, Surface::Plane(_)) {
        return;
    }
    let positions = &boundaries.mesh.positions;
    let mut runs: [Vec<BTreeMap<usize, f64>>; 2] = [Vec::new(), Vec::new()];
    let mut noise = [0.0_f64; 2];
    for &boundary in &model.face(face).loops {
        let Loop::Coedges(uses) = model.loop_(boundary) else {
            continue;
        };
        for &coedge in uses {
            let edge: EdgeId = model.coedge(coedge).edge;
            let samples = &boundaries.mesh.edges[boundaries.edges[&edge]].vertices;
            let own = chart.rounding(samples.iter().map(|&i| positions[i]));
            let uvs: Vec<_> = samples.iter().map(|&i| chart.whole(positions[i])).collect();
            for axis in 0..2 {
                noise[axis] = noise[axis].max(own[axis]);
                let run: BTreeMap<_, _> = samples
                    .iter()
                    .zip(&uvs)
                    .map(|(&sample, uv)| (sample, uv[axis]))
                    .collect();
                if spread(chart, axis, run.values().copied()) <= 2.0 * own[axis] {
                    join(&mut runs[axis], run);
                }
            }
        }
    }
    for axis in 0..2 {
        for run in &runs[axis] {
            if spread(chart, axis, run.values().copied()) > 2.0 * noise[axis] {
                continue;
            }
            let (_, &value) = run.first_key_value().expect("a sampled edge");
            for (&sample, &own) in run {
                let settled = value + turns(chart, axis, own - value);
                chart.settled.entry(sample).or_default()[axis] = Some(settled);
            }
        }
    }
}

/// Whole turns in a difference of an angular parameter.
fn turns(chart: &Chart, axis: usize, difference: f64) -> f64 {
    if chart.angular(axis) {
        libm::round(difference)
    } else {
        0.0
    }
}

fn spread(chart: &Chart, axis: usize, mut values: impl Iterator<Item = f64>) -> f64 {
    let Some(first) = values.next() else {
        return 0.0;
    };
    let (mut low, mut high) = (0.0_f64, 0.0_f64);
    for value in values {
        let off = value - first - turns(chart, axis, value - first);
        low = low.min(off);
        high = high.max(off);
    }
    high - low
}

/// Adds a run to those it shares a sample with.
fn join(runs: &mut Vec<BTreeMap<usize, f64>>, mut run: BTreeMap<usize, f64>) {
    let mut apart = Vec::with_capacity(runs.len() + 1);
    for other in runs.drain(..) {
        if other.keys().any(|sample| run.contains_key(sample)) {
            run.extend(other);
        } else {
            apart.push(other);
        }
    }
    apart.push(run);
    *runs = apart;
}
