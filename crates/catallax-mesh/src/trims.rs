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
//! This ends where the edges of the face keep a distance from each other away
//! from their common ends, and part there at an angle. Each split leaves a
//! quarter of the chord's deviation, so after finitely many splits no deviation
//! reaches another edge. Edges that leave a common end with one tangent are not
//! covered: the vertex and work limits stop a face that cannot be had there. A facet beside a chord turns from the surface by about the
//! chord's deviation over the facet's height, plus the turn of the surface over
//! the facet. A face asks for a split only while the first of these alone could
//! take the allowance, and puts a point nearer to the chord otherwise.

use std::{
    cell::RefCell,
    collections::{BTreeMap, BTreeSet},
};

use catallax_numbers::{Decider, Refusal};
use catallax_shapes::Surface;
use catallax_topology::{EdgeId, FaceId, Loop, LoopId, Model};

use crate::{
    chart::Chart,
    edges::{Boundaries, OwnedChord, Owners},
};

/// Chords one face asks to have split before it is built again.
#[derive(Default)]
pub(crate) struct Wishes<'a> {
    owners: Option<&'a Owners>,
    chords: RefCell<BTreeSet<OwnedChord>>,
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
        let Some(&(edge, _)) = self.owners.and_then(|owners| owners.get(&pair)) else {
            return false;
        };
        self.chords.borrow_mut().insert((edge, pair));
        true
    }

    /// How far at most the edge of a chord runs from it, for a chord of a curved
    /// edge.
    pub(crate) fn reach(&self, a: usize, b: usize) -> Option<f64> {
        let pair = [a.min(b), a.max(b)];
        let &(_, reach) = self.owners?.get(&pair)?;
        Some(reach)
    }

    /// The chords to split after a face could not be built. A face that names
    /// none may still have chords that do not nest as its edges do, such as a
    /// small hole behind a chord of the outline, or that leave it no room. Every
    /// chord that another sample of its border may lie behind is split then.
    pub(crate) fn take(
        &self,
        model: &Model,
        face: FaceId,
        boundaries: &Boundaries,
        dec: &mut Decider,
    ) -> Result<BTreeSet<OwnedChord>, Refusal> {
        let mut chords = self.chords.take();
        if chords.is_empty() {
            let near = near_chords(model, face, boundaries, dec)?;
            chords.extend(near.into_iter().map(|(chord, _)| chord));
        }
        Ok(chords)
    }
}

/// Chords to split before a face on a ball or a tube is built.
///
/// A border whose samples lie on the wrong side of its own chords turns inside
/// out. Elsewhere the face then runs off its chart and is refused. On a surface
/// closed both ways the rest of it is as good a face as the one asked for, so
/// there each loop needs one chord known to have its face on the right side.
/// That is a chord with no sample in its reach, whose own ends lie in the reach
/// of no other. The loop crosses nothing, so its other chords follow this one.
pub(crate) fn untrusted_chords(
    model: &Model,
    face: FaceId,
    boundaries: &Boundaries,
    dec: &mut Decider,
) -> Result<BTreeSet<OwnedChord>, Refusal> {
    let mut split = BTreeSet::new();
    let surface = model.geom().surface(model.face(face).surface);
    if !matches!(surface, Surface::Sphere(_) | Surface::Torus(_)) {
        return Ok(split);
    }
    let near = near_chords(model, face, boundaries, dec)?;
    if near.is_empty() {
        return Ok(split);
    }
    let hidden: BTreeSet<usize> = near.iter().map(|&(_, sample)| sample).collect();
    let near: BTreeSet<OwnedChord> = near.into_iter().map(|(chord, _)| chord).collect();
    for &boundary in &model.face(face).loops {
        let own = loop_chords(model, boundary, boundaries);
        let trusted = own.iter().any(|&(edge, [a, b])| {
            !near.contains(&(edge, [a.min(b), a.max(b)]))
                && !hidden.contains(&a)
                && !hidden.contains(&b)
        });
        if !trusted {
            split.extend(
                (own.into_iter())
                    .map(|(edge, [a, b])| (edge, [a.min(b), a.max(b)]))
                    .filter(|chord| near.contains(chord)),
            );
        }
    }
    Ok(split)
}

/// The chords of a loop with their edges, in the direction of each edge.
fn loop_chords(model: &Model, boundary: LoopId, boundaries: &Boundaries) -> Vec<OwnedChord> {
    let mut chords = Vec::new();
    if let Loop::Coedges(uses) = model.loop_(boundary) {
        for &coedge in uses {
            let id = model.coedge(coedge).edge;
            let edge = &boundaries.mesh.edges[boundaries.edges[&id]];
            chords.extend(
                edge.vertices
                    .windows(2)
                    .map(|ends| (id, [ends[0], ends[1]])),
            );
        }
    }
    chords
}

/// The chords of a face's border with each other sample of it that lies no
/// further off than the edge may run from the chord.
fn near_chords(
    model: &Model,
    face: FaceId,
    boundaries: &Boundaries,
    dec: &mut Decider,
) -> Result<Vec<(OwnedChord, usize)>, Refusal> {
    let positions = &boundaries.mesh.positions;
    let chords: Vec<_> = (model.face(face).loops.iter())
        .flat_map(|&boundary| loop_chords(model, boundary, boundaries))
        .collect();
    let mut samples: Vec<usize> = chords.iter().flat_map(|(_, ends)| *ends).collect();
    samples.sort_unstable();
    samples.dedup();
    // Along the longest side of the border, so that few samples share a height.
    let axis = (0..3)
        .map(|axis| {
            let along = || samples.iter().map(|&sample| positions[sample][axis]);
            let low = along().fold(f64::INFINITY, f64::min);
            (along().fold(f64::NEG_INFINITY, f64::max) - low, axis)
        })
        .max_by(|a, b| a.0.total_cmp(&b.0))
        .map_or(0, |(_, axis)| axis);
    samples.sort_by(|&a, &b| positions[a][axis].total_cmp(&positions[b][axis]));
    let mut near = Vec::new();
    for (_, [a, b]) in chords {
        let pair = [a.min(b), a.max(b)];
        let Some(&(edge, reach)) = boundaries.owners.get(&pair) else {
            continue;
        };
        let ends = [positions[a], positions[b]];
        let low = ends[0][axis].min(ends[1][axis]) - reach;
        let high = ends[0][axis].max(ends[1][axis]) + reach;
        let first = samples.partition_point(|&sample| positions[sample][axis] < low);
        for &sample in &samples[first..] {
            dec.charge_traversal(1)?;
            if positions[sample][axis] > high {
                break;
            }
            if sample != a && sample != b && off_segment(positions[sample], ends) <= reach {
                near.push(((edge, pair), sample));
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
