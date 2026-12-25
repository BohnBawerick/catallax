//! Which faces bound which piece of material.
//!
//! A solid is any number of pieces, each an outer shell with any number of
//! hollows (ISO 10303-42, `brep_with_voids`). A shell is what its shared edges
//! join. Where a body has one shell there is nothing more to say. Otherwise the
//! shells must keep clear of each other, and each must lie where its side says:
//! an outer shell in the open, a hollow in material.
//!
//! Clearance is decided on whole faces. Each is covered by patches that lie in
//! the convex hull of a few points, and two patches with a plane between them
//! are apart; what is not apart is halved. So two walls that cross are found
//! wherever they cross, not only at an edge.
//!
//! Once no shell crosses another, one point decides where a whole shell lies.
//! It is placed by the signed crossings of a ray with the other shells. A ray
//! that grazes a face or runs near an edge is not counted, and two rays must
//! agree.

use std::collections::BTreeMap;

use catallax_numbers::{Decider, Rational, Refusal};
use catallax_shapes::{Curve, Surface};

use super::gap::{FramedCurve, FramedSurface, FramedUvCurve};
use super::{NumericalDefinition, bad, native::Index, outline, tolerance::BodyFrame};
use crate::{BodyKind, Sense};

type V2 = [f64; 2];
type V3 = [f64; 3];
type Rect = [V2; 2];

/// The faces of each shell of each piece of material, a piece's outer shell
/// first.
pub(super) type Lumps = Vec<Vec<Vec<usize>>>;

/// Straight steps to a curved run of a boundary, for each of its spans.
const STEPS: usize = 32;
/// The size of patches past which two shells are not told apart, as a share of
/// how clear of each other they must be.
const LEAF: f64 = 0.125;
/// The narrowest patch a ray is followed to, as a share of the body.
const RAY_LEAF: f64 = 1e-8;
/// A ray counts only where it meets a face at more than about a degree.
const GRAZING: f64 = 0.02;
/// Binary64 steps to a unit of work, as for a display sample.
const STEPS_PER_UNIT: u64 = 64;

/// Directions with no relation to each other or to the axes of a part.
const DIRECTIONS: [V3; 12] = [
    [0.532_4, 0.271_8, 0.801_6],
    [-0.311_9, 0.842_7, 0.438_8],
    [0.713_2, -0.612_4, 0.340_9],
    [-0.223_6, -0.417_1, -0.880_9],
    [0.905_3, 0.183_7, -0.383_1],
    [-0.647_5, 0.359_2, -0.672_1],
    [0.128_4, -0.953_6, 0.272_3],
    [-0.834_1, -0.491_3, 0.250_7],
    [0.391_7, 0.667_9, -0.632_8],
    [0.061_3, 0.342_6, 0.937_5],
    [-0.968_2, 0.103_9, 0.227_4],
    [0.471_1, -0.292_7, -0.832_1],
];

/// The nearest number to `t` in a range. `f64::clamp` panics on a range that is
/// not one, and a range may come from a file.
pub(super) fn held(t: f64, [low, high]: V2) -> f64 {
    t.max(low).min(high)
}

fn sub(a: V3, b: V3) -> V3 {
    std::array::from_fn(|k| a[k] - b[k])
}
fn dot(a: V3, b: V3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn cross(a: V3, b: V3) -> V3 {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
fn unit(a: V3) -> Option<V3> {
    let length = dot(a, a).sqrt();
    (length > 0.0 && length.is_finite()).then(|| a.map(|c| c / length))
}

/// The faces shared edges join, by their numbers, in the order of each group's
/// first face. `edges` gives the edges of a face.
pub fn joined_by_edges<K: Ord, E: IntoIterator<Item = K>>(
    faces: usize,
    edges: impl Fn(usize) -> E,
) -> Vec<Vec<usize>> {
    fn root(parents: &mut [usize], mut at: usize) -> usize {
        while parents[at] != at {
            parents[at] = parents[parents[at]];
            at = parents[at];
        }
        at
    }
    let mut parents: Vec<usize> = (0..faces).collect();
    let mut first = BTreeMap::new();
    for face in 0..faces {
        for edge in edges(face) {
            let other = *first.entry(edge).or_insert(face);
            let (a, b) = (root(&mut parents, face), root(&mut parents, other));
            parents[a.max(b)] = a.min(b);
        }
    }
    let mut groups: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    for face in 0..faces {
        let group = root(&mut parents, face);
        groups.entry(group).or_default().push(face);
    }
    groups.into_values().collect()
}

/// A body of the shells its edges join, before any is placed: one piece holds
/// them all. A sheet is one shell whatever its edges join.
pub(super) fn of_kind(definition: &NumericalDefinition, kind: BodyKind) -> Lumps {
    vec![match kind {
        BodyKind::Solid => joined_by_edges(definition.faces.len(), |face| {
            let loops = definition.faces[face].loops.iter();
            loops.flatten().map(|trim| trim.edge)
        }),
        _ => vec![(0..definition.faces.len()).collect()],
    }]
}

/// Work counted in binary64 steps.
#[derive(Default)]
struct Meter(u64);
impl Meter {
    fn step(&mut self, dec: &mut Decider) -> Result<(), Refusal> {
        self.0 += 1;
        if self.0.is_multiple_of(STEPS_PER_UNIT) {
            dec.charge_work(1)?;
        }
        Ok(())
    }
}

/// A patch of a face and the points whose hull holds it.
struct Patch {
    rect: Rect,
    points: Vec<V3>,
    /// The surface at the rectangle's corners: low and high u at low v, then
    /// at high v.
    corners: [V3; 4],
}

impl Patch {
    fn new(surface: &FramedSurface, rect: Rect) -> Self {
        let rows = surface.hull(rect);
        let ends = |row: &Vec<V3>| [row[0], row[row.len() - 1]];
        let ([a, b], [c, d]) = (ends(&rows[0]), ends(&rows[rows.len() - 1]));
        Self {
            rect,
            points: rows.into_iter().flatten().collect(),
            corners: [a, b, c, d],
        }
    }

    fn normal(&self) -> Option<V3> {
        let [a, b, c, d] = self.corners;
        unit(cross(sub(d, a), sub(c, b)))
    }

    fn range(&self, axis: V3) -> V2 {
        self.points
            .iter()
            .fold([f64::INFINITY, f64::NEG_INFINITY], |[low, high], p| {
                let at = dot(*p, axis);
                [low.min(at), high.max(at)]
            })
    }

    fn size(&self) -> f64 {
        [[1., 0., 0.], [0., 1., 0.], [0., 0., 1.]]
            .into_iter()
            .map(|axis| {
                let [low, high] = self.range(axis);
                high - low
            })
            .fold(0.0, f64::max)
    }

    /// The two halves across the direction the patch is longer in.
    fn halves(&self) -> [Rect; 2] {
        let length = |a: V3, b: V3| dot(sub(a, b), sub(a, b)).sqrt();
        let [a, b, c, d] = self.corners;
        let along = [
            length(a, b).max(length(c, d)),
            length(a, c).max(length(b, d)),
        ];
        // A patch that closes on itself has its ends together. Then the wider
        // half of its rectangle says more than its corners do.
        let axis = if along[0].max(along[1]) < self.size() / 4.0 {
            usize::from(self.rect[1][1] - self.rect[1][0] > self.rect[0][1] - self.rect[0][0])
        } else {
            usize::from(along[1] > along[0])
        };
        let [low, high] = self.rect[axis];
        let middle = low + (high - low) / 2.0;
        let mut halves = [self.rect; 2];
        halves[0][axis][1] = middle;
        halves[1][axis][0] = middle;
        halves
    }
}

/// Whether a plane lies between two patches with more than `clearance` to
/// spare.
fn apart(a: &Patch, b: &Patch, clearance: f64) -> bool {
    let middle = |patch: &Patch| -> V3 {
        std::array::from_fn(|k| patch.corners.iter().map(|c| c[k]).sum::<f64>() / 4.0)
    };
    [
        Some([1., 0., 0.]),
        Some([0., 1., 0.]),
        Some([0., 0., 1.]),
        a.normal(),
        b.normal(),
        unit(sub(middle(b), middle(a))),
    ]
    .into_iter()
    .flatten()
    .any(|axis| {
        let ([a_low, a_high], [b_low, b_high]) = (a.range(axis), b.range(axis));
        a_low - b_high > clearance || b_low - a_high > clearance
    })
}

/// A face as this check reads it.
struct Side {
    surface: FramedSurface,
    rect: Rect,
    /// The boundary as closed polygons in u and v.
    loops: Vec<Vec<V2>>,
    /// How far the boundary may be from the polygons, in u and v.
    slack: V2,
    /// One where the surface's normal looks out of the material, else minus one.
    out: f64,
    /// How far off its boundary the face's neighbours may be, in space.
    tolerance: f64,
    bounds: [V2; 3],
}

impl Side {
    fn new(
        definition: &NumericalDefinition,
        native: &Index<'_>,
        index: usize,
        centre: &[Rational; 3],
        tolerance: f64,
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        let face = &definition.faces[index];
        let surface = FramedSurface::new(&face.surface, centre, dec)?;
        let mut slack = [0.0_f64; 2];
        let mut loops = Vec::with_capacity(face.loops.len());
        for (row, boundary) in face.loops.iter().enumerate() {
            let mut polygon = Vec::new();
            for (use_index, ends) in outline(boundary) {
                let start = ends[0].each_ref().map(Rational::to_f64_nearest);
                let Some(use_index) = use_index else {
                    // Along a pole, where the chart has a line and no edge.
                    polygon.push(start);
                    continue;
                };
                let trim = &boundary[use_index];
                let edge = &definition.edges[trim.edge];
                let mut run: Vec<f64> = match trim.sense {
                    Sense::Same => edge
                        .parameters
                        .iter()
                        .map(Rational::to_f64_nearest)
                        .collect(),
                    Sense::Reversed => edge
                        .parameters
                        .iter()
                        .rev()
                        .map(Rational::to_f64_nearest)
                        .collect(),
                };
                let copy = native.get(index, row, use_index);
                let knots = copy
                    .map(|curve| curve.knots())
                    .into_iter()
                    .chain(match &edge.curve {
                        Curve::BSpline(curve) => Some(curve.knots()),
                        _ => None,
                    })
                    .flatten()
                    .map(Rational::to_f64_nearest);
                let [low, high] = [run[0].min(run[1]), run[0].max(run[1])];
                run.extend(knots.filter(|t| *t > low && *t < high));
                run.sort_by(f64::total_cmp);
                run.dedup();
                if trim.sense == Sense::Reversed && edge.parameters[0] < edge.parameters[1]
                    || trim.sense == Sense::Same && edge.parameters[1] < edge.parameters[0]
                {
                    run.reverse();
                }
                let mut at: Box<dyn FnMut(f64) -> V2> = if let Some(curve) = copy {
                    let mut curve = FramedUvCurve::new(curve, dec)?;
                    Box::new(move |t| curve.point(t))
                } else if matches!(face.surface, Surface::Plane(_))
                    && !matches!(edge.curve, Curve::Line(_))
                {
                    let mut curve =
                        FramedCurve::new(&edge.curve, edge.parameters.each_ref(), centre, dec)?;
                    let surface = &surface;
                    Box::new(move |t| {
                        surface
                            .plane_parameters(&curve.point(t))
                            .expect("a plane has parameters")
                    })
                } else {
                    polygon.push(start);
                    continue;
                };
                dec.charge_work((run.len() * STEPS) as u64)?;
                for span in run.windows(2) {
                    let step = (span[1] - span[0]) / STEPS as f64;
                    let mut previous = at(span[0]);
                    for k in 0..STEPS {
                        let next = at(span[0] + step * (k + 1) as f64);
                        let middle = at(span[0] + step * (k as f64 + 0.5));
                        for axis in 0..2 {
                            let bow = middle[axis] - (previous[axis] + next[axis]) / 2.0;
                            slack[axis] = slack[axis].max(2.0 * bow.abs());
                        }
                        polygon.push(previous);
                        previous = next;
                    }
                }
            }
            loops.push(polygon);
        }
        let mut rect = [[f64::INFINITY, f64::NEG_INFINITY]; 2];
        for uv in loops.iter().flatten() {
            for axis in 0..2 {
                rect[axis][0] = rect[axis][0].min(uv[axis]);
                rect[axis][1] = rect[axis][1].max(uv[axis]);
            }
        }
        for axis in 0..2 {
            rect[axis][0] -= slack[axis];
            rect[axis][1] += slack[axis];
        }
        let mut side = Self {
            surface,
            rect,
            loops,
            slack,
            out: if face.sense == Sense::Same { 1.0 } else { -1.0 },
            tolerance,
            bounds: [[f64::INFINITY, f64::NEG_INFINITY]; 3],
        };
        for cell in side.surface.cells(rect) {
            dec.charge_work(1)?;
            for point in Patch::new(&side.surface, cell).points {
                for axis in 0..3 {
                    side.bounds[axis][0] = side.bounds[axis][0].min(point[axis]);
                    side.bounds[axis][1] = side.bounds[axis][1].max(point[axis]);
                }
            }
        }
        if side.bounds.iter().flatten().any(|c| !c.is_finite()) {
            return Err(unplaced("a face has no finite extent"));
        }
        Ok(side)
    }

    /// Whether the boundary comes into a rectangle or within reach of it.
    fn boundary_meets(&self, rect: Rect) -> bool {
        let [u, v]: Rect =
            std::array::from_fn(|k| [rect[k][0] - self.slack[k], rect[k][1] + self.slack[k]]);
        self.loops.iter().any(|polygon| {
            (0..polygon.len()).any(|k| {
                let (a, b) = (polygon[k], polygon[(k + 1) % polygon.len()]);
                if a[0].max(b[0]) < u[0]
                    || a[0].min(b[0]) > u[1]
                    || a[1].max(b[1]) < v[0]
                    || a[1].min(b[1]) > v[1]
                {
                    return false;
                }
                let turn = |p: V2| (b[0] - a[0]) * (p[1] - a[1]) - (b[1] - a[1]) * (p[0] - a[0]);
                let turns = [[u[0], v[0]], [u[0], v[1]], [u[1], v[0]], [u[1], v[1]]].map(turn);
                !(turns.iter().all(|t| *t > 0.0) || turns.iter().all(|t| *t < 0.0))
            })
        })
    }

    /// Whether a place is inside the boundary, by the even-odd rule.
    fn inside(&self, uv: V2) -> bool {
        let mut inside = false;
        for polygon in &self.loops {
            for k in 0..polygon.len() {
                let (a, b) = (polygon[k], polygon[(k + 1) % polygon.len()]);
                if (a[1] > uv[1]) != (b[1] > uv[1])
                    && uv[0] < a[0] + (uv[1] - a[1]) * (b[0] - a[0]) / (b[1] - a[1])
                {
                    inside = !inside;
                }
            }
        }
        inside
    }

    /// Whether a rectangle may hold a part of the face.
    fn holds(&self, rect: Rect) -> bool {
        self.boundary_meets(rect) || self.inside(rect.map(|[low, high]| low + (high - low) / 2.0))
    }

    /// A small rectangle about a place, for its normal and its distance from
    /// the boundary. It reaches as far each way as the face and its neighbours
    /// may miss each other, so no line slips between them uncounted.
    fn about(&self, uv: V2) -> Rect {
        let around =
            |steps: V2| -> Rect { std::array::from_fn(|k| [uv[k] - steps[k], uv[k] + steps[k]]) };
        let steps = self.rect.map(|[low, high]| (high - low) * 1e-5);
        let Some(cell) = self.cell(uv) else {
            return around(steps);
        };
        let small = around(steps);
        let small = std::array::from_fn(|k| small[k].map(|t| held(t, cell[k])));
        let [a, b, c, d] = Patch::new(&self.surface, small).corners;
        let length = |a: V3, b: V3| dot(sub(a, b), sub(a, b)).sqrt();
        let lengths = [
            length(a, b).max(length(c, d)),
            length(a, c).max(length(b, d)),
        ];
        around(std::array::from_fn(|k| {
            // Half of the rectangle is one step, or less at the end of a cell.
            let speed = lengths[k] / (small[k][1] - small[k][0]);
            let reach = self.tolerance / speed;
            if reach.is_finite() {
                steps[k].max(reach)
            } else {
                steps[k]
            }
        }))
    }

    /// The surface's cell that holds a place, in which a hull can be taken.
    fn cell(&self, uv: V2) -> Option<Rect> {
        let mut cells = self.surface.cells(self.rect).into_iter();
        cells.find(|cell| (0..2).all(|k| uv[k] >= cell[k][0] && uv[k] <= cell[k][1]))
    }

    /// The normal at a place well inside the boundary that looks out of the
    /// material. `None` near the boundary or where there is no normal.
    fn outward(&self, uv: V2) -> Option<V3> {
        let about = self.about(uv);
        if self.boundary_meets(about) {
            return None;
        }
        let cell = self.cell(uv)?;
        let rect = std::array::from_fn(|k| about[k].map(|t| held(t, cell[k])));
        Some(
            Patch::new(&self.surface, rect)
                .normal()?
                .map(|c| c * self.out),
        )
    }

    /// Where a line meets the face, as the distance along it and whether it
    /// leaves the material there. `None` where that is not clear.
    fn met(
        &self,
        from: V3,
        frame: &[V3; 3],
        leaf: f64,
        meter: &mut Meter,
        dec: &mut Decider,
    ) -> Result<Option<Vec<(f64, bool)>>, Refusal> {
        let near = |points: &mut dyn Iterator<Item = V3>| {
            let mut range = [[f64::INFINITY, f64::NEG_INFINITY]; 2];
            for p in points {
                for k in 0..2 {
                    let at = dot(sub(p, from), frame[k]);
                    range[k] = [range[k][0].min(at), range[k][1].max(at)];
                }
            }
            range
                .iter()
                .all(|[low, high]| *low <= leaf && *high >= -leaf)
        };
        let corner = |i: usize| std::array::from_fn(|k| self.bounds[k][i >> k & 1]);
        if !near(&mut (0..8).map(corner)) {
            return Ok(Some(Vec::new()));
        }
        let mut found: Vec<(f64, bool)> = Vec::new();
        let mut open = self.surface.cells(self.rect);
        while let Some(rect) = open.pop() {
            meter.step(dec)?;
            let patch = Patch::new(&self.surface, rect);
            if !near(&mut patch.points.iter().copied()) {
                continue;
            }
            let flat = (0..2).any(|k| {
                let middle = rect[k][0] + (rect[k][1] - rect[k][0]) / 2.0;
                middle <= rect[k][0] || middle >= rect[k][1]
            });
            if patch.size() > leaf && !flat {
                open.extend(patch.halves());
                continue;
            }
            let uv = rect.map(|[low, high]| low + (high - low) / 2.0);
            if !self.holds(self.about(uv)) {
                continue;
            }
            let Some(normal) = self.outward(uv) else {
                return Ok(None);
            };
            let slope = dot(normal, frame[2]);
            if slope.abs() < GRAZING {
                return Ok(None);
            }
            let at = dot(sub(patch.corners[0], from), frame[2]);
            // Neighbouring patches share their border and find one place twice.
            if !found.iter().any(|(t, _)| (t - at).abs() < 100.0 * leaf) {
                found.push((at, slope > 0.0));
            }
        }
        Ok(Some(found))
    }
}

/// A direction and two at right angles to it, the direction last.
fn frame(direction: V3) -> [V3; 3] {
    let along = unit(direction).expect("a direction");
    let other = if along[0].abs() < 0.6 {
        [1., 0., 0.]
    } else {
        [0., 1., 0.]
    };
    let first = unit(cross(along, other)).expect("not along the axis");
    [first, cross(along, first), along]
}

/// One shell: its faces, its box and a corner of it.
struct Part {
    sides: Vec<Side>,
    bounds: [V2; 3],
    corner: V3,
}

impl Part {
    /// The first answer two rays agree on.
    fn agreed<T: PartialEq>(
        &self,
        leaf: f64,
        meter: &mut Meter,
        dec: &mut Decider,
        mut read: impl FnMut(&[(f64, bool)]) -> Option<T>,
        from: impl Fn(V3) -> V3,
    ) -> Result<T, Refusal> {
        let mut before: Option<T> = None;
        'rays: for direction in DIRECTIONS {
            let frame = frame(direction);
            let mut met = Vec::new();
            for side in &self.sides {
                match side.met(from(frame[2]), &frame, leaf, meter, dec)? {
                    Some(more) => met.extend(more),
                    None => continue 'rays,
                }
            }
            met.sort_by(|a, b| a.0.total_cmp(&b.0));
            let Some(answer) = read(&met) else {
                continue;
            };
            if before.as_ref() == Some(&answer) {
                return Ok(answer);
            }
            before = Some(answer);
        }
        Err(unplaced("no two lines through it agree on its sides"))
    }

    /// How often the shell goes round a point: one inside an outer shell, minus
    /// one inside a hollow, and none outside.
    fn turns(
        &self,
        point: V3,
        leaf: f64,
        meter: &mut Meter,
        dec: &mut Decider,
    ) -> Result<i64, Refusal> {
        if (0..3).any(|k| point[k] < self.bounds[k][0] || point[k] > self.bounds[k][1]) {
            return Ok(0);
        }
        let count = |met: &[(f64, bool)]| {
            Some(
                met.iter()
                    .filter(|(at, _)| *at > 0.0)
                    .map(|(_, leaves)| if *leaves { 1 } else { -1 })
                    .sum(),
            )
        };
        self.agreed(leaf, meter, dec, count, |_| point)
    }

    /// Whether the shell looks outwards: a line from far off enters material at
    /// the first face it meets.
    fn outer(&self, leaf: f64, meter: &mut Meter, dec: &mut Decider) -> Result<bool, Refusal> {
        let point = self
            .sides
            .iter()
            .find_map(Side::place)
            .ok_or_else(|| unplaced("it has no face with room for a point"))?;
        let far: f64 = self
            .bounds
            .iter()
            .map(|[low, high]| high - low)
            .sum::<f64>()
            * 2.0;
        let first = |met: &[(f64, bool)]| met.first().map(|(_, leaves)| !leaves);
        self.agreed(leaf, meter, dec, first, |along| {
            std::array::from_fn(|k| point[k] - far * along[k])
        })
    }
}

impl Side {
    /// A point of the face away from its boundary.
    fn place(&self) -> Option<V3> {
        [3, 7, 19, 53]
            .into_iter()
            .find_map(|count| {
                (0..count * count).find_map(|k| {
                    let share = [k % count, k / count].map(|i| (i as f64 + 0.5) / count as f64);
                    let uv = std::array::from_fn(|k| {
                        self.rect[k][0] + share[k] * (self.rect[k][1] - self.rect[k][0])
                    });
                    (self.inside(uv) && self.outward(uv).is_some()).then_some(uv)
                })
            })
            .map(|uv| {
                let mut rect = self.cell(uv).expect("the cells cover the face");
                for k in 0..2 {
                    rect[k][0] = uv[k];
                }
                Patch::new(&self.surface, rect).corners[0]
            })
    }
}

fn unplaced(why: &str) -> Refusal {
    bad(
        "shell-nesting",
        format!("the body has several shells and one of them cannot be placed: {why}"),
    )
}

/// Refuses two shells that come within `clearance` of each other.
fn keep_clear(
    a: &Part,
    b: &Part,
    clearance: f64,
    meter: &mut Meter,
    dec: &mut Decider,
) -> Result<(), Refusal> {
    let boxes_apart = |a: &[V2; 3], b: &[V2; 3]| {
        (0..3).any(|k| a[k][0] - b[k][1] > clearance || b[k][0] - a[k][1] > clearance)
    };
    if boxes_apart(&a.bounds, &b.bounds) {
        return Ok(());
    }
    for one in a
        .sides
        .iter()
        .filter(|side| !boxes_apart(&side.bounds, &b.bounds))
    {
        for other in b
            .sides
            .iter()
            .filter(|side| !boxes_apart(&side.bounds, &one.bounds))
        {
            let patches = |side: &Side| -> Vec<Patch> {
                side.surface
                    .cells(side.rect)
                    .into_iter()
                    .filter(|rect| side.holds(*rect))
                    .map(|rect| Patch::new(&side.surface, rect))
                    .collect()
            };
            let (ones, others) = (patches(one), patches(other));
            for first in &ones {
                for second in &others {
                    let mut open = vec![(first.rect, second.rect)];
                    while let Some((p, q)) = open.pop() {
                        meter.step(dec)?;
                        let (p, q) = (Patch::new(&one.surface, p), Patch::new(&other.surface, q));
                        if apart(&p, &q, clearance) {
                            continue;
                        }
                        let (p_size, q_size) = (p.size(), q.size());
                        if p_size.max(q_size) <= clearance * LEAF {
                            return Err(bad(
                                "shell-crossing",
                                "two shells of the body cross or touch: a hollow must keep clear of every other wall",
                            ));
                        }
                        if p_size >= q_size {
                            let halves = p.halves().into_iter().filter(|rect| one.holds(*rect));
                            open.extend(halves.map(|rect| (rect, q.rect)));
                        } else {
                            let halves = q.halves().into_iter().filter(|rect| other.holds(*rect));
                            open.extend(halves.map(|rect| (p.rect, rect)));
                        }
                    }
                }
            }
        }
    }
    Ok(())
}

/// The pieces of material that closed shells bound. Shells closer than
/// `clearance` are not told apart.
pub(super) fn pieces(
    definition: &NumericalDefinition,
    native: &Index<'_>,
    shells: Vec<Vec<usize>>,
    clearance: &Rational,
    dec: &mut Decider,
) -> Result<Lumps, Refusal> {
    if shells.len() < 2 {
        return Ok(vec![shells]);
    }
    let frame = BodyFrame::of(definition, dec)?;
    let clearance = clearance.to_f64_nearest();
    let mut parts = Vec::with_capacity(shells.len());
    for shell in &shells {
        let mut sides = Vec::with_capacity(shell.len());
        for index in shell {
            sides.push(Side::new(
                definition,
                native,
                *index,
                &frame.centre,
                clearance,
                dec,
            )?);
        }
        let bounds = std::array::from_fn(|k| {
            sides
                .iter()
                .fold([f64::INFINITY, f64::NEG_INFINITY], |[low, high], side| {
                    [low.min(side.bounds[k][0]), high.max(side.bounds[k][1])]
                })
        });
        let edge = definition.faces[shell[0]].loops[0][0].edge;
        let vertex = &definition.vertices[definition.edges[edge].vertices[0]].position;
        let corner = std::array::from_fn(|k| (&vertex[k] - &frame.centre[k]).to_f64_nearest());
        parts.push(Part {
            sides,
            bounds,
            corner,
        });
    }
    let mut meter = Meter::default();
    for (index, part) in parts.iter().enumerate() {
        for other in &parts[..index] {
            keep_clear(part, other, clearance, &mut meter, dec)?;
        }
    }
    let leaf = RAY_LEAF * frame.extent_mm.to_f64_nearest().max(clearance);
    let mut outer = Vec::with_capacity(parts.len());
    for part in &parts {
        outer.push(part.outer(leaf, &mut meter, dec)?);
    }
    // The outer shells each shell lies in.
    let mut around: Vec<Vec<usize>> = Vec::with_capacity(parts.len());
    for (index, part) in parts.iter().enumerate() {
        let mut material = 0;
        let mut inside = Vec::new();
        for (other, shell) in parts.iter().enumerate() {
            if other == index {
                continue;
            }
            let turns = shell.turns(part.corner, leaf, &mut meter, dec)?;
            material += turns;
            if outer[other] && turns != 0 {
                inside.push(other);
            }
        }
        if material != i64::from(!outer[index]) {
            return Err(bad(
                "shell-nesting",
                if outer[index] {
                    "one piece of the body lies in the material of another"
                } else {
                    "a hollow of the body does not lie in its material"
                },
            ));
        }
        around.push(inside);
    }
    let mut pieces: Vec<(usize, Vec<usize>)> = (0..parts.len())
        .filter(|index| outer[*index])
        .map(|index| (index, vec![index]))
        .collect();
    for hollow in (0..parts.len()).filter(|index| !outer[*index]) {
        // The innermost of the shells around it: the one most others are round.
        let owner = around[hollow]
            .iter()
            .max_by_key(|shell| around[**shell].len())
            .expect("a hollow in material has a shell round it");
        pieces
            .iter_mut()
            .find(|(index, _)| index == owner)
            .expect("every outer shell is a piece")
            .1
            .push(hollow);
    }
    let mut shells: Vec<Option<Vec<usize>>> = shells.into_iter().map(Some).collect();
    Ok(pieces
        .into_iter()
        .map(|(_, piece)| {
            piece
                .into_iter()
                .map(|index| shells[index].take().expect("a shell is in one piece"))
                .collect()
        })
        .collect())
}
