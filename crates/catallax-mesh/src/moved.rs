//! The display of a moved copy, taken from the display of what it copies.
//!
//! A rigid motion keeps every distance, so triangles as near to a body as a
//! tolerance asks are as near to the moved body once they are moved with it. The
//! only new error is the rounding of the moved corners, and it adds to the bound.
//! Sampling the copy afresh would look for the same triangles again through
//! longer numbers: a turn fills every coordinate with roots or long fractions.

use catallax_numbers::{Answer, Decider, Interval, Rational, Real, Refusal};
use catallax_shapes::{Isometry, Surface};
use catallax_topology::{BodyId, Model, counterparts, made_from};
use std::collections::BTreeMap;

use crate::{Mesh, MeshOptions, PreviewMesh, PreviewOmission, Spans, Triangle, chart, controls};

/// The part of a chord tolerance, as one over this, that a source leaves to the
/// rounding of its copy.
const ROUNDING_SHARE: i64 = 1024;

/// A motion in hardware intervals.
struct Motion {
    rows: [[Interval; 3]; 3],
    shift: [Interval; 3],
}

impl Motion {
    fn new(map: &Isometry, dec: &Decider) -> Result<Self, Refusal> {
        // The entries of a turn by an angle share its sine and cosine.
        catallax_numbers::reuse_operation_enclosures();
        let read = |value: &Real| -> Result<Interval, Refusal> {
            Ok(dec.enclose_at(value, chart::BITS)?.to_interval())
        };
        let three = |[x, y, z]: [&Real; 3]| -> Result<[Interval; 3], Refusal> {
            Ok([read(x)?, read(y)?, read(z)?])
        };
        let [a, b, c] = map.matrix();
        let t = &map.translation;
        Ok(Self {
            rows: [
                three(a.each_ref())?,
                three(b.each_ref())?,
                three(c.each_ref())?,
            ],
            shift: three([&t.x, &t.y, &t.z])?,
        })
    }

    /// The moved points, and a bound on how far rounding took any one of them.
    /// Nothing where a coordinate leaves the range of binary64.
    fn points(&self, points: &[[f64; 3]]) -> Option<(Vec<[f64; 3]>, f64)> {
        let mut furthest = 0.0_f64;
        let mut moved = Vec::with_capacity(points.len());
        for point in points {
            let mut place = [0.0; 3];
            let mut error = Interval::point(0.0)?;
            for (axis, coordinate) in place.iter_mut().enumerate() {
                let mut sum = self.shift[axis];
                for (factor, x) in self.rows[axis].iter().zip(point) {
                    sum = sum + *factor * Interval::point(*x)?;
                }
                if !sum.is_finite() {
                    return None;
                }
                let middle = sum.mid();
                *coordinate = if middle == 0.0 { 0.0 } else { middle };
                let at = Interval::point(middle)?;
                let above = Interval::point(sum.hi())? - at;
                let below = at - Interval::point(sum.lo())?;
                error = error + Interval::point(above.hi().max(below.hi()))?;
            }
            furthest = furthest.max(error.hi());
            moved.push(place);
        }
        furthest.is_finite().then_some((moved, furthest))
    }
}

fn labelled<F: Copy + Ord>(
    triangles: &[Triangle<F>],
    faces: &BTreeMap<F, F>,
    turned_over: bool,
) -> Option<Vec<Triangle<F>>> {
    triangles
        .iter()
        .map(|triangle| {
            let [a, b, c] = triangle.vertices;
            Some(Triangle {
                vertices: if turned_over { [a, c, b] } else { [a, b, c] },
                face: *faces.get(&triangle.face)?,
            })
        })
        .collect()
}

impl Mesh {
    /// This mesh of `source`, moved to `copy`, a copy of `source` that `map` took
    /// to its place. Nothing is sampled again. Every stated chord error grows by
    /// the rounding of the moved coordinates.
    ///
    /// Nothing where the two bodies do not match, or where rounding would leave a
    /// triangle of a curved face flat or facing the other way:
    /// [`crate::mesh_body`] meshes the copy then. On a flat face no triangle is
    /// looked at. It stays within rounding of its plane, and one that is thinner
    /// than rounding can come out flat or turned over. Angular and edge-length
    /// controls are not carried over.
    pub fn moved(
        &self,
        model: &Model,
        source: BodyId,
        copy: BodyId,
        map: &Isometry,
        dec: &Decider,
    ) -> Result<Option<Self>, Refusal> {
        dec.check_deadline()?;
        let (faces, edges) = counterparts(model, source, copy, map.reversing());
        let Some((positions, rounding)) = Motion::new(map, dec)?.points(&self.positions) else {
            return Ok(None);
        };
        let Some(triangles) = labelled(&self.triangles, &faces, map.reversing()) else {
            return Ok(None);
        };
        let mut moved = Self {
            positions,
            triangles,
            faces: self.faces.clone(),
            edges: self.edges.clone(),
            unavailable_controls: self.unavailable_controls.clone(),
        };
        let rounding_bound = chart::q(rounding);
        for face in &mut moved.faces {
            dec.check_deadline()?;
            let flat = matches!(
                model.geom().surface(model.face(face.face).surface),
                Surface::Plane(_)
            );
            let mut aspect = Some(Rational::zero());
            for triangle in &moved.triangles[face.triangles.clone()] {
                let corners = triangle.vertices.map(|i| moved.positions[i]);
                // A planar strip may be thinner than rounding. It stays in its
                // plane, and no side of it is looked at.
                if !flat && !controls::outlasts(corners, rounding) {
                    return Ok(None);
                }
                aspect = aspect
                    .zip(controls::aspect(corners)?)
                    .map(|(a, b)| a.max(b));
            }
            let Some(&own) = faces.get(&face.face) else {
                return Ok(None);
            };
            face.face = own;
            face.max_chord_error = &face.max_chord_error + &rounding_bound;
            face.max_aspect_ratio = aspect;
            face.max_angular_deviation = None;
            if map.reversing() {
                moved.triangles[face.triangles.clone()].sort_unstable_by_key(|t| t.vertices);
            }
        }
        for edge in &mut moved.edges {
            let Some(&own) = edges.get(&edge.edge) else {
                return Ok(None);
            };
            edge.edge = own;
            edge.max_chord_error = &edge.max_chord_error + &rounding_bound;
        }
        for control in &mut moved.unavailable_controls {
            if let Some(&own) = faces.get(&control.face) {
                control.face = own;
            }
        }
        Ok(Some(moved))
    }
}

impl PreviewMesh {
    /// As [`Mesh::moved`], for a preview, which states no bound. No triangle is
    /// looked at: one that is thinner than rounding can come out flat or turned
    /// over. Nothing only where the two bodies do not match or a coordinate leaves
    /// the range of its numbers.
    pub fn moved(
        &self,
        model: &Model,
        source: BodyId,
        copy: BodyId,
        map: &Isometry,
        dec: &Decider,
    ) -> Result<Option<Self>, Refusal> {
        dec.check_deadline()?;
        let (faces, edges) = counterparts(model, source, copy, map.reversing());
        let Some((positions, _)) = Motion::new(map, dec)?.points(&self.positions) else {
            return Ok(None);
        };
        let Some(triangles) = labelled(&self.triangles, &faces, map.reversing()) else {
            return Ok(None);
        };
        let mut moved = self.clone();
        moved.positions = positions;
        moved.triangles = triangles;
        for face in &mut moved.faces {
            let Some(&own) = faces.get(&face.face) else {
                return Ok(None);
            };
            face.face = own;
        }
        for edge in &mut moved.edges {
            let Some(&own) = edges.get(&edge.edge) else {
                return Ok(None);
            };
            edge.edge = own;
        }
        for omission in &mut moved.omitted {
            match omission {
                PreviewOmission::Face { face, .. } => *face = *faces.get(face).unwrap_or(face),
                PreviewOmission::Edge { edge, .. } => *edge = *edges.get(edge).unwrap_or(edge),
            }
        }
        Ok(Some(moved))
    }
}

/// The mesh of a body that is a turned copy, from the mesh of what it copies.
/// Nothing for any other body, and where the copy has to be meshed itself.
pub(crate) fn mesh(
    model: &Model,
    body: BodyId,
    options: &MeshOptions,
    spans: Spans,
    dec: &mut Decider,
) -> Result<Option<Answer<Mesh>>, Refusal> {
    let (source, map) = made_from(model, body);
    if source == body
        || options.angular_deviation.is_some()
        || options.max_edge_length.is_some()
        || options.max_aspect_ratio.is_some()
        || options.chord_tolerance <= Rational::zero()
    {
        return Ok(None);
    }
    let room = &options.chord_tolerance / &Rational::from_i64(ROUNDING_SHARE);
    let tighter = MeshOptions {
        chord_tolerance: &options.chord_tolerance - &room,
        ..options.clone()
    };
    let answer = crate::mesh_body_checked(model, source, &tighter, None, spans, dec)?;
    let Some(moved) = answer.value.moved(model, source, body, &map, dec)? else {
        return Ok(None);
    };
    let within = |error: &Rational| *error <= options.chord_tolerance;
    let kept = moved.faces.iter().all(|face| within(&face.max_chord_error))
        && moved.edges.iter().all(|edge| within(&edge.max_chord_error));
    Ok(kept.then(|| Answer::with_marks(moved, answer.marks)))
}

/// As [`mesh`], for a preview.
pub(crate) fn preview(
    model: &Model,
    body: BodyId,
    options: &crate::PreviewOptions,
    dec: &mut Decider,
) -> Result<Option<PreviewMesh>, Refusal> {
    let (source, map) = made_from(model, body);
    if source == body {
        return Ok(None);
    }
    crate::preview::preview_checked(model, source, options, dec)?
        .moved(model, source, body, &map, dec)
}
