//! A fillet or a chamfer of edges of a body with tolerant entities.
//!
//! Checkpoint 2 decisions, section 4.5: "Tolerant entities never reach the
//! exact intersector". The exact fillet and chamfer builders decide by exact
//! incidence, which such a body does not have, so it has this construction
//! instead. See RECIPE.md sections 4.5 and 4.6 for the recipe inputs.
//!
//! # The rule
//!
//! It is the Boolean's rule ([the parent module](super)), applied to an edge.
//!
//! 1. Nothing fitted is fitted again. A face that is kept keeps its surface,
//!    and each use of an edge on it is decided once, before anything is
//!    made. A use of an edge the strips leave as it is is carried: its
//!    curve, its parameters and the copy the source holds for it on the
//!    face, u/v ends and u/v curve alike. A use of an edge a strip ends on
//!    is shortened: the same curve and the same copy over the kept range,
//!    with the new end a point of the old copy in exact rationals. Every
//!    other use is new. See [`Handover`] for how embedding uses these records.
//! 2. What is new is solved on the definitions. The path of a strip is
//!    placed on the surfaces of the edge's two faces, and not at the edge's
//!    vertices or on its curve, which are only near them. A rail is the
//!    line or circle a strip meets a face along. A strip's end is the curve
//!    its surface shares with the face that cuts it. Where a plane cuts a
//!    bevel, the closure is the line through the two rail-plane intersections.
//!    Curved closures are walked on the two surfaces and fitted once. A ball's
//!    face between planes and cylinders is a cylinder or a torus. A bevel
//!    along a straight edge lies in a plane.
//! 3. A strip takes a part of the body, which RECIPE.md section 4.5 calls
//!    the blend region: within the strip's width of its edge, between the
//!    edge's two faces and on the edge's side of the strip. The construction
//!    is local to that edge, so everything else has to be clear of that
//!    part. Each edge of the body is read over its whole range and each
//!    face over the whole of the part, with a margin of the gaps proved for
//!    the body's edges and rule T1's floor. An edge or a face in the part or
//!    within the margin of it refuses by name. The ball does not roll on
//!    over a neighbour here.
//! 4. Admission measures the result under the source body's cap (rules T4
//!    and T7). It certifies new and changed edge copies over their full
//!    ranges, and an edge the edit leaves as it is carries its proof, as
//!    after a Boolean.
//!
//! # How it is built
//!
//! The body is read back as a model: every chart face on its surface, every
//! edge on its curve, every vertex at its position. Selection groups charts
//! on coincident periodic surfaces and the co-circular pieces of a rim.
//! It skips joins within a chart group. The strips use the [native rolling
//! ball](crate::fillet::numerical::native) with the model vertices as
//! proposals. A bevel uses a straight cross-section between its setback
//! contacts.
//!
//! # What is built, and what refuses
//!
//! An edge between two planes, or between a plane and a cylinder square to
//! it or parallel to it, is rounded. An edge between two planes is bevelled.
//! Each end of a strip is at a vertex of three edges and is cut by the plane
//! or cylinder there, or runs on tangentially into the next strip of a
//! round. For a chamfer, replace the `fillet.` prefix in the codes below
//! with `chamfer.` where the table gives no separate code.
//!
//! | Case | Refusal |
//! |---|---|
//! | a named reference resolves to no physical edge | `fillet.lost-edge` |
//! | an empty selection, a `near` candidate without a finite distance bound, or `"all"` on an edge with a face that has no closed form | `fillet.tolerant-selection` |
//! | no uniquely nearest physical edge for `near` | `recipe.ambiguous-reference` |
//! | a body the edit cannot read: a face with no boundary or normal, an edge curve other than a line, circle or spline | `fillet.tolerant-source` |
//! | an edge whose faces are not such a pair: a face on a torus, a cone, a sphere or a fitted spline carrier, a smooth edge, a closed edge with no vertex, or for a bevel a cylinder | `fillet.tolerant-support` |
//! | a strip end that no face cuts cleanly: a vertex of more than three edges, a face tangent to the strip there, a cutting face that is no plane or cylinder, two strips with no junction, two bevels that meet, or an edit that needs to cross a seam used twice by one face | `fillet.tolerant-end` |
//! | a strip that ends on a fitted edge, or a copy the source holds that cannot be kept over the range the edit leaves | `fillet.tolerant-border` |
//! | an edge or a face in the part of the body a strip takes, or two strips that take the same part | `fillet.tolerant-clearance` |
//! | a ball wider than an edge its strip ends on | `fillet.radius-too-large`, or `chamfer.tolerant-clearance` |
//!
//! Embedding and numerical admission can also return their own refusals.

use std::collections::{BTreeMap, BTreeSet};

use catallax_numbers::{Ball, Decider, Rational, Real, Refusal, Sign};
use catallax_recipe::{EdgeSelection, Origin, StepId};
use catallax_shapes::{Curve, Point3, PointDef, Surface};
use catallax_topology::{
    Body, BodyId, BodyKind, Coedge, Edge, EdgeId, Face, FaceId, Loop, Lump, Model, Sense, Shell,
    Vertex, VertexId,
    numerical::{NumericalBody, tolerance},
};

use super::geometry::{FLATTEST, Implicit, Path, V, cross, dot, mul, norm, point64, sub};
use super::operand::{ChartJoins, Operand, Place};
use super::section::{boxes_apart, physical_runs};
use super::{Built, refuse};
use crate::fillet::numerical::native::{Blend, Network, Part, construct};
use crate::numerical_embedding::{CarriedUse, Handover, TrimUse, definition_from_handover};

/// The edit of the selected edges.
pub(crate) enum Edit<'a> {
    /// A rolling ball's round of this radius.
    Fillet(&'a Rational),
    /// A bevel with these setbacks. `ordered` where the recipe gives two:
    /// the first is then on the face matching the first pattern of each
    /// edge reference.
    Chamfer {
        distances: [&'a Rational; 2],
        ordered: bool,
    },
}

/// The parts of a refusal code after `fillet.tolerant-` or `chamfer.tolerant-`.
#[derive(Clone, Copy)]
enum Cause {
    Selection,
    Source,
    Support,
    End,
    Border,
    Clearance,
}

impl Edit<'_> {
    fn code(&self, cause: Cause) -> &'static str {
        match (self, cause) {
            (Self::Fillet(_), Cause::Selection) => "fillet.tolerant-selection",
            (Self::Fillet(_), Cause::Source) => "fillet.tolerant-source",
            (Self::Fillet(_), Cause::Support) => "fillet.tolerant-support",
            (Self::Fillet(_), Cause::End) => "fillet.tolerant-end",
            (Self::Fillet(_), Cause::Border) => "fillet.tolerant-border",
            (Self::Fillet(_), Cause::Clearance) => "fillet.tolerant-clearance",
            (Self::Chamfer { .. }, Cause::Selection) => "chamfer.tolerant-selection",
            (Self::Chamfer { .. }, Cause::Source) => "chamfer.tolerant-source",
            (Self::Chamfer { .. }, Cause::Support) => "chamfer.tolerant-support",
            (Self::Chamfer { .. }, Cause::End) => "chamfer.tolerant-end",
            (Self::Chamfer { .. }, Cause::Border) => "chamfer.tolerant-border",
            (Self::Chamfer { .. }, Cause::Clearance) => "chamfer.tolerant-clearance",
        }
    }

    fn name(&self) -> &'static str {
        match self {
            Self::Fillet(_) => "fillet",
            Self::Chamfer { .. } => "chamfer",
        }
    }
}

/// The body read back as a model, with what the embedding is to keep.
struct Source {
    model: Model,
    body: BodyId,
    /// The model's vertices, edges and faces in the definition's order.
    vertices: Vec<VertexId>,
    edges: Vec<EdgeId>,
    faces: Vec<FaceId>,
    /// The parameters of every edge at its two ends.
    known: BTreeMap<EdgeId, [Rational; 2]>,
    /// The face copy the body holds for every use of an edge: its u/v ends
    /// in the edge's own direction, and its u/v curve where it has one.
    copies: BTreeMap<TrimUse, CarriedUse>,
}

impl Source {
    fn read(
        source: &NumericalBody,
        origins: &dyn Fn(&str) -> Vec<Origin>,
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        let definition = source.definition();
        dec.charge_work(
            (definition.vertices.len() + definition.edges.len() + definition.faces.len()) as u64,
        )?;
        let mut model = Model::new();
        let vertices: Vec<VertexId> = definition
            .vertices
            .iter()
            .map(|vertex| {
                let [x, y, z] = vertex.position.clone();
                let point = model.geom_mut().add_point(PointDef::Explicit(Point3::new(
                    x.into(),
                    y.into(),
                    z.into(),
                )));
                model.add_vertex(Vertex {
                    point,
                    tolerance: None,
                })
            })
            .collect();
        let mut known = BTreeMap::new();
        let edges: Vec<EdgeId> = definition
            .edges
            .iter()
            .map(|edge| {
                let curve = model.geom_mut().add_curve(edge.curve.clone());
                let id = model.add_edge(Edge {
                    curve,
                    sense: if edge.parameters[0] < edge.parameters[1] {
                        Sense::Same
                    } else {
                        Sense::Reversed
                    },
                    start: Some(vertices[edge.vertices[0]]),
                    end: Some(vertices[edge.vertices[1]]),
                    tolerance: None,
                });
                known.insert(id, edge.parameters.clone());
                id
            })
            .collect();
        let mut faces = Vec::with_capacity(definition.faces.len());
        for face in &definition.faces {
            let surface = model.geom_mut().add_surface(face.surface.clone());
            let loops = face
                .loops
                .iter()
                .map(|row| {
                    let coedges = row
                        .iter()
                        .map(|trim| {
                            model.add_coedge(Coedge {
                                edge: edges[trim.edge],
                                sense: trim.sense,
                            })
                        })
                        .collect();
                    model.add_loop(Loop::Coedges(coedges))
                })
                .collect();
            faces.push(model.add_named_face(
                Face {
                    surface,
                    sense: face.sense,
                    loops,
                    tolerance: None,
                },
                origins(&face.key),
            ));
        }
        let shell = model.add_shell(Shell {
            faces: faces.clone(),
        });
        let lump = model.add_lump(Lump {
            shells: vec![shell],
        });
        let body = model.add_body(Body {
            kind: BodyKind::Solid,
            lumps: vec![lump],
            wires: Vec::new(),
            marks: Default::default(),
        });
        let native: BTreeMap<_, _> = source
            .native_trims()
            .iter()
            .map(|trim| {
                (
                    (trim.face.as_str(), trim.boundary, trim.use_index),
                    &trim.curve,
                )
            })
            .collect();
        let mut copies = BTreeMap::new();
        for (face, &id) in definition.faces.iter().zip(&faces) {
            for (boundary, row) in face.loops.iter().enumerate() {
                for (slot, trim) in row.iter().enumerate() {
                    let mut uv = trim.uv.clone();
                    if trim.sense == Sense::Reversed {
                        uv.reverse();
                    }
                    let curve = native
                        .get(&(face.key.as_str(), boundary, slot))
                        .map(|curve| (*curve).clone());
                    copies.insert(
                        (id, edges[trim.edge], trim.sense),
                        CarriedUse { ends: uv, curve },
                    );
                }
            }
        }
        Ok(Self {
            model,
            body,
            vertices,
            edges,
            faces,
            known,
            copies,
        })
    }
}

/// The edges a selection names, and for a bevel the face of each that takes
/// the first setback with the two setbacks in millimetres.
type Selected = (Vec<EdgeId>, BTreeMap<EdgeId, (FaceId, [Rational; 2])>);

fn select(
    read: &Source,
    operand: &Operand,
    selection: &EdgeSelection,
    edit: &Edit<'_>,
    dec: &mut Decider,
) -> Result<Selected, Refusal> {
    dec.charge_work(operand.edges.len() as u64)?;
    let mut at_vertex = vec![Vec::new(); operand.vertices.len()];
    let groups: Vec<_> = physical_runs(operand, ChartJoins::Periodic, dec)
        .into_iter()
        .filter_map(|run| {
            let [(a, ..), (b, ..)] = operand.edges[run.parts[0].0].uses[..] else {
                return None;
            };
            let faces = [operand.group_of[a], operand.group_of[b]];
            if faces[0] == faces[1] {
                return None;
            }
            let pieces: Vec<_> = run.parts.into_iter().map(|(piece, ..)| piece).collect();
            Some((faces, pieces))
        })
        .collect();
    for (group, (_, pieces)) in groups.iter().enumerate() {
        for &piece in pieces {
            for end in operand.edges[piece].ends {
                at_vertex[end].push(group);
            }
        }
    }

    let matching = |face: usize, pattern: &catallax_recipe::OriginPattern| {
        operand.charts(face).iter().any(|&chart| {
            read.model
                .face_origins(read.faces[chart])
                .iter()
                .any(|origin| pattern.matches(origin))
        })
    };
    let mut chosen = BTreeMap::new();
    match selection {
        EdgeSelection::All => {
            for (group, (faces, pieces)) in groups.iter().enumerate() {
                let edge = &operand.edges[pieces[0]];
                let mut sharp = false;
                for end in edge.ends {
                    let at = operand.vertices[end];
                    let [Some(first), Some(second)] = faces.map(|face| operand.normal(face, at))
                    else {
                        return Err(refuse(
                            edit.code(Cause::Selection),
                            format!(
                                "edge {} has a face with no closed form: name the edges",
                                edge.key
                            ),
                        ));
                    };
                    sharp |= norm(cross(first, second)) > 1e-6 || dot(first, second) < 0.0;
                }
                if sharp {
                    chosen.insert(group, faces[0]);
                }
            }
        }
        EdgeSelection::Refs(references) => {
            for reference in references {
                let mut found = Vec::new();
                for (group, ([a, b], pieces)) in groups.iter().enumerate() {
                    dec.charge_work(1)?;
                    let forward =
                        matching(*a, &reference.between[0]) && matching(*b, &reference.between[1]);
                    let backward =
                        matching(*b, &reference.between[0]) && matching(*a, &reference.between[1]);
                    if !forward && !backward {
                        continue;
                    }
                    if !reference.touching.iter().all(|pattern| {
                        pieces
                            .iter()
                            .flat_map(|&piece| operand.edges[piece].ends)
                            .any(|end| {
                                at_vertex[end].iter().filter(|&&i| i == group).count() == 1
                                    && at_vertex[end].iter().any(|&i| {
                                        groups[i].0.iter().any(|&face| matching(face, pattern))
                                    })
                            })
                    }) {
                        continue;
                    }
                    found.push((group, if forward { *a } else { *b }, forward && backward));
                }
                if found.is_empty() {
                    return Err(refuse(
                        match edit {
                            Edit::Fillet(_) => "fillet.lost-edge",
                            Edit::Chamfer { .. } => "chamfer.lost-edge",
                        },
                        format!("no input edge resolves {reference:?}"),
                    ));
                }
                if let Some(near) = &reference.near
                    && found.len() > 1
                {
                    let point = near.0.each_ref().map(|axis| axis.value().to_f64_nearest());
                    let mut ranked = Vec::with_capacity(found.len());
                    for &(group, first, ambiguous) in &found {
                        let mut lower = f64::INFINITY;
                        let mut upper = f64::INFINITY;
                        for &piece in &groups[group].1 {
                            let edge = &operand.edges[piece];
                            if matches!(edge.path, Path::Spline { .. }) {
                                return Err(refuse(
                                    edit.code(Cause::Selection),
                                    "nearest-edge selection needs a distance bound for a fitted edge",
                                ));
                            }
                            let gap = edge.path.nearest(point, edge.range).0;
                            let slack = edge.tolerance
                                + 64.0
                                    * f64::EPSILON
                                    * (1.0
                                        + norm(point)
                                        + norm(operand.vertices[edge.ends[0]])
                                        + edge.path.speed());
                            if !gap.is_finite() || !slack.is_finite() {
                                return Err(refuse(
                                    edit.code(Cause::Selection),
                                    "nearest-edge distance is outside finite range",
                                ));
                            }
                            lower = lower.min(gap - slack);
                            upper = upper.min(gap + slack);
                        }
                        ranked.push((upper, lower, (group, first, ambiguous)));
                    }
                    ranked.sort_by(|a, b| a.0.total_cmp(&b.0));
                    let (upper, _, nearest) = ranked[0];
                    if !upper.is_finite() || ranked[1..].iter().any(|(_, lower, _)| *lower <= upper)
                    {
                        return Err(refuse(
                            "recipe.ambiguous-reference",
                            "near point has no uniquely nearest physical edge",
                        ));
                    }
                    found.clear();
                    found.push(nearest);
                }
                for (group, first, ambiguous) in found {
                    if let Edit::Chamfer {
                        distances,
                        ordered: true,
                    } = edit
                    {
                        if ambiguous {
                            return Err(refuse(
                                "chamfer.ambiguous-order",
                                "an edge matches its two-distance reference both ways",
                            ));
                        }
                        if distances[0] != distances[1]
                            && chosen.get(&group).is_some_and(|earlier| *earlier != first)
                        {
                            return Err(refuse(
                                "chamfer.conflicting-distances",
                                "overlapping references assign different setbacks to an input face",
                            ));
                        }
                    }
                    chosen.insert(group, first);
                }
            }
        }
    }
    let mut selected = Vec::new();
    let mut setbacks = BTreeMap::new();
    for (group, first) in chosen {
        for &piece in &groups[group].1 {
            let id = read.edges[piece];
            selected.push(id);
            if let Edit::Chamfer { distances, .. } = edit {
                let face = operand.edges[piece]
                    .uses
                    .iter()
                    .find(|(face, ..)| operand.group_of[*face] == first)
                    .expect("the piece has both faces of its physical edge")
                    .0;
                setbacks.insert(id, (read.faces[face], (*distances).map(Clone::clone)));
            }
        }
    }
    selected.sort_unstable();
    if selected.is_empty() {
        return Err(refuse(
            edit.code(Cause::Selection),
            "the selection contains no edge",
        ));
    }
    Ok((selected, setbacks))
}

/// The distance from a point to the whole line or circle of a path.
fn off(path: &Path, p: V) -> Option<f64> {
    match path {
        Path::Line { origin, direction } => {
            let from = sub(p, *origin);
            let along = dot(from, *direction) / dot(*direction, *direction);
            Some(norm(sub(from, mul(*direction, along))))
        }
        Path::Circle(circle) => {
            let axis = cross(circle.x, circle.y);
            let from = sub(p, circle.center);
            let height = dot(from, axis);
            Some(libm::hypot(
                norm(sub(from, mul(axis, height))) - circle.radius,
                height,
            ))
        }
        Path::Spline { .. } => None,
    }
}

/// The parameter of the point of a line or circle nearest a point: on a
/// circle, in the turn nearest `near`.
fn along(path: &Path, p: V, near: f64) -> Option<f64> {
    match path {
        Path::Line { origin, direction } => {
            Some(dot(sub(p, *origin), *direction) / dot(*direction, *direction))
        }
        Path::Circle(circle) => {
            let turn = std::f64::consts::TAU;
            let phase = circle.phase(p);
            Some(phase + ((near - phase) / turn).round() * turn)
        }
        Path::Spline { .. } => None,
    }
}

/// One strip as rule 3 reads it: the part of the body the strip takes, which
/// RECIPE.md section 4.5 calls the blend region.
///
/// That part is within the strip's width of its edge. It is behind both of
/// the edge's faces where the edge is convex, and in front of both where it
/// is concave. It is on the edge's side of the strip's own surface.
struct Band {
    /// The edge in the body's tables.
    edge: usize,
    /// The range of the edge's path the strip covers: the edge's own, and on
    /// to where the curves that close the strip reach.
    span: [f64; 2],
    /// The part of that range each of the two closing curves covers.
    ends: [[f64; 2]; 2],
    /// The two faces the strip lies between, in the order of its rails, and
    /// how far each rail is from the edge.
    faces: [usize; 2],
    widths: [f64; 2],
    /// The signed distance of each of those faces, positive where the strip
    /// takes nothing.
    supports: [(Implicit, f64); 2],
    /// The signed distance of the strip's own surface,
    /// negative past the strip from its edge.
    surface: (Implicit, f64),
    /// A box that holds the part.
    bounds: [V; 2],
}

impl Band {
    fn width(&self) -> f64 {
        self.widths[0].max(self.widths[1])
    }

    /// Whether no point within `reach` of `at` is in the part the strip
    /// takes, or within `margin` of it. `width` is how far the part reaches
    /// from the edge where the point is.
    ///
    /// Each signed distance changes by at most one per millimetre, so a
    /// point farther on the clear side than `reach` and the margin is clear
    /// with everything round it.
    fn clear(&self, path: &Path, at: V, reach: f64, width: f64, margin: f64) -> bool {
        path.nearest(at, self.span).0 - reach > width + margin
            || self
                .supports
                .iter()
                .any(|(surface, side)| side * surface.signed(at) - reach > margin)
            || self.surface.1 * self.surface.0.signed(at) + reach < -margin
    }
}

/// The middle of a box and half its diagonal.
fn middle([low, high]: &[V; 2]) -> (V, f64) {
    (
        std::array::from_fn(|axis| 0.5 * (low[axis] + high[axis])),
        0.5 * norm(sub(*high, *low)),
    )
}

/// The eight boxes a box is cut into through its middle.
fn eighths(cell: [V; 2]) -> impl Iterator<Item = [V; 2]> {
    let (centre, _) = middle(&cell);
    (0..8).map(move |corner| {
        let mut part = cell;
        for axis in 0..3 {
            part[usize::from((corner >> axis) & 1 == 0)][axis] = centre[axis];
        }
        part
    })
}

/// The box two boxes share.
fn shared(a: &[V; 2], b: &[V; 2]) -> Option<[V; 2]> {
    (!boxes_apart(a, b)).then(|| {
        [
            std::array::from_fn(|axis| a[0][axis].max(b[0][axis])),
            std::array::from_fn(|axis| a[1][axis].min(b[1][axis])),
        ]
    })
}

/// Rule 3: every edge and face of the body that the strips do not replace
/// is clear of the part of the body each strip takes, and no two strips take
/// the same part.
///
/// An edge is read in pieces along its curve, and a face's surface and
/// another strip's part in boxes. A piece or a box is clear when its middle
/// is ([`Band::clear`]). One that is not is cut up and read again, down to a
/// size at which it counts as in the part. An edge a strip ends on is read
/// from the end the strip gave it. A face's surface in the part is no fault
/// where the face itself is not there, and none where the face cuts the
/// strip at the end of the strip's edge it comes to.
#[allow(clippy::too_many_arguments)]
fn clearance(
    read: &Source,
    operand: &Operand,
    selected: &[EdgeId],
    network: &Network,
    shortened: &BTreeMap<EdgeId, [Rational; 2]>,
    edit: &Edit<'_>,
    margin: f64,
    fit: &Rational,
    dec: &mut Decider,
) -> Result<(), Refusal> {
    let near = |what: String| refuse(edit.code(Cause::Clearance), what);
    let edge_index: BTreeMap<EdgeId, usize> = read
        .edges
        .iter()
        .enumerate()
        .map(|(index, id)| (*id, index))
        .collect();
    let face_index: BTreeMap<FaceId, usize> = read
        .faces
        .iter()
        .enumerate()
        .map(|(index, id)| (*id, index))
        .collect();
    let mut bands = Vec::with_capacity(selected.len());
    for (strip, id) in selected.iter().enumerate() {
        let edge = edge_index[id];
        let source = &operand.edges[edge];
        let unread = || {
            refuse(
                edit.code(Cause::Support),
                format!(
                    "edge {} is not a line or a circle between two planes or cylinders",
                    source.key
                ),
            )
        };
        let rails = network.rails[strip];
        let mut widths = [0.0f64; 2];
        for side in 0..2 {
            for end in rails[side] {
                widths[side] = widths[side].max(off(&source.path, end).ok_or_else(unread)?);
            }
        }
        // Where each closing curve is along the edge, and with them the
        // whole of the strip.
        let mut ends = source.range.map(|at| [at, at]);
        for end in 0..2 {
            for point in rails
                .iter()
                .map(|rail| &rail[end])
                .chain(&network.closings[strip][end])
            {
                let at = along(&source.path, *point, source.range[end]).ok_or_else(unread)?;
                ends[end] = [ends[end][0].min(at), ends[end][1].max(at)];
            }
        }
        let mut span = [ends[0][0].min(ends[1][0]), ends[0][1].max(ends[1][1])];
        if matches!(source.path, Path::Circle(_)) {
            span[1] = span[1].min(span[0] + std::f64::consts::TAU);
        }
        let faces = network.sides[strip].map(|face| face_index[&face]);
        // The strip's part is behind the faces of a convex edge, where
        // their outward distances are negative, and in front of the faces
        // of a concave one.
        let inward = if network.convex[strip] { 1.0 } else { -1.0 };
        let [Some(first), Some(second)] = faces.map(|face| {
            let face = &operand.faces[face];
            face.implicit
                .clone()
                .map(|surface| (surface, inward * face.outward))
        }) else {
            return Err(unread());
        };
        let at_middle = source.path.point(0.5 * (source.range[0] + source.range[1]));
        let own = network.model.face(network.strips[strip]).surface;
        let surface = Implicit::read(network.model.geom().surface(own), dec)?.ok_or_else(|| {
            refuse(
                edit.code(Cause::Support),
                format!(
                    "strip of edge {} has no signed-distance equation",
                    source.key
                ),
            )
        })?;
        let side = surface.signed(at_middle).signum();
        let reach = widths[0].max(widths[1]) + margin;
        const PIECES: usize = 32;
        let bulge = 0.5 * source.path.speed() * (span[1] - span[0]) / PIECES as f64 + reach;
        let mut bounds = [[f64::INFINITY; 3], [f64::NEG_INFINITY; 3]];
        for piece in 0..=PIECES {
            let at = source
                .path
                .point(span[0] + (span[1] - span[0]) * piece as f64 / PIECES as f64);
            for axis in 0..3 {
                bounds[0][axis] = bounds[0][axis].min(at[axis] - bulge);
                bounds[1][axis] = bounds[1][axis].max(at[axis] + bulge);
            }
        }
        bands.push(Band {
            edge,
            span,
            ends,
            faces,
            widths,
            supports: [first, second],
            surface: (surface, side),
            bounds,
        });
    }
    // The physical faces at each vertex.
    let mut at_vertex: Vec<BTreeSet<usize>> = vec![BTreeSet::new(); operand.vertices.len()];
    for edge in &operand.edges {
        for end in edge.ends {
            for (face, ..) in &edge.uses {
                at_vertex[end].insert(operand.group_of[*face]);
            }
        }
    }
    let chosen: BTreeSet<usize> = bands.iter().map(|band| band.edge).collect();
    for (strip, band) in bands.iter().enumerate() {
        let own = &operand.edges[band.edge];
        let groups = band.faces.map(|face| operand.group_of[face]);
        // An edge counts as in the part at a quarter of the margin, and a
        // box at a thirty-second of the strip's width.
        let finest = 0.25 * margin;
        let coarsest = (band.width() / 32.0).max(2.0 * margin);
        for (index, other) in operand.edges.iter().enumerate() {
            if chosen.contains(&index) || other.chart_only || other.uses.is_empty() {
                continue;
            }
            // On one of the strip's two faces the part reaches to that
            // face's rail.
            let on = [0, 1].map(|side| {
                other
                    .uses
                    .iter()
                    .any(|(face, ..)| operand.group_of[*face] == groups[side])
            });
            let width = match on {
                [true, false] => band.widths[0],
                [false, true] => band.widths[1],
                _ => band.width(),
            };
            let mut range = other.range;
            if let Some(kept) = shortened.get(&read.edges[index]) {
                let moved = [0, 1].map(|end| kept[end] != other.parameters[end]);
                let kept = kept.each_ref().map(Rational::to_f64_nearest);
                // The end a strip of this edge moved is on that strip's
                // rail, at the edge of its part. The edge has to leave the
                // part from there, within the length the margin allows a
                // crossing at the flattest angle that places one.
                range = kept;
                let leave = margin / FLATTEST / other.path.speed();
                for end in 0..2 {
                    if moved[end] && own.ends.contains(&other.ends[end]) {
                        range[end] += leave * (kept[1 - end] - kept[end]).signum();
                    }
                }
                if (range[1] - range[0]) * (kept[1] - kept[0]) <= 0.0 {
                    continue;
                }
            }
            let speed = other.path.speed();
            let mut pieces = vec![(range[0].min(range[1]), range[0].max(range[1]))];
            while let Some((from, to)) = pieces.pop() {
                dec.charge_work(1)?;
                let at = 0.5 * (from + to);
                let reach = 0.5 * speed * (to - from);
                if band.clear(&own.path, other.path.point(at), reach, width, margin) {
                    continue;
                }
                if reach.partial_cmp(&finest) != Some(std::cmp::Ordering::Greater) {
                    return Err(near(format!(
                        "edge {} is in the part of the body within {width:e} mm of edge {} that its strip takes",
                        other.key, own.key
                    )));
                }
                pieces.push((at, to));
                pieces.push((from, at));
            }
        }
        // How far along the edge a box may lie from a closing curve and
        // still be at it.
        let speed = own.path.speed();
        let pad = 4.0 * coarsest / speed;
        let centre = 0.5 * (band.span[0] + band.span[1]);
        let low_end = usize::from(own.range[1] < own.range[0]);
        for (index, face) in operand.faces.iter().enumerate() {
            let group = operand.group_of[index];
            if groups.contains(&group) {
                continue;
            }
            let Some(start) = shared(&face.bounds, &band.bounds) else {
                continue;
            };
            let Some(surface) = &face.implicit else {
                return Err(near(format!(
                    "face {} has no closed form and its box reaches the strip of edge {}",
                    face.key, own.key
                )));
            };
            let mut cells = vec![start];
            while let Some(cell) = cells.pop() {
                dec.charge_work(1)?;
                let (at, reach) = middle(&cell);
                let gap = surface.signed(at);
                if band.clear(&own.path, at, reach, band.width(), margin)
                    || gap.abs() - reach > margin
                {
                    continue;
                }
                if reach > coarsest {
                    cells.extend(eighths(cell));
                    continue;
                }
                // The surface is in the part here. The face is not, where
                // the surface's point is outside the face.
                let foot = match surface.gradient(at) {
                    Some(gradient) => sub(at, mul(gradient, gap)),
                    None => at,
                };
                if operand.place(index, foot, margin + 2.0 * reach, fit, dec)? == Place::Outside {
                    continue;
                }
                let cuts = along(&own.path, at, centre).is_some_and(|at| {
                    let param_reach = (reach + margin) / speed;
                    (0..2).any(|end| {
                        // The distance band has a round cap beyond a straight strip's span.
                        let past_end = matches!(own.path, Path::Line { .. })
                            && if end == low_end {
                                at + param_reach < band.span[0]
                            } else {
                                at - param_reach > band.span[1]
                            };
                        at_vertex[own.ends[end]].contains(&group)
                            && (past_end
                                || (band.ends[end][0] - pad..=band.ends[end][1] + pad)
                                    .contains(&at))
                    })
                });
                if !cuts {
                    return Err(near(format!(
                        "face {} is in the part of the body within {:e} mm of edge {} that its strip takes",
                        face.key,
                        band.width(),
                        own.key
                    )));
                }
            }
        }
        // Two strips that share a vertex close on each other there. Two
        // that do not each take a part of their own.
        for partner in &bands[strip + 1..] {
            let other = &operand.edges[partner.edge];
            if other.ends.iter().any(|end| own.ends.contains(end)) {
                continue;
            }
            let Some(start) = shared(&band.bounds, &partner.bounds) else {
                continue;
            };
            let coarsest = coarsest.min((partner.width() / 32.0).max(2.0 * margin));
            let mut cells = vec![start];
            while let Some(cell) = cells.pop() {
                dec.charge_work(1)?;
                let (at, reach) = middle(&cell);
                if band.clear(&own.path, at, reach, band.width(), margin)
                    || partner.clear(&other.path, at, reach, partner.width(), margin)
                {
                    continue;
                }
                if reach > coarsest {
                    cells.extend(eighths(cell));
                    continue;
                }
                return Err(near(format!(
                    "the strips of edges {} and {} take the same part of the body",
                    own.key, other.key
                )));
            }
        }
    }
    Ok(())
}

/// Rounds or bevels the selected edges of `source`. `step` names the new
/// entities, and `origins` gives the origins of a face of the source by its
/// key. With `curvature_corner` the round was asked to close three edges
/// that end at one vertex on a curvature-continuous patch: where no three
/// selected edges do, that changes nothing, and where they do it refuses.
pub(crate) fn blend(
    source: &NumericalBody,
    edit: &Edit<'_>,
    selection: &EdgeSelection,
    curvature_corner: bool,
    step: &StepId,
    origins: &dyn Fn(&str) -> Vec<Origin>,
    dec: &mut Decider,
) -> Result<Built, Refusal> {
    match edit {
        Edit::Fillet(radius) if radius.sign() != Sign::Positive => {
            return Err(refuse(
                "fillet.non-positive-radius",
                "fillet radius must be positive",
            ));
        }
        Edit::Chamfer { distances, .. }
            if distances
                .iter()
                .any(|distance| distance.sign() != Sign::Positive) =>
        {
            return Err(refuse(
                "chamfer.non-positive-distance",
                "chamfer distances must be positive",
            ));
        }
        _ => {}
    }
    let staged = |stage: &str, mut refusal: Refusal| {
        refusal.detail = format!(
            "{} of a tolerant body, {stage}: {}",
            edit.name(),
            refusal.detail
        );
        refusal
    };
    let definition = source.definition();
    let bounds = Ball::with_series_reciprocals(|| source.edge_edit_bounds(dec))?;
    let operand = Operand::read(
        definition,
        source.native_trims(),
        &|key| bounds.as_map()[key].to_f64_nearest().next_up(),
        ChartJoins::Periodic,
        dec,
    )
    .map_err(|refusal| {
        if refusal.code.starts_with("boolean.tolerant-") {
            refuse(edit.code(Cause::Source), refusal.detail)
        } else {
            staged("reading", refusal)
        }
    })?;
    let read = Source::read(source, origins, dec)?;
    let (selected, setbacks) = select(&read, &operand, selection, edit, dec)?;
    if curvature_corner && crate::fillet_build::most_at_a_vertex(&read.model, &selected) >= 3 {
        return Err(refuse(
            crate::fillet::UNSUPPORTED_CORNER,
            "a curvature-continuous corner patch has no construction on a body with tolerant entities",
        ));
    }
    let seam_vertices: BTreeSet<_> = operand
        .edges
        .iter()
        .filter(|edge| matches!(edge.uses[..], [(a, ..), (b, ..)] if a == b))
        .flat_map(|edge| edge.ends)
        .collect();
    if operand.edges.iter().zip(&read.edges).any(|(edge, id)| {
        selected.binary_search(id).is_ok()
            && edge.ends.iter().any(|end| seam_vertices.contains(end))
    }) {
        return Err(refuse(
            edit.code(Cause::End),
            "a selected strip needs to cross a periodic seam",
        ));
    }

    let blend = match edit {
        Edit::Fillet(radius) => Blend::Round(radius),
        Edit::Chamfer { .. } => Blend::Flat(&setbacks),
    };
    let network = match construct(&read.model, read.body, &selected, &blend, step, true, dec)
        .map_err(|refusal| {
            if refusal.code == crate::fillet::RADIUS_TOO_LARGE
                && matches!(edit, Edit::Chamfer { .. })
            {
                refuse(
                    edit.code(Cause::Clearance),
                    "the bevel is wider than an edge it ends on: its rail end passes that edge's far end",
                )
            } else {
                refusal
            }
        })? {
        Ok(network) => network,
        Err(unbuilt) => {
            return Err(refuse(
                edit.code(match unbuilt.part {
                    Part::Source => Cause::Source,
                    Part::Clearance => Cause::Clearance,
                    Part::Support => Cause::Support,
                    Part::End => Cause::End,
                    Part::Border => Cause::Border,
                }),
                unbuilt.detail,
            ));
        }
    };
    let mut shortened = BTreeMap::new();
    for (index, old) in read.edges.iter().enumerate() {
        let Some(new) = network.replaced.get(old) else {
            continue;
        };
        let edge = &operand.edges[index];
        let before = read.model.edge(*old);
        let after = network.model.edge(*new);
        let border = || {
            refuse(
                edit.code(Cause::Border),
                format!(
                    "edge {} has no retained subrange for the moved ends",
                    edge.key
                ),
            )
        };
        let mut parameters = edge.parameters.clone();
        let [lo, hi] = if edge.parameters[0] < edge.parameters[1] {
            [&edge.parameters[0], &edge.parameters[1]]
        } else {
            [&edge.parameters[1], &edge.parameters[0]]
        };
        for (end, (was, now)) in [(before.start, after.start), (before.end, after.end)]
            .into_iter()
            .enumerate()
        {
            if now == was {
                continue;
            }
            let vertex = now.ok_or_else(border)?;
            let at = point64(
                &network
                    .model
                    .geom()
                    .position(network.model.vertex(vertex).point),
                dec,
            )?;
            let (_, t) = edge.path.nearest(at, edge.range);
            let t = Rational::from_f64_exact(t).ok_or_else(border)?;
            if &t <= lo || &t >= hi {
                return Err(border());
            }
            parameters[end] = t;
        }
        if parameters[0].cmp(&parameters[1]) != edge.parameters[0].cmp(&edge.parameters[1]) {
            return Err(border());
        }
        shortened.insert(*old, parameters);
    }

    // The margin: four times the widest gap proved for an edge of the body
    // with rule T1's floor, as the Boolean's reach is taken.
    let floor = source.tolerances().floor_mm.to_f64_nearest();
    let widest = operand
        .edges
        .iter()
        .fold(0.0f64, |widest, edge| widest.max(edge.tolerance));
    let fit = tolerance::own_fitted(&source.tolerances().floor_mm, None).target_mm;
    clearance(
        &read,
        &operand,
        &selected,
        &network,
        &shortened,
        edit,
        4.0 * (widest + floor),
        &fit,
        dec,
    )?;

    // Rule 1, decided once for each use of an edge on a kept face. A use of
    // an edge the strips left as it was is carried: the copy the source
    // holds. A use of an edge a strip ends on is shortened: the same copy
    // over the kept range. Every other use is new, and the embedding makes
    // it.
    let face_now: BTreeMap<FaceId, FaceId> = network.kept.iter().copied().collect();
    let mut uses = BTreeMap::new();
    for ((face, edge, sense), mut copy) in read.copies {
        let Some(new_face) = face_now.get(&face) else {
            continue;
        };
        let new_edge = network.replaced.get(&edge).copied().unwrap_or(edge);
        if let Some(range) = shortened.get(&edge) {
            let old = &read.known[&edge];
            let surface = read.model.geom().surface(read.model.face(face).surface);
            let curve = read.model.geom().curve(read.model.edge(edge).curve);
            let original = copy.ends.clone();
            for (end, t) in range.iter().enumerate() {
                if t == &old[end] {
                    continue;
                }
                let border = || {
                    refuse(
                        edit.code(Cause::Border),
                        "the moved end has no exact rational point on the retained UV copy",
                    )
                };
                copy.ends[end] = if let Some(spline) = &copy.curve {
                    let [lo, hi] = spline.domain();
                    if t < lo || t > hi {
                        return Err(border());
                    }
                    let at = spline.point_at(&Real::from_rational(t.clone()), dec)?;
                    [
                        dec.rational_value(&at.x)?.ok_or_else(border)?,
                        dec.rational_value(&at.y)?.ok_or_else(border)?,
                    ]
                } else if matches!((surface, curve), (Surface::Plane(_), Curve::Circle(_))) {
                    return Err(border());
                } else {
                    let share = (t - &old[0]) / (&old[1] - &old[0]);
                    let [a, b] = &original;
                    std::array::from_fn(|axis| &a[axis] + &(&share * &(&b[axis] - &a[axis])))
                };
            }
        }
        uses.insert((*new_face, new_edge, sense), copy);
    }
    let mut parameters = read.known;
    parameters.extend(
        shortened
            .into_iter()
            .map(|(old, range)| (network.replaced[&old], range)),
    );
    let positions = read
        .vertices
        .iter()
        .zip(&definition.vertices)
        .map(|(&id, vertex)| (id, vertex.position.clone()))
        .collect();
    let handover = Handover {
        positions,
        parameters,
        uses,
    };
    let (mut built, mut native_trims) = Ball::with_series_reciprocals(|| {
        definition_from_handover(
            &network.model,
            network.body,
            definition.name.clone(),
            &fit,
            &handover,
            dec,
        )
    })
    .map_err(|refusal| {
        if refusal.code == "features.retained-trim" {
            refuse(edit.code(Cause::Border), refusal.detail)
        } else {
            staged("embedding", refusal)
        }
    })?;
    // The source's keys for what was kept, and the step's for what is new.
    // An edge a strip ends on is a piece of the edge it was.
    let mut vertex_keys = BTreeMap::new();
    for (vertex, id) in definition.vertices.iter().zip(&read.vertices) {
        vertex_keys.insert(format!("{id:?}"), vertex.key.clone());
    }
    let mut edge_keys = BTreeMap::new();
    for (edge, id) in definition.edges.iter().zip(&read.edges) {
        edge_keys.insert(format!("{id:?}"), edge.key.clone());
        if let Some(piece) = network.replaced.get(id) {
            edge_keys.insert(format!("{piece:?}"), format!("{}/{step}/0", edge.key));
        }
    }
    let mut face_keys = BTreeMap::new();
    let mut face_origins = BTreeMap::new();
    for (face, id) in definition.faces.iter().zip(&read.faces) {
        if let Some(now) = face_now.get(id) {
            face_keys.insert(format!("{now:?}"), face.key.clone());
            face_origins.insert(face.key.clone(), origins(&face.key));
        }
    }
    let renamed = |names: &BTreeMap<String, String>, old: &str| {
        names
            .get(old)
            .cloned()
            .unwrap_or_else(|| format!("{step}/{old}"))
    };
    for strip in &network.strips {
        face_origins.insert(
            renamed(&face_keys, &format!("{strip:?}")),
            network.model.face_origins(*strip).to_vec(),
        );
    }
    for vertex in &mut built.vertices {
        vertex.key = renamed(&vertex_keys, &vertex.key);
    }
    for edge in &mut built.edges {
        edge.key = renamed(&edge_keys, &edge.key);
    }
    for face in &mut built.faces {
        face.key = renamed(&face_keys, &face.key);
    }
    for native in &mut native_trims {
        native.face = renamed(&face_keys, &native.face);
        native.edge = renamed(&edge_keys, &native.edge);
    }
    let body = Ball::with_series_reciprocals(|| {
        source.rebuild_with_certified_edges(built, native_trims, &bounds, dec)
    })
    .map_err(|refusal| staged("admission", refusal))?;
    Ok(Built {
        body,
        origins: face_origins,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use catallax_shapes::BSplineCurve;
    use catallax_topology::numerical::{NumericalOptions, build_with_native_trims};

    #[test]
    fn edits_refuse_to_shorten_a_spline_border() {
        let recipe = catallax_recipe::Recipe::parse(
            r#"{"format":"catallax-recipe/5","name":"Spline border",
                "steps":[{"id":"box","op":"block","size":["10","10","10"],
                    "pose":{"rotation":["1","0","0","0"],"translation":["0","0","0"]}}],
                "result":"box"}"#,
        )
        .unwrap();
        let mut dec = Decider::default();
        let exact = crate::evaluate(&recipe, &mut dec).unwrap();
        let options = NumericalOptions::default();
        let (mut definition, trims) = crate::numerical_embedding::definition_from_exact_model(
            &exact.model,
            exact.result,
            "Spline border".into(),
            &options.tolerance_mm,
            &mut dec,
        )
        .unwrap();
        let border = definition
            .edges
            .iter_mut()
            .find(|edge| {
                edge.vertices.iter().all(|&id| {
                    let [_, y, z] = &definition.vertices[id].position;
                    y == &Rational::zero() && z == &Rational::zero()
                })
            })
            .unwrap();
        let controls = border
            .vertices
            .map(|id| {
                let [x, y, z] = definition.vertices[id].position.clone();
                Point3::new(x.into(), y.into(), z.into())
            })
            .to_vec();
        let [zero, one] = [Rational::zero(), Rational::one()];
        border.curve = Curve::BSpline(
            BSplineCurve::new(
                1,
                vec![zero.clone(), zero.clone(), one.clone(), one.clone()],
                controls,
                vec![Real::one(); 2],
                &mut dec,
            )
            .unwrap(),
        );
        border.parameters = [zero, one];
        let body = build_with_native_trims(definition, trims, options, &mut dec).unwrap();
        let origins: BTreeMap<_, _> = exact
            .model
            .faces_of_body(exact.result)
            .into_iter()
            .map(|face| (format!("{face:?}"), exact.model.face_origins(face).to_vec()))
            .collect();
        let selection = serde_json::from_value(serde_json::json!([{"between": [
            {"step": "box", "role": {"side": {"segment": "x_min"}}},
            {"step": "box", "role": {"side": {"segment": "y_min"}}}
        ]}]))
        .unwrap();
        let reach = Rational::one();
        for (edit, code) in [
            (Edit::Fillet(&reach), "fillet.tolerant-border"),
            (
                Edit::Chamfer {
                    distances: [&reach; 2],
                    ordered: false,
                },
                "chamfer.tolerant-border",
            ),
        ] {
            let refusal = blend(
                &body,
                &edit,
                &selection,
                false,
                &StepId::new("edit").unwrap(),
                &|face| origins[face].clone(),
                &mut dec,
            )
            .err()
            .expect("the strip would shorten the spline border");
            assert_eq!(refusal.code, code, "{}", refusal.detail);
            assert!(
                refusal
                    .detail
                    .contains("cannot be shortened on its fitted curve")
            );
        }
    }
}
