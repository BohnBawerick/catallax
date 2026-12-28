//! Several placed copies of parts: the inputs of an assembly view, the
//! binary64 placement of a drawing curve, and the viewer's edges.
//!
//! A part is defined once, in its own coordinates, and placed by exact
//! isometries. What a query finds about a definition it finds once, however
//! many instances use it; an instance adds only its placement.

use catallax_intersect::curve_is_closed;
use catallax_numbers::{Answer, Answered, Decider, MarkLog, Refusal};
use catallax_shapes::Isometry;
use catallax_topology::{BodyId, EdgeId, FaceId, Model, Sense};

use super::drawing::{DrawingCurve, DrawnCurve, edge_drawn, out};
use super::{piece_point, stops_the_view};
use crate::queries::{QueryRefusal, query_refusal, sign};

/// One part, in its own coordinates.
#[derive(Clone, Copy, Debug)]
pub struct PartDefinition<'a> {
    /// The model holding the body. Definitions may share one.
    pub model: &'a Model,
    /// The part's body.
    pub body: BodyId,
}

/// One placed copy of a part.
#[derive(Clone, Debug)]
pub struct PartInstance {
    /// Index of its definition.
    pub definition: usize,
    /// Motion from part coordinates to assembly coordinates. Rational
    /// matrices, as from a [`catallax_shapes::Pose`] of a rational
    /// quaternion, keep the view's numbers short.
    pub placement: Isometry,
}

/// A placement in binary64, for drawing curves and display meshes. Each entry
/// is the nearest binary64 value of the exact one. An assembly view whose
/// allowance cannot pay for that of an irrational entry takes the middle of the
/// number's own error bounds instead.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct DrawingPlacement {
    /// Orthogonal matrix, by rows.
    pub matrix: [[f64; 3]; 3],
    /// Translation after it, in millimetres.
    pub translation: [f64; 3],
    /// The placement mirrors the part.
    pub reversing: bool,
}

impl DrawingPlacement {
    pub(super) fn new(map: &Isometry, dec: &mut Decider) -> Result<Self, Refusal> {
        let mut matrix = [[0.0; 3]; 3];
        for (row, exact) in matrix.iter_mut().zip(map.matrix()) {
            for (value, exact) in row.iter_mut().zip(exact) {
                *value = out(exact, dec)?;
            }
        }
        let t = &map.translation;
        Ok(Self {
            matrix,
            translation: [out(&t.x, dec)?, out(&t.y, dec)?, out(&t.z, dec)?],
            reversing: map.reversing(),
        })
    }

    /// The placement without the work to refine it: each irrational entry is
    /// the middle of the interval the number already carries.
    pub(super) fn unrefined(map: &Isometry) -> Self {
        let t = &map.translation;
        Self {
            matrix: std::array::from_fn(|r| std::array::from_fn(|c| map.matrix()[r][c].to_f64())),
            translation: [t.x.to_f64(), t.y.to_f64(), t.z.to_f64()],
            reversing: map.reversing(),
        }
    }

    /// A direction of the part, in the assembly.
    pub fn vector(&self, v: [f64; 3]) -> [f64; 3] {
        self.matrix.map(|m| m[0] * v[0] + m[1] * v[1] + m[2] * v[2])
    }

    /// A point of the part, in the assembly.
    pub fn point(&self, p: [f64; 3]) -> [f64; 3] {
        let q = self.vector(p);
        std::array::from_fn(|k| q[k] + self.translation[k])
    }

    /// A drawing curve of the part, in the assembly, run the same way.
    pub fn curve(&self, curve: &DrawingCurve) -> DrawingCurve {
        // A mirror image runs clockwise about the mirrored axis.
        let axis = |n: [f64; 3]| {
            let n = self.vector(n);
            if self.reversing { n.map(|x| -x) } else { n }
        };
        match curve {
            DrawingCurve::Line { a, b } => DrawingCurve::Line {
                a: self.point(*a),
                b: self.point(*b),
            },
            DrawingCurve::Arc {
                center,
                normal,
                x_axis,
                radius,
                start_deg,
                end_deg,
            } => DrawingCurve::Arc {
                center: self.point(*center),
                normal: axis(*normal),
                x_axis: self.vector(*x_axis),
                radius: *radius,
                start_deg: *start_deg,
                end_deg: *end_deg,
            },
            DrawingCurve::Circle {
                center,
                normal,
                radius,
            } => DrawingCurve::Circle {
                center: self.point(*center),
                normal: axis(*normal),
                radius: *radius,
            },
            DrawingCurve::Nurbs {
                degree,
                knots,
                points,
                weights,
            } => DrawingCurve::Nurbs {
                degree: *degree,
                knots: knots.clone(),
                points: points.iter().map(|p| self.point(*p)).collect(),
                weights: weights.clone(),
            },
        }
    }
}

/// Runs a query on placed parts whose instances all name a definition. A
/// refusal lists every definition's size, in order.
pub(super) fn checked<T>(
    definitions: &[PartDefinition],
    instances: &[PartInstance],
    run: impl FnOnce() -> Answered<T>,
) -> Result<Answer<T>, QueryRefusal> {
    let answer = if instances.iter().all(|i| i.definition < definitions.len()) {
        crate::measured(run)
    } else {
        Err(Refusal::new(
            "app.view-instance",
            "an instance names a part definition that is not in the list",
        ))
    };
    answer.map_err(|refusal| QueryRefusal {
        operands: definitions
            .iter()
            .flat_map(|d| query_refusal(d.model, &[d.body], refusal.clone()).operands)
            .collect(),
        refusal,
    })
}

/// How an edge separates its faces, as a viewer styles it.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum EdgeKind {
    /// Its two faces are proved to meet at an angle, or it bounds one face.
    Sharp,
    /// Its two faces are proved tangent: the exact test that marks a drawing's
    /// strokes smooth, at a point inside the edge.
    Smooth,
    /// The same face lies on both sides.
    Seam,
    /// Not decided, as for an edge drawn by a fitted curve. Show it like a
    /// sharp edge.
    Unproved,
}

/// One edge of a part, for a viewer.
#[derive(Clone, Debug)]
pub struct PartEdge {
    /// The edge, in the definition's model: the id its display mesh gives the
    /// edge's polyline.
    pub edge: EdgeId,
    /// Its faces.
    pub faces: Vec<FaceId>,
    /// How it separates them.
    pub kind: EdgeKind,
    /// Its curve in part coordinates, from its start to its end, with the fit
    /// of an approximate one; or why it has none. The edge is listed either
    /// way.
    pub drawn: Result<DrawnCurve, Refusal>,
}

/// Where a viewer shows one copy of a part's edges.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PlacedEdges {
    /// Index into [`AssemblyEdges::definitions`].
    pub definition: usize,
    /// Where the copy stands.
    pub placement: DrawingPlacement,
}

/// The edges of an assembly for a viewer: each part's edges once, and one
/// placement per instance.
#[derive(Clone, Debug)]
pub struct AssemblyEdges {
    /// Every definition's edges, in edge order.
    pub definitions: Vec<Vec<PartEdge>>,
    /// The instances, in input order.
    pub instances: Vec<PlacedEdges>,
}

fn edge_kind(
    scratch: &mut Model,
    edge: EdgeId,
    faces: &[FaceId],
    marks: &mut MarkLog,
    dec: &mut Decider,
) -> Result<EdgeKind, Refusal> {
    let &[f, g] = faces else {
        return Ok(EdgeKind::Sharp);
    };
    let stored = scratch.edge(edge).clone();
    let ends = match (stored.start, stored.end) {
        (Some(a), Some(b)) if a != b => {
            let (a, b) = (scratch.vertex(a).point, scratch.vertex(b).point);
            match stored.sense {
                Sense::Same => (Some(a), Some(b)),
                Sense::Reversed => (Some(b), Some(a)),
            }
        }
        _ => (None, None),
    };
    let closed = curve_is_closed(scratch.geom(), stored.curve, dec)?;
    let p = piece_point(scratch, stored.curve, closed, ends, marks, dec)?;
    let [n, m] = [f, g].map(|face| scratch.face(face).surface);
    let n = scratch.geom().surface(n).normal_at(&p, dec)?;
    let m = scratch.geom().surface(m).normal_at(&p, dec)?;
    Ok(if sign(&n.cross(&m).norm_squared(), dec)? == 0 {
        EdgeKind::Smooth
    } else {
        EdgeKind::Sharp
    })
}

/// The faces an edge bounds, and whether one face lies on both its sides.
pub(super) fn edge_faces(model: &Model, edge: EdgeId) -> (Vec<FaceId>, bool) {
    let uses = model.coedges_of_edge(edge);
    let mut faces: Vec<FaceId> = Vec::new();
    for &coedge in &uses {
        if let Some((_, face)) = model.owner_of_coedge(coedge)
            && !faces.contains(&face)
        {
            faces.push(face);
        }
    }
    let seam = faces.len() == 1 && uses.len() >= 2;
    (faces, seam)
}

fn part_edges(
    definition: PartDefinition,
    marks: &mut MarkLog,
    dec: &mut Decider,
) -> Result<Vec<PartEdge>, Refusal> {
    let PartDefinition { model, body } = definition;
    let mut scratch = model.clone();
    let mut edges = Vec::new();
    for edge in model.edges_of_body(body) {
        dec.check_deadline()?;
        let (faces, seam) = edge_faces(model, edge);
        let drawn = match edge_drawn(model, edge, dec) {
            Ok(drawn) => {
                marks.extend(&drawn.marks);
                Ok(drawn.value)
            }
            Err(refusal) if stops_the_view(&refusal) => return Err(refusal),
            Err(refusal) => Err(refusal),
        };
        let kind = if seam {
            EdgeKind::Seam
        } else if drawn.as_ref().is_ok_and(|d| d.fit.is_none()) {
            match edge_kind(&mut scratch, edge, &faces, marks, dec) {
                Err(refusal) if stops_the_view(&refusal) => return Err(refusal),
                kind => kind.unwrap_or(EdgeKind::Unproved),
            }
        } else {
            EdgeKind::Unproved
        };
        edges.push(PartEdge {
            edge,
            faces,
            kind,
            drawn,
        });
    }
    Ok(edges)
}

/// The edges a viewer shows on an assembly. Each definition is drawn and
/// classified once, whatever the number of its instances; show it at each
/// instance's placement. Every edge of every definition is listed.
pub fn assembly_edges(
    definitions: &[PartDefinition],
    instances: &[PartInstance],
    dec: &mut Decider,
) -> Result<Answer<AssemblyEdges>, QueryRefusal> {
    checked(definitions, instances, || {
        let mut marks = MarkLog::new();
        let mut edges = Vec::with_capacity(definitions.len());
        for &definition in definitions {
            edges.push(part_edges(definition, &mut marks, dec)?);
        }
        let mut placed = Vec::with_capacity(instances.len());
        for instance in instances {
            placed.push(PlacedEdges {
                definition: instance.definition,
                placement: DrawingPlacement::new(&instance.placement, dec)?,
            });
        }
        Ok(Answer::with_marks(
            AssemblyEdges {
                definitions: edges,
                instances: placed,
            },
            marks,
        ))
    })
}
