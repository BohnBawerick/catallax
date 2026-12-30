//! A smooth closed body from a cage of flat faces.
//!
//! - [`form_surface`] gives the spline faces in binary64 for drawing and
//!   picking. A caller that moves points of one cage again and again keeps the
//!   [`FormLayout`] and asks it for each picture.
//! - [`form_solid`] gives the checked solid, as the recipe step `form` does
//!   (RECIPE.md section 4.28).

use crate::{BuildError, EvaluationOutcome, ImportFiles, evaluate_incremental_outcome};
use catallax_import::tolerant::edit::{EditSolid, Published};
use catallax_numbers::{Decider, MarkLog, Rational, Real, Refusal};
use catallax_recipe::{Cage, Operation, Origin, Recipe, Role, Step, StepId};
use catallax_shapes::form::{
    CageFault, CageMirror, ExactFace, FormCage, FormLayout, FormSurface, named,
};
use catallax_shapes::{
    BSplineCurve, BSplineSurface, Curve, Point3, PointDef, RationalAtlas, SplineBoundary,
    SplineSupport, Surface,
};
use catallax_topology::numerical::{
    CopyRule, CopySource, CopyTag, NumericalDefinition, NumericalEdge, NumericalFace,
    NumericalNativeTrim, NumericalOptions, NumericalTrim, NumericalVertex, tolerance,
};
use catallax_topology::{
    Body, BodyId, BodyKind, Coedge, Edge, EntityCounts, Face, Loop, Lump, Model, Sense, Shell,
    Trace, TracePath, Vertex,
};
use std::collections::BTreeMap;
use std::sync::Arc;

/// A form kept as one body of the model, with the recipe that built it.
#[derive(Clone, Debug, catallax_numbers::Transfer)]
pub struct ModelBody {
    recipe: Arc<Recipe>,
    model: Model,
    body: BodyId,
    tolerance_mm: Rational,
}

impl ModelBody {
    pub(crate) fn new(recipe: Arc<Recipe>, form: HeldForm) -> Self {
        Self {
            recipe,
            model: form.model,
            body: form.body,
            tolerance_mm: form.options.tolerance_mm,
        }
    }

    /// The tolerance the form was checked within, in millimetres. No vertex or
    /// edge of it has a wider one.
    pub fn tolerance_mm(&self) -> &Rational {
        &self.tolerance_mm
    }

    /// The STEP file of the form, written as every solid within a tolerance is,
    /// and opened from the written bytes.
    pub fn publish(&self, dec: &mut Decider) -> Result<Published, Refusal> {
        EditSolid::of_model(&self.model, self.body, dec)?.publish(dec)
    }

    /// The recipe the form was built from.
    pub fn recipe(&self) -> &Recipe {
        &self.recipe
    }

    /// The model that holds the form. It may also hold the body as it was
    /// before a tolerance was stored.
    pub fn model(&self) -> &Model {
        &self.model
    }

    /// The form.
    pub fn body(&self) -> BodyId {
        self.body
    }

    /// How many lumps, shells, faces, edges and vertices the form has.
    pub fn counts(&self) -> EntityCounts {
        self.model.counts(self.body)
    }
}

/// What a later bend or twist needs of a form, besides the model itself.
#[derive(Clone, Debug)]
pub(crate) struct HeldForm {
    pub(crate) model: Model,
    pub(crate) body: BodyId,
    pub(crate) floor_mm: Rational,
    pub(crate) options: NumericalOptions,
    pub(crate) origins: BTreeMap<String, Vec<Origin>>,
}

/// Reads a cage and checks that it is legal.
pub fn form_cage(cage: &Cage) -> Result<FormCage, CageFault> {
    if cage.form != Cage::VERSION {
        return Err(CageFault::written(
            format!(
                "this cage is written in version {} of the format, and version {} is known here",
                cage.form,
                Cage::VERSION
            ),
            [&[], &[]],
        ));
    }
    let [points, faces] = [&cage.point_ids, &cage.face_ids].map(|ids| {
        let mut late: Vec<u64> = ids
            .iter()
            .copied()
            .filter(|id| *id >= cage.next_id)
            .collect();
        late.sort_unstable();
        late
    });
    if !points.is_empty() || !faces.is_empty() {
        let late: Vec<String> = [("point", &points), ("face", &faces)]
            .into_iter()
            .filter(|(_, ids)| !ids.is_empty())
            .map(|(kind, ids)| named(kind, ids))
            .collect();
        return Err(CageFault::written(
            format!(
                "the cage's next number is {}, and {} already have that number or a later one",
                cage.next_id,
                late.join(" and ")
            ),
            [&points, &faces],
        ));
    }
    let mirrors: Vec<CageMirror> = cage
        .mirror
        .iter()
        .map(|mirror| CageMirror {
            axis: mirror.axis as usize,
            pairs: mirror.points.clone(),
        })
        .collect();
    FormCage::new(
        cage.points
            .iter()
            .map(|p| p.0.each_ref().map(|x| x.value().clone()))
            .collect(),
        cage.point_ids.clone(),
        cage.faces.clone(),
        cage.face_ids.clone(),
        &mirrors,
    )
}

/// The spline faces of a cage in binary64, one for each of its faces.
pub fn form_surface(cage: &Cage) -> Result<FormSurface, CageFault> {
    let cage = form_cage(cage)?;
    Ok(drawn(&cage, &FormLayout::new(&cage)))
}

/// Looks for a place where the form runs through itself or folds, and names
/// the two faces. The search is charged to the request, and its allowance and
/// deadline stop it.
pub fn form_crossing(
    cage: &FormCage,
    surface: &FormSurface,
    dec: &mut Decider,
) -> Result<Option<CageFault>, Refusal> {
    debug_assert_eq!(surface.faces.len(), cage.faces().len());
    crossing(cage, &FormLayout::new(cage), dec)
}

fn crossing(
    cage: &FormCage,
    layout: &FormLayout,
    dec: &mut Decider,
) -> Result<Option<CageFault>, Refusal> {
    let Some(found) = catallax_shapes::form::form_crossing(cage, layout, dec)? else {
        return Ok(None);
    };
    let mut faces = found.faces.map(|f| cage.face_ids()[f]).to_vec();
    faces.dedup();
    let place = found.near.map(|x| format!("{x:.3}")).join(", ");
    Ok(Some(CageFault {
        code: "form.crosses-itself",
        detail: match faces[..] {
            [face] => format!("face {face} of the form folds over itself near ({place})"),
            _ => format!(
                "faces {} and {} of the form run through each other near ({place})",
                faces[0], faces[1]
            ),
        },
        points: Vec::new(),
        faces,
    }))
}

fn drawn(cage: &FormCage, layout: &FormLayout) -> FormSurface {
    let points: Vec<[f64; 3]> = cage
        .points()
        .iter()
        .map(|p| p.each_ref().map(|x| x.to_f64_nearest()))
        .collect();
    layout.surface(&points)
}

/// The spline of a face with the proof that it is smooth. What is wrong with
/// one is said of the form's face.
fn support(face: &ExactFace, dec: &mut Decider) -> Result<RationalAtlas, Refusal> {
    proved(face, dec).map_err(|refusal| {
        if refusal.code != "shapes.rational-atlas-unproven" {
            return refusal;
        }
        Refusal::new(
            "form.unproven-face",
            format!(
                "face {} of the form turns too sharply to be shown smooth; move its points further apart",
                face.id
            ),
        )
    })
}

fn proved(face: &ExactFace, dec: &mut Decider) -> Result<RationalAtlas, Refusal> {
    let carrier = BSplineSurface::new(
        [3, 3],
        [face.knots.clone(), face.knots.clone()],
        [face.count, face.count],
        face.controls
            .iter()
            .map(|p| {
                let [x, y, z] = p.clone().map(Real::from);
                Point3::new(x, y, z)
            })
            .collect(),
        vec![Real::one(); face.controls.len()],
        dec,
    )?;
    let [atlas] = <[_; 1]>::try_from(RationalAtlas::partition_with_polynomial_bounds(
        carrier,
        [false, false],
        dec,
    )?)
    .map_err(|_| {
        Refusal::new(
            "form.crosses-itself",
            format!("face {} of the form has a crease inside", face.id),
        )
    })?;
    Ok(atlas)
}

/// The solid of a cage, checked as every body that is not exact is, with the
/// origins of each face.
///
/// The faces are the splines [`FormLayout::exact`] gives, with rational
/// control points. An edge is the boundary of one of its two faces. Each copy
/// is derived, with a bound of zero. The faces are proved not to run into one
/// another, so
/// [`measured_proved_body`](catallax_topology::numerical::measured_proved_body)
/// only applies the tolerance rules and checks the topology.
pub(crate) fn admit(cage: &Cage, step: &StepId, dec: &mut Decider) -> Result<HeldForm, Refusal> {
    let cage = form_cage(cage)?;
    let layout = FormLayout::new(&cage);
    if let Some(fault) = crossing(&cage, &layout, dec)? {
        return Err(fault.into());
    }
    // One for each control point, before they are worked out exactly.
    dec.charge_work(layout.controls_count() as u64)?;
    let exact = layout.exact(&cage);
    let atlases = exact
        .iter()
        .map(|face| support(face, dec))
        .collect::<Result<Vec<_>, _>>()?;
    let vertices: Vec<NumericalVertex> = cage
        .fans()
        .iter()
        .zip(cage.point_ids())
        .map(|(fan, id)| {
            let [f, corner] = fan[0];
            let (n, controls) = (exact[f].count, &exact[f].controls);
            NumericalVertex {
                key: format!("{step}/point/{id}"),
                position: controls[[0, n * (n - 1), n * n - 1, n - 1][corner]].clone(),
            }
        })
        .collect();
    let keys: Vec<String> = exact
        .iter()
        .map(|face| format!("{step}/face/{}", face.id))
        .collect();
    let mut edges = Vec::with_capacity(cage.edges().len());
    let mut uses = vec![[None; 4]; exact.len()];
    for (index, edge) in cage.edges().iter().enumerate() {
        // The face cut into more pieces gives the curve. Sides two and three
        // of a face run against its parameters.
        let owner = usize::from(exact[edge.faces[1]].count > exact[edge.faces[0]].count);
        let (face, side) = (edge.faces[owner], edge.sides[owner]);
        let (boundary, forward) = [
            (SplineBoundary::VMin, true),
            (SplineBoundary::UMax, true),
            (SplineBoundary::VMax, false),
            (SplineBoundary::UMin, false),
        ][side];
        let [a, b] = edge.ends;
        let along_owner = if owner == 0 { [a, b] } else { [b, a] };
        let ends = if forward {
            along_owner
        } else {
            [along_owner[1], along_owner[0]]
        };
        // By the lesser number first, whatever order the cage lists them in.
        let mut beside = edge.faces.map(|f| exact[f].id);
        beside.sort_unstable();
        edges.push(NumericalEdge {
            key: format!("{step}/edge/{}/{}", beside[0], beside[1]),
            curve: Curve::BSpline(BSplineCurve::boundary(atlases[face].source(), boundary)),
            vertices: ends,
            parameters: [Rational::zero(), Rational::one()],
        });
        for k in 0..2 {
            uses[edge.faces[k]][edge.sides[k]] = Some((index, (k == owner) == forward, k == owner));
        }
    }
    let corner = |k: usize| {
        let at = |x: bool| if x { Rational::one() } else { Rational::zero() };
        [at(k == 1 || k == 2), at(k >= 2)]
    };
    let mut faces = Vec::with_capacity(exact.len());
    let mut native = Vec::with_capacity(4 * exact.len());
    let mut origins = BTreeMap::new();
    for ((face, atlas), (key, uses)) in exact.iter().zip(atlases).zip(keys.iter().zip(uses)) {
        let mut row = Vec::with_capacity(4);
        for (side, used) in uses.into_iter().enumerate() {
            let (edge, same, own) = used.expect("every side of a legal cage is an edge");
            let uv = [corner(side), corner((side + 1) % 4)];
            let tag = CopyTag::Derived {
                from: CopySource::Carrier,
                rule: if own {
                    CopyRule::BlendRow
                } else {
                    CopyRule::ExactComposition
                },
                bound: Rational::zero(),
            };
            let [start, end] = if same {
                [&uv[0], &uv[1]]
            } else {
                [&uv[1], &uv[0]]
            };
            let place = |uv: &[Rational; 2]| {
                let [u, v] = uv.clone().map(Real::from);
                Point3::new(u, v, Real::zero())
            };
            native.push(NumericalNativeTrim {
                face: key.clone(),
                boundary: 0,
                use_index: side,
                edge: edges[edge].key.clone(),
                curve: BSplineCurve::new(
                    1,
                    [0, 0, 1, 1].map(Rational::from_i64).to_vec(),
                    vec![place(start), place(end)],
                    vec![Real::one(); 2],
                    dec,
                )?,
                tag: tag.clone(),
            });
            row.push(NumericalTrim {
                edge,
                sense: if same { Sense::Same } else { Sense::Reversed },
                uv,
                tag,
            });
        }
        origins.insert(
            key.clone(),
            vec![Origin {
                step: step.clone(),
                role: Role::Form { face: face.id },
            }],
        );
        faces.push(NumericalFace {
            key: key.clone(),
            surface: Surface::BSpline(SplineSupport::RationalAtlas(atlas)),
            sense: Sense::Same,
            loops: vec![row],
        });
    }
    let positions: Vec<[Rational; 3]> = vertices.iter().map(|v| v.position.clone()).collect();
    let floor = tolerance::BodyFrame::of_points(&positions).floor_mm();
    let cap = tolerance::own_fitted(&floor, None).cap_mm;
    let mut model = Model::new();
    let points: Vec<_> = vertices
        .iter()
        .map(|vertex| {
            let [x, y, z] = vertex.position.clone();
            model.geom_mut().add_point(PointDef::Explicit(Point3::new(
                x.into(),
                y.into(),
                z.into(),
            )))
        })
        .collect();
    let curves: Vec<_> = edges
        .iter()
        .map(|edge| model.geom_mut().add_curve(edge.curve.clone()))
        .collect();
    let surfaces: Vec<_> = faces
        .iter()
        .map(|face| model.geom_mut().add_surface(face.surface.clone()))
        .collect();
    let vertex_ids: Vec<_> = points
        .iter()
        .map(|point| {
            model.add_vertex(Vertex {
                point: *point,
                tolerance: None,
            })
        })
        .collect();
    let edge_ids: Vec<_> = edges
        .iter()
        .enumerate()
        .map(|(index, edge)| {
            model.add_ranged_edge(
                Edge {
                    curve: curves[index],
                    sense: Sense::Same,
                    start: Some(vertex_ids[edge.vertices[0]]),
                    end: Some(vertex_ids[edge.vertices[1]]),
                    tolerance: None,
                },
                [Rational::zero(), Rational::one()],
            )
        })
        .collect();
    let mut copies = native.into_iter();
    let mut face_ids = Vec::with_capacity(faces.len());
    for (index, face) in faces.iter().enumerate() {
        let mut loops = Vec::with_capacity(face.loops.len());
        for boundary in &face.loops {
            let mut coedges = Vec::with_capacity(boundary.len());
            for trim in boundary {
                let copy = copies.next().ok_or_else(|| {
                    Refusal::new("form.source", "a form edge has no copy on its face")
                })?;
                coedges.push(model.add_traced_coedge(
                    Coedge {
                        edge: edge_ids[trim.edge],
                        sense: trim.sense,
                    },
                    Trace {
                        path: TracePath::Curve(copy.curve),
                        tag: trim.tag.clone(),
                    },
                ));
            }
            loops.push(model.add_loop(Loop::Coedges(coedges)));
        }
        face_ids.push(model.add_named_face(
            Face {
                surface: surfaces[index],
                sense: face.sense,
                loops,
                tolerance: None,
            },
            origins.get(&face.key).cloned().unwrap_or_default(),
        ));
    }
    let shell = model.add_shell(Shell { faces: face_ids });
    let lump = model.add_lump(Lump {
        shells: vec![shell],
    });
    let body = model.add_body(Body {
        kind: BodyKind::Solid,
        lumps: vec![lump],
        wires: Vec::new(),
        marks: MarkLog::new(),
    });
    let measured =
        catallax_topology::numerical::measured_proved_body(&mut model, body, &cap, &cap, dec)?;
    Ok(HeldForm {
        model,
        body: measured.body,
        floor_mm: floor,
        options: NumericalOptions {
            tolerance_mm: cap,
            vertex_tolerance_mm: None,
        },
        origins,
    })
}

/// The definition a bend or a twist still refits, read back from the model.
///
/// The form itself is not stored as one. Face keys are `{step}/face/{id}`
/// from the form origin, which is what the refit looks up.
pub(crate) fn definition_of(
    model: &Model,
    body: BodyId,
) -> Result<(NumericalDefinition, Vec<NumericalNativeTrim>), Refusal> {
    let faces = model.faces_of_body(body);
    let step = faces
        .first()
        .and_then(|face| model.face_origins(*face).first())
        .map(|origin| origin.step.clone())
        .ok_or_else(|| Refusal::new("form.source", "a form face has no origin"))?;
    let vertex_ids = model.vertices_of_body(body);
    let edge_ids = model.edges_of_body(body);
    let vertex_at: BTreeMap<_, _> = vertex_ids
        .iter()
        .enumerate()
        .map(|(index, id)| (*id, index))
        .collect();
    let edge_at: BTreeMap<_, _> = edge_ids
        .iter()
        .enumerate()
        .map(|(index, id)| (*id, index))
        .collect();
    // The face of the cage a face of the form stands for.
    let form_face = |face| {
        model
            .face_origins(face)
            .iter()
            .find_map(|origin| match origin.role {
                Role::Form { face } => Some(face),
                _ => None,
            })
            .ok_or_else(|| Refusal::new("form.source", "a form face lost its origin"))
    };
    // An edge is named by the two faces of the cage beside it.
    let mut beside: BTreeMap<_, Vec<_>> = BTreeMap::new();
    for face in &faces {
        let id = form_face(*face)?;
        for boundary in &model.face(*face).loops {
            let Loop::Coedges(coedges) = model.loop_(*boundary) else {
                return Err(Refusal::new(
                    "form.source",
                    "a form face has a point boundary",
                ));
            };
            for coedge in coedges {
                beside
                    .entry(model.coedge(*coedge).edge)
                    .or_default()
                    .push(id);
            }
        }
    }
    for ids in beside.values_mut() {
        ids.sort_unstable();
    }
    let number = |value: &Real| {
        value
            .as_rational()
            .or_else(|| value.plain_rational())
            .ok_or_else(|| {
                Refusal::new(
                    "form.source",
                    "a coordinate of a form is not a rational number",
                )
            })
    };
    let vertices = vertex_ids
        .iter()
        .enumerate()
        .map(|(index, id)| {
            let point = model.geom().position(model.vertex(*id).point);
            Ok(NumericalVertex {
                key: format!("{step}/point/{index}"),
                position: [number(&point.x)?, number(&point.y)?, number(&point.z)?],
            })
        })
        .collect::<Result<Vec<_>, Refusal>>()?;
    let edges = edge_ids
        .iter()
        .map(|id| {
            let [a, b] = beside[id][..] else {
                return Err(Refusal::new(
                    "form.source",
                    "a form edge is not between two faces",
                ));
            };
            let edge = model.edge(*id);
            let range = model.edge_range(*id).ok_or_else(|| {
                Refusal::new(
                    "form.source",
                    "a form edge does not say which part of its curve it is",
                )
            })?;
            let (Some(start), Some(end)) = (edge.start, edge.end) else {
                return Err(Refusal::new("form.source", "a form edge has no end"));
            };
            let parameters = if edge.sense == Sense::Same {
                range.clone()
            } else {
                [range[1].clone(), range[0].clone()]
            };
            Ok(NumericalEdge {
                key: format!("{step}/edge/{a}/{b}"),
                curve: model.geom().curve(edge.curve).clone(),
                vertices: [vertex_at[&start], vertex_at[&end]],
                parameters,
            })
        })
        .collect::<Result<Vec<_>, Refusal>>()?;
    let mut native = Vec::new();
    let mut definition_faces = Vec::with_capacity(faces.len());
    for face_id in faces {
        let face = model.face(face_id);
        let key = format!("{step}/face/{}", form_face(face_id)?);
        let mut loops = Vec::with_capacity(face.loops.len());
        for (boundary, loop_id) in face.loops.iter().enumerate() {
            let Loop::Coedges(coedges) = model.loop_(*loop_id) else {
                return Err(Refusal::new(
                    "form.source",
                    "a form face has a point boundary",
                ));
            };
            let mut row = Vec::with_capacity(coedges.len());
            for (use_index, coedge_id) in coedges.iter().enumerate() {
                let coedge = model.coedge(*coedge_id);
                let trace = model.trace(*coedge_id).ok_or_else(|| {
                    Refusal::new("form.source", "a form edge has no copy on its face")
                })?;
                let TracePath::Curve(curve) = &trace.path else {
                    return Err(Refusal::new("form.source", "a form copy is not a curve"));
                };
                let at = |control: usize| -> Result<[Rational; 2], Refusal> {
                    let point = curve.control(control);
                    Ok([number(&point.x)?, number(&point.y)?])
                };
                let [low, high] = [at(0)?, at(1)?];
                let uv = if coedge.sense == Sense::Same {
                    [low, high]
                } else {
                    [high, low]
                };
                native.push(NumericalNativeTrim {
                    face: key.clone(),
                    boundary,
                    use_index,
                    edge: edges[edge_at[&coedge.edge]].key.clone(),
                    curve: curve.clone(),
                    tag: trace.tag.clone(),
                });
                row.push(NumericalTrim {
                    edge: edge_at[&coedge.edge],
                    sense: coedge.sense,
                    uv,
                    tag: trace.tag.clone(),
                });
            }
            loops.push(row);
        }
        definition_faces.push(NumericalFace {
            key,
            surface: model.geom().surface(face.surface).clone(),
            sense: face.sense,
            loops,
        });
    }
    Ok((
        NumericalDefinition {
            name: step.to_string(),
            vertices,
            edges,
            faces: definition_faces,
        },
        native,
    ))
}

/// The checked solid of a cage: the result of a recipe with this one step.
pub fn form_solid(cage: &Cage, dec: &mut Decider) -> Result<Arc<ModelBody>, BuildError> {
    let id = StepId::new("form").expect("a plain step name");
    let recipe = Recipe {
        format: catallax_recipe::FORMAT_V6.into(),
        name: "form".into(),
        description: String::new(),
        steps: vec![Step {
            id: id.clone(),
            op: Operation::Form { cage: cage.clone() },
        }],
        result: id,
        materials: Vec::new(),
    };
    match evaluate_incremental_outcome(&recipe, None, &ImportFiles::new(), dec)? {
        EvaluationOutcome::Model(form) => Ok(form),
        EvaluationOutcome::Numerical(_) => unreachable!("a form is a body of the model"),
        EvaluationOutcome::Exact(_) => unreachable!("a form is admitted within a tolerance"),
        EvaluationOutcome::Tolerant(_) => unreachable!("nothing was cut from the form"),
    }
}
