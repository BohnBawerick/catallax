//! A body of the one solid that is known within a tolerance, warped.

use super::{SourceGaps, Warp, WarpBounds, bad, below, warp};
use crate::numerical_embedding::surface_parameters;
use crate::tolerance::{self, BodyFrame};
use catallax_import::tolerant::edit::EditSolid;
use catallax_numbers::{Decider, Rational, Real, Refusal};
use catallax_shapes::{ChartedSurface, Point3, PointDef, RationalAtlas, SplineSupport, Surface};
use catallax_topology::numerical::{
    CopyTag, NumericalDefinition, NumericalEdge, NumericalFace, NumericalNativeTrim, NumericalTrim,
    NumericalVertex,
};
use catallax_topology::{
    Body, BodyId, Coedge, Edge, Face, Loop, Lump, Model, Sense, Shell, Trace, TracePath, Vertex,
};
use std::collections::BTreeMap;

/// Bends or twists a body that is known within a tolerance. Every face and edge is refitted
/// as an exact body's are, with the same proof. The gaps of such a body are measured, and
/// so are those of the result. The faces keep their origins.
pub(crate) fn warped(
    solid: &EditSolid,
    map: &Warp,
    bounds: &WarpBounds,
    dec: &mut Decider,
) -> Result<EditSolid, Refusal> {
    let (model, body) = solid.to_model(dec)?;
    let within = Rational::from_f64_exact(solid.tolerance_mm())
        .ok_or_else(|| bad("the body has no tolerance"))?;
    let held = Held::of(&model, body, &within, dec)?;
    let corners: Vec<_> = (held.definition.vertices.iter())
        .map(|v| v.position.clone())
        .collect();
    let fitted = tolerance::own_fitted(&BodyFrame::of_points(&corners).floor_mm(), None);
    let gaps = SourceGaps {
        stated: None,
        cap_mm: below(&fitted.cap_mm.max(within)),
        exact: false,
    };
    let target = fitted.target_mm.to_f64_nearest();
    let made = warp(
        &held.definition,
        &held.trims,
        map,
        bounds,
        target,
        &gaps,
        dec,
    )?;
    let (model, body) = refitted(&model, body, made.definition, made.native_trims, dec)?;
    EditSolid::of_refitted(&model, body, dec)
}

/// The body with the places, the curves, the surfaces and the paths of a warp's tables,
/// which are in the order of its own.
fn refitted(
    source: &Model,
    body: BodyId,
    tables: NumericalDefinition,
    paths: Vec<NumericalNativeTrim>,
    dec: &mut Decider,
) -> Result<(Model, BodyId), Refusal> {
    let mut model = Model::new();
    let mut vertices = BTreeMap::new();
    for (id, made) in source
        .vertices_of_body(body)
        .into_iter()
        .zip(tables.vertices)
    {
        dec.charge_work(1)?;
        let [x, y, z] = made.position.map(Real::from);
        let place = PointDef::Explicit(Point3::new(x, y, z));
        let point = model.geom_mut().add_point(place);
        let tolerance = source.vertex(id).tolerance.clone();
        vertices.insert(id, model.add_vertex(Vertex { point, tolerance }));
    }
    let mut edges = BTreeMap::new();
    for (id, made) in source.edges_of_body(body).into_iter().zip(tables.edges) {
        dec.charge_work(1)?;
        let old = source.edge(id);
        let edge = Edge {
            curve: model.geom_mut().add_curve(made.curve),
            sense: old.sense,
            start: old.start.map(|v| vertices[&v]),
            end: old.end.map(|v| vertices[&v]),
            tolerance: old.tolerance.clone(),
        };
        edges.insert(id, model.add_ranged_edge(edge, made.parameters));
    }
    let mut paths = paths.into_iter();
    let mut faces = BTreeMap::new();
    for (id, made) in source.faces_of_body(body).into_iter().zip(tables.faces) {
        dec.charge_work(1)?;
        let old = source.face(id);
        let mut loops = Vec::with_capacity(old.loops.len());
        for row in &old.loops {
            let Loop::Coedges(uses) = source.loop_(*row) else {
                unreachable!("read by Held::of");
            };
            let uses = (uses.iter().zip(&mut paths))
                .map(|(&coedge, path)| {
                    let used = source.coedge(coedge);
                    let coedge = Coedge {
                        edge: edges[&used.edge],
                        sense: used.sense,
                    };
                    model.add_traced_coedge(coedge, Trace::new(TracePath::Curve(path.curve)))
                })
                .collect();
            loops.push(model.add_loop(Loop::Coedges(uses)));
        }
        let face = Face {
            surface: model.geom_mut().add_surface(made.surface),
            sense: old.sense,
            loops,
            tolerance: old.tolerance.clone(),
        };
        let origins = source.face_origins(id).to_vec();
        faces.insert(id, model.add_named_face(face, origins));
    }
    let old = source.body(body);
    let mut lumps = Vec::with_capacity(old.lumps.len());
    for lump in &old.lumps {
        let mut shells = Vec::new();
        for shell in &source.lump(*lump).shells {
            let faces = (source.shell(*shell).faces.iter())
                .map(|face| faces[face])
                .collect();
            shells.push(model.add_shell(Shell { faces }));
        }
        lumps.push(model.add_lump(Lump { shells }));
    }
    let body = model.add_body(Body {
        lumps,
        ..old.clone()
    });
    Ok((model, body))
}

/// A body with its faces' paths, in tables that a warp reads.
struct Held {
    definition: NumericalDefinition,
    trims: Vec<NumericalNativeTrim>,
}

fn rational(value: &Real) -> Result<Rational, Refusal> {
    value
        .plain_rational()
        .ok_or_else(|| bad("a corner of the body has no rational place"))
}

/// The surface as one that a warp takes: a spline is one regular piece.
fn carrier(surface: &Surface, dec: &mut Decider) -> Result<Surface, Refusal> {
    let Surface::Charted(ChartedSurface::Spline(patch)) = surface else {
        return Ok(surface.clone());
    };
    let pieces =
        RationalAtlas::partition_with_polynomial_bounds((**patch).clone(), [false; 2], dec)?;
    let [atlas] = <[_; 1]>::try_from(pieces).map_err(|_| {
        super::refusal(
            "deform.unsupported-face",
            "a spline surface of the body is not one regular piece",
        )
    })?;
    Ok(Surface::BSpline(SplineSupport::RationalAtlas(atlas)))
}

impl Held {
    /// Reads a body whose uses have a path on every face that is not flat, and whose edges
    /// have their ranges. The corners of a flat face are known to `within` millimetres.
    fn of(
        model: &Model,
        body: BodyId,
        within: &Rational,
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        let mut vertex_at = BTreeMap::new();
        let mut vertices = Vec::new();
        for id in model.vertices_of_body(body) {
            dec.charge_work(1)?;
            let place = model.geom().position(model.vertex(id).point);
            vertex_at.insert(id, vertices.len());
            vertices.push(NumericalVertex {
                key: format!("{id:?}"),
                position: [
                    rational(&place.x)?,
                    rational(&place.y)?,
                    rational(&place.z)?,
                ],
            });
        }
        let mut edge_at = BTreeMap::new();
        let mut edges = Vec::new();
        for id in model.edges_of_body(body) {
            dec.charge_work(1)?;
            let edge = model.edge(id);
            let (Some(range), Some(start), Some(end), Sense::Same) =
                (model.edge_range(id), edge.start, edge.end, edge.sense)
            else {
                return Err(bad("an edge of the body has no range along its curve"));
            };
            edge_at.insert(id, edges.len());
            edges.push(NumericalEdge {
                key: format!("{id:?}"),
                curve: model.geom().curve(edge.curve).clone(),
                vertices: [vertex_at[&start], vertex_at[&end]],
                parameters: range.clone(),
            });
        }
        let mut held = Self {
            definition: NumericalDefinition {
                name: String::new(),
                vertices,
                edges,
                faces: Vec::new(),
            },
            trims: Vec::new(),
        };
        for id in model.faces_of_body(body) {
            dec.charge_work(1)?;
            let face = model.face(id);
            let key = format!("{id:?}");
            let surface = model.geom().surface(face.surface);
            let mut loops = Vec::with_capacity(face.loops.len());
            for (boundary, row) in face.loops.iter().enumerate() {
                let Loop::Coedges(uses) = model.loop_(*row) else {
                    return Err(super::refusal(
                        "deform.unsupported-face",
                        "a face of the body has a boundary that is one point",
                    ));
                };
                let mut trims = Vec::with_capacity(uses.len());
                for (use_index, &coedge) in uses.iter().enumerate() {
                    let used = model.coedge(coedge);
                    let edge = &held.definition.edges[edge_at[&used.edge]];
                    let mut uv = match model.trace(coedge).map(|trace| &trace.path) {
                        Some(TracePath::Straight(ends)) => (**ends).clone(),
                        Some(TracePath::Curve(path)) => {
                            held.trims.push(NumericalNativeTrim {
                                face: key.clone(),
                                boundary,
                                use_index,
                                edge: edge.key.clone(),
                                curve: path.clone(),
                                tag: CopyTag::Independent,
                            });
                            if path.domain() != edge.parameters.each_ref() {
                                return Err(bad("a path of the body is not over its edge"));
                            }
                            let at = |k: usize| -> Result<[Rational; 2], Refusal> {
                                let point = path.control(k);
                                Ok([rational(&point.x)?, rational(&point.y)?])
                            };
                            [at(0)?, at(path.control_count() - 1)?]
                        }
                        None => {
                            let at = edge.vertices.map(|vertex| {
                                let place = held.definition.vertices[vertex].position.clone();
                                let [x, y, z] = place.map(Real::from);
                                let place = catallax_shapes::Point3::new(x, y, z);
                                surface_parameters(surface, &place, within, dec)
                            });
                            let [low, high] = at;
                            [low?, high?]
                        }
                    };
                    if used.sense == Sense::Reversed {
                        uv.reverse();
                    }
                    trims.push(NumericalTrim {
                        edge: edge_at[&used.edge],
                        sense: used.sense,
                        uv,
                        tag: CopyTag::Independent,
                    });
                }
                loops.push(trims);
            }
            held.definition.faces.push(NumericalFace {
                key,
                surface: carrier(surface, dec)?,
                sense: face.sense,
                loops,
            });
        }
        Ok(held)
    }
}
