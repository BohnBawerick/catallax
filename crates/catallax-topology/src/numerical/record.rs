//! What the model does not say of the definition a body was admitted from, and
//! the definition read back from the two. The model holds the body's points,
//! curves, surfaces and incidence; nothing here repeats them.

use super::*;
use crate::{Loop, Model, TracePath};
use catallax_numbers::Real;
use catallax_shapes::BSplineCurve;

/// Names, the range of each edge, and the places and tag of each use. All are
/// in the order in which the model holds its entities.
#[derive(Clone, Debug, catallax_numbers::Transfer)]
pub(super) struct Record {
    name: String,
    vertex_keys: Vec<String>,
    edge_keys: Vec<String>,
    edge_parameters: Vec<[Rational; 2]>,
    face_keys: Vec<String>,
    /// By face, loop and place in the loop.
    places: Vec<Vec<Vec<Place>>>,
    /// The retained u/v curves, in the order they were given.
    native: Vec<Native>,
}

/// Where a use starts and ends on its face, the way its loop goes.
#[derive(Clone, Debug, catallax_numbers::Transfer)]
struct Place {
    uv: [[Rational; 2]; 2],
    /// Not stored: a body that is read back has every copy independent.
    #[transfer(skip)]
    tag: CopyTag,
}

/// A retained u/v curve.
#[derive(Clone, Debug, catallax_numbers::Transfer)]
struct Native {
    face: usize,
    boundary: usize,
    use_index: usize,
    edge: String,
    /// The curve, where the model holds no copy of this use: a flat face has
    /// none.
    own: Option<BSplineCurve>,
    #[transfer(skip)]
    tag: CopyTag,
}

/// The definition and native trims of a body, as they were admitted.
#[derive(Clone, Debug)]
pub(super) struct View {
    pub(super) definition: NumericalDefinition,
    pub(super) native_trims: Vec<NumericalNativeTrim>,
}

impl Record {
    pub(super) fn of(
        definition: &NumericalDefinition,
        native_trims: &[NumericalNativeTrim],
    ) -> Self {
        let faces: BTreeMap<&str, usize> = definition
            .faces
            .iter()
            .enumerate()
            .map(|(index, face)| (face.key.as_str(), index))
            .collect();
        let native = native_trims
            .iter()
            .map(|trim| {
                let face = faces[trim.face.as_str()];
                let flat = matches!(definition.faces[face].surface, Surface::Plane(_));
                Native {
                    face,
                    boundary: trim.boundary,
                    use_index: trim.use_index,
                    edge: trim.edge.clone(),
                    own: flat.then(|| trim.curve.clone()),
                    tag: trim.tag.clone(),
                }
            })
            .collect();
        Self {
            name: definition.name.clone(),
            vertex_keys: definition.vertices.iter().map(|v| v.key.clone()).collect(),
            edge_keys: definition.edges.iter().map(|e| e.key.clone()).collect(),
            edge_parameters: definition
                .edges
                .iter()
                .map(|e| e.parameters.clone())
                .collect(),
            face_keys: definition.faces.iter().map(|f| f.key.clone()).collect(),
            places: definition
                .faces
                .iter()
                .map(|face| {
                    let rows = face.loops.iter();
                    rows.map(|row| {
                        row.iter()
                            .map(|trim| Place {
                                uv: trim.uv.clone(),
                                tag: trim.tag.clone(),
                            })
                            .collect()
                    })
                    .collect()
                })
                .collect(),
            native,
        }
    }

    /// The definition the model was made from. `model` is the one an admission
    /// built: it holds the definition's entities and no others, in its order.
    pub(super) fn read_back(&self, model: &Model) -> View {
        let vertex_ids = model.vertex_handles();
        let edge_ids = model.edge_handles();
        let face_ids = model.face_handles();
        let vertex_at: BTreeMap<_, _> = vertex_ids.iter().copied().zip(0..).collect();
        let edge_at: BTreeMap<_, _> = edge_ids.iter().copied().zip(0..).collect();
        let number = |value: &Real| {
            value
                .as_rational()
                .or_else(|| value.plain_rational())
                .expect("an admitted vertex is a rational point")
        };
        let vertices = vertex_ids
            .iter()
            .zip(&self.vertex_keys)
            .map(|(id, key)| {
                let point = model.geom().position(model.vertex(*id).point);
                NumericalVertex {
                    key: key.clone(),
                    position: [number(&point.x), number(&point.y), number(&point.z)],
                }
            })
            .collect();
        let edges: Vec<_> = edge_ids
            .iter()
            .zip(&self.edge_keys)
            .zip(&self.edge_parameters)
            .map(|((id, key), parameters)| {
                let edge = model.edge(*id);
                NumericalEdge {
                    key: key.clone(),
                    curve: model.geom().curve(edge.curve).clone(),
                    vertices: [edge.start, edge.end]
                        .map(|end| vertex_at[&end.expect("an admitted edge has its ends")]),
                    parameters: parameters.clone(),
                }
            })
            .collect();
        let coedges = |face: usize, boundary: usize| {
            let loop_ = model.face(face_ids[face]).loops[boundary];
            match model.loop_(loop_) {
                Loop::Coedges(coedges) => coedges,
                _ => unreachable!("an admitted face has boundaries of coedges"),
            }
        };
        let faces = face_ids
            .iter()
            .enumerate()
            .map(|(index, id)| {
                let face = model.face(*id);
                NumericalFace {
                    key: self.face_keys[index].clone(),
                    surface: model.geom().surface(face.surface).clone(),
                    sense: face.sense,
                    loops: self.places[index]
                        .iter()
                        .enumerate()
                        .map(|(boundary, row)| {
                            row.iter()
                                .zip(coedges(index, boundary))
                                .map(|(place, coedge)| {
                                    let coedge = model.coedge(*coedge);
                                    NumericalTrim {
                                        edge: edge_at[&coedge.edge],
                                        sense: coedge.sense,
                                        uv: place.uv.clone(),
                                        tag: place.tag.clone(),
                                    }
                                })
                                .collect()
                        })
                        .collect(),
                }
            })
            .collect();
        let native_trims = self
            .native
            .iter()
            .map(|native| {
                let curve = native.own.clone().unwrap_or_else(|| {
                    let coedge = coedges(native.face, native.boundary)[native.use_index];
                    let trace = model.trace(coedge).expect("a curved face holds its copy");
                    let TracePath::Curve(curve) = &trace.path else {
                        unreachable!("a retained curve is the copy of its use")
                    };
                    curve.clone()
                });
                NumericalNativeTrim {
                    face: self.face_keys[native.face].clone(),
                    boundary: native.boundary,
                    use_index: native.use_index,
                    edge: native.edge.clone(),
                    curve,
                    tag: native.tag.clone(),
                }
            })
            .collect();
        View {
            definition: NumericalDefinition {
                name: self.name.clone(),
                vertices,
                edges,
                faces,
            },
            native_trims,
        }
    }
}
