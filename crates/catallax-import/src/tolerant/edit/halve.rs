//! A body of a model without what lies in a tool, by the one cut, with which face and
//! edge of the body each of the result's is.

use std::collections::BTreeMap;

use catallax_numbers::{Decider, Refusal};
use catallax_recipe::{Origin, Role, StepId};
use catallax_topology::{BodyId, EdgeId, FaceId, Model};

use super::{BooleanKind, EditSolid, solid, taken};

/// What is left of a body beside a tool.
#[derive(Debug)]
pub struct Halved {
    /// Owns the result.
    pub model: Model,
    /// The body of it.
    pub body: BodyId,
    /// Of each face of the result, the faces of the body it is part of, and `None` for a
    /// face of the tool.
    pub faces: BTreeMap<FaceId, Vec<Option<FaceId>>>,
    /// Of each edge of the result, the edges of the body it runs along. An edge the cut
    /// made has none.
    pub edges: BTreeMap<EdgeId, Vec<EdgeId>>,
}

/// The name a face carries through the cut.
fn tag(key: String) -> Vec<Origin> {
    let step = StepId::new("section").expect("a step name");
    vec![Origin {
        step,
        role: Role::Imported { key },
    }]
}

/// A body of `model` without what lies in the tool that `tool` makes for bounds that hold
/// the whole body.
pub fn halve(
    model: &Model,
    body: BodyId,
    tool: impl FnOnce([[f64; 3]; 2], &mut Decider) -> Result<(Model, BodyId), Refusal>,
    dec: &mut Decider,
) -> Result<Halved, Refusal> {
    let faces = model.faces_of_body(body);
    let places: BTreeMap<FaceId, usize> = faces.iter().copied().zip(0..).collect();
    let named = |face: FaceId| tag(format!("f{}", places[&face]));
    let (solid, sources) = taken::taken_named(model, body, false, &named, dec)?;
    let held = EditSolid {
        solid,
        kept: None,
        copies: None,
    };
    let bounds = held.bounds(dec)?;
    let (scratch, block) = tool(bounds, dec)?;
    let block = EditSolid {
        solid: taken::taken(&scratch, block, &|_| tag("tool".into()), dec)?,
        kept: None,
        copies: None,
    };
    let cut = held.boolean(&block, BooleanKind::Subtract, dec)?;
    let (result, left) = cut.to_model(dec)?;

    let mut from = BTreeMap::new();
    for face in result.faces_of_body(left) {
        let origins = result.face_origins(face).iter();
        let list = origins.filter_map(|origin| match &origin.role {
            Role::Imported { key } => Some(key.strip_prefix('f').and_then(|n| n.parse().ok())),
            _ => None,
        });
        let list = list.map(|place: Option<usize>| place.map(|place| faces[place]));
        from.insert(face, list.collect());
    }

    // An edge of the result runs along an edge of the body where places spread over it
    // are on that edge.
    let (after, after_edges) = taken::taken_named(&result, left, false, &|_| Vec::new(), dec)?;
    let read = solid::Read::new(&held.solid, dec)?;
    let mut edges: BTreeMap<EdgeId, Vec<EdgeId>> = BTreeMap::new();
    for (edge, id) in after.edges().iter().zip(after_edges) {
        dec.check_deadline()?;
        let [low, high] = edge.range;
        let places = [0.25, 0.5, 0.75].map(|share| edge.curve.point(low + share * (high - low)));
        let list = edges.entry(id).or_default();
        for (source, original) in sources.iter().enumerate() {
            let near = edge.tol + held.solid.edges()[source].tol + 1e-6;
            if places
                .iter()
                .all(|&p| read.nearest_on(source, p).gap <= near)
                && !list.contains(original)
            {
                list.push(*original);
            }
        }
        dec.charge_work(1 + sources.len() as u64 / 16)?;
    }
    Ok(Halved {
        model: result,
        body: left,
        faces: from,
        edges,
    })
}
