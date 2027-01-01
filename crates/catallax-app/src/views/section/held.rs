//! The cut of a body that is exact only within a tolerance, by the cut of the edit steps.

use std::collections::BTreeMap;

use catallax_import::tolerant::edit::halve;
use catallax_numbers::{Answer, Answered, Decider, Rational, Refusal};
use catallax_topology::{BodyId, Loop, Model};

use super::tool_block;
use crate::queries::{SectionPlane, SectionSolid, SectionSource};

pub(super) fn cut(
    model: &Model,
    body: BodyId,
    plane: &SectionPlane,
    dec: &mut Decider,
) -> Answered<SectionSolid> {
    let tool = |bounds: [[f64; 3]; 2], _: &mut Decider| {
        let whole = |side: usize, out: f64| -> Result<[Rational; 3], Refusal> {
            let of = |x: f64| Rational::from_f64_exact((x + out).round());
            let found = bounds[side].map(of);
            match found {
                [Some(x), Some(y), Some(z)] => Ok([x, y, z]),
                _ => Err(Refusal::new("app.section-bounds", "the body has no bounds")),
            }
        };
        let mut scratch = Model::new();
        let block = tool_block(&mut scratch, &whole(0, -1.0)?, &whole(1, 1.0)?, plane)?;
        Ok((scratch, block))
    };
    let halved = halve(model, body, tool, dec)?;
    let mut edge_sources: BTreeMap<_, Vec<_>> = halved
        .edges
        .into_iter()
        .map(|(edge, originals)| {
            let originals = originals.into_iter().map(SectionSource::Original);
            (edge, originals.collect())
        })
        .collect();
    let mut face_sources = BTreeMap::new();
    for (face, originals) in halved.faces {
        let is_cap = originals.contains(&None);
        let originals = originals.into_iter().flatten();
        let mut sources: Vec<_> = originals.map(SectionSource::Original).collect();
        if is_cap {
            sources.push(SectionSource::Cap(face));
            for &loop_id in &halved.model.face(face).loops {
                let Loop::Coedges(coedges) = halved.model.loop_(loop_id) else {
                    continue;
                };
                for &coedge in coedges {
                    let edge = halved.model.coedge(coedge).edge;
                    let sources = edge_sources.entry(edge).or_default();
                    if sources.last() != Some(&SectionSource::Cap(face)) {
                        sources.push(SectionSource::Cap(face));
                    }
                }
            }
        }
        face_sources.insert(face, sources);
    }
    Ok(Answer::with_marks(
        SectionSolid {
            model: halved.model,
            body: halved.body,
            face_sources,
            edge_sources,
        },
        model.body(body).marks.clone(),
    ))
}
