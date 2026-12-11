//! Unite bodies that meet only across shared cap faces, without a surface
//! intersection: match the caps' boundaries exactly, drop the caps and sew.

use crate::geometry::{coincident, oriented, refusal};
use crate::points::curve_sample;
use catallax_intersect::{same_curve, tangent_at};
use catallax_numbers::{Answered, Decider, MarkLog, Outcome, Refusal, StrictSign};
use catallax_shapes::{CurveId, PointId};
use catallax_topology::{BodyId, BodyKind, EdgeId, FaceId, Loop, Model, VertexId};
use std::collections::{BTreeMap, BTreeSet};

fn mismatch(detail: &'static str) -> Refusal {
    refusal("boolean.glue-mismatch", detail)
}

/// Whether two points are proven equal; anything else is no match.
fn same_point(model: &Model, a: PointId, b: PointId, dec: &mut Decider) -> Result<bool, Refusal> {
    Ok(match model.geom().same_point(a, b, dec) {
        Outcome::ProvenCoincident(_) => true,
        Outcome::Refused(e) => return Err(e),
        _ => false,
    })
}

/// How an edge of the second cap lies on the first cap's matching edge.
struct EdgeMatch {
    edge: EdgeId,
    reversed: bool,
    vertices: Vec<(VertexId, VertexId)>,
}

fn edge_ends(model: &Model, edge: EdgeId) -> Option<[VertexId; 2]> {
    let edge = model.edge(edge);
    edge.start.zip(edge.end).map(|(s, e)| [s, e])
}

/// The traversal tangent of `edge` at `point`, which lies on its curve.
fn traversal(
    model: &Model,
    edge: EdgeId,
    point: PointId,
    dec: &mut Decider,
) -> Result<catallax_shapes::Vector3, Refusal> {
    let edge = model.edge(edge);
    Ok(oriented(
        &tangent_at(model.geom(), edge.curve, point, dec)?[1],
        edge.sense,
    ))
}

/// Proves `b` is the same arc as `a`, run either way.
fn match_edge(
    model: &mut Model,
    a: EdgeId,
    b: EdgeId,
    dec: &mut Decider,
) -> Result<Option<EdgeMatch>, Refusal> {
    let (ca, cb) = (model.edge(a).curve, model.edge(b).curve);
    let (ends_a, ends_b) = (edge_ends(model, a), edge_ends(model, b));
    if ends_a.is_some() != ends_b.is_some() {
        return Ok(None);
    }
    let order = match (ends_a, ends_b) {
        (Some([sa, ea]), Some([sb, eb])) => {
            let point = |v: VertexId| model.vertex(v).point;
            let [sa, ea, sb, eb] = [sa, ea, sb, eb].map(point);
            let forward = same_point(model, sa, sb, dec)? && same_point(model, ea, eb, dec)?;
            let backward = same_point(model, sa, eb, dec)? && same_point(model, ea, sb, dec)?;
            if !forward && !backward {
                return Ok(None);
            }
            Some((forward, backward))
        }
        _ => None,
    };
    if ca != cb
        && !coincident(
            same_curve(model.geom(), ca, cb, dec),
            "boolean.glue-mismatch",
        )?
    {
        return Ok(None);
    }
    let point = match ends_a {
        Some([start, _]) => model.vertex(start).point,
        None => curve_sample(model, ca, None, None, dec)?,
    };
    let along = traversal(model, a, point, dec)?.dot(&traversal(model, b, point, dec)?);
    let reversed = match dec.sign(&along) {
        Outcome::Proven(StrictSign::Positive) => false,
        Outcome::Proven(StrictSign::Negative) => true,
        Outcome::Refused(e) => return Err(e),
        _ => return Ok(None),
    };
    let vertices = match (ends_a, ends_b, order) {
        (Some([sa, ea]), Some([sb, eb]), Some((forward, backward))) => {
            // Same ends and direction is the same arc; swapped ends and
            // opposite direction is that arc reversed. Otherwise the arcs
            // are complementary on one carrier.
            if reversed && backward {
                vec![(sb, ea), (eb, sa)]
            } else if !reversed && forward {
                vec![(sb, sa), (eb, ea)]
            } else {
                return Ok(None);
            }
        }
        _ => Vec::new(),
    };
    Ok(Some(EdgeMatch {
        edge: a,
        reversed,
        vertices,
    }))
}

fn cap_edges(model: &Model, face: FaceId) -> Result<Vec<EdgeId>, Refusal> {
    let mut edges = Vec::new();
    for &lp in &model.face(face).loops {
        match model.loop_(lp) {
            Loop::Coedges(coedges) => {
                edges.extend(coedges.iter().map(|&c| model.coedge(c).edge));
            }
            Loop::Vertex(_) => return Err(mismatch("a glued cap has an isolated vertex")),
        }
    }
    Ok(edges)
}

/// Replacements that put `second`'s cap boundaries onto `first`'s.
#[derive(Default)]
struct Rejoin {
    vertices: BTreeMap<VertexId, VertexId>,
    edges: BTreeMap<EdgeId, EdgeId>,
    reversed: BTreeSet<EdgeId>,
    curves: BTreeMap<CurveId, CurveId>,
}

/// Matches every boundary edge of cap `b` to a distinct edge of cap `a`.
fn match_face(
    model: &mut Model,
    a: FaceId,
    b: FaceId,
    dec: &mut Decider,
) -> Result<Option<Vec<(EdgeId, EdgeMatch)>>, Refusal> {
    let (sa, sb) = (model.face(a).surface, model.face(b).surface);
    if sa != sb
        && !coincident(
            model.geom().same_surface(sa, sb, dec),
            "boolean.glue-mismatch",
        )?
    {
        return Ok(None);
    }
    let (edges_a, edges_b) = (cap_edges(model, a)?, cap_edges(model, b)?);
    if edges_a.len() != edges_b.len() {
        return Ok(None);
    }
    let mut matched = Vec::with_capacity(edges_b.len());
    let mut taken = BTreeSet::new();
    for eb in edges_b {
        let mut found = None;
        for &ea in &edges_a {
            if !taken.contains(&ea)
                && let Some(m) = match_edge(model, ea, eb, dec)?
            {
                found = Some(m);
                break;
            }
        }
        let Some(m) = found else {
            return Ok(None);
        };
        taken.insert(m.edge);
        matched.push((eb, m));
    }
    Ok(Some(matched))
}

fn match_caps(
    model: &mut Model,
    first: &[FaceId],
    second: &[FaceId],
    dec: &mut Decider,
) -> Result<Rejoin, Refusal> {
    if first.len() != second.len() || first.is_empty() {
        return Err(mismatch("glued caps must pair one to one"));
    }
    let mut rejoin = Rejoin::default();
    let mut used = BTreeSet::new();
    for &b in second {
        let mut found = None;
        for &a in first {
            if !used.contains(&a)
                && let Some(matched) = match_face(model, a, b, dec)?
            {
                found = Some((a, matched));
                break;
            }
        }
        let Some((a, matched)) = found else {
            return Err(mismatch("a cap has no matching cap on the other body"));
        };
        used.insert(a);
        for (eb, m) in matched {
            for (from, to) in m.vertices {
                if *rejoin.vertices.entry(from).or_insert(to) != to {
                    return Err(mismatch("a cap vertex matches two vertices"));
                }
            }
            let (from, to) = (model.edge(eb).curve, model.edge(m.edge).curve);
            if from != to {
                rejoin.curves.insert(from, to);
            }
            if m.reversed {
                rejoin.reversed.insert(eb);
            }
            rejoin.edges.insert(eb, m.edge);
        }
    }
    Ok(rejoin)
}

/// Unites a chain of solids that meet only across paired cap faces.
///
/// `joins[k]` pairs faces of `pieces[k]` with faces of `pieces[k + 1]`.
/// The caller proves that consecutive pieces meet exactly in those caps, that
/// the caps of a pair are the same planar regions with opposite outward
/// normals, and that pieces further apart in the chain are disjoint. Under
/// that proof no surface intersection is needed: the caps' boundaries are
/// matched exactly here, each later piece is copied onto the earlier piece's
/// boundary edges, the paired caps are dropped and the rest is sewn into
/// maximal faces. A boundary that does not match refuses with
/// `boolean.glue-mismatch`, so the caller can unite by a boolean instead.
pub fn glue(
    model: &mut Model,
    pieces: &[BodyId],
    joins: &[[Vec<FaceId>; 2]],
    dec: &mut Decider,
) -> Answered<BodyId> {
    assert_eq!(pieces.len(), joins.len() + 1, "one join between each pair");
    for &piece in pieces {
        let body = model.body(piece);
        if body.kind != BodyKind::Solid || !body.wires.is_empty() {
            return Err(mismatch("only solids glue"));
        }
        if model.chart_expansion(piece).is_some()
            || body
                .lumps
                .iter()
                .any(|&lump| model.lump(lump).shells.len() != 1)
        {
            return Err(mismatch(
                "glued pieces need one shell per lump and no charts",
            ));
        }
    }
    let mut copies = vec![pieces[0]];
    let mut removed = BTreeSet::new();
    let mut faces: BTreeMap<FaceId, FaceId> = model
        .faces_of_body(pieces[0])
        .into_iter()
        .map(|f| (f, f))
        .collect();
    for (k, [ends, starts]) in joins.iter().enumerate() {
        let ends: Vec<_> = ends.iter().map(|f| faces[f]).collect();
        let rejoin = match_caps(model, &ends, starts, dec)?;
        let (copy, mapped) = catallax_topology::rejoined_body(
            model,
            pieces[k + 1],
            rejoin.vertices,
            rejoin.edges,
            rejoin.reversed,
            rejoin.curves,
        );
        removed.extend(ends);
        removed.extend(starts.iter().map(|f| mapped[f]));
        faces = mapped;
        copies.push(copy);
    }
    let mut marks = MarkLog::new();
    let mut kept = Vec::new();
    for &copy in &copies {
        marks.extend(&model.body(copy).marks);
        kept.extend(
            model
                .faces_of_body(copy)
                .into_iter()
                .filter(|f| !removed.contains(f)),
        );
    }
    // Every piece is bounded by outer shells and the chain glues them along
    // caps only, so no result shell bounds a void.
    crate::sewing::sew_glued(model, kept, marks, dec)
}
