//! Ordered-wire connection and reorder, following ShapeFix_Wire's separation
//! between topology order and measured endpoint connection.
use std::sync::Arc;

use super::super::TolerantEdge;
use super::super::plain::{Meter, PlainCurve, PlainReader};
use super::*;

struct VertexJoin {
    source: usize,
    retained: usize,
    upper: Rational,
}
struct OrderedUse {
    original: usize,
    coedge: TolerantUse,
    reversed: bool,
}

fn resolve(
    aliases: &BTreeMap<usize, usize>,
    mut index: usize,
    dec: &mut Decider,
) -> Result<usize, Error> {
    let mut steps = 0;
    while let Some(next) = aliases.get(&index) {
        dec.charge_work(1)?;
        steps += 1;
        if steps > aliases.len() {
            return Err(failure(
                "import.healing-topology",
                "cyclic wire endpoint plan",
            ));
        }
        index = *next;
    }
    Ok(index)
}

fn connection_plan(
    body: &TolerantBody,
    uses: &[TolerantUse],
    dec: &mut Decider,
) -> Result<Option<Vec<VertexJoin>>, Error> {
    let mut aliases = BTreeMap::new();
    let mut joins = Vec::new();
    let squared_cap = arithmetic(&body.options.maximum_mm, &body.options.maximum_mm, '*', dec)?;
    for i in 0..uses.len() {
        dec.charge_work(1)?;
        let a = resolve(&aliases, endpoints(body, &uses[i])[1], dec)?;
        let b = resolve(
            &aliases,
            endpoints(body, &uses[(i + 1) % uses.len()])[0],
            dec,
        )?;
        if a == b {
            continue;
        }
        let squared = distance_squared(
            &body.vertices[a].source.point,
            &body.vertices[b].source.point,
            dec,
        )?;
        if compare(&squared, &squared_cap, dec)?.is_gt() {
            return Ok(None);
        }
        // Preserve the first source anchor at closure; preceding connections
        // preserve the already-walked endpoint. No nearest entity is searched.
        let (source, retained) = if i + 1 == uses.len() { (a, b) } else { (b, a) };
        let upper = distance_upper(&squared, &body.options.maximum_mm, dec)?;
        aliases.insert(source, retained);
        joins.push(VertexJoin {
            source,
            retained,
            upper,
        });
    }
    Ok(Some(joins))
}

fn reorder(
    body: &TolerantBody,
    uses: &[TolerantUse],
    dec: &mut Decider,
) -> Result<Option<Vec<OrderedUse>>, Error> {
    let mut remaining: Vec<_> = uses
        .iter()
        .cloned()
        .enumerate()
        .map(|(original, coedge)| OrderedUse {
            original,
            coedge,
            reversed: false,
        })
        .collect();
    let mut ordered = vec![remaining.remove(0)];
    while !remaining.is_empty() {
        let wanted = endpoints(body, &ordered.last().expect("first use").coedge)[1];
        let mut choices = Vec::new();
        for (index, item) in remaining.iter().enumerate() {
            dec.charge_work(1)?;
            if endpoints(body, &item.coedge)[0] == wanted {
                choices.push((index, false));
            }
        }
        if choices.is_empty() {
            for (index, item) in remaining.iter().enumerate() {
                dec.charge_work(1)?;
                if endpoints(body, &item.coedge)[1] == wanted {
                    choices.push((index, true));
                }
            }
        }
        if choices.len() != 1 {
            return Ok(None);
        }
        let (index, reversed) = choices[0];
        let mut item = remaining.remove(index);
        item.coedge.forward ^= reversed;
        item.reversed = reversed;
        ordered.push(item);
    }
    Ok(Some(ordered))
}

fn apply_join(
    body_index: usize,
    body: &mut TolerantBody,
    join: VertexJoin,
    plan: &mut Plan,
    dec: &mut Decider,
) -> Result<(), Error> {
    let source = body.vertices[join.source].source.name.clone();
    let retained = body.vertices[join.retained].source.name.clone();
    plan.measured(
        body,
        &format!("wire {source} -> {retained}"),
        "ordered-adjacent-source-endpoint-gap",
        &join.upper,
    );
    for name in [&source, &retained] {
        plan.need(
            body_index,
            ToleranceEntity::Vertex(name.clone()),
            join.upper.clone(),
            "healing.measured-wire-endpoint-connection",
        );
    }
    for edge in &mut body.edges {
        for vertex in &mut edge.vertices {
            dec.charge_work(1)?;
            if *vertex == join.source {
                *vertex = join.retained;
            }
        }
    }
    for shell in &mut body.shells {
        for face in &mut shell.faces {
            for boundary in &mut face.loops {
                dec.charge_work(1)?;
                if boundary.vertex == Some(join.source) {
                    boundary.vertex = Some(join.retained);
                }
            }
        }
    }
    plan.changes.push(HealingChange::VerticesJoined {
        body: body.name.clone(),
        source,
        retained,
        distance_upper_mm: join.upper.to_string(),
    });
    Ok(())
}

pub(super) fn fix(
    body_index: usize,
    source: &TolerantBody,
    body: &mut TolerantBody,
    plan: &mut Plan,
    reader: Option<&mut PlainReader<'_>>,
    dec: &mut Decider,
) -> Result<(), Error> {
    for s in 0..body.shells.len() {
        for f in 0..body.shells[s].faces.len() {
            for b in 0..body.shells[s].faces[f].loops.len() {
                let boundary = &body.shells[s].faces[f].loops[b];
                let name = body.shells[s].faces[f].name.clone();
                if boundary.edges.is_empty() {
                    if boundary.vertex.is_some() {
                        plan.passed(body, &name, "wire.retained-vertex-loop");
                    } else {
                        plan.unresolved(body, &name, "wire.empty-boundary");
                    }
                    continue;
                }
                let original = boundary.edges.clone();
                let mut ordered: Vec<_> = original
                    .iter()
                    .cloned()
                    .enumerate()
                    .map(|(original, coedge)| OrderedUse {
                        original,
                        coedge,
                        reversed: false,
                    })
                    .collect();
                let connected = original.iter().enumerate().all(|(index, usage)| {
                    endpoints(body, usage)[1]
                        == endpoints(body, &original[(index + 1) % original.len()])[0]
                });
                let reordered_uses;
                let uses = if !connected && let Some(reordered) = reorder(body, &original, dec)? {
                    ordered = reordered;
                    reordered_uses = ordered
                        .iter()
                        .map(|item| item.coedge.clone())
                        .collect::<Vec<_>>();
                    &reordered_uses
                } else {
                    &original
                };
                let Some(joins) = connection_plan(body, uses, dec)? else {
                    plan.unresolved(body, &name, "wire.open-or-over-cap-connection");
                    continue;
                };
                // All connections and final closure have been planned before the first
                // write. Whole-body source/cap/topology checks still precede publication.
                for join in joins {
                    apply_join(body_index, body, join, plan, dec)?;
                }
                let order: Vec<_> = ordered.iter().map(|item| item.original).collect();
                let reversed_use_indices: Vec<_> = ordered
                    .iter()
                    .filter(|item| item.reversed)
                    .map(|item| item.original)
                    .collect();
                if order.iter().enumerate().any(|(i, j)| i != *j)
                    || !reversed_use_indices.is_empty()
                {
                    plan.changes.push(HealingChange::WireReordered {
                        body: body.name.clone(),
                        face: name.clone(),
                        boundary: b,
                        order,
                        reversed_use_indices,
                    });
                }
                body.shells[s].faces[f].loops[b].edges =
                    ordered.into_iter().map(|item| item.coedge).collect();
                plan.passed(body, &name, "wire.closed-shared-vertex-walk");
            }
        }
    }
    remove_edges_of_no_length(body_index, source, body, plan, reader, dec)?;
    Ok(())
}

/// What a source declaration says, or `None` where it cannot be read. Only the
/// end of the request's allowance stops the caller.
pub(super) fn readable<T>(read: Result<T, Error>) -> Result<Option<T>, Error> {
    match read {
        Ok(value) => Ok(Some(value)),
        Err(error) if super::super::native::control(&error) => Err(error),
        Err(_) => Ok(None),
    }
}

/// A curve, and the parameters between which it is an edge.
pub(super) type Stretch = (Arc<PlainCurve>, [f64; 2]);

/// The curve of an edge with the part of it that is the edge, from its start to its
/// end: the part between its vertices that the passes after this one check. `closed`
/// is whether its ends are one vertex, which on a closed curve is a whole turn.
pub(super) fn plain_curve(
    edge: &TolerantEdge,
    ends: [&Vec3; 2],
    closed: bool,
    reader: Option<&mut PlainReader<'_>>,
    dec: &mut Decider,
) -> Result<Option<Stretch>, Error> {
    let curve = match (&edge.curve, reader) {
        (Curve::Retained(source), Some(reader)) => readable(reader.curve(source.entity(), dec))?,
        (Curve::Retained(source), None) => {
            let Some(angles) = readable(source.angles().map_err(Error::from))? else {
                return Ok(None);
            };
            let mut reader = PlainReader::new(source.source(), source.length_mm(), &angles);
            readable(reader.curve(source.entity(), dec))?
        }
        (curve, _) => Some(PlainCurve::recognized(curve).map(Arc::new)),
    };
    // What is wrong with a curve is for the pass that needs it to say.
    let Some(curve) = curve.flatten() else {
        return Ok(None);
    };
    let mut meter = Meter::default();
    let range = match &edge.source_range {
        Some(range) => range.each_ref().map(Rational::to_f64_nearest),
        None => {
            let ends = ends
                .map(|end| curve.project(end.each_ref().map(Rational::to_f64_nearest), &mut meter));
            curve.finite_range(ends, edge.curve_same_sense, closed, &mut meter)
        }
    };
    meter.charge(dec)?;
    Ok(Some((curve, range)))
}

/// The square of how far an edge gets from where it starts on its curve, where
/// that is no more than `limit`. The edge is the part that [`plain_curve`] gives.
fn curve_length(
    edge: &TolerantEdge,
    ends: [&Vec3; 2],
    closed: bool,
    limit: &Rational,
    reader: Option<&mut PlainReader<'_>>,
    dec: &mut Decider,
) -> Result<Option<Rational>, Error> {
    let Some((curve, range)) = plain_curve(edge, ends, closed, reader, dec)? else {
        return Ok(None);
    };
    let mut meter = Meter::default();
    let extent = curve.extent(range, limit.to_f64_nearest(), &mut meter);
    meter.charge(dec)?;
    let Some(extent) = extent.and_then(Rational::from_f64_exact) else {
        return Ok(None);
    };
    let extent = extent.min(limit.clone());
    Ok(Some(arithmetic(&extent, &extent, '*', dec)?))
}

/// The square of a finite line's length, where neither it nor the distance of
/// its two vertices is more than `limit_squared`.
fn line_length(
    [a, b]: [&Vec3; 2],
    origin: &Vec3,
    direction: &Vec3,
    limit_squared: &Rational,
    dec: &mut Decider,
) -> Result<Option<Rational>, Error> {
    let source_chord = distance_squared(a, b, dec)?;
    if compare(&source_chord, limit_squared, dec)?.is_gt() {
        return Ok(None);
    }
    // Smallness uses the immutable finite source interval, not a chord
    // accidentally collapsed by an earlier wire or sewing repair.
    let p = checks::project_line(a, origin, direction, dec)?;
    let q = checks::project_line(b, origin, direction, dec)?;
    let length = distance_squared(&p, &q, dec)?;
    Ok(compare(&length, limit_squared, dec)?
        .is_le()
        .then_some(length))
}

/// Takes the edges out of their loops that are no longer than the initial
/// uncertainty, and makes one vertex of the two such an edge may have.
///
/// The extent of an edge is above zero (ISO 10303-42, `edge` and
/// `edge_curve`). One without bounds nothing: the edges beside it meet in its
/// vertex. A system that keeps its faces in u and v has such edges where a
/// surface closes in a point, and may write them, used once. A shell that
/// counts two uses of every edge would then call the body open. The passes that
/// follow find a surface's poles themselves, whether the file had an edge there
/// or not. A loop of nothing else is that one point.
fn remove_edges_of_no_length(
    body_index: usize,
    source: &TolerantBody,
    body: &mut TolerantBody,
    plan: &mut Plan,
    mut reader: Option<&mut PlainReader<'_>>,
    dec: &mut Decider,
) -> Result<(), Error> {
    let uses = usage(body, dec)?;
    let minimum = body.options.initial_mm.clone();
    let minimum_squared = arithmetic(&minimum, &minimum, '*', dec)?;
    for (index, incidence) in uses.iter().enumerate() {
        if incidence.is_empty() {
            continue;
        }
        let name = body.edges[index].name.clone();
        let original = &source.edges[source.edge_indices[&name]];
        let ends = original
            .vertices
            .map(|vertex| &source.vertices[vertex].source.point);
        let length = match &original.curve {
            Curve::Line(origin, direction) => {
                line_length(ends, origin, direction, &minimum_squared, dec)?
            }
            _ => {
                // Most edges are longer by far, which needs no curve.
                dec.charge_work(1)?;
                let far = 2.0 * minimum.to_f64_nearest();
                let apart = |(a, b): (&Rational, &Rational)| {
                    (a.to_f64_nearest() - b.to_f64_nearest()).abs() > far
                };
                if original.vertices[0] != original.vertices[1]
                    && std::iter::zip(ends[0], ends[1]).any(apart)
                {
                    continue;
                }
                // Two ends that were joined by now can be those of a rim, written
                // apart, which is a whole turn. A rim has a face on either side.
                let one = |edge: &TolerantEdge| edge.vertices[0] == edge.vertices[1];
                let closed = one(original) || one(&body.edges[index]) && incidence.len() > 1;
                let squared = distance_squared(ends[0], ends[1], dec)?;
                if compare(&squared, &minimum_squared, dec)?.is_gt() {
                    continue;
                }
                let reader = reader.as_deref_mut();
                curve_length(original, ends, closed, &minimum, reader, dec)?
            }
        };
        let Some(length) = length else {
            continue;
        };
        let mut safe = true;
        for shell in &body.shells {
            for face in &shell.faces {
                for boundary in &face.loops {
                    dec.charge_work(1 + boundary.edges.len() as u64)?;
                    if !boundary.edges.iter().any(|u| u.edge == index) {
                        continue;
                    }
                    // Two faces that meet in nothing else would come apart.
                    safe &= incidence.len() == 1 || boundary.edges.iter().any(|u| u.edge != index);
                }
            }
        }
        if !safe {
            plan.unresolved(
                body,
                &name,
                "wire.small-line-requires-curved-or-empty-boundary-analysis",
            );
            continue;
        }
        let [retained, removed] = body.edges[index].vertices;
        if retained != removed {
            let squared = distance_squared(
                &body.vertices[removed].source.point,
                &body.vertices[retained].source.point,
                dec,
            )?;
            let upper = distance_upper(&squared, &body.options.maximum_mm, dec)?;
            apply_join(
                body_index,
                body,
                VertexJoin {
                    source: removed,
                    retained,
                    upper,
                },
                plan,
                dec,
            )?;
        }
        for shell in &mut body.shells {
            for face in &mut shell.faces {
                for boundary in &mut face.loops {
                    dec.charge_work(1 + boundary.edges.len() as u64)?;
                    let before = boundary.edges.len();
                    boundary.edges.retain(|u| u.edge != index);
                    if boundary.edges.is_empty() && before > 0 {
                        boundary.vertex = Some(retained);
                    }
                }
            }
        }
        let upper = distance_upper(&length, &minimum, dec)?;
        plan.measured(
            body,
            &name,
            match original.curve {
                Curve::Line(..) => "complete-original-finite-line-length-before-removal",
                _ => "complete-original-curve-extent-before-removal",
            },
            &upper,
        );
        plan.changes.push(HealingChange::SmallLineRemoved {
            body: body.name.clone(),
            edge: name,
            retained_vertex: body.vertices[retained].source.name.clone(),
            source_length_upper_mm: upper.to_string(),
        });
    }
    Ok(())
}
