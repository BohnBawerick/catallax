//! Shared topology for strips that close on a corner's patch at some ends
//! and on the face beside the edge at the others (RECIPE.md section 4.5.3).

use super::body::{material_sense, occurrence, publish};
use super::rolling::{RolledChain, RolledStrip};
use super::vertex::{VertexBlend, boundaries};
use super::*;
use catallax_shapes::NumericalSurfaceCut;
use catallax_topology::FaceId;

fn keyed<'a>(mut keys: impl Iterator<Item = &'a String>, wanted: &str) -> Option<usize> {
    keys.position(|key| key == wanted)
}

/// Where a strip ends on the face beside its edge's end.
struct EndCut {
    /// The strip's parameter along the edge at each rail.
    taus: [Rational; 2],
    curve: BSplineCurve,
    /// The curve in the strip's parameters and in the face's.
    on_strip: BSplineCurve,
    on_face: BSplineCurve,
}

/// The strip's own section at the edge's end, where that section lies in the
/// plane of the face there: a strip's sections stand square to its edge, so
/// this is every end on a plane square to the edge. The section is a
/// parameter line of the strip, and a plane's parameters keep straight
/// lines, so both curves are exact.
fn end_section(
    strip: &RolledStrip,
    end: usize,
    face: &Surface,
    tolerance: &Rational,
    dec: &mut Decider,
) -> Result<Option<EndCut>, Refusal> {
    if !matches!(face, Surface::Plane(_)) {
        return Ok(None);
    }
    let surface = strip.fillet.surface().source();
    let tau = q(end as i64);
    let curve = boundaries::isocurve(surface, &tau, dec)?;
    let limit = tolerance.mul_pow2(-3);
    let mut controls = Vec::with_capacity(curve.controls().len());
    for control in curve.controls() {
        let xyz = [
            dec.enclose_budgeted_at(&control.x, 128)?.mid(),
            dec.enclose_budgeted_at(&control.y, 128)?.mid(),
            dec.enclose_budgeted_at(&control.z, 128)?.mid(),
        ];
        let uv = plane_uv(face, &xyz, dec)?;
        // A control off the plane puts the section off it.
        let at = uv.each_ref().map(|value| Ball::from_rational(value, 128));
        let back = face.evaluate(&at[0], &at[1], dec)?;
        let gap = (0..3).fold(Rational::zero(), |sum, i| {
            sum + (&back[i].lo() - &xyz[i])
                .abs()
                .max((&back[i].hi() - &xyz[i]).abs())
        });
        if gap > limit {
            return Ok(None);
        }
        controls.push(Point3::new(
            uv[0].clone().into(),
            uv[1].clone().into(),
            Real::zero(),
        ));
    }
    let on_face = BSplineCurve::new(
        curve.degree(),
        curve.knots().to_vec(),
        controls,
        curve.weights().cloned().collect(),
        dec,
    )?;
    let across = surface.domain()[1];
    let on_strip = BSplineCurve::new(
        1,
        [0, 0, 1, 1].map(Rational::from_i64).to_vec(),
        across
            .map(|v| Point3::new(tau.clone().into(), v.clone().into(), Real::zero()))
            .to_vec(),
        vec![Real::one(); 2],
        dec,
    )?;
    Ok(Some(EndCut {
        taus: [tau.clone(), tau],
        curve,
        on_strip,
        on_face,
    }))
}

/// A strip's end curve that a neighbouring face's boundary takes in.
struct Closing {
    face: usize,
    edge: usize,
    vertices: [usize; 2],
    curve: BSplineCurve,
}

pub(crate) fn build(
    source: &NumericalBody,
    chains: &[RolledChain],
    corners: &[VertexBlend],
    key: &str,
    tolerance: &Rational,
    dec: &mut Decider,
) -> Result<NumericalBody, Refusal> {
    let original = source.definition();
    let strips: Vec<_> = chains
        .iter()
        .enumerate()
        .flat_map(|(chain, group)| {
            group
                .strips
                .iter()
                .enumerate()
                .map(move |(index, strip)| (chain, index, strip))
        })
        .collect();
    let corner_face_start = original.faces.len() + strips.len();
    let face_index = |id: FaceId| {
        keyed(
            original.faces.iter().map(|face| &face.key),
            &format!("{id:?}"),
        )
        .ok_or_else(|| bad("a rolling support has no retained source face"))
    };
    let mut end_sections = BTreeMap::new();
    let mut geometry = Vec::with_capacity(corners.len());
    for (corner_index, vertex) in corners.iter().enumerate() {
        let section = |index: usize, dec: &mut Decider| {
            let section = &vertex.sections[index];
            boundaries::construct(
                &chains[section.strip.chain],
                vertex,
                section,
                tolerance,
                dec,
            )
        };
        geometry.push([section(0, dec)?, section(1, dec)?, section(2, dec)?]);
        let name = format!("{:?}", vertex.source);
        let at = keyed(original.vertices.iter().map(|vertex| &vertex.key), &name)
            .ok_or_else(|| bad("a corner has no retained source vertex"))?;
        for (index, section) in vertex.sections.iter().enumerate() {
            if end_sections
                .insert(
                    (section.strip.chain, section.strip.strip, at),
                    (corner_index, index),
                )
                .is_some()
            {
                return Err(bad("a rolling end has more than one shared vertex section"));
            }
        }
    }
    let mut d = original.clone();
    // As in `fillet_numerical::build_impl`: earlier derived copies are
    // measured again.
    d.reset_copy_tags();
    d.name = format!("{} / {key}", original.name);
    let mut native = native_rows(source)?;
    let mut parameters: Parameters = BTreeMap::new();
    let mut corner_vertices = Vec::with_capacity(corners.len());
    for (corner_index, corner) in corners.iter().enumerate() {
        let mut canonical: [Option<&boundaries::BoundaryContact>; 3] = [None; 3];
        for boundary in &geometry[corner_index] {
            for contact in &boundary.contacts {
                if let Some(previous) = canonical[contact.contact]
                    && (previous.xyz != contact.xyz || previous.sphere_uv != contact.sphere_uv)
                {
                    return Err(bad(
                        "shared sections disagree on a canonical vertex contact",
                    ));
                }
                canonical[contact.contact] = Some(contact);
            }
        }
        let mut ids = [0; 3];
        for contact in 0..3 {
            let canonical = canonical[contact]
                .ok_or_else(|| bad("a vertex contact has no section boundary"))?;
            let id = d.vertices.len();
            ids[contact] = id;
            d.vertices.push(NumericalVertex {
                key: format!(
                    "{key}/vertex/{:?}/contact/{:?}",
                    corner.source, corner.faces[contact]
                ),
                position: canonical.xyz.clone(),
            });
            parameters.insert(
                (face_index(corner.faces[contact])?, id),
                corner.ball.parameters()[contact].clone(),
            );
            parameters.insert(
                (corner_face_start + corner_index, id),
                canonical.sphere_uv.clone(),
            );
        }
        corner_vertices.push(ids);
    }
    let mut section_edges = Vec::with_capacity(corners.len());
    for (corner_index, corner) in corners.iter().enumerate() {
        let mut edges = [0; 3];
        for (index, boundary) in geometry[corner_index].iter().enumerate() {
            let section = &corner.sections[index];
            let strip = &chains[section.strip.chain].strips[section.strip.strip];
            edges[index] = d.edges.len();
            d.edges.push(NumericalEdge {
                key: format!(
                    "{key}/vertex/{:?}/section/{:?}",
                    corner.source, strip.source.edge
                ),
                curve: Curve::BSpline(boundary.curve.clone()),
                vertices: boundary
                    .contacts
                    .each_ref()
                    .map(|contact| corner_vertices[corner_index][contact.contact]),
                parameters: [q(0), q(1)],
            });
        }
        section_edges.push(edges);
    }
    let mut sampled = source.sampled_carriers().clone();
    let mut closings = Vec::new();
    for (flat, (chain_index, strip_index, strip)) in strips.iter().enumerate() {
        let edge_key = format!("{:?}", strip.source.edge);
        let selected = keyed(original.edges.iter().map(|edge| &edge.key), &edge_key)
            .ok_or_else(|| bad("a rolling network edge has no retained source occurrence"))?;
        let input = &original.edges[selected];
        let sides = [
            face_index(strip.source.faces[0])?,
            face_index(strip.source.faces[1])?,
        ];
        let occurrences = [
            occurrence(original, sides[0], selected)?,
            occurrence(original, sides[1], selected)?,
        ];
        let senses = std::array::from_fn::<_, 2, _>(|side| {
            original.faces[sides[side]].loops[occurrences[side].0][occurrences[side].1].sense
        });
        let face = original.faces.len() + flat;
        // Each end's rail vertices and parameters by side, its curve on the
        // strip and the edge that closes the strip there.
        let mut rail_vertices = [[0; 2]; 2];
        let mut taus: [[Rational; 2]; 2] = std::array::from_fn(|_| [q(0), q(0)]);
        let mut end_edges = [0; 2];
        let mut end_curves = Vec::with_capacity(2);
        for end in 0..2 {
            let at = input.vertices[end];
            if let Some(&(corner, section)) = end_sections.get(&(*chain_index, *strip_index, at)) {
                let boundary = &geometry[corner][section];
                for side in 0..2 {
                    let contact = boundary.contacts[side].contact;
                    if corners[corner].faces[contact] != strip.source.faces[side] {
                        return Err(bad(
                            "a vertex section contact names a different rolling support",
                        ));
                    }
                    rail_vertices[side][end] = corner_vertices[corner][contact];
                    taus[side][end] = corners[corner].sections[section].tau.clone();
                }
                end_edges[end] = section_edges[corner][section];
                end_curves.push(boundary.parameters[0].clone());
                continue;
            }
            let cap = end_face(original, at, sides)?;
            let cap_face = &original.faces[cap];
            let xyz = &original.vertices[at].position;
            let point = Point3::new(
                xyz[0].clone().into(),
                xyz[1].clone().into(),
                xyz[2].clone().into(),
            );
            let seed = crate::numerical_embedding::surface_parameters(
                &cap_face.surface,
                &point,
                tolerance,
                dec,
            )?;
            let cut = match end_section(strip, end, &cap_face.surface, tolerance, dec)? {
                Some(cut) => cut,
                None => {
                    let cut: NumericalSurfaceCut = strip
                        .fillet
                        .surface_cut(
                            cap_face.surface.clone(),
                            [q(end as i64), seed[0].clone(), seed[1].clone()],
                            dec,
                        )
                        .map_err(|error| {
                            at_stage(&format!("neighbour {} intersection", cap_face.key), error)
                        })?;
                    EndCut {
                        taus: cut.tau_ends().clone(),
                        curve: cut.curve().clone(),
                        on_strip: cut.parameters()[0].clone(),
                        on_face: cut.parameters()[1].clone(),
                    }
                }
            };
            for side in 0..2 {
                let rail = strip
                    .fillet
                    .rail(side)
                    .ok_or_else(|| bad("a rolling rail is missing"))?;
                let tau = &cut.taus[side];
                let position = rail
                    .evaluate_box([tau, tau], 128, dec)?
                    .map(|value| value.mid());
                let vertex = d.vertices.len();
                rail_vertices[side][end] = vertex;
                taus[side][end] = tau.clone();
                d.vertices.push(NumericalVertex {
                    key: format!(
                        "{key}/{edge_key}/rail/{}/end/{end}",
                        original.faces[sides[side]].key
                    ),
                    position,
                });
                let border = neighbour(original, sides[side], selected, at)?;
                let t = project(
                    &original.edges[border],
                    &d.vertices[vertex].position,
                    tolerance,
                    dec,
                )
                .map_err(|error| {
                    at_stage(
                        &format!("border {} contact", original.edges[border].key),
                        error,
                    )
                })?;
                let slot = usize::from(original.edges[border].vertices[1] == at);
                d.edges[border].vertices[slot] = vertex;
                d.edges[border].parameters[slot] = t.clone();
                for (face_at, face) in d.faces.iter_mut().enumerate() {
                    for (boundary, row) in face.loops.iter_mut().enumerate() {
                        for (use_index, trim) in row.iter_mut().enumerate() {
                            if trim.edge != border {
                                continue;
                            }
                            let uv = match &native[face_at][boundary][use_index] {
                                Some(curve) => uv_at(curve, &t, dec)?,
                                None => plane_uv(&face.surface, &d.vertices[vertex].position, dec)?,
                            };
                            let endpoint = if trim.sense == Sense::Same {
                                slot
                            } else {
                                1 - slot
                            };
                            trim.uv[endpoint] = uv.clone();
                            parameters.insert((face_at, vertex), uv);
                        }
                    }
                }
            }
            end_edges[end] = d.edges.len();
            d.edges.push(NumericalEdge {
                key: format!("{key}/{edge_key}/end/{end}/{}", cap_face.key),
                curve: Curve::BSpline(cut.curve.clone()),
                vertices: [rail_vertices[0][end], rail_vertices[1][end]],
                parameters: [q(0), q(1)],
            });
            closings.push(Closing {
                face: cap,
                edge: end_edges[end],
                vertices: [rail_vertices[0][end], rail_vertices[1][end]],
                curve: cut.on_face,
            });
            end_curves.push(cut.on_strip);
        }
        let mut rails = [0; 2];
        for side in 0..2 {
            let interval = taus[side].clone();
            if interval[0] >= interval[1] {
                return Err(bad(
                    "corner and neighbour contacts consume or reverse a rolling strip interval",
                ));
            }
            let endpoints =
                rail_vertices[side].map(|vertex| parameters[&(sides[side], vertex)].clone());
            let (pcurve, _) = constrained_rail(
                strip
                    .fillet
                    .parameter_rail(side)
                    .ok_or_else(|| bad("a rolling contact pcurve is missing"))?,
                &interval,
                &endpoints,
                None,
                dec,
            )?;
            let (boundary, use_index) = occurrences[side];
            native[sides[side]][boundary][use_index] = Some(pcurve);
            rails[side] = d.edges.len();
            d.edges.push(NumericalEdge {
                key: format!("{key}/{edge_key}/rail/{}", original.faces[sides[side]].key),
                curve: Curve::BSpline(
                    strip
                        .fillet
                        .rail(side)
                        .ok_or_else(|| bad("a rolling rail is missing"))?
                        .clone(),
                ),
                vertices: rail_vertices[side],
                parameters: interval,
            });
            let uv = walked(&d.edges[rails[side]], senses[side])
                .map(|vertex| parameters[&(sides[side], vertex)].clone());
            d.faces[sides[side]].loops[boundary][use_index] =
                new_trim(rails[side], senses[side], uv);
            for end in 0..2 {
                parameters.insert(
                    (face, rail_vertices[side][end]),
                    [taus[side][end].clone(), q(side as i64)],
                );
            }
        }
        let first = (rails[0], flip(senses[0]));
        let reaches = usize::from(first.1 == Sense::Same);
        let path = [
            first,
            (end_edges[reaches], Sense::Same),
            (rails[1], flip(senses[1])),
            (end_edges[1 - reaches], Sense::Reversed),
        ];
        let mut loop_ = Vec::with_capacity(4);
        let mut curves = Vec::with_capacity(4);
        for (edge, sense) in path {
            let pcurve = if edge == rails[0] {
                parameter_line(strip.fillet.rail(0).unwrap().domain(), 0, dec)?
            } else if edge == rails[1] {
                parameter_line(strip.fillet.rail(1).unwrap().domain(), 1, dec)?
            } else {
                end_curves[usize::from(edge == end_edges[1])].clone()
            };
            curves.push(Some(pcurve));
            let mut trim = new_trim(
                edge,
                sense,
                walked(&d.edges[edge], sense).map(|vertex| parameters[&(face, vertex)].clone()),
            );
            if rails.contains(&edge) {
                trim.tag = blend_row();
            }
            loop_.push(trim);
        }
        let face_key = format!("{key}/blend/{edge_key}");
        sampled.insert(face_key.clone());
        let middle = (&taus[0][0] + &taus[0][1]).mul_pow2(-1);
        d.faces.push(NumericalFace {
            key: face_key,
            surface: Surface::BSpline(SplineSupport::RationalAtlas(strip.fillet.surface().clone())),
            sense: material_sense(strip, &middle, dec)?,
            loops: vec![loop_],
        });
        native.push(vec![curves]);
    }
    // Each neighbouring face takes the end curves into the gaps the
    // shortened border edges left in its boundaries.
    let mut used = vec![false; closings.len()];
    let faces: BTreeSet<usize> = closings.iter().map(|closing| closing.face).collect();
    for face in faces {
        let old_loops = std::mem::take(&mut d.faces[face].loops);
        let old_native = std::mem::take(&mut native[face]);
        for (boundary, bindings) in old_loops.into_iter().zip(old_native) {
            let first = boundary
                .first()
                .ok_or_else(|| bad("a neighbour boundary is empty"))?;
            let first_uv = first.uv[0].clone();
            let first_vertex = walked(&d.edges[first.edge], first.sense)[0];
            let mut replacement = Vec::with_capacity(boundary.len() + 1);
            let mut replacement_native = Vec::with_capacity(boundary.len() + 1);
            let mut uses = boundary.into_iter().zip(bindings).peekable();
            while let Some((trim, curve)) = uses.next() {
                let a = walked(&d.edges[trim.edge], trim.sense)[1];
                let b = uses.peek().map_or(first_vertex, |(next, _)| {
                    walked(&d.edges[next.edge], next.sense)[0]
                });
                replacement.push(trim);
                replacement_native.push(curve);
                if a == b {
                    continue;
                }
                let (index, sense) = closings
                    .iter()
                    .enumerate()
                    .find_map(|(index, closing)| {
                        if closing.face != face {
                            None
                        } else if closing.vertices == [a, b] {
                            Some((index, Sense::Same))
                        } else if closing.vertices == [b, a] {
                            Some((index, Sense::Reversed))
                        } else {
                            None
                        }
                    })
                    .ok_or_else(|| {
                        bad("a neighbour loop has a gap unrelated to a rolling strip")
                    })?;
                used[index] = true;
                let closing = &closings[index];
                let uv = closing
                    .vertices
                    .map(|vertex| parameters[&(face, vertex)].clone());
                let (pcurve, _) = constrained_rail(&closing.curve, &[q(0), q(1)], &uv, None, dec)?;
                let next_uv = uses
                    .peek()
                    .map_or_else(|| first_uv.clone(), |(next, _)| next.uv[0].clone());
                replacement.push(new_trim(
                    closing.edge,
                    sense,
                    [replacement.last().unwrap().uv[1].clone(), next_uv],
                ));
                replacement_native.push(Some(pcurve));
            }
            d.faces[face].loops.push(replacement);
            native[face].push(replacement_native);
        }
    }
    if used.iter().any(|taken| !taken) {
        return Err(bad(
            "a strip's end curve found no gap in its neighbouring face",
        ));
    }
    for (corner_index, corner) in corners.iter().enumerate() {
        let face = corner_face_start + corner_index;
        let mut loop_ = Vec::with_capacity(3);
        let mut curves = Vec::with_capacity(3);
        for (index, geometry) in geometry[corner_index].iter().enumerate() {
            let edge = section_edges[corner_index][index];
            let sense = if geometry.reversed {
                Sense::Reversed
            } else {
                Sense::Same
            };
            loop_.push(new_trim(
                edge,
                sense,
                walked(&d.edges[edge], sense).map(|vertex| parameters[&(face, vertex)].clone()),
            ));
            curves.push(Some(geometry.parameters[1].clone()));
        }
        let face_key = format!("{key}/corner/{:?}", corner.source);
        if corner.patch.is_some() {
            sampled.insert(face_key.clone());
        }
        d.faces.push(NumericalFace {
            key: face_key,
            surface: corner.surface.clone(),
            sense: corner.sense,
            loops: vec![loop_],
        });
        native.push(vec![curves]);
    }
    publish(source, d, native, sampled, dec)
}
