//! Shared topology for rolling strips whose ends meet three-support vertices.

use super::body::Laid;
use super::rolling::RolledChain;
use super::vertex::{VertexBlend, boundaries};
use super::*;
use catallax_topology::Model;

pub(crate) fn build(
    source: &BodyEdit,
    model: &Model,
    chains: &[RolledChain],
    corners: &[VertexBlend],
    key: &str,
    tolerance: &Rational,
    dec: &mut Decider,
) -> Result<BodyEdit, Refusal> {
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
        for (index, section) in vertex.sections.iter().enumerate() {
            let address = (
                section.strip.chain,
                section.strip.strip,
                section.strip.source_end,
            );
            if end_sections
                .insert(address, (corner_index, index))
                .is_some()
            {
                return Err(bad("a rolling end has more than one shared vertex section"));
            }
        }
    }
    for (chain_index, chain) in chains.iter().enumerate() {
        for (strip_index, strip) in chain.strips.iter().enumerate() {
            let edge = model.edge(strip.source.edge);
            for (end, vertex) in [edge.start, edge.end].into_iter().enumerate() {
                let Some(vertex) = vertex else {
                    return Err(bad("a vertex network contains an unbounded or ring end"));
                };
                let (corner, _) = end_sections
                    .get(&(chain_index, strip_index, end))
                    .copied()
                    .ok_or_else(|| {
                        bad(format!(
                            "rolling end {vertex:?} does not have a three-support vertex section"
                        ))
                    })?;
                if corners[corner].source != vertex {
                    return Err(bad("a shared section names a different source vertex"));
                }
            }
        }
    }
    let mut cut = Cut::of(source, dec)?;
    let original = cut.clone();
    let mut places = Parameters::new();
    // The vertices of each corner and where each is on the corner's surface.
    let mut vertices = Vec::with_capacity(corners.len());
    for (corner_index, corner) in corners.iter().enumerate() {
        let mut canonical: [Option<&boundaries::BoundaryContact>; 3] = [None; 3];
        for boundary in &geometry[corner_index] {
            for contact in &boundary.contacts {
                catallax_numbers::tick();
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
        let mut own = Vec::with_capacity(3);
        for contact in 0..3 {
            let canonical = canonical[contact]
                .ok_or_else(|| bad("a vertex contact has no section boundary"))?;
            let face = corner.faces[contact];
            let name = format!("{key}/vertex/{:?}/contact/{face:?}", corner.source);
            let id = cut.edit.add_vertex(&name, canonical.xyz.clone());
            let uv = corner.ball.parameters()[contact].clone();
            places.insert((original.support(face)?, id), uv);
            own.push((id, canonical.sphere_uv.clone()));
        }
        vertices.push(own);
    }
    let mut section_edges = Vec::with_capacity(corners.len());
    for (corner_index, corner) in corners.iter().enumerate() {
        let mut edges = [0; 3];
        for (index, boundary) in geometry[corner_index].iter().enumerate() {
            let section = &corner.sections[index];
            let strip = &chains[section.strip.chain].strips[section.strip.strip];
            edges[index] = cut.edit.add_edge(
                &format!(
                    "{key}/vertex/{:?}/section/{:?}",
                    corner.source, strip.source.edge
                ),
                Curve::BSpline(boundary.curve.clone()),
                boundary
                    .contacts
                    .each_ref()
                    .map(|contact| vertices[corner_index][contact.contact].0),
                [q(0), q(1)],
            )?;
        }
        section_edges.push(edges);
    }
    for (chain_index, chain) in chains.iter().enumerate() {
        for (strip_index, strip) in chain.strips.iter().enumerate() {
            let seat = original.seat(strip)?;
            let ends = [0, 1].map(|end| end_sections[&(chain_index, strip_index, end)]);
            let tau = ends.map(|(corner, section)| corners[corner].sections[section].tau.clone());
            let mut ids = [[0; 2]; 2];
            for (end, &(corner, section)) in ends.iter().enumerate() {
                catallax_numbers::tick();
                for side in 0..2 {
                    let contact = geometry[corner][section].contacts[side].contact;
                    if corners[corner].faces[contact] != strip.source.faces[side] {
                        return Err(bad(
                            "a vertex section contact names a different rolling support",
                        ));
                    }
                    ids[side][end] = vertices[corner][contact].0;
                }
            }
            let on_support = [0, 1]
                .map(|side| ids[side].map(|vertex| places[&(seat.sides[side], vertex)].clone()));
            let laid = Laid {
                strip,
                seat,
                vertices: ids,
                taus: [tau.clone(), tau],
                places: on_support,
                ends: ends.map(|(corner, section)| {
                    (
                        section_edges[corner][section],
                        geometry[corner][section].parameters[0].clone(),
                    )
                }),
            };
            cut.lay(key, laid, dec)?;
        }
    }
    for (corner_index, corner) in corners.iter().enumerate() {
        let mut boundary = Vec::with_capacity(3);
        for (index, own) in geometry[corner_index].iter().enumerate() {
            let edge = section_edges[corner_index][index];
            let sense = if own.reversed {
                Sense::Reversed
            } else {
                Sense::Same
            };
            let ends = walked(&cut.edit, edge, sense).map(|vertex| {
                let mut own = vertices[corner_index].iter();
                let at = own.find(|(id, _)| *id == vertex);
                at.expect("a section ends at two corners of its patch")
                    .1
                    .clone()
            });
            boundary.push(Placed::new(
                edge,
                sense,
                ends,
                Some(own.parameters[1].clone()),
            ));
        }
        cut.add_face(
            &format!("{key}/corner/{:?}", corner.source),
            corner.surface.clone(),
            corner.sense,
            boundary,
        )?;
    }
    cut.finish()
}

#[cfg(test)]
mod tests {
    use super::super::tag_audit::{Stream, assert_blend_rows, flat_area, measured};
    use super::*;
    use catallax_numbers::{BudgetPolicy, with_operation_budget};
    use catallax_shapes::Pose;
    use catallax_topology::numerical::FittedBody;

    /// A block of `size` with all its edges rounded at `radius`.
    fn rolled_block(size: &[Rational; 3], radius: &Rational) -> FittedBody {
        let (body, work) = with_operation_budget(100_000_000, || {
            let mut dec = Decider::new(BudgetPolicy {
                max_work: 100_000_000,
                ..Default::default()
            });
            let mut model = Model::default();
            let body =
                catallax_topology::block(&mut model, size.clone(), &Pose::identity()).unwrap();
            let tolerance = Rational::parse("0.0000001").unwrap();
            let selected = model.edges_of_body(body);
            let chains = super::super::rolling::construct(
                &model, body, &selected, radius, &tolerance, &mut dec,
            )
            .unwrap();
            let corners =
                super::super::vertex::construct(&model, &chains, radius, &tolerance, &mut dec)
                    .unwrap();
            let (source, shells) =
                crate::numerical_embedding::embedded(&model, body, &tolerance, &mut dec).unwrap();
            let edit = build(
                &source, &model, &chains, &corners, "round", &tolerance, &mut dec,
            )
            .unwrap();
            measured(edit, shells, &tolerance, &mut dec)
        });
        assert!(!work.exhausted, "{work:?}");
        println!(
            "twelve rolling edges, shared corner boundaries and closed-body publication work={}",
            work.used
        );
        body
    }

    #[test]
    fn twelve_rolling_edges_publish_one_body_with_the_trimmed_source_domains() {
        let body = rolled_block(&[20, 30, 40].map(q), &q(1));
        for (axis, coordinate, expected) in [
            (0, 0.0, 1064.0),
            (0, 20.0, 1064.0),
            (1, 0.0, 684.0),
            (1, 30.0, 684.0),
            (2, 0.0, 504.0),
            (2, 40.0, 504.0),
        ] {
            let area = flat_area(&body, axis, coordinate);
            assert!(
                (area - expected).abs() <= 0.00001,
                "axis={axis}, coordinate={coordinate}: area={area}, expected={expected}"
            );
        }
    }

    /// Property test of the producer of blend-row tags on a rolled network
    /// (decision Q8, section 4.4): a block of random size with all twelve
    /// edges rounded at a random radius, and the full check on the two rails
    /// of each of the twelve blend faces.
    #[test]
    fn the_rails_of_a_rolled_network_are_rows_of_their_blend_faces() {
        let mut random = Stream::seeded("rolled network");
        let size = [(); 3].map(|()| q(random.between(8, 40)));
        // A radius between 1/4 and 3 mm, in quarters.
        let radius = q(random.between(1, 12)).mul_pow2(-2);
        println!(
            "size={:?} radius={radius}",
            size.each_ref().map(ToString::to_string)
        );
        assert_blend_rows(&rolled_block(&size, &radius), 12);
    }
}
