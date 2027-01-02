//! Each strip end closes on its own corner patch or on the neighbouring
//! face. Build shared contacts before trimming either rail (RECIPE 4.5.3).

use super::body::Laid;
use super::rolling::{RolledChain, RolledStrip};
use super::vertex::{VertexBlend, boundaries};
use super::*;

/// Where a strip ends on the face beside its edge's end.
struct EndCut {
    /// The strip's parameter along the edge at each rail.
    taus: [Rational; 2],
    curve: BSplineCurve,
    on_strip: BSplineCurve,
    /// The curve's copy on the face, where that is not flat.
    on_face: Option<BSplineCurve>,
}

/// The strip's own section at the edge's end, where that section lies in the
/// plane of the face there: a strip's sections stand square to its edge, so
/// this is every end on a plane square to the edge. The section is a
/// parameter line of the strip.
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
    }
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
        on_face: None,
    }))
}

/// Cuts strips that meet in fitted corner patches into a laid-out body.
pub(crate) fn build(
    source: &BodyEdit,
    chains: &[RolledChain],
    corners: &[VertexBlend],
    touching: &super::rolling::TouchingEnds,
    key: &str,
    tolerance: &Rational,
    dec: &mut Decider,
) -> Result<BodyEdit, Refusal> {
    let mut cut = Cut::of(source, dec)?;
    let original = cut.clone();
    let mut places = Parameters::new();
    let mut end_sections = BTreeMap::new();
    let mut closings = Vec::new();
    let mut patches = Vec::with_capacity(corners.len());
    for corner in corners {
        let name = format!("{:?}", corner.source);
        let at = (0..source.vertices().len())
            .find(|vertex| source.vertex_key(*vertex) == name)
            .ok_or_else(|| bad("a corner has no retained source vertex"))?;
        let mut vertices: Vec<Option<usize>> = vec![None; corner.faces.len()];
        // Where the vertices are on the patch.
        let mut on_patch: BTreeMap<usize, [Rational; 2]> = BTreeMap::new();
        let mut boundary = Vec::with_capacity(corner.sections.len());
        for section in &corner.sections {
            let end = section.strip;
            let strip = &chains[end.chain].strips[end.strip];
            let own = boundaries::construct(&chains[end.chain], corner, section, tolerance, dec)?;
            let mut pair = [0; 2];
            for (side, contact) in own.contacts.iter().enumerate() {
                catallax_numbers::tick();
                let index = contact.contact;
                let face = corner.faces[index];
                if face != strip.source.faces[side] {
                    return Err(bad(
                        "a vertex section contact names a different rolling support",
                    ));
                }
                pair[side] = match vertices[index] {
                    Some(id) => {
                        if cut.edit.position(id)? != contact.xyz
                            || on_patch[&id] != contact.sphere_uv
                        {
                            return Err(bad(
                                "shared sections disagree on a canonical vertex contact",
                            ));
                        }
                        id
                    }
                    None => {
                        let mut name = format!("{key}/vertex/{name}/contact/{face:?}");
                        if corner.plane_edge.is_some() && index >= 2 {
                            name = format!("{name}/{}", index - 2);
                        }
                        let id = cut.edit.add_vertex(&name, contact.xyz.clone());
                        let support = original.support(face)?;
                        let mut uv = corner.contact(index).1.clone();
                        if matches!(source.surface(support), Surface::Cylinder(_)) {
                            let start = original.uses[support]
                                .iter()
                                .flatten()
                                .find_map(|own| {
                                    walked(source, own.used.edge, own.used.sense)
                                        .iter()
                                        .position(|vertex| *vertex == at)
                                        .map(|slot| &own.ends[slot][0])
                                })
                                .ok_or_else(|| bad("missing cylinder corner on its source rim"))?;
                            uv[0] = &uv[0] + &nearest_turn(&uv[0], start);
                        }
                        places.insert((support, id), uv);
                        on_patch.insert(id, contact.sphere_uv.clone());
                        vertices[index] = Some(id);
                        id
                    }
                };
            }
            let edge = cut.edit.add_edge(
                &format!("{key}/vertex/{name}/section/{:?}", strip.source.edge),
                Curve::BSpline(own.curve),
                pair,
                [q(0), q(1)],
            )?;
            let sense = if own.reversed {
                Sense::Reversed
            } else {
                Sense::Same
            };
            let ends = walked(&cut.edit, edge, sense).map(|vertex| on_patch[&vertex].clone());
            let [on_strip, copy] = own.parameters;
            boundary.push(Placed::new(edge, sense, ends, Some(copy)));
            let section = (edge, section.tau.clone(), on_strip);
            if end_sections
                .insert((end.chain, end.strip, at), section)
                .is_some()
            {
                return Err(bad("a rolling end has more than one shared vertex section"));
            }
        }
        if let Some((curve, reversed)) = &corner.plane_edge {
            let patch = corner.patch.as_ref().expect("mixed corner patch");
            let face = original.support(corner.faces[2])?;
            let pair = [2, 3].map(|i| vertices[i].expect("mixed plane contact"));
            let edge = cut.edit.add_edge(
                &format!("{key}/vertex/{name}/plane"),
                Curve::BSpline(curve.clone()),
                pair,
                [q(0), q(1)],
            )?;
            let controls = curve.controls().map(|p| {
                let xyz = [&p.x, &p.y, &p.z]
                    .map(|x| x.rational_ref().expect("rational plane controls").clone());
                let [u, v] = patch.parameters(&xyz);
                Point3::new(u.into(), v.into(), Real::zero())
            });
            let copy = BSplineCurve::new(
                curve.degree(),
                curve.knots().to_vec(),
                controls.collect(),
                curve.weights().cloned().collect(),
                dec,
            )?;
            let sense = if *reversed {
                Sense::Reversed
            } else {
                Sense::Same
            };
            let ends = walked(&cut.edit, edge, sense).map(|vertex| on_patch[&vertex].clone());
            boundary.push(Placed::new(edge, sense, ends, Some(copy)));
            closings.push(Closing {
                face,
                edge,
                copy: None,
            });
        }
        patches.push((corner, boundary));
    }
    for (chain_index, chain) in chains.iter().enumerate() {
        for (strip_index, strip) in chain.strips.iter().enumerate() {
            let seat = original.seat(strip)?;
            let edge_key = source.edge_key(seat.edge);
            // Each end's rail vertices and parameters by side, and the edge
            // that closes the strip there with its copy on the strip.
            let mut vertices = [[0; 2]; 2];
            let mut taus: [[Rational; 2]; 2] = std::array::from_fn(|_| [q(0), q(0)]);
            let mut ends = Vec::with_capacity(2);
            for (end, at) in source.edge_ends(seat.edge).into_iter().enumerate() {
                catallax_numbers::tick();
                if let Some((edge, tau, copy)) =
                    end_sections.remove(&(chain_index, strip_index, at))
                {
                    let pair = cut.edit.edge_ends(edge);
                    for side in 0..2 {
                        vertices[side][end] = pair[side];
                        taus[side][end] = tau.clone();
                    }
                    ends.push((edge, copy));
                    continue;
                }
                let cap = end_face(&original, at, seat.sides)?;
                let own = end_cut(source, strip, touching, [cap, at, end], tolerance, dec)?;
                for side in 0..2 {
                    // The lip of a pocket runs past its side wall. The end
                    // section exposes a sliver of the planar cap, extending
                    // its top line by one radius, never past its other end.
                    let mixed = corners.iter().find(|corner| {
                        corner.plane_edge.is_some()
                            && corner.faces[2] == strip.source.faces[side]
                            && corner.sections.iter().any(|section| {
                                (section.strip.chain, section.strip.strip)
                                    == (chain_index, strip_index)
                            })
                    });
                    let beyond = mixed
                        .filter(|_| original.flat(cap))
                        .map(|mixed| mixed.ball.radius() + tolerance);
                    taus[side][end] = own.taus[side].clone();
                    vertices[side][end] = cut.end_rail(
                        &original,
                        (strip, &seat),
                        key,
                        [side, end],
                        &own.taus[side],
                        beyond.as_ref(),
                        tolerance,
                        &mut places,
                        dec,
                    )?;
                }
                let edge = cut.edit.add_edge(
                    &format!("{key}/{edge_key}/end/{end}/{}", source.face_key(cap)),
                    Curve::BSpline(own.curve),
                    [vertices[0][end], vertices[1][end]],
                    [q(0), q(1)],
                )?;
                closings.push(Closing {
                    face: cap,
                    edge,
                    copy: own.on_face,
                });
                ends.push((edge, own.on_strip));
            }
            let on_support = [0, 1].map(|side| {
                vertices[side].map(|vertex| places[&(seat.sides[side], vertex)].clone())
            });
            let laid = Laid {
                strip,
                seat,
                vertices,
                taus,
                places: on_support,
                ends: ends.try_into().expect("two ends"),
            };
            cut.lay(key, laid, dec)?;
        }
    }
    // Each neighbouring face takes the end curves into the gaps the
    // shortened border edges left in its boundaries.
    cut.close(closings, &places, dec)?;
    if !end_sections.is_empty() {
        return Err(bad("a patch section has no incident strip end"));
    }
    for (corner, boundary) in patches {
        cut.add_face(
            &format!("{key}/corner/{:?}", corner.source),
            corner.surface.clone(),
            corner.sense,
            boundary,
        )?;
    }
    cut.finish()
}

/// Where a strip ends on the face `cap` beside the end `end` of its edge, at the vertex
/// `at`.
fn end_cut(
    source: &BodyEdit,
    strip: &RolledStrip,
    touching: &super::rolling::TouchingEnds,
    [cap, at, end]: [usize; 3],
    tolerance: &Rational,
    dec: &mut Decider,
) -> Result<EndCut, Refusal> {
    let surface = source.surface(cap);
    let point = point3(source.position(at)?);
    let seed = crate::numerical_embedding::surface_parameters(surface, &point, tolerance, dec)?;
    if let Some(cut) = end_section(strip, end, surface, tolerance, dec)? {
        return Ok(cut);
    }
    let seed = [q(end as i64), seed[0].clone(), seed[1].clone()];
    let cut = strip
        .cut_end(touching, end, surface, seed, dec)
        .map_err(|error| {
            at_stage(
                &format!("neighbour {} intersection", source.face_key(cap)),
                error,
            )
        })?;
    let flat = matches!(surface, Surface::Plane(_));
    Ok(EndCut {
        taus: cut.tau_ends().clone(),
        curve: cut.curve().clone(),
        on_strip: cut.parameters()[0].clone(),
        on_face: (!flat).then(|| cut.parameters()[1].clone()),
    })
}
