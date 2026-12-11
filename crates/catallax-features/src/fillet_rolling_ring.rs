//! Topology publication of a strip rolled once round a closed edge: a
//! hole's rim or a boss's root.
//!
//! The strip's guide starts at the ring's vertex
//! ([`crate::numerical_embedding::guide_started_at`]), where the periodic
//! faces beside the ring have their seams. So each rail is one closed edge
//! from its first station round to it, a support's seam runs on from that
//! vertex, and the band's own seam is its first section, used once at each
//! end of the strip.

use super::body::{material_sense, occurrence, publish};
use super::rolling::RolledStrip;
use super::*;
use catallax_shapes::SplineBoundary;

/// The parameters of `point` on `surface`, each angle within half a turn
/// of `near`: a seam's two uses keep their two sides.
fn support_uv(
    surface: &Surface,
    point: &[Rational; 3],
    near: &[Rational; 2],
    tolerance: &Rational,
    dec: &mut Decider,
) -> Result<[Rational; 2], Refusal> {
    let position = Point3::new(
        point[0].clone().into(),
        point[1].clone().into(),
        point[2].clone().into(),
    );
    let mut uv =
        crate::numerical_embedding::surface_parameters(surface, &position, tolerance, dec)?;
    let periodic = match surface {
        Surface::Cylinder(_) | Surface::Cone(_) => [true, false],
        Surface::Torus(_) => [true, true],
        _ => [false, false],
    };
    // The period the embedding gives a seam's two uses (`rings::close_band`).
    let turn = Ball::pi(128).mid().mul_pow2(1);
    for axis in 0..2 {
        if !periodic[axis] {
            continue;
        }
        let turns = ((&near[axis] - &uv[axis]).to_f64_nearest() / turn.to_f64_nearest()).round();
        if turns != 0.0 {
            uv[axis] = &uv[axis] + &(&turn * &q(turns as i64));
        }
    }
    Ok(uv)
}

/// The straight u/v line between `ends`, over the parameters 0 to 1.
fn uv_line(ends: [[Rational; 2]; 2], dec: &mut Decider) -> Result<BSplineCurve, Refusal> {
    BSplineCurve::new(
        1,
        vec![q(0), q(0), q(1), q(1)],
        ends.map(|[u, v]| Point3::new(u.into(), v.into(), Real::zero()))
            .to_vec(),
        vec![Real::one(); 2],
        dec,
    )
}

/// The straight line `u = tau` across the band, in the band's parameters.
fn section_line(tau: &Rational, dec: &mut Decider) -> Result<BSplineCurve, Refusal> {
    uv_line([[tau.clone(), q(0)], [tau.clone(), q(1)]], dec)
}

/// Replaces a closed edge by the strip rolled round it and publishes the edit.
pub(crate) fn cap_ring(
    source: &NumericalBody,
    strip: &RolledStrip,
    key: &str,
    tolerance: &Rational,
    dec: &mut Decider,
) -> Result<NumericalBody, Refusal> {
    let original = source.definition();
    let edge_key = format!("{:?}", strip.source.edge);
    let selected = original
        .edges
        .iter()
        .position(|edge| edge.key == edge_key)
        .ok_or_else(|| bad("the ring strip has no retained source edge"))?;
    let input = &original.edges[selected];
    let start = input.vertices[0];
    if input.vertices[1] != start {
        return Err(bad("a ring strip needs a closed source edge"));
    }
    let face_index = |id| {
        let face_key = format!("{id:?}");
        original
            .faces
            .iter()
            .position(|face| face.key == face_key)
            .ok_or_else(|| bad("a rolling support has no retained source face"))
    };
    let sides = [
        face_index(strip.source.faces[0])?,
        face_index(strip.source.faces[1])?,
    ];
    let occurrences = [
        occurrence(original, sides[0], selected)?,
        occurrence(original, sides[1], selected)?,
    ];
    let rail = |side: usize| {
        strip
            .fillet
            .rail(side)
            .ok_or_else(|| bad("a rolling rail is missing"))
    };
    let [lo, hi] = rail(0)?.domain().map(Clone::clone);
    // Whether the strip runs the way the ring does: compare a step along
    // each from where both start.
    let along = {
        let share = Rational::from_ratio(1, 64).unwrap();
        let ring_at = |t: &Rational| point_at(&input.curve, t, dec);
        let [t0, t1] = &input.parameters;
        let ring_step = {
            let a = ring_at(t0)?;
            let b = ring_at(&(t0 + &(&(t1 - t0) * &share)))?;
            std::array::from_fn::<_, 3, _>(|i| &b[i] - &a[i])
        };
        let tau = &lo + &(&(&hi - &lo) * &share);
        let a = rail(0)?.evaluate_box([&lo, &lo], 128, dec)?;
        let b = rail(0)?.evaluate_box([&tau, &tau], 128, dec)?;
        let projection = (0..3).fold(q(0), |sum, i| {
            sum + &ring_step[i] * &(&b[i].mid() - &a[i].mid())
        });
        match projection.sign() {
            Sign::Positive => true,
            Sign::Negative => false,
            Sign::Zero => return Err(bad("the ring strip's direction is unresolved")),
        }
    };
    let senses = std::array::from_fn::<_, 2, _>(|side| {
        let (boundary, use_index) = occurrences[side];
        let sense = original.faces[sides[side]].loops[boundary][use_index].sense;
        if along { sense } else { flip(sense) }
    });
    if senses[0] == senses[1] {
        return Err(bad("the ring's two supports use it the same way"));
    }
    let mut d = original.clone();
    // As in `fillet_numerical::build_impl`: earlier derived copies are
    // measured again.
    d.reset_copy_tags();
    d.name = format!("{} / {key}", original.name);
    let mut native = native_rows(source)?;
    let mut starts = [0; 2];
    for side in 0..2 {
        let point = rail(side)?
            .evaluate_box([&lo, &lo], 128, dec)?
            .map(|value| value.mid());
        starts[side] = d.vertices.len();
        d.vertices.push(NumericalVertex {
            key: format!(
                "{key}/{edge_key}/rail/{}/start",
                original.faces[sides[side]].key
            ),
            position: point,
        });
    }
    // A border that ended at the ring's vertex, a periodic support's seam,
    // now ends where that support's rail starts. Each of its uses keeps its
    // side of the seam: `moved` maps a use's old u/v there to its new one.
    let mut moved: BTreeMap<(usize, [Rational; 2]), [Rational; 2]> = BTreeMap::new();
    for side in 0..2 {
        let vertex = starts[side];
        let position = d.vertices[vertex].position.clone();
        let borders: BTreeSet<_> = original.faces[sides[side]]
            .loops
            .iter()
            .flatten()
            .filter(|trim| {
                trim.edge != selected && original.edges[trim.edge].vertices.contains(&start)
            })
            .map(|trim| trim.edge)
            .collect();
        for border in borders {
            if original.edges[border].vertices == [start, start] {
                return Err(bad("a closed border meets the ring's vertex"));
            }
            let slot = usize::from(original.edges[border].vertices[1] == start);
            d.edges[border].vertices[slot] = vertex;
            // A straight seam is drawn again from the rail's start: the
            // strip's first section is square to the fitted guide, not to the
            // ring, so that start is off the old line by the guide's error.
            let straight = matches!(original.edges[border].curve, Curve::Line(_));
            let t = if straight {
                let [from, to] = d.edges[border].vertices.map(|v| {
                    let [x, y, z] = d.vertices[v].position.clone();
                    Point3::new(x.into(), y.into(), z.into())
                });
                d.edges[border].curve = Curve::Line(catallax_shapes::Line::new(
                    from.clone(),
                    to.minus(&from),
                    dec,
                )?);
                d.edges[border].parameters = [q(0), q(1)];
                q(slot as i64)
            } else {
                let t = project(&original.edges[border], &position, tolerance, dec).map_err(
                    |error| {
                        at_stage(
                            &format!("border {} contact", original.edges[border].key),
                            error,
                        )
                    },
                )?;
                d.edges[border].parameters[slot] = t.clone();
                t
            };
            for (face_index, face) in d.faces.iter_mut().enumerate() {
                let NumericalFace { surface, loops, .. } = face;
                for (boundary, row) in loops.iter_mut().enumerate() {
                    for (use_index, trim) in row.iter_mut().enumerate() {
                        if trim.edge != border {
                            continue;
                        }
                        let endpoint = if trim.sense == Sense::Same {
                            slot
                        } else {
                            1 - slot
                        };
                        let old = trim.uv[endpoint].clone();
                        let pcurve = &mut native[face_index][boundary][use_index];
                        let uv = match pcurve {
                            Some(curve) if !straight => uv_at(curve, &t, dec)?,
                            _ => support_uv(surface, &position, &old, tolerance, dec)?,
                        };
                        moved.insert((face_index, old), uv.clone());
                        trim.uv[endpoint] = uv;
                        if straight && pcurve.is_some() {
                            let mut ends = trim.uv.clone();
                            if trim.sense == Sense::Reversed {
                                ends.reverse();
                            }
                            *pcurve = Some(uv_line(ends, dec)?);
                        }
                    }
                }
            }
        }
    }
    let mut rails = [0; 2];
    for side in 0..2 {
        let face = sides[side];
        let (boundary, use_index) = occurrences[side];
        let old = &original.faces[face].loops[boundary][use_index];
        let position = d.vertices[starts[side]].position.clone();
        let mut uv: [[Rational; 2]; 2] = std::array::from_fn(|_| [q(0), q(0)]);
        for end in 0..2 {
            uv[end] = match moved.get(&(face, old.uv[end].clone())) {
                Some(uv) => uv.clone(),
                None => support_uv(
                    &original.faces[face].surface,
                    &position,
                    &old.uv[end],
                    tolerance,
                    dec,
                )?,
            };
        }
        // A plane's u/v are its projection; other supports take the
        // strip's contact pcurve, held to the use's ends.
        native[face][boundary][use_index] =
            if matches!(original.faces[face].surface, Surface::Plane(_)) {
                None
            } else {
                let by_tau = if senses[side] == Sense::Same {
                    uv.clone()
                } else {
                    [uv[1].clone(), uv[0].clone()]
                };
                let (pcurve, _) = constrained_rail(
                    strip
                        .fillet
                        .parameter_rail(side)
                        .ok_or_else(|| bad("a rolling contact pcurve is missing"))?,
                    &[lo.clone(), hi.clone()],
                    &by_tau,
                    None,
                    dec,
                )?;
                Some(pcurve)
            };
        rails[side] = d.edges.len();
        d.edges.push(NumericalEdge {
            key: format!("{key}/{edge_key}/rail/{}", original.faces[face].key),
            curve: Curve::BSpline(rail(side)?.clone()),
            vertices: [starts[side]; 2],
            parameters: [lo.clone(), hi.clone()],
        });
        d.faces[face].loops[boundary][use_index] = new_trim(rails[side], senses[side], uv);
    }
    // The band's seam: its first section, from the first rail to the second.
    let carrier = strip.fillet.surface().source();
    let seam = d.edges.len();
    d.edges.push(NumericalEdge {
        key: format!("{key}/{edge_key}/seam"),
        curve: Curve::BSpline(BSplineCurve::boundary(carrier, SplineBoundary::UMin)),
        vertices: starts,
        parameters: [q(0), q(1)],
    });
    // The loop runs along the first rail, across the end section it reaches,
    // back along the second rail and across the other end section.
    let ends = [lo.clone(), hi.clone()];
    let reaches = usize::from(flip(senses[0]) == Sense::Same);
    let rail_use = |side: usize, sense: Sense| {
        let row = q(side as i64);
        let mut uv = [[lo.clone(), row.clone()], [hi.clone(), row]];
        if sense == Sense::Reversed {
            uv.reverse();
        }
        let mut trim = new_trim(rails[side], sense, uv);
        trim.tag = blend_row();
        trim
    };
    let seam_use = |tau: &Rational, sense: Sense| {
        let mut uv = [[tau.clone(), q(0)], [tau.clone(), q(1)]];
        if sense == Sense::Reversed {
            uv.reverse();
        }
        new_trim(seam, sense, uv)
    };
    let boundary = vec![
        rail_use(0, flip(senses[0])),
        seam_use(&ends[reaches], Sense::Same),
        rail_use(1, flip(senses[1])),
        seam_use(&ends[1 - reaches], Sense::Reversed),
    ];
    let blend_native = vec![
        Some(parameter_line(rail(0)?.domain(), 0, dec)?),
        Some(section_line(&ends[reaches], dec)?),
        Some(parameter_line(rail(1)?.domain(), 1, dec)?),
        Some(section_line(&ends[1 - reaches], dec)?),
    ];
    let face_key = format!("{key}/blend/{edge_key}");
    let tau = (&lo + &hi).mul_pow2(-1);
    d.faces.push(NumericalFace {
        key: face_key.clone(),
        surface: Surface::BSpline(SplineSupport::RationalAtlas(strip.fillet.surface().clone())),
        sense: material_sense(strip, &tau, dec)?,
        loops: vec![boundary],
    });
    native.push(vec![blend_native]);
    let mut sampled = source.sampled_carriers().clone();
    sampled.insert(face_key);
    publish(source, d, native, sampled, dec)
}
