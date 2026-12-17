//! A cut parallel to both ends of a ruled loft. Every wall has one edge
//! on each end and two longitudinal edges. The transverse section of a
//! bilinear wall is a line; on a fillet it is the proved monotone graph.
//! Keep the lower ring and replace the upper one in the same loop order.

use super::*;
use catallax_numbers::{Fact, FactKind, FactOrigin, Real, Sign};
use catallax_shapes::{Curve, GeomKey, IntersectionCurve, Line, Point3, PointDef, SplineSupport};
use catallax_topology::{BodyKind, Face, Lump, Shell, Vertex, VertexId};

fn incident(model: &mut Model, a: GeomKey, b: GeomKey) {
    model.geom_mut().record_fact(Fact {
        kind: FactKind::Incident,
        a,
        b,
        at: None,
        origin: FactOrigin::Construction("transverse section of ruled walls"),
    });
}

fn ring(model: &Model, id: FaceId) -> Option<Vec<EdgeId>> {
    let [lp] = model.face(id).loops.as_slice() else {
        return None;
    };
    let Loop::Coedges(cs) = model.loop_(*lp) else {
        return None;
    };
    Some(cs.iter().map(|&c| model.coedge(c).edge).collect())
}

pub(super) fn cut(
    model: &Model,
    body: BodyId,
    plane: &SectionPlane,
    dec: &mut Decider,
) -> Result<Option<SectionSolid>, Refusal> {
    let input = model.body(body);
    if input.kind != BodyKind::Solid
        || input.lumps.len() != 1
        || model.lump(input.lumps[0]).shells.len() != 1
        || model.tolerant_entity(body).is_some()
    {
        return Ok(None);
    }
    let normal = plane.normal.to_real();
    let origin = plane.origin.to_real();
    let height = |p: &Point3| p.minus(&origin).dot(&normal).as_rational();
    let point = |v: VertexId| model.geom().position(model.vertex(v).point);
    let faces = model.faces_of_body(body);
    let mut levels = BTreeMap::new();
    let mut band = None;
    for &id in &faces {
        let face = model.face(id);
        match model.geom().surface(face.surface) {
            Surface::Plane(p)
                if p.normal
                    .cross(&normal)
                    .norm_squared()
                    .as_rational()
                    .is_some_and(|q| q.is_zero()) =>
            {
                let Some(h) = height(&p.origin) else {
                    return Ok(None);
                };
                if h.is_zero() || levels.insert(h.sign() == Sign::Positive, (id, h)).is_some() {
                    return Ok(None);
                }
            }
            Surface::BSpline(SplineSupport::SplineFillet(_)) if band.is_some() => return Ok(None),
            Surface::BSpline(SplineSupport::SplineFillet(fillet)) => band = Some((id, fillet)),
            _ => {}
        }
    }
    let (Some(&(top, ref high)), Some(&(bottom, ref low)), Some((blend, fillet))) =
        (levels.get(&true), levels.get(&false), band)
    else {
        return Ok(None);
    };
    let (Some(upper), Some(lower)) = (ring(model, top), ring(model, bottom)) else {
        return Ok(None);
    };
    if upper.len() != lower.len() || upper.len() + 2 != faces.len() {
        return Ok(None);
    }
    let n = &plane.normal;
    let o = &plane.origin;
    let offset = &(&(&n.x * &o.x) + &(&n.y * &o.y)) + &(&n.z * &o.z);
    let Some(cut) = fillet.transverse_cut([n.x.clone(), n.y.clone(), n.z.clone()], offset, dec)?
    else {
        return Ok(None);
    };
    let mut walls = BTreeMap::new();
    for &id in &faces {
        if id == top || id == bottom {
            continue;
        }
        let Some(edges) = ring(model, id) else {
            return Ok(None);
        };
        let Some(edge) = edges.iter().position(|e| upper.contains(e)) else {
            return Ok(None);
        };
        if edges.len() != 4
            || !lower.contains(&edges[(edge + 2) % 4])
            || walls.insert(edges[edge], id).is_some()
        {
            return Ok(None);
        }
        if id == blend {
            continue;
        }
        let patch = match model.geom().surface(model.face(id).surface) {
            Surface::Plane(_) => continue,
            Surface::BSpline(SplineSupport::RationalPatch(p)) => p,
            Surface::BSpline(SplineSupport::RationalAtlas(a)) if a.charts().len() == 1 => {
                a.charts()[0].patch()
            }
            _ => return Ok(None),
        };
        let net = patch.carrier();
        if net.degrees() != [1, 1]
            || net.control_count() != [2, 2]
            || !net
                .weights()
                .iter()
                .all(|w| w.as_rational() == Some(Rational::one()))
        {
            return Ok(None);
        }
        let z: Vec<_> = net.controls().iter().map(height).collect();
        let pairs = |a: usize, b: usize| {
            z[a].as_ref() == Some(low) && z[b].as_ref() == Some(high)
                || z[a].as_ref() == Some(high) && z[b].as_ref() == Some(low)
        };
        if !pairs(0, 3) || !pairs(1, 2) {
            return Ok(None);
        }
    }
    let mut result = model.clone();
    let mut vertices = BTreeMap::new();
    let mut rail_sides = BTreeMap::new();
    let mut replacements = BTreeMap::new();
    let mut edge_sources = BTreeMap::new();
    let share = Real::from(high / &(high - low));
    let borders = fillet.borders();
    if borders.len() != 4 {
        return Ok(None);
    }
    for id in model.edges_of_body(body) {
        let edge = model.edge(id);
        let (Some(a), Some(b)) = (edge.start, edge.end) else {
            return Ok(None);
        };
        let (pa, pb) = (point(a), point(b));
        let (Some(ha), Some(hb)) = (height(&pa), height(&pb)) else {
            return Ok(None);
        };
        if lower.contains(&id) || upper.contains(&id) {
            let level = if lower.contains(&id) { low } else { high };
            if &ha != level || &hb != level {
                return Ok(None);
            }
            if level == low {
                edge_sources.insert(id, vec![SectionSource::Original(id)]);
            }
            continue;
        }
        let (old, above, below) = if &ha == high && &hb == low {
            (a, pa, pb)
        } else if &hb == high && &ha == low {
            (b, pb, pa)
        } else {
            return Ok(None);
        };
        let at = match model.geom().curve(edge.curve) {
            Curve::Line(_) => above.plus(&below.minus(&above).scaled(&share)),
            Curve::BSpline(curve) => {
                let mut found = None;
                for side in 0..2 {
                    let (a, b) = (&borders[2 * side], &borders[2 * side + 1]);
                    let (a, b) = (a.min(b), a.max(b));
                    if curve.same_definition(&fillet.rail_curve(side, a, b, dec)?) {
                        let t = &cut.ends[side];
                        if sign(&(t - &Real::from(a.clone())), dec)? != 1
                            || sign(&(t - &Real::from(b.clone())), dec)? != -1
                        {
                            return Ok(None);
                        }
                        rail_sides.insert(old, side);
                        found = Some(fillet.rail_at(side, t, dec)?);
                        break;
                    }
                }
                let Some(at) = found else { return Ok(None) };
                at
            }
            _ => return Ok(None),
        };
        let p = result.geom_mut().add_point(PointDef::Explicit(at));
        // Either affine interpolation on the original line, or evaluation
        // of the identical rail at its isolated parameter.
        incident(&mut result, GeomKey::Point(p), GeomKey::Curve(edge.curve));
        let v = result.add_vertex(Vertex {
            point: p,
            tolerance: None,
        });
        if vertices.insert(old, v).is_some() {
            return Ok(None);
        }
        let mut shortened = edge.clone();
        if old == a {
            shortened.start = Some(v);
        } else {
            shortened.end = Some(v);
        }
        let new = result.add_edge(shortened);
        replacements.insert(id, new);
        edge_sources.insert(new, vec![SectionSource::Original(id)]);
    }
    if rail_sides.len() != 2 || vertices.len() != upper.len() {
        return Ok(None);
    }
    let reference = perpendicular(&normal, dec)?;
    let surface = result.geom_mut().add_surface(Surface::Plane(Plane {
        origin,
        normal,
        ref_dir: reference,
    }));
    for &id in &upper {
        let mut edge = model.edge(id).clone();
        let (a, b) = (edge.start.unwrap(), edge.end.unwrap());
        let (Some(&from), Some(&to)) = (vertices.get(&a), vertices.get(&b)) else {
            return Ok(None);
        };
        let start = result.vertex(from).point;
        let curve = if walls[&id] == blend {
            let (Some(&i), Some(&j)) = (rail_sides.get(&a), rail_sides.get(&b)) else {
                return Ok(None);
            };
            if i == j {
                return Ok(None);
            }
            edge.sense = if i == 0 { Sense::Same } else { Sense::Reversed };
            Curve::Intersection(IntersectionCurve {
                surfaces: [surface, model.face(blend).surface],
                witness: start,
            })
        } else {
            if !matches!(model.geom().curve(edge.curve), Curve::Line(_)) {
                return Ok(None);
            }
            let origin = result.geom().position(start);
            let dir = result
                .geom()
                .position(result.vertex(to).point)
                .minus(&origin);
            edge.sense = Sense::Same;
            Curve::Line(Line::new(origin, dir, dec)?)
        };
        edge.curve = result.geom_mut().add_curve(curve);
        let key = GeomKey::Curve(edge.curve);
        let end = result.vertex(to).point;
        incident(&mut result, GeomKey::Point(start), key);
        incident(&mut result, GeomKey::Point(end), key);
        if walls[&id] != blend {
            // Constant height selects a ruling on the bilinear net. Its
            // two trimmed ends define the line on both supports.
            incident(&mut result, key, GeomKey::Surface(surface));
            incident(
                &mut result,
                key,
                GeomKey::Surface(model.face(walls[&id]).surface),
            );
        }
        edge.start = Some(from);
        edge.end = Some(to);
        replacements.insert(id, result.add_edge(edge));
    }
    let mut face_sources = BTreeMap::new();
    face_sources.insert(bottom, vec![SectionSource::Original(bottom)]);
    for id in faces {
        if id == bottom {
            continue;
        }
        let old = model.face(id);
        let Loop::Coedges(cs) = model.loop_(old.loops[0]) else {
            return Ok(None);
        };
        let copies = cs
            .iter()
            .map(|&c| {
                let mut coedge = model.coedge(c).clone();
                if let Some(&e) = replacements.get(&coedge.edge) {
                    coedge.edge = e;
                }
                result.add_coedge(coedge)
            })
            .collect();
        let loops = vec![result.add_loop(Loop::Coedges(copies))];
        if id == top {
            let cap = result.add_face(Face {
                surface,
                loops,
                sense: Sense::Same,
                tolerance: None,
            });
            face_sources.insert(cap, vec![SectionSource::Cap(cap)]);
            for e in &upper {
                edge_sources.insert(replacements[e], vec![SectionSource::Cap(cap)]);
            }
        } else {
            let wall = result.add_named_face(
                Face {
                    loops,
                    ..old.clone()
                },
                model.face_origins(id).to_vec(),
            );
            face_sources.insert(wall, vec![SectionSource::Original(id)]);
        }
    }
    let shell = result.add_shell(Shell {
        faces: face_sources.keys().copied().collect(),
    });
    let lump = result.add_lump(Lump {
        shells: vec![shell],
    });
    let body = result.add_body(catallax_topology::Body {
        lumps: vec![lump],
        ..input.clone()
    });
    if !result.check(body).is_empty() {
        return Ok(None);
    }
    Ok(Some(SectionSolid {
        model: result,
        body,
        face_sources,
        edge_sources,
    }))
}
