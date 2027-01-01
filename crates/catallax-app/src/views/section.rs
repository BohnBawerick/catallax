//! Plane sections of a solid, face by face.
//!
//! OpenCASCADE's section builder (`BRepAlgoAPI_Section` over
//! `BOPAlgo_Section`) intersects every face with the section face, trims each
//! curve to both faces, and adds the edges of faces that coincide with it.
//! SMLib's `SmBrep::CreatePlanarSectionCurves` sections each face's surface
//! by the infinite plane (`SmSurface::CreatePlanarSectionCurves`, as
//! `SmCutter` uses it) and trims the curves to the face.
//! Against an unbounded plane the trim to the plane is empty, so each face
//! of the solid is cut on its own: the exact intersection of its surface
//! with the plane, cut where the face boundary crosses the plane, and each
//! piece kept or dropped by exact membership of one interior point, the way
//! [`super::contour_generators`] trims a generator to its face. A planar face
//! in the plane gives its boundary edges, and any boundary edge lying in the
//! plane is reported once, under its own id; a cut along such an edge is
//! that edge. Only the faces themselves are touched, never a Boolean of the
//! whole body.

mod held;
mod loft;
mod neck;

use std::collections::{BTreeMap, BTreeSet};

use catallax_boolean::{face_contains_point, subtract_with_history};
use catallax_intersect::{Component, SurfacePair, intersect_surfaces};
use catallax_numbers::{Answer, Answered, Decider, Rational, Refusal};
use catallax_shapes::{Plane, PointId, RPoint3, RVector3, Surface};
use catallax_topology::{BodyId, EdgeId, FaceId, Loop, Model, Sense, block_in_frame};

use super::{boundary_cuts, carrier_pieces, on_span, runs, same_point};
use crate::queries::{
    SectionArc, SectionCurves, SectionPlane, SectionSolid, SectionSource, perpendicular, sign,
};

/// A block in `scratch` that holds all of the box that lies on the side the section
/// normal points to.
fn tool_block(
    scratch: &mut Model,
    min: &[Rational; 3],
    max: &[Rational; 3],
    plane: &SectionPlane,
) -> Result<BodyId, Refusal> {
    let o = &plane.origin;
    // This L1 radius strictly contains the whole body. Each frame vector
    // has length at least one, so only the near face of the tool can cut it.
    let reach = [&o.x, &o.y, &o.z]
        .iter()
        .enumerate()
        .fold(Rational::one(), |sum, (i, &coord)| {
            sum + (&min[i] - coord).abs().max((&max[i] - coord).abs())
        });
    let rescale = |v: RVector3| {
        let component = v.x.abs().max(v.y.abs()).max(v.z.abs());
        v.scaled(&(Rational::one() / component))
    };
    let n = rescale(plane.normal.clone());
    let axis = if n.x.is_zero() && n.y.is_zero() {
        RVector3::new(1.into(), 0.into(), 0.into())
    } else {
        RVector3::new(0.into(), 0.into(), 1.into())
    };
    // The plane does not need an orthonormal frame. Keeping the box rational
    // avoids introducing square roots before any surfaces are intersected.
    let u = rescale(axis.cross(&n));
    let v = rescale(n.cross(&u));
    let a = u.scaled(&reach);
    let b = v.scaled(&reach);
    let corner = o.plus(&RVector3::zero().minus(&a).minus(&b));
    block_in_frame(
        scratch,
        &corner,
        &[a.plus(&a), b.plus(&b), n.scaled(&reach)],
    )
}

pub(crate) fn cut_solid(
    model: &Model,
    body: BodyId,
    plane: &SectionPlane,
    dec: &mut Decider,
) -> Answered<SectionSolid> {
    // A body that is exact only within a tolerance has no exact cut. It is cut as the
    // edit steps cut it.
    if crate::views::hidden::held_within(model, body) {
        return held::cut(model, body, plane, dec);
    }
    let bounds = match catallax_measure::bounding_box(model, body, &Default::default(), dec) {
        Ok(answer) => answer.value,
        Err(error)
            if matches!(
                error.code,
                "measure.unsupported-surface" | "measure.rational-patch-domain"
            ) =>
        {
            // The cutter only needs to contain the solid, not touch its extrema.
            if model.faces_of_body(body).into_iter().any(|id| {
                !crate::queries::separation::finite(model.geom().surface(model.face(id).surface))
            }) {
                return Err(error);
            }
            if let Some(cut) = neck::cut(model, body, plane, dec) {
                dec.check_deadline()?;
                return Ok(Answer::with_marks(cut, model.body(body).marks.clone()));
            }
            let bounds = crate::queries::separation::face_union(model, body, dec);
            dec.check_deadline()?;
            Some(bounds.ok_or(error)?)
        }
        Err(error) => return Err(error),
    };
    let mut scratch = model.clone();
    let Some(bounds) = bounds else {
        return Ok(Answer::with_marks(
            SectionSolid {
                model: scratch,
                body,
                face_sources: BTreeMap::new(),
                edge_sources: BTreeMap::new(),
            },
            model.body(body).marks.clone(),
        ));
    };
    let tool = tool_block(&mut scratch, &bounds.min, &bounds.max, plane)?;
    let (cut, history) = match subtract_with_history(&mut scratch, body, tool, dec) {
        Ok(answer) => answer,
        Err(error) if error.refusal.code == "intersect.unsupported-pair" => {
            if let Some(section) = loft::cut(model, body, plane, dec)? {
                return Ok(Answer::with_marks(section, model.body(body).marks.clone()));
            }
            // Give the caller the actual restriction on the fitted carrier,
            // rather than the Boolean's generic unsupported-pair message.
            for id in model.faces_of_body(body) {
                if let Surface::BSpline(catallax_shapes::SplineSupport::SplineFillet(fillet)) =
                    model.geom().surface(model.face(id).surface)
                {
                    let (n, o) = (&plane.normal, &plane.origin);
                    let offset = &(&(&n.x * &o.x) + &(&n.y * &o.y)) + &(&n.z * &o.z);
                    fillet.plane_cut([n.x.clone(), n.y.clone(), n.z.clone()], offset, dec)?;
                }
            }
            return held::cut(model, body, plane, dec).map_err(|_| error.refusal);
        }
        Err(error) => return Err(error.refusal),
    };
    let tool_faces = scratch.faces_of_body(tool);
    let tool_edges = scratch.edges_of_body(tool);
    let mut edge_sources: BTreeMap<_, Vec<_>> = history
        .edges
        .into_iter()
        .map(|(edge, originals)| {
            (
                edge,
                originals
                    .into_iter()
                    .filter(|id| !tool_edges.contains(id))
                    .map(SectionSource::Original)
                    .collect(),
            )
        })
        .collect();
    let face_sources = history
        .faces
        .into_iter()
        .map(|(face, originals)| {
            let mut is_cap = false;
            let mut sources: Vec<_> = originals
                .into_iter()
                .filter_map(|id| {
                    if tool_faces.contains(&id) {
                        is_cap = true;
                        None
                    } else {
                        Some(SectionSource::Original(id))
                    }
                })
                .collect();
            if is_cap {
                sources.push(SectionSource::Cap(face));
                for &loop_id in &scratch.face(face).loops {
                    if let Loop::Coedges(coedges) = scratch.loop_(loop_id) {
                        for &coedge in coedges {
                            let edge = scratch.coedge(coedge).edge;
                            let sources = edge_sources
                                .get_mut(&edge)
                                .expect("subtraction records all result edges");
                            if sources.last() != Some(&SectionSource::Cap(face)) {
                                sources.push(SectionSource::Cap(face));
                            }
                        }
                    }
                }
            }
            (face, sources)
        })
        .collect();
    Ok(Answer::with_marks(
        SectionSolid {
            model: scratch,
            body: cut.body,
            face_sources,
            edge_sources,
        },
        cut.marks,
    ))
}

/// The section of `body` by the plane through `origin` with `normal`.
pub(crate) fn plane_section(
    model: &Model,
    body: BodyId,
    origin: &RPoint3,
    normal: &RVector3,
    dec: &mut Decider,
) -> Answered<SectionCurves> {
    let n = normal.to_real();
    let o = origin.to_real();
    let faces = model.faces_of_body(body);
    let mut scratch = model.clone();
    let mut marks = model.body(body).marks.clone();
    let ref_dir = perpendicular(&n, dec)?;
    let plane = scratch.geom_mut().add_surface(Surface::Plane(Plane {
        origin: o.clone(),
        normal: n.clone(),
        ref_dir,
    }));
    let mut in_plane: BTreeSet<EdgeId> = BTreeSet::new();
    let mut arcs: Vec<SectionArc> = Vec::new();
    let mut points: Vec<PointId> = Vec::new();
    for &face in &faces {
        dec.check_deadline()?;
        let support = scratch.face(face).surface;
        if let Surface::Plane(p) = scratch.geom().surface(support)
            && sign(&p.normal.cross(&n).norm_squared(), dec)? == 0
            && sign(&o.minus(&p.origin).dot(&n), dec)? == 0
        {
            for &lp in &scratch.face(face).loops {
                if let Loop::Coedges(coedges) = scratch.loop_(lp) {
                    in_plane.extend(coedges.iter().map(|&c| scratch.coedge(c).edge));
                }
            }
            continue;
        }
        let pair = intersect_surfaces(scratch.geom_mut(), support, plane, dec)?;
        marks.extend(&pair.marks);
        let components = match pair.value {
            SurfacePair::Disjoint => continue,
            SurfacePair::Coincident { .. } => {
                return Err(Refusal::new(
                    "app.section-coincident",
                    "a curved face coincides with the section plane",
                ));
            }
            SurfacePair::Meets(components) => components,
        };
        let boundary = boundary_cuts(&mut scratch, face, plane, &mut marks, dec)?;
        in_plane.extend(&boundary.in_plane);
        for component in components {
            match component {
                Component::Point { point } => {
                    if face_contains_point(&mut scratch, face, point, dec)? {
                        points.push(point);
                    }
                }
                Component::Curve {
                    curve, singular, ..
                } => {
                    let pieces = carrier_pieces(
                        &mut scratch,
                        &faces,
                        face,
                        curve,
                        &boundary,
                        &singular,
                        &mut marks,
                        dec,
                    )?;
                    // A piece along an edge in the plane is that edge.
                    let keys = pieces
                        .labels
                        .iter()
                        .map(|l| {
                            l.as_ref()
                                .filter(|along| along.edge.is_none())
                                .map(|along| along.faces.clone())
                        })
                        .collect();
                    for ((start, end), faces) in runs(&pieces.spans, keys, pieces.closed) {
                        arcs.push(SectionArc {
                            curve,
                            start,
                            end,
                            faces,
                            edge: None,
                        });
                    }
                }
            }
        }
    }
    let mut edges = Vec::new();
    for edge in model.edges_of_body(body) {
        if !in_plane.contains(&edge) {
            continue;
        }
        let stored = scratch.edge(edge);
        let (start, end) = match (stored.start, stored.end) {
            (Some(a), Some(b)) => {
                let (a, b) = (scratch.vertex(a).point, scratch.vertex(b).point);
                match stored.sense {
                    Sense::Same => (Some(a), Some(b)),
                    Sense::Reversed => (Some(b), Some(a)),
                }
            }
            _ => (None, None),
        };
        let mut on: Vec<FaceId> = Vec::new();
        for coedge in scratch.coedges_of_edge(edge) {
            if let Some((_, face)) = scratch.owner_of_coedge(coedge)
                && faces.contains(&face)
                && !on.contains(&face)
            {
                on.push(face);
            }
        }
        on.sort_by_key(|f| faces.iter().position(|g| g == f));
        edges.push(SectionArc {
            curve: stored.curve,
            start,
            end,
            faces: on,
            edge: Some(edge),
        });
    }
    edges.append(&mut arcs);
    let curves = edges;
    // Vertices that touch the plane off every curve are isolated contacts
    // too, as are tangent points; each is kept once.
    let mut touching: Vec<PointId> = Vec::new();
    for vertex in model.vertices_of_body(body) {
        let point = scratch.vertex(vertex).point;
        if sign(&scratch.geom().position(point).minus(&o).dot(&n), dec)? == 0 {
            touching.push(point);
        }
    }
    touching.extend(std::mem::take(&mut points));
    'candidates: for point in touching {
        dec.check_deadline()?;
        for &kept in &points {
            if same_point(&scratch, point, kept, dec)? {
                continue 'candidates;
            }
        }
        for arc in &curves {
            for end in [arc.start, arc.end].into_iter().flatten() {
                if same_point(&scratch, point, end, dec)? {
                    continue 'candidates;
                }
            }
            let ends = arc.start.zip(arc.end).map(|(a, b)| [a, b]);
            if on_span(&scratch, arc.curve, ends, point, dec)? {
                continue 'candidates;
            }
        }
        points.push(point);
    }
    Ok(Answer::with_marks(
        SectionCurves {
            model: scratch,
            curves,
            points,
        },
        marks,
    ))
}
