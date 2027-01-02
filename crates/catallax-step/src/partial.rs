//! Exact export-only topology over regular periodic charts. Spherical callers
//! certify that both chart poles are outside the requested trimmed domain.
//! An interior pole first moves onto its own export-only cap.

use crate::{canonical, chart, cut, frames, number, poles, trim, wire};
use catallax_numbers::{Decider, Rational, Real, Refusal};
use catallax_shapes::{Curve, SplineSupport, Surface};
use catallax_topology::{BodyId, Coedge, EdgeId, FaceId, Loop, Model, Sense, Shell};
use std::collections::{BTreeMap, BTreeSet};

pub(crate) struct Prepared {
    pub model: Model,
    pub bodies: Vec<BodyId>,
    pub plan: chart::Plan,
    face_map: BTreeMap<FaceId, FaceId>,
    /// Source face to the faces an export-only cut adds beside its mapped face.
    added: BTreeMap<FaceId, Vec<FaceId>>,
    edge_map: BTreeMap<EdgeId, Vec<EdgeId>>,
}

impl Prepared {
    /// Manufacturing information with each face named as this copy names it.
    pub(crate) fn pmi(&self, pmi: &crate::pmi::Pmi<FaceId>) -> crate::pmi::Pmi<FaceId> {
        let mapped = pmi.try_map(|_, face| {
            Ok::<_, std::convert::Infallible>(self.face_map.get(face).copied().unwrap_or(*face))
        });
        match mapped {
            Ok(pmi) => pmi,
            Err(never) => match never {},
        }
    }

    /// Face styles moved onto the faces of this copy.
    pub(crate) fn styles(
        &self,
        styles: &BTreeMap<FaceId, catallax_topology::FaceStyle>,
    ) -> BTreeMap<FaceId, catallax_topology::FaceStyle> {
        styles
            .iter()
            .flat_map(|(face, style)| {
                std::iter::once(self.face_map.get(face).copied().unwrap_or(*face))
                    .chain(self.added.get(face).into_iter().flatten().copied())
                    .map(|face| (face, style.clone()))
            })
            .collect()
    }

    /// Names faces as the model before an export-only step names them. The
    /// step replaced each key of `faces` with its value and put the `added`
    /// faces beside it.
    fn adopt(&mut self, faces: BTreeMap<FaceId, FaceId>, added: BTreeMap<FaceId, Vec<FaceId>>) {
        for (source, moved) in faces {
            let charted = self.face_map.get(&moved).copied().unwrap_or(moved);
            self.face_map.insert(source, charted);
            let mut beside = self.added.get(&moved).cloned().unwrap_or_default();
            for face in added.get(&source).into_iter().flatten() {
                beside.push(self.face_map.get(face).copied().unwrap_or(*face));
                beside.extend(self.added.get(face).into_iter().flatten().copied());
            }
            if !beside.is_empty() {
                self.added.insert(source, beside);
            }
        }
    }

    /// The source face of each face this copy replaced or added.
    pub(crate) fn written_sources(&self) -> BTreeMap<FaceId, FaceId> {
        let mut sources = self.source_faces();
        for (source, added) in &self.added {
            sources.extend(added.iter().map(|face| (*face, *source)));
        }
        sources
    }

    /// The source face of each face this copy replaced.
    pub(crate) fn source_faces(&self) -> BTreeMap<FaceId, FaceId> {
        self.face_map
            .iter()
            .map(|(source, copy)| (*copy, *source))
            .collect()
    }
}

/// Preserve the legacy encoder for scenes outside the regular-chart contract,
/// and for complete bands already handled without changing their STEP bytes.
/// With `reframe`, every trimmed spherical face is first moved onto its
/// sphere's perpendicular frame.
/// `retry_frame` is set only for a certified interior pole with no clear cap.
pub(crate) fn prepare(
    model: &Model,
    bodies: impl Iterator<Item = BodyId> + Clone,
    options: &crate::StepOptions,
    reframe: bool,
    retry_frame: &mut bool,
    dec: &mut Decider,
) -> Result<Option<Prepared>, Refusal> {
    let bodies: Vec<_> = bodies.collect();
    let first = prepare_framed(model, &bodies, options, reframe, retry_frame, dec);
    if matches!(first, Ok(Some(_))) || matches!(&first, Err(refusal) if allowance_bound(refusal)) {
        return first;
    }
    // A torus band across its outer equator has no chart until it is cut
    // there. Scenes that chart without the cut never look for one.
    let Some(split) =
        crate::equator::split(model, &bodies, options.seams == crate::Seams::Required, dec)?
    else {
        return first;
    };
    let Some(mut prepared) = prepare_framed(
        &split.model,
        &split.bodies,
        options,
        reframe,
        retry_frame,
        dec,
    )?
    else {
        return Ok(None);
    };
    prepared.plan.added_edges += split.rings;
    let lowers = split
        .lowers
        .into_iter()
        .map(|(source, lower)| (source, vec![lower]))
        .collect();
    prepared.adopt(split.faces, lowers);
    Ok(Some(prepared))
}

fn prepare_framed(
    model: &Model,
    bodies: &[BodyId],
    options: &crate::StepOptions,
    reframe: bool,
    retry_frame: &mut bool,
    dec: &mut Decider,
) -> Result<Option<Prepared>, Refusal> {
    if !reframe {
        // A band has a seam, and a wall it winds round must cut there.
        let Some(framed) = crate::observe("step.chart-frames", &"export", dec, |dec| {
            frames::band_walls(model, bodies, dec)
        })?
        else {
            return prepare_charts(
                model,
                bodies.iter().copied(),
                options,
                true,
                true,
                retry_frame,
                dec,
            );
        };
        let Some(mut prepared) = prepare_charts(
            &framed.model,
            framed.bodies.iter().copied(),
            options,
            true,
            true,
            retry_frame,
            dec,
        )?
        else {
            return Ok(None);
        };
        prepared.adopt(framed.faces, BTreeMap::new());
        return Ok(Some(prepared));
    }
    let reframed = frames::perpendicular(model, bodies);
    let Some(mut prepared) = prepare_charts(
        &reframed.model,
        reframed.bodies.iter().copied(),
        options,
        true,
        true,
        retry_frame,
        dec,
    )?
    else {
        return Ok(None);
    };
    prepared.adopt(reframed.faces, BTreeMap::new());
    Ok(Some(prepared))
}

fn prepare_charts(
    model: &Model,
    bodies: impl Iterator<Item = BodyId> + Clone,
    options: &crate::StepOptions,
    split_poles: bool,
    boundary_frames: bool,
    retry_frame: &mut bool,
    dec: &mut Decider,
) -> Result<Option<Prepared>, Refusal> {
    // Under the seam contract a sphere's pole marked by a vertex loop is
    // carried by a pole cap like any interior pole, so the loop is dropped.
    if options.seams == crate::Seams::Required {
        let listed: Vec<_> = bodies.clone().collect();
        if let Some(stripped) = poles::strip(model, &listed, dec)? {
            let Some(mut prepared) = prepare_charts(
                &stripped.model,
                stripped.bodies.iter().copied(),
                options,
                split_poles,
                boundary_frames,
                retry_frame,
                dec,
            )?
            else {
                return Ok(None);
            };
            prepared.adopt(stripped.faces, BTreeMap::new());
            return Ok(Some(prepared));
        }
    }
    if options.seams == crate::Seams::Required {
        let listed: Vec<_> = bodies.clone().collect();
        if let Some(canonical) = canonical::circles(model, &listed, dec)? {
            let Some(mut prepared) = prepare_charts(
                &canonical.model,
                canonical.bodies.iter().copied(),
                options,
                split_poles,
                boundary_frames,
                retry_frame,
                dec,
            )?
            else {
                return Ok(None);
            };
            prepared.adopt(canonical.faces, BTreeMap::new());
            return Ok(Some(prepared));
        }
    }
    let faces = || {
        bodies
            .clone()
            .flat_map(|body| model.body(body).lumps.iter())
            .flat_map(|lump| model.lump(*lump).shells.iter())
            .flat_map(|shell| model.shell(*shell).faces.iter().copied())
    };
    if !faces().any(|face| {
        let definition = model.face(face);
        !definition.loops.is_empty()
            && matches!(
                model.geom().surface(definition.surface),
                Surface::Cylinder(_)
                    | Surface::Cone(_)
                    | Surface::Sphere(_)
                    | Surface::Torus(_)
                    | Surface::TorusSheet(_)
                    | Surface::EllipticCylinder(_)
            )
    }) {
        return Ok(None);
    }
    // Classify structure before doing exact membership work. In particular,
    // this is not an arbitrary cone, elliptic-cylinder or torus-trim cutover.
    // Trimmed tori need explicit finite trims and a proven exterior v seam.
    let wide = options.seams == crate::Seams::Required;
    let mut apex_checked = BTreeSet::new();
    for face in faces() {
        let definition = model.face(face);
        match model.geom().surface(definition.surface) {
            Surface::Plane(_) if unchanged_planar_boundary(model, face, wide) => {}
            Surface::Sphere(_) | Surface::Torus(_) if definition.loops.is_empty() => {}
            Surface::Torus(_) | Surface::TorusSheet(_) if explicit_torus_boundary(model, face) => {}
            // A band gains at most a vertex on its rails, written as they are.
            Surface::BSpline(
                SplineSupport::RollingPipe(_)
                | SplineSupport::RollingSaddle(_)
                | SplineSupport::RollingMitre(_)
                | SplineSupport::RollingSphere(_)
                | SplineSupport::BezierExtrusion(_),
            ) => {}
            Surface::Cylinder(_) | Surface::Sphere(_)
                if definition
                    .loops
                    .iter()
                    .all(|id| matches!(model.loop_(*id), Loop::Coedges(_))) => {}
            // A cone charts like a cylinder away from its apex, where its
            // chart degenerates. Rings round the axis bound a band of the
            // nappe that cannot hold the apex; other faces keep their route.
            Surface::Cone(cone) if axial_rings(model, face, cone, dec)? => {}
            // Under the seam contract a trimmed cone face charts like a
            // cylinder's once the apex is proved outside it; the meridian's
            // crossings give that proof. Legacy files keep their route.
            Surface::Cone(_)
                if wide
                    && definition
                        .loops
                        .iter()
                        .all(|id| matches!(model.loop_(*id), Loop::Coedges(_))) =>
            {
                apex_checked.insert(face);
            }
            // An oblique extrusion's elliptic wall charts like a cylinder's.
            Surface::EllipticCylinder(_)
                if wide
                    && definition
                        .loops
                        .iter()
                        .all(|id| matches!(model.loop_(*id), Loop::Coedges(_))) => {}
            _ => return Ok(None),
        }
    }
    let framed = faces().any(|face| trim::fillet_face(model, face));
    let mut geometry = trim::Geometry::new(model, framed);
    let mut selected = BTreeSet::new();
    let mut poles = BTreeMap::new();
    let mut interior = Vec::new();
    // A pole on a trim fits neither chart nor cap in the stored frame.
    let mut boundary_poles = BTreeSet::new();
    for face in faces() {
        if selected.contains(&face) {
            continue;
        }
        let definition = model.face(face);
        match model.geom().surface(definition.surface) {
            Surface::Cylinder(_) | Surface::Cone(_) | Surface::EllipticCylinder(_) => {}
            Surface::Torus(_) | Surface::TorusSheet(_) if !definition.loops.is_empty() => {}
            Surface::Sphere(sphere) if !definition.loops.is_empty() => {
                let points = *poles.entry(definition.surface).or_insert_with(|| {
                    let radius = number::unit(&sphere.axis).scaled(&sphere.radius);
                    [
                        geometry.point(sphere.center.plus(&radius.scaled(&(-Real::one())))),
                        geometry.point(sphere.center.plus(&radius)),
                    ]
                });
                let mut inside = [false; 2];
                for (index, point) in points.into_iter().enumerate() {
                    match geometry.sphere_contains(model, face, point, dec)? {
                        Some(trim::Location::Outside) => {}
                        Some(trim::Location::Inside) if split_poles => inside[index] = true,
                        Some(trim::Location::Boundary) if boundary_frames => {
                            boundary_poles.insert(definition.surface);
                        }
                        _ => return Ok(None),
                    }
                }
                if boundary_poles.contains(&definition.surface) {
                    continue;
                }
                if inside.contains(&true) {
                    interior.push((face, inside));
                    continue;
                }
            }
            _ => continue,
        }
        selected.insert(face);
    }
    let bodies: Vec<_> = bodies.collect();
    if !boundary_poles.is_empty() {
        let Some(reframed) = frames::reframe(
            model,
            &bodies,
            &boundary_poles,
            split_poles,
            &mut geometry,
            dec,
        )?
        else {
            return Ok(None);
        };
        let Some(mut prepared) = prepare_charts(
            &reframed.model,
            reframed.bodies.iter().copied(),
            options,
            split_poles,
            false,
            retry_frame,
            dec,
        )?
        else {
            return Ok(None);
        };
        prepared.adopt(reframed.faces, BTreeMap::new());
        return Ok(Some(prepared));
    }
    if !interior.is_empty() {
        let Some(split) = poles::split(model, &bodies, &interior, &mut geometry, dec)? else {
            *retry_frame = true;
            return Ok(None);
        };
        let Some(mut prepared) = prepare_charts(
            &split.model,
            split.bodies.iter().copied(),
            options,
            false,
            false,
            retry_frame,
            dec,
        )?
        else {
            return Ok(None);
        };
        prepared.plan.added_edges += split.rings;
        prepared.adopt(split.faces, split.caps);
        return Ok(Some(prepared));
    }
    if selected.is_empty() {
        return Ok(None);
    }
    // What a reader resolves: its own floor, or the file's tolerance where
    // that is wider.
    let resolution = options.curve_tolerance.abs().max(number::reader_floor());
    let Some(mut prepared) = prepare_regular(
        model,
        &bodies,
        selected,
        &apex_checked,
        geometry,
        &resolution,
        dec,
    )?
    else {
        return Ok(None);
    };
    // A touching spherical domain needs simple chart cycles and coupled
    // pcurve fits. Other repeated corners still keep the legacy encoding.
    for (&face, chart) in &prepared.plan.faces {
        if !matches!(
            prepared
                .model
                .geom()
                .surface(prepared.model.face(face).surface),
            Surface::Sphere(_)
        ) {
            continue;
        }
        let mut corners = BTreeSet::new();
        for id in &prepared.model.face(face).loops {
            if chart.touching {
                corners.clear();
            }
            let Loop::Coedges(coedges) = prepared.model.loop_(*id) else {
                continue;
            };
            for id in coedges {
                let coedge = prepared.model.coedge(*id);
                let edge = prepared.model.edge(coedge.edge);
                // Sides follow the curve's natural direction, as in the walks.
                let sides = chart.sides[id];
                let (a, b) = if edge.sense == Sense::Same {
                    (edge.start, edge.end)
                } else {
                    (edge.end, edge.start)
                };
                let (vertex, side) = if coedge.sense == edge.sense {
                    (a, sides[0])
                } else {
                    (b, sides[1])
                };
                if let Some(vertex) = vertex
                    && !corners.insert((vertex, side))
                {
                    return Ok(None);
                }
            }
        }
    }
    // The raw translator cannot resolve separate vertices below its 1e-7
    // model-unit precision. Do not turn a rounded-away sliver into full
    // periodic coverage. Keep the legacy bytes rather than regularizing it.
    // Check every written edge: an uncharted sliver leaves the scene unresolved.
    let mut edges = BTreeSet::new();
    for &body in &prepared.bodies {
        for face in prepared.model.faces_of_body(body) {
            for id in &prepared.model.face(face).loops {
                if let Loop::Coedges(coedges) = prepared.model.loop_(*id) {
                    edges.extend(coedges.iter().map(|c| prepared.model.coedge(*c).edge));
                }
            }
        }
    }
    for edge in edges {
        let definition = prepared.model.edge(edge);
        let (Some(start), Some(end)) = (definition.start, definition.end) else {
            assert!(
                !prepared.plan.uses.contains_key(&edge),
                "chart edge without endpoints"
            );
            continue;
        };
        for vertex in [start, end] {
            if let std::collections::btree_map::Entry::Vacant(entry) =
                prepared.plan.written_vertices.entry(vertex)
            {
                let point = crate::observe("step.vertex-rounding", &vertex.index(), dec, |dec| {
                    number::vertex(&prepared.model, vertex, options, dec)
                })?;
                if point.error() > options.curve_tolerance.abs() {
                    return Ok(None);
                }
                entry.insert(point);
            }
        }
        if start == end {
            continue;
        }
        let a = &prepared.plan.written_vertices[&start];
        let b = &prepared.plan.written_vertices[&end];
        let distance_squared = a
            .xyz
            .iter()
            .zip(&b.xyz)
            .fold(Rational::zero(), |sum, (a, b)| {
                let delta = &a.value - &b.value;
                sum + (&delta * &delta)
            });
        let margin = resolution.clone() + a.error() + b.error();
        if distance_squared <= &margin * &margin {
            return Ok(None);
        }
    }
    Ok(Some(prepared))
}

/// A split edge can leave a loop passing one vertex twice, where a closed
/// trim touches the rest of its boundary. On a reversed planar face the raw
/// translator's wire check rejects such a loop unless it starts at that
/// vertex. Other faces keep their loop start, and with it their bytes.
fn start_at_repeated_vertex(model: &Model, wire: &mut [Coedge]) {
    let starts: Vec<_> = wire
        .iter()
        .map(|coedge| {
            let edge = model.edge(coedge.edge);
            let (a, b) = if edge.sense == Sense::Same {
                (edge.start, edge.end)
            } else {
                (edge.end, edge.start)
            };
            if coedge.sense == edge.sense { a } else { b }
        })
        .collect();
    let mut seen = BTreeSet::new();
    let Some(repeated) = starts
        .iter()
        .flatten()
        .find(|vertex| !seen.insert(**vertex))
    else {
        return;
    };
    let first = starts
        .iter()
        .position(|vertex| *vertex == Some(*repeated))
        .expect("a repeated vertex starts a coedge");
    wire.rotate_left(first);
}

// Uncharted caps may gain exact subdivisions, but must keep the same native
// space curves. An opaque intersection could otherwise receive the
// chart fitter's different 3D approximation without a proven chart for this face.
fn unchanged_planar_boundary(model: &Model, face: FaceId, wide: bool) -> bool {
    let definition = model.face(face);
    !definition.loops.is_empty()
        && definition.loops.iter().all(|id| {
            let Loop::Coedges(coedges) = model.loop_(*id) else {
                return false;
            };
            !coedges.is_empty()
                && coedges.iter().all(|id| {
                    match model.geom().curve(model.edge(model.coedge(*id).edge).curve) {
                        Curve::Line(_)
                        | Curve::Circle(_)
                        | Curve::Ellipse(_)
                        | Curve::BSpline(_) => true,
                        Curve::PatchSection(section) => {
                            matches!(section.surface(), catallax_shapes::SectionSurface::Plane(_))
                        }
                        Curve::Intersection(curve) => {
                            curve
                                .surfaces
                                .iter()
                                .any(|id| matches!(model.geom().surface(*id), Surface::Plane(_)))
                                && curve.surfaces.iter().all(|id| {
                                    (wide && matches!(model.geom().surface(*id), Surface::Cone(_)))
                                        || matches!(
                                            model.geom().surface(*id),
                                            Surface::Plane(_)
                                                | Surface::Cylinder(_)
                                                | Surface::Sphere(_)
                                        )
                                })
                        }
                        _ => false,
                    }
                })
        })
}

// Opaque torus intersections are quartic. Their membership queries are not
// part of this cutover and can exhaust an operation allowance that the legacy
// encoder never spends, so they keep the legacy bytes.
fn explicit_torus_boundary(model: &Model, face: FaceId) -> bool {
    let definition = model.face(face);
    !definition.loops.is_empty()
        && definition.loops.iter().all(|id| {
            let Loop::Coedges(coedges) = model.loop_(*id) else {
                return false;
            };
            !coedges.is_empty()
                && coedges.iter().all(|id| {
                    matches!(
                        model.geom().curve(model.edge(model.coedge(*id).edge).curve),
                        Curve::Circle(_) | Curve::BSpline(_)
                    )
                })
        })
}

fn touching_spherical_trims(model: &Model, face: FaceId) -> bool {
    if !matches!(
        model.geom().surface(model.face(face).surface),
        Surface::Sphere(_)
    ) {
        return false;
    }
    let mut starts = BTreeSet::new();
    for id in &model.face(face).loops {
        let Loop::Coedges(coedges) = model.loop_(*id) else {
            continue;
        };
        for id in coedges {
            let coedge = model.coedge(*id);
            let edge = model.edge(coedge.edge);
            let vertex = if coedge.sense == Sense::Same {
                edge.start
            } else {
                edge.end
            };
            if let Some(vertex) = vertex
                && !starts.insert(vertex)
            {
                return true;
            }
        }
    }
    false
}

pub(crate) fn prepare_regular(
    model: &Model,
    bodies: &[BodyId],
    faces: BTreeSet<FaceId>,
    apex_checked: &BTreeSet<FaceId>,
    mut geometry: trim::Geometry,
    resolution: &Rational,
    dec: &mut Decider,
) -> Result<Option<Prepared>, Refusal> {
    assert!(!faces.is_empty(), "empty periodic preparation");
    let mut cuts = cut::Cuts::default();
    let mut meridians = BTreeMap::new();
    let mut touching = BTreeSet::new();
    for face in faces {
        let coupled = touching_spherical_trims(model, face);
        if coupled {
            touching.insert(face);
        }
        let mut meridian = crate::observe("step.chart-meridian", &face.index(), dec, |dec| {
            chart::meridian(&mut geometry, model, face, coupled, resolution, dec)
        })?;
        if matches!(
            geometry.store.surface(model.face(face).surface),
            Surface::Torus(_) | Surface::TorusSheet(_)
        ) && !chart::torus_seam_outside(&mut geometry, model, face, &meridian, dec)?
        {
            return Ok(None);
        }
        if apex_checked.contains(&face)
            && !chart::apex_outside(&mut geometry, model, face, &meridian, dec)?
        {
            return Ok(None);
        }
        crate::observe("step.chart-cuts", &face.index(), dec, |dec| {
            cuts.add(&geometry, &mut meridian, dec)
        })?;
        meridians.insert(face, meridian);
    }
    cuts.rings(&mut geometry, model, meridians.keys().copied());
    let splits = crate::observe("step.chart-splitting", &"export", dec, |dec| {
        cuts.prepare(&mut geometry, model, dec)
    })?;
    let mut prepared = model.clone();
    *prepared.geom_mut() = geometry.store;
    let splits = splits.apply(&mut prepared);
    let mut added_edges = splits.added_edges;
    let mut face_map = BTreeMap::new();
    let mut charts = BTreeMap::new();
    for (face, meridian) in meridians {
        let mut chart = wire::cut_face(&mut prepared, face, meridian, &splits)?;
        if touching.contains(&face) {
            chart = chart.split_touching(&prepared)?;
        }
        added_edges += chart.seams.len();
        let (replacement, mut chart) = chart.store(&mut prepared, face);
        chart.touching = touching.contains(&face);
        face_map.insert(face, replacement);
        charts.insert(replacement, chart);
    }
    let mut seen = BTreeSet::new();
    for &body in bodies {
        for face in model.faces_of_body(body) {
            if !seen.insert(face) || face_map.contains_key(&face) {
                continue;
            }
            let source = model.face(face);
            let changed = source.loops.iter().any(|id| match model.loop_(*id) {
                Loop::Coedges(coedges) => coedges
                    .iter()
                    .any(|c| splits.replacements.contains_key(&model.coedge(*c).edge)),
                Loop::Vertex(_) => false,
            });
            if !changed {
                continue;
            }
            let mut face_definition = source.clone();
            let mut loops = Vec::with_capacity(source.loops.len());
            for id in &source.loops {
                loops.push(match model.loop_(*id) {
                    Loop::Coedges(coedges) => {
                        let mut expanded = splits.expand(&prepared, coedges);
                        if source.sense == Sense::Reversed
                            && matches!(model.geom().surface(source.surface), Surface::Plane(_))
                        {
                            start_at_repeated_vertex(&prepared, &mut expanded);
                        }
                        let coedges = expanded
                            .into_iter()
                            .map(|coedge| prepared.add_coedge(coedge))
                            .collect();
                        prepared.add_loop(Loop::Coedges(coedges))
                    }
                    Loop::Vertex(_) => *id,
                });
            }
            face_definition.loops = loops;
            face_map.insert(face, prepared.add_face(face_definition));
        }
    }
    let mut replacements = Vec::with_capacity(bodies.len());
    for &body in bodies {
        let mut body = model.body(body).clone();
        for id in &mut body.lumps {
            let mut lump = model.lump(*id).clone();
            for id in &mut lump.shells {
                let faces = model
                    .shell(*id)
                    .faces
                    .iter()
                    .map(|face| face_map.get(face).copied().unwrap_or(*face))
                    .collect();
                *id = prepared.add_shell(Shell { faces });
            }
            *id = prepared.add_lump(lump);
        }
        replacements.push(prepared.add_body(body));
    }
    let plan = chart::Plan::new(&prepared, charts, added_edges, splits.added_vertices);
    let edge_map = splits
        .replacements
        .into_iter()
        .map(|(edge, replacements)| (edge, replacements.into_iter().map(|c| c.edge).collect()))
        .collect();
    Ok(Some(Prepared {
        model: prepared,
        bodies: replacements,
        plan,
        face_map,
        added: BTreeMap::new(),
        edge_map,
    }))
}

impl Prepared {
    pub fn errors(
        &self,
        faces: BTreeMap<FaceId, Rational>,
        edges: BTreeMap<EdgeId, Rational>,
    ) -> (BTreeMap<FaceId, Rational>, BTreeMap<EdgeId, Rational>) {
        let faces = faces
            .into_iter()
            .map(|(face, error)| (self.face_map.get(&face).copied().unwrap_or(face), error))
            .collect();
        let mut remapped = BTreeMap::new();
        for (edge, error) in edges {
            if let Some(replacements) = self.edge_map.get(&edge) {
                for &replacement in replacements {
                    remapped.insert(replacement, error.clone());
                }
            } else {
                remapped.insert(edge, error);
            }
        }
        (faces, remapped)
    }
}

// Whether a cone face is trimmed by a cone band's wall rail, which only a
// chart can carry, and every loop is one closed edge that winds once round the
// cone's axis: a circle about it, a plane's closed section of the nappe, or
// that rail. Such a face is a band between rings, so its chart misses the
// apex. Other cone faces keep their legacy topology and bytes.
fn axial_rings(
    model: &Model,
    face: FaceId,
    cone: &catallax_shapes::Cone,
    dec: &mut Decider,
) -> Result<bool, Refusal> {
    let definition = model.face(face);
    if definition.loops.is_empty() {
        return Ok(false);
    }
    let mut railed = false;
    for id in &definition.loops {
        let Loop::Coedges(coedges) = model.loop_(*id) else {
            return Ok(false);
        };
        let [coedge] = coedges.as_slice() else {
            return Ok(false);
        };
        let edge = model.edge(model.coedge(*coedge).edge);
        if edge.start.is_some() || edge.end.is_some() {
            return Ok(false);
        }
        let rings = match model.geom().curve(edge.curve) {
            catallax_shapes::Curve::Circle(circle) => {
                proven_zero(&circle.normal.cross(&cone.axis).norm_squared(), dec)?
                    && proven_zero(
                        &circle.center.minus(&cone.apex).cross(&cone.axis).norm_squared(),
                        dec,
                    )?
            }
            catallax_shapes::Curve::Ellipse(_) => true,
            catallax_shapes::Curve::BSpline(rail) => model
                .coedges_of_edge(model.coedge(*coedge).edge)
                .into_iter()
                .filter_map(|use_| model.owner_of_coedge(use_))
                .any(|(_, owner)| match model.geom().surface(model.face(owner).surface) {
                    Surface::BSpline(SplineSupport::RollingPipe(pipe)) => {
                        pipe.is_conical()
                            && matches!(pipe.wall_curve(dec), Ok(catallax_shapes::Curve::BSpline(row)) if row.same_definition(rail))
                    }
                    _ => false,
                }),
            _ => false,
        };
        if !rings {
            return Ok(false);
        }
        railed |= matches!(
            model.geom().curve(edge.curve),
            catallax_shapes::Curve::BSpline(_)
        );
    }
    Ok(railed)
}

// Whether `value` is proven zero. An undecided sign refuses: reading it as
// "not zero" would keep the legacy topology, so the bytes would depend on the
// allowance.
fn proven_zero(value: &catallax_numbers::Real, dec: &mut Decider) -> Result<bool, Refusal> {
    match dec.sign(value) {
        catallax_numbers::Outcome::ProvenCoincident(_) => Ok(true),
        catallax_numbers::Outcome::Proven(_) => Ok(false),
        catallax_numbers::Outcome::NotExact(decision) => Err(Refusal::from(decision)),
        catallax_numbers::Outcome::Refused(refusal) => Err(refusal),
    }
}

/// Whether a refusal may depend on the work or precision allowance. Such a
/// refusal must reach the caller: answering it by another route would make
/// the written layout depend on the allowance.
pub(crate) fn allowance_bound(refusal: &Refusal) -> bool {
    refusal.undecided().is_some()
        || matches!(
            refusal.code,
            "numbers.operation-budget"
                | "numbers.deadline"
                | "numbers.budget-exhausted"
                | "numbers.precision-limit"
                | "step.budget-exhausted"
        )
}
