//! Distance feature construction from immutable input boundaries.

use catallax_import::tolerant::edit::too_thick;
use catallax_numbers::{Decider, Real, Refusal, Sign};
use catallax_recipe::{FaceRef, Origin, StepId, ThickenSide};
use catallax_shapes::Surface;
use catallax_topology::{Body, BodyId, BodyKind, Face, Loop, Lump, Model, Sense, Shell};

use crate::{
    graded_wall::{WallGrade, opens_all, unsupported_source},
    polyhedron::{ConvexCell, PlaneFace},
    profile::sign,
    radial::RadialBand,
};

#[path = "analytic_shell.rs"]
pub(crate) mod analytic_shell;

#[path = "bored_shell.rs"]
mod bored;
#[path = "planar_shell.rs"]
mod planar;
#[path = "revolution_shell.rs"]
pub(crate) mod revolution;
#[path = "spline_cap_shell.rs"]
mod spline_caps;
#[path = "spline_prism_shell.rs"]
pub(crate) mod spline_prism;

fn bad(detail: &str) -> Refusal {
    Refusal::new("distance.unsupported-envelope", detail)
}
fn nothing_left(largest: Option<Real>) -> Refusal {
    too_thick(
        "nothing is left inside",
        largest.map(|value| value.to_f64()),
    )
}
fn radial_limit(surface: &Surface) -> Option<Real> {
    match surface {
        Surface::Sphere(sphere) => Some(sphere.radius.clone()),
        Surface::Torus(torus) => Some(torus.minor.clone()),
        _ => None,
    }
}
fn positive(thickness: &Real, dec: &mut Decider) -> Result<(), Refusal> {
    if sign(thickness, dec)? != Sign::Positive {
        return Err(Refusal::new(
            "distance.non-positive-thickness",
            "thickness must be positive",
        ));
    }
    Ok(())
}
fn radial(model: &Model, body: BodyId) -> Option<(Surface, Vec<Origin>)> {
    let faces = model.faces_of_body(body);
    let [face] = faces.as_slice() else {
        return None;
    };
    let f = model.face(*face);
    let surface = model.geom().surface(f.surface);
    if f.sense != Sense::Same
        || !f.loops.is_empty()
        || !matches!(surface, Surface::Sphere(_) | Surface::Torus(_))
    {
        return None;
    }
    Some((surface.clone(), model.face_origins(*face).to_vec()))
}
fn closed(model: &mut Model, band: RadialBand) -> BodyId {
    let mut shells = Vec::new();
    for ((surface, origins), sense) in std::iter::once((band.outer, Sense::Same))
        .chain(band.inner.map(|inner| (inner, Sense::Reversed)))
    {
        let surface = model.geom_mut().add_surface(surface);
        let face = model.add_named_face(
            Face {
                surface,
                sense,
                loops: Vec::new(),
                tolerance: None,
            },
            origins,
        );
        shells.push(model.add_shell(Shell { faces: vec![face] }));
    }
    let lump = model.add_lump(Lump { shells });
    model.add_body(Body {
        kind: BodyKind::Solid,
        lumps: vec![lump],
        wires: Vec::new(),
        marks: Default::default(),
    })
}
fn cylindrical(
    model: &Model,
    body: BodyId,
    dec: &mut Decider,
) -> Result<Option<crate::cylinder_skin::CylinderSkin>, Refusal> {
    let mut surfaces = Vec::new();
    for face in model.faces_of_body(body) {
        let f = model.face(face);
        let Some(surface) = analytic_shell::outward(model, face) else {
            return Ok(None);
        };
        for lp in &f.loops {
            let Loop::Coedges(cs) = model.loop_(*lp) else {
                return Ok(None);
            };
            let [coedge] = cs.as_slice() else {
                return Ok(None);
            };
            let edge = model.edge(model.coedge(*coedge).edge);
            if edge.start.is_some()
                || edge.end.is_some()
                || !matches!(
                    model.geom().curve(edge.curve),
                    catallax_shapes::Curve::Circle(_)
                )
            {
                return Ok(None);
            }
        }
        surfaces.push((surface, model.face_origins(face).to_vec()));
    }
    crate::cylinder_skin::CylinderSkin::new(&surfaces, dec)
}

fn cylinder(model: &mut Model, skin: &crate::cylinder_skin::CylinderSkin) -> BodyId {
    use catallax_shapes::{Circle, Curve};
    use catallax_topology::Edge;
    let rings = skin.ends.each_ref().map(|center| {
        let curve = model.geom_mut().add_curve(Curve::Circle(Circle {
            center: center.clone(),
            normal: skin.cylinder.axis.clone(),
            radius_sq: skin.cylinder.radius_sq.clone(),
            ref_dir: skin.cylinder.ref_dir.clone(),
        }));
        model.add_edge(Edge {
            curve,
            sense: Sense::Same,
            start: None,
            end: None,
            tolerance: None,
        })
    });
    let surfaces = skin.surfaces();
    let faces = vec![
        crate::extrude::face(
            model,
            surfaces[0].clone(),
            Sense::Same,
            vec![vec![(rings[0], Sense::Reversed)]],
            None,
            skin.origins[0].clone(),
        ),
        crate::extrude::face(
            model,
            surfaces[1].clone(),
            Sense::Same,
            vec![vec![(rings[1], Sense::Same)]],
            None,
            skin.origins[1].clone(),
        ),
        crate::extrude::face(
            model,
            surfaces[2].clone(),
            Sense::Same,
            vec![
                vec![(rings[0], Sense::Same)],
                vec![(rings[1], Sense::Reversed)],
            ],
            None,
            skin.origins[2].clone(),
        ),
    ];
    let shell = model.add_shell(Shell { faces });
    let lump = model.add_lump(Lump {
        shells: vec![shell],
    });
    model.add_body(Body {
        kind: BodyKind::Solid,
        lumps: vec![lump],
        wires: Vec::new(),
        marks: Default::default(),
    })
}
/// A cylinder between two planar caps at any angle to its axis. Each face
/// must be complete: one closed vertex-free edge per loop.
fn capped_cylinder(
    model: &Model,
    body: BodyId,
    dec: &mut Decider,
) -> Result<Option<crate::cylinder_skin::CappedCylinder>, Refusal> {
    let faces = model.faces_of_body(body);
    // Decide nothing for other bodies, so their charged work stays the same.
    if faces.len() != 3
        || !faces.iter().any(|face| {
            matches!(
                model.geom().surface(model.face(*face).surface),
                Surface::Cylinder(_)
            )
        })
    {
        return Ok(None);
    }
    let mut surfaces = Vec::new();
    for face in faces {
        let f = model.face(face);
        let Some(surface) = analytic_shell::outward(model, face) else {
            return Ok(None);
        };
        for lp in &f.loops {
            let Loop::Coedges(cs) = model.loop_(*lp) else {
                return Ok(None);
            };
            let [coedge] = cs.as_slice() else {
                return Ok(None);
            };
            let edge = model.edge(model.coedge(*coedge).edge);
            if edge.start.is_some()
                || edge.end.is_some()
                || !matches!(
                    model.geom().curve(edge.curve),
                    catallax_shapes::Curve::Circle(_) | catallax_shapes::Curve::Ellipse(_)
                )
            {
                return Ok(None);
            }
        }
        surfaces.push((surface, model.face_origins(face).to_vec()));
    }
    crate::cylinder_skin::CappedCylinder::new(&surfaces, dec)
}

fn capped_cylinder_body(
    model: &mut Model,
    skin: &crate::cylinder_skin::CappedCylinder,
    dec: &mut Decider,
) -> Result<BodyId, Refusal> {
    use catallax_topology::Edge;
    let mut rings = Vec::with_capacity(2);
    for cap in 0..2 {
        let curve = skin.section(cap, dec)?;
        let curve = model.geom_mut().add_curve(curve);
        rings.push(model.add_edge(Edge {
            curve,
            sense: Sense::Same,
            start: None,
            end: None,
            tolerance: None,
        }));
    }
    let surfaces = skin.surfaces();
    let faces = vec![
        crate::extrude::face(
            model,
            surfaces[0].clone(),
            Sense::Same,
            vec![vec![(rings[0], Sense::Reversed)]],
            None,
            skin.origins[0].clone(),
        ),
        crate::extrude::face(
            model,
            surfaces[1].clone(),
            Sense::Same,
            vec![vec![(rings[1], Sense::Same)]],
            None,
            skin.origins[1].clone(),
        ),
        crate::extrude::face(
            model,
            surfaces[2].clone(),
            Sense::Same,
            vec![
                vec![(rings[0], Sense::Same)],
                vec![(rings[1], Sense::Reversed)],
            ],
            None,
            skin.origins[2].clone(),
        ),
    ];
    let shell = model.add_shell(Shell { faces });
    let lump = model.add_lump(Lump {
        shells: vec![shell],
    });
    Ok(model.add_body(Body {
        kind: BodyKind::Solid,
        lumps: vec![lump],
        wires: Vec::new(),
        marks: Default::default(),
    }))
}

fn convex(model: &Model, body: BodyId, dec: &mut Decider) -> Result<ConvexCell, Refusal> {
    let mut planes = Vec::new();
    let mut points = Vec::new();
    for face in model.faces_of_body(body) {
        let f = model.face(face);
        let Surface::Plane(plane) = model.geom().surface(f.surface) else {
            return Err(bad(
                "curved trimmed skins require their offset and edge-envelope arrangement",
            ));
        };
        let mut plane = plane.clone();
        if f.sense == Sense::Reversed {
            plane.normal = plane.normal.scaled(&Real::from_i64(-1));
        }
        planes.push(PlaneFace {
            plane,
            origins: model.face_origins(face).to_vec(),
        });
        for lp in &f.loops {
            let Loop::Coedges(coedges) = model.loop_(*lp) else {
                return Err(bad("a convex planar face needs a polygonal boundary"));
            };
            for coedge in coedges {
                catallax_numbers::tick();
                let edge = model.edge(model.coedge(*coedge).edge);
                if !matches!(
                    model.geom().curve(edge.curve),
                    catallax_shapes::Curve::Line(_)
                ) {
                    return Err(bad("a convex planar skin requires straight polygon edges"));
                }
                let Some(vertex) = edge.start else {
                    return Err(bad("a polygon edge requires finite endpoints"));
                };
                points.push(model.geom().position(model.vertex(vertex).point));
            }
        }
    }
    let cell = ConvexCell::new(planes, dec)?;
    if cell.is_empty() || !cell.contains_vertices(&points, dec)? {
        return Err(bad(
            "nonconvex planar skins need the complete trimmed-face envelope arrangement",
        ));
    }
    Ok(cell)
}
fn closed_selection(origins: &[Origin], refs: &[FaceRef]) -> Result<bool, Refusal> {
    for reference in refs {
        if !reference.touching.is_empty() || !reference.matches_origins(origins) {
            return Err(Refusal::new(
                "reference.lost-face",
                format!("no closed input face resolves {reference:?}"),
            ));
        }
    }
    Ok(!refs.is_empty())
}

pub(crate) fn offset(
    model: &mut Model,
    body: BodyId,
    distance: &Real,
    step: &StepId,
    dec: &mut Decider,
) -> Result<BodyId, Refusal> {
    let direction = sign(distance, dec)?;
    // A zero distance and an empty body are identities defined by section 4.8;
    // callers rely on the unchanged empty result.
    if direction == Sign::Zero || model.body(body).kind == BodyKind::Empty {
        catallax_numbers::record_operation_path("distance.offset.identity");
        return Ok(body);
    }
    if model.faces_of_body(body).iter().any(|face| {
        matches!(
            model.geom().surface(model.face(*face).surface),
            Surface::BSpline(_)
        )
    }) {
        return Err(Refusal::new(
            "distance.spline-offset-unsupported",
            "nonzero spline-face offsets require M10's certified offset and trim arrangement",
        ));
    }
    if let Some((surface, origins)) = radial(model, body) {
        catallax_numbers::record_operation_path(match &surface {
            Surface::Sphere(_) => "distance.offset.sphere-radius",
            Surface::Torus(_) => "distance.offset.torus-minor-radius",
            _ => unreachable!(),
        });
        return match surface.parallel_support(distance, dec)? {
            Some(surface) => Ok(closed(
                model,
                RadialBand {
                    outer: (surface, origins),
                    inner: None,
                },
            )),
            None => Err(nothing_left(radial_limit(&surface))),
        };
    }
    if direction == Sign::Positive
        && let Some(skin) = crate::circular_build::skin(model, body, dec)?
    {
        catallax_numbers::record_operation_path("distance.offset.circular-rounded-rims");
        return crate::circular_build::outward(model, &skin, distance, step, dec);
    }
    if let Some(skin) = cylindrical(model, body, dec)? {
        catallax_numbers::record_operation_path("distance.offset.cylinder-exact");
        return match skin.eroded(&(-distance), dec)? {
            Some(eroded) => Ok(cylinder(model, &eroded)),
            None => Err(nothing_left(skin.largest_wall(&[false; 3], dec)?)),
        };
    }
    if let Some(skin) = crate::cone_build::skin(model, body, dec)? {
        catallax_numbers::record_operation_path("distance.offset.cone-exact");
        if direction == Sign::Positive {
            return crate::cone_rounded::build(model, &skin, distance, step, dec);
        }
        return match skin.eroded(&(-distance), dec)? {
            Some(eroded) => Ok(crate::cone_build::build(model, &eroded)),
            None => {
                let open = vec![false; skin.faces.len()];
                Err(nothing_left(skin.largest_wall(&open, dec)?))
            }
        };
    }
    if direction == Sign::Negative
        && let Some(skin) = capped_cylinder(model, body, dec)?
    {
        catallax_numbers::record_operation_path("distance.offset.capped-cylinder");
        return match skin.eroded(&(-distance), dec)? {
            Some(eroded) => capped_cylinder_body(model, &eroded, dec),
            None => Err(nothing_left(None)),
        };
    }
    catallax_numbers::record_operation_path("distance.offset.planar-exact");
    let cell = match convex(model, body, dec) {
        Ok(cell) => cell,
        Err(error)
            if direction == Sign::Negative
                && error.code == "distance.unsupported-envelope"
                && model.faces_of_body(body).iter().all(|face| {
                    matches!(
                        model.geom().surface(model.face(*face).surface),
                        Surface::Plane(_)
                    )
                }) =>
        {
            return planar::build(
                model,
                body,
                &[],
                &(-distance),
                step,
                planar::Region::Erosion,
                dec,
            );
        }
        Err(error) => return Err(error),
    };
    if direction == Sign::Positive {
        let marks = model.body(body).marks.clone();
        return crate::rounded_polyhedron::build(model, &cell, distance, step, marks, dec);
    }
    let eroded = cell.eroded(&(-distance), dec)?;
    if eroded.is_empty() {
        let open = vec![false; cell.faces.len()];
        return Err(nothing_left(cell.largest_wall(&open, dec)?));
    }
    Ok(eroded.build(model))
}

pub(crate) fn shell(
    model: &mut Model,
    body: BodyId,
    open: &[FaceRef],
    thickness: &Real,
    step: &StepId,
    dec: &mut Decider,
) -> Result<BodyId, Refusal> {
    positive(thickness, dec)?;
    if model.body(body).kind == BodyKind::Empty {
        // Shelling nothing leaves nothing; callers of an empty cut rely on it.
        if open.is_empty() {
            return Ok(body);
        }
        return Err(Refusal::new(
            "reference.lost-face",
            "an empty body has no open face",
        ));
    }
    // With no kept face the defining distance is infinite, for any input geometry.
    if !open.is_empty()
        && open
            .iter()
            .all(|r| r.face.is_none() && r.touching.is_empty() && r.near.is_none())
    {
        // Opening every face removes the body; the empty result is the
        // definition, and callers rely on it.
        return Ok(catallax_topology::empty(model));
    }
    if let Some((surface, origins)) = radial(model, body) {
        catallax_numbers::record_operation_path(match &surface {
            Surface::Sphere(_) => "distance.shell.sphere-radius",
            Surface::Torus(_) => "distance.shell.torus-minor-radius",
            _ => unreachable!(),
        });
        if closed_selection(&origins, open)? {
            // Every face is open: the body is removed, as callers rely on.
            return Ok(catallax_topology::empty(model));
        }
        let band = RadialBand::shell(&surface, &origins, thickness, step, dec)?;
        if band.inner.is_none() {
            return Err(nothing_left(radial_limit(&surface)));
        }
        return Ok(closed(model, band));
    }
    if let Some(result) = spline_caps::shell(model, body, open, thickness, step, dec)? {
        catallax_numbers::record_operation_path("distance.shell.planar-spline-caps");
        return Ok(result);
    }
    if let Some(result) = bored::shell(model, body, open, thickness, step, dec)? {
        catallax_numbers::record_operation_path("distance.shell.bored-exact");
        return Ok(result);
    }
    if let Some(skin) = cylindrical(model, body, dec)? {
        catallax_numbers::record_operation_path("distance.shell.cylinder-exact");
        let direct = model.faces_of_body(body).iter().any(|face| {
            let f = model.face(*face);
            f.sense == Sense::Reversed
                && matches!(model.geom().surface(f.surface), Surface::Plane(_))
        });
        let selected = skin.select(open)?;
        if selected.iter().all(|v| *v) {
            // Every face is open: the body is removed, as callers rely on.
            return Ok(catallax_topology::empty(model));
        }
        let Some(cavity) = skin.cavity(&selected, thickness, Some(step), dec)? else {
            return Err(nothing_left(skin.largest_wall(&selected, dec)?));
        };
        let openings = skin
            .surfaces()
            .into_iter()
            .zip(&selected)
            .filter_map(|(surface, open)| open.then_some(surface))
            .collect::<Vec<_>>();
        let cavity = cylinder(model, &cavity);
        if direct {
            catallax_numbers::record_operation_path("distance.shell.cylinder-sewn");
            return analytic_shell::sew(model, body, cavity, &openings, dec);
        }
        return Ok(catallax_boolean::boolean(
            model,
            body,
            cavity,
            catallax_boolean::BoolOp::Subtract,
            dec,
        )
        .map_err(|e| e.refusal)?
        .body);
    }
    // Perpendicular caps took the branch above; the circular skins below
    // refuse oblique caps.
    if let Some(skin) = capped_cylinder(model, body, dec)? {
        catallax_numbers::record_operation_path("distance.shell.capped-cylinder");
        let selected = skin.select(open)?;
        if selected.iter().all(|v| *v) {
            // Every face is open: the body is removed, as callers rely on.
            return Ok(catallax_topology::empty(model));
        }
        let Some(cavity) = skin.cavity(&selected, thickness, Some(step), dec)? else {
            return Err(nothing_left(None));
        };
        let cavity = capped_cylinder_body(model, &cavity, dec)?;
        if selected[2] {
            return Ok(catallax_boolean::boolean(
                model,
                body,
                cavity,
                catallax_boolean::BoolOp::Subtract,
                dec,
            )
            .map_err(|e| e.refusal)?
            .body);
        }
        // The cavity is nested inside the solid and meets it only on the
        // open caps, which it shares; the walls sew without a Boolean.
        let openings: Vec<_> = skin
            .surfaces()
            .into_iter()
            .zip(&selected)
            .filter_map(|(surface, open)| open.then_some(surface))
            .collect();
        return analytic_shell::sew(model, body, cavity, &openings, dec);
    }
    if let Some(skin) = crate::cone_build::skin(model, body, dec)? {
        catallax_numbers::record_operation_path("distance.shell.cone-exact");
        let direct = model.faces_of_body(body).iter().any(|face| {
            let f = model.face(*face);
            f.sense == Sense::Reversed
                && matches!(model.geom().surface(f.surface), Surface::Plane(_))
        });
        let selected = skin.select(open)?;
        if selected.iter().all(|v| *v) {
            // Every face is open: the body is removed, as callers rely on.
            return Ok(catallax_topology::empty(model));
        }
        let cavity = match skin.cavity(&selected, thickness, step, dec) {
            Ok(Some(cavity)) => cavity,
            Ok(None) => return Err(nothing_left(skin.largest_wall(&selected, dec)?)),
            Err(e) => return Err(e),
        };
        let openings = skin
            .faces
            .iter()
            .zip(&selected)
            .filter_map(|(face, open)| open.then_some(face.surface.clone()))
            .collect::<Vec<_>>();
        let cavity = crate::cone_build::build(model, &cavity);
        if direct {
            catallax_numbers::record_operation_path("distance.shell.cone-sewn");
            return analytic_shell::sew(model, body, cavity, &openings, dec);
        }
        return Ok(catallax_boolean::boolean(
            model,
            body,
            cavity,
            catallax_boolean::BoolOp::Subtract,
            dec,
        )
        .map_err(|e| e.refusal)?
        .body);
    }
    if let Some(skin) = crate::circular_build::skin(model, body, dec)? {
        catallax_numbers::record_operation_path("distance.shell.circular-exact");
        let direct = model.faces_of_body(body).iter().any(|face| {
            let f = model.face(*face);
            f.sense == Sense::Reversed
                && matches!(model.geom().surface(f.surface), Surface::Plane(_))
        });
        let selected = skin.select(open)?;
        if selected.iter().all(|v| *v) {
            // Every face is open: the body is removed, as callers rely on.
            return Ok(catallax_topology::empty(model));
        }
        let Some(cavity) = skin.cavity(&selected, thickness, step, dec)? else {
            return Err(nothing_left(None));
        };
        let openings = skin
            .faces
            .iter()
            .zip(&selected)
            .filter_map(|(face, open)| open.then_some(face.surface.clone()))
            .collect::<Vec<_>>();
        let cavity = crate::cone_build::sections(model, &cavity.faces, &cavity.boundaries, None);
        if direct {
            catallax_numbers::record_operation_path("distance.shell.circular-sewn");
            return analytic_shell::sew(model, body, cavity, &openings, dec);
        }
        return Ok(catallax_boolean::boolean(
            model,
            body,
            cavity,
            catallax_boolean::BoolOp::Subtract,
            dec,
        )
        .map_err(|e| e.refusal)?
        .body);
    }
    catallax_numbers::record_operation_path("distance.shell.planar-exact");
    let cell = match convex(model, body, dec) {
        Ok(cell) => cell,
        Err(error) if error.code == "distance.unsupported-envelope" => {
            return planar::build(
                model,
                body,
                open,
                thickness,
                step,
                planar::Region::Shell,
                dec,
            );
        }
        Err(error) => return Err(error),
    };
    let selected = cell.select(open, dec)?;
    if selected.iter().all(|v| *v) {
        // Every face is open: the body is removed, as callers rely on.
        return Ok(catallax_topology::empty(model));
    }
    let cavity = match cell.cavity(&selected, thickness, step, dec) {
        Ok(cavity) => cavity,
        Err(e) if e.code == "distance.planar-domain" => {
            let mut walls = catallax_topology::empty(model);
            for (i, opened) in selected.iter().enumerate() {
                if *opened || cell.polygons[i].is_empty() {
                    continue;
                }
                let tube = crate::rounded_polyhedron::plate(model, &cell, i, thickness, step, dec)?;
                walls = catallax_boolean::boolean(
                    model,
                    walls,
                    tube,
                    catallax_boolean::BoolOp::Unite,
                    dec,
                )
                .map_err(|e| e.refusal)?
                .body;
            }
            return Ok(catallax_boolean::boolean(
                model,
                body,
                walls,
                catallax_boolean::BoolOp::Intersect,
                dec,
            )
            .map_err(|e| e.refusal)?
            .body);
        }
        Err(e) => return Err(e),
    };
    if cavity.is_empty() {
        return Err(nothing_left(cell.largest_wall(&selected, dec)?));
    }
    let cavity = cavity.build(model);
    Ok(
        catallax_boolean::boolean(model, body, cavity, catallax_boolean::BoolOp::Subtract, dec)
            .map_err(|e| e.refusal)?
            .body,
    )
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn thicken(
    model: &mut Model,
    body: BodyId,
    refs: &[FaceRef],
    thickness: &Real,
    side: ThickenSide,
    step: &StepId,
    sharp_joins: bool,
    dec: &mut Decider,
) -> Result<BodyId, Refusal> {
    positive(thickness, dec)?;
    if refs.is_empty() || model.body(body).kind == BodyKind::Empty {
        return Err(Refusal::new(
            "reference.lost-face",
            "thicken needs a surviving selected face",
        ));
    }
    if let Some((surface, origins)) = radial(model, body) {
        catallax_numbers::record_operation_path(match &surface {
            Surface::Sphere(_) => "distance.thicken.sphere-radius",
            Surface::Torus(_) => "distance.thicken.torus-minor-radius",
            _ => unreachable!(),
        });
        if !closed_selection(&origins, refs)? {
            return Err(Refusal::new(
                "reference.lost-face",
                "thicken needs a selected face",
            ));
        }
        return Ok(closed(
            model,
            RadialBand::thicken(&surface, &origins, thickness, side, step, dec)?,
        ));
    }
    if let Some(skin) = cylindrical(model, body, dec)? {
        catallax_numbers::record_operation_path("distance.thicken.cylinder-exact");
        let selected = skin.select(refs)?;
        let indices: Vec<_> = selected
            .iter()
            .enumerate()
            .filter_map(|(i, v)| v.then_some(i))
            .collect();
        let [index] = indices.as_slice() else {
            if !sharp_joins {
                return Err(bad(
                    "selected cylinder joins require their projection normal sectors",
                ));
            }
            return crate::sharp_thicken::RotationalThicken::cylindrical(
                &skin, &selected, thickness, side, step, dec,
            )?
            .build(model, side, dec);
        };
        let band = skin.thicken(*index, thickness, side, step, dec)?;
        let outer = cylinder(model, &band.outer);
        return if let Some(inner) = band.inner {
            let inner = cylinder(model, &inner);
            Ok(catallax_boolean::boolean(
                model,
                outer,
                inner,
                catallax_boolean::BoolOp::Subtract,
                dec,
            )
            .map_err(|e| e.refusal)?
            .body)
        } else {
            Ok(outer)
        };
    }
    if let Some(skin) = crate::cone_build::skin(model, body, dec)? {
        catallax_numbers::record_operation_path("distance.thicken.cone-exact");
        let selected = skin.select(refs)?;
        let indices: Vec<_> = selected
            .iter()
            .enumerate()
            .filter_map(|(i, v)| v.then_some(i))
            .collect();
        let [index] = indices.as_slice() else {
            if !sharp_joins {
                return Err(bad(
                    "sharp selected conical joins require their projection normal sectors",
                ));
            }
            return crate::sharp_thicken::RotationalThicken::conical(
                &skin, &selected, thickness, side, step, dec,
            )?
            .build(model, side, dec);
        };
        let sweep = skin.face_sweep(*index, thickness, side, step, dec)?;
        return crate::cone_build::sweep(model, &sweep, dec);
    }
    if let Some(skin) = crate::circular_build::skin(model, body, dec)? {
        catallax_numbers::record_operation_path("distance.thicken.circular-exact");
        let selected = skin.select(refs)?;
        let indices: Vec<_> = selected
            .iter()
            .enumerate()
            .filter_map(|(i, v)| v.then_some(i))
            .collect();
        let [index] = indices.as_slice() else {
            return Err(bad(
                "sharp selected circular joins require their projection normal sectors",
            ));
        };
        let sweep = skin.face_sweep(*index, thickness, side, step, dec)?;
        return crate::cone_build::sweep(model, &sweep, dec);
    }
    catallax_numbers::record_operation_path("distance.thicken.planar-exact");
    let cell = match convex(model, body, dec) {
        Ok(cell) => cell,
        Err(e) => {
            return crate::planar_face::thicken(model, body, refs, thickness, side, step, e, dec);
        }
    };
    let selected = cell.select(refs, dec)?;
    let indices: Vec<_> = selected
        .iter()
        .enumerate()
        .filter_map(|(i, v)| v.then_some(i))
        .collect();
    let [index] = indices.as_slice() else {
        if !sharp_joins {
            return Err(bad(
                "sharp selected joins require their projection normal sectors",
            ));
        }
        return crate::sharp_planar::PlanarThicken::new(cell, selected)?
            .build(model, thickness, side, step, dec);
    };
    Ok(cell
        .face_sweep(*index, thickness, side, step, dec)?
        .build(model))
}

fn graded_source(model: &Model, body: BodyId, dec: &mut Decider) -> Result<ConvexCell, Refusal> {
    let bad = || unsupported_source("graded walls need one exact convex planar solid");
    let input = model.body(body);
    let [lump] = input.lumps.as_slice() else {
        return Err(bad());
    };
    if input.kind != BodyKind::Solid || model.lump(*lump).shells.len() != 1 {
        return Err(bad());
    }
    let faces = model.faces_of_body(body);
    let cell = convex(model, body, dec).map_err(|e| {
        if e.code == "distance.unsupported-envelope" {
            bad()
        } else {
            e
        }
    })?;
    if cell.faces.len() != faces.len() {
        return Err(bad());
    }
    // A halfspace arrangement certifies the source only when its full polygons
    // agree with the physical trims. In particular, holes and split coplanar
    // faces cannot silently become an untrimmed convex hull.
    for (face, polygon) in faces.into_iter().zip(&cell.polygons) {
        let face = model.face(face);
        let [lp] = face.loops.as_slice() else {
            return Err(bad());
        };
        let Loop::Coedges(coedges) = model.loop_(*lp) else {
            return Err(bad());
        };
        if face.tolerance.is_some() || polygon.len() != coedges.len() || polygon.len() < 3 {
            return Err(bad());
        }
        let mut points = Vec::with_capacity(coedges.len());
        for coedge in coedges {
            let coedge = model.coedge(*coedge);
            let edge = model.edge(coedge.edge);
            let endpoint = if coedge.sense == Sense::Same {
                edge.start
            } else {
                edge.end
            };
            let vertex = model.vertex(endpoint.ok_or_else(bad)?);
            if edge.tolerance.is_some() || vertex.tolerance.is_some() {
                return Err(bad());
            }
            points.push(model.geom().position(vertex.point));
        }
        let at = |j: usize| &cell.vertices()[polygon[j % polygon.len()]];
        let mut first = None;
        for j in 0..polygon.len() {
            if sign(&points[0].minus(at(j)).norm_squared(), dec)? == Sign::Zero {
                first = Some(j);
                break;
            }
        }
        let first = first.ok_or_else(bad)?;
        let forward = sign(&points[1].minus(at(first + 1)).norm_squared(), dec)? == Sign::Zero;
        for (i, point) in points.iter().enumerate().skip(1) {
            let j = if forward {
                first + i
            } else {
                first + polygon.len() - i
            };
            if sign(&point.minus(at(j)).norm_squared(), dec)? != Sign::Zero {
                return Err(bad());
            }
        }
    }
    Ok(cell)
}

fn join_graded_cells(
    model: &mut Model,
    cells: Vec<ConvexCell>,
    dec: &mut Decider,
) -> Result<BodyId, Refusal> {
    let mut cells = cells.into_iter();
    let Some(first) = cells.next() else {
        return Ok(catallax_topology::empty(model));
    };
    let mut body = first.build(model);
    for cell in cells {
        let next = cell.build(model);
        body = catallax_boolean::boolean(model, body, next, catallax_boolean::BoolOp::Unite, dec)
            .map_err(|e| e.refusal)?
            .body;
    }
    Ok(body)
}

pub(crate) fn graded_shell(
    model: &mut Model,
    body: BodyId,
    open: &[FaceRef],
    grade: &WallGrade,
    step: &StepId,
    dec: &mut Decider,
) -> Result<BodyId, Refusal> {
    if model.body(body).kind == BodyKind::Empty || opens_all(open) {
        return shell(
            model,
            body,
            open,
            &grade.maximum().clone().into(),
            step,
            dec,
        );
    }
    catallax_numbers::record_operation_path("distance.shell.graded-planar");
    let source = graded_source(model, body, dec)?;
    let selection = source.select(open, dec)?;
    if selection.iter().all(|open| *open) {
        // Every face is open: the body is removed, as callers rely on.
        return Ok(catallax_topology::empty(model));
    }
    let cavity = join_graded_cells(model, grade.cavity(&source, &selection, step, dec)?, dec)?;
    Ok(
        catallax_boolean::boolean(model, body, cavity, catallax_boolean::BoolOp::Subtract, dec)
            .map_err(|e| e.refusal)?
            .body,
    )
}

pub(crate) fn graded_thicken(
    model: &mut Model,
    body: BodyId,
    faces: &[FaceRef],
    grade: &WallGrade,
    side: ThickenSide,
    step: &StepId,
    dec: &mut Decider,
) -> Result<BodyId, Refusal> {
    if faces.is_empty() || model.body(body).kind == BodyKind::Empty {
        return Err(Refusal::new(
            "reference.lost-face",
            "thicken needs a surviving selected face",
        ));
    }
    catallax_numbers::record_operation_path("distance.thicken.graded-planar");
    let source = graded_source(model, body, dec)?;
    join_graded_cells(model, grade.thicken(&source, faces, side, step, dec)?, dec)
}

pub(crate) fn inherit_marks(model: &mut Model, source: BodyId, result: BodyId) -> BodyId {
    if source == result
        || model.body(source).marks.is_empty()
        || model.body(source).marks == model.body(result).marks
    {
        return result;
    }
    let mut body = model.body(result).clone();
    body.marks.extend(&model.body(source).marks);
    model.add_body(body)
}
