//! Immutable topology construction from drafted support arrangements.

use crate::draft::{
    DraftDefinition,
    annular::{AnnularCell, AnnularWall, ObliqueAnnularBound},
    arrangement::{Patch, Polyhedron, Skin},
    bored::{self, Bore, BoredCell, Head},
    bossed::{self, Boss, BossedCell},
    capped::CappedCylinder,
    cell::{PlanarCell, PlanePatch},
    near,
    oblique::{self, ObliqueCell},
    round::RoundCell,
};
use catallax_numbers::{Decider, Fact, FactKind, FactOrigin, Rational, Real, Refusal};
use catallax_recipe::{FaceRef, Origin, StepId};
use catallax_shapes::{Circle, Curve, GeomKey, Line, Point3, PointDef, Surface, Vector3};
use catallax_topology::{
    Body, BodyId, BodyKind, Edge, EdgeId, FaceId, Loop, LoopId, Lump, Model, Sense, Shell, Vertex,
};
use std::collections::{BTreeMap, BTreeSet};

#[path = "draft_build_oblique.rs"]
mod oblique_build;
#[path = "draft_build_openings.rs"]
mod openings;

use crate::polyhedron::ConvexCell;

/// Removed face history, separate from selectable surviving origins.
#[derive(Clone, Debug, catallax_numbers::Transfer)]
pub struct ConsumedFace {
    /// Draft or fillet operation that consumed the source face.
    pub step: StepId,
    /// Complete original origin set of the removed face.
    pub source: Vec<Origin>,
    /// Origins of the replacing drafted faces, never a new draft origin, or
    /// of the fillet blend whose affected region removed the face.
    pub by: Vec<Origin>,
}

/// One vertex-free circular wire shared by a cap hole and the bore wall.
#[derive(Clone)]
struct BoreRing {
    curve: Curve,
    edge_sense: Sense,
    cap_sense: Sense,
    wall_sense: Sense,
    cap: FaceId,
}

/// The cone that opens a bore, and the ring it shares with the bore's wall. In `seam`,
/// the wall's sense is the bore wall's and the cap's sense is the cone's.
struct SourceHead {
    face: FaceId,
    seam: BoreRing,
}

/// One inward bore wall and the two rings that trim it. Under a head, the ring on
/// the head's cap belongs to the cone, and `head.seam` trims this wall instead.
struct SourceBore {
    wall: FaceId,
    rings: [BoreRing; 2],
    head: Option<SourceHead>,
}

/// A planar envelope's source wires and its unselected bore walls.
struct BoredSource {
    skin: Skin,
    planes: Vec<FaceId>,
    bores: Vec<SourceBore>,
    openings: Vec<openings::Opening>,
}

/// A preserved cone's sense, the cap holding its mouth ring, and its shared ring.
struct BoundHead {
    sense: Sense,
    mouth: FaceId,
    seam: BoreRing,
}

/// One preserved wall's sense, and its rings bound to their cap supports. `None`
/// binds a ring to the boss's end, which no support of the base carries.
struct BoundBore {
    rings: [(BoreRing, Option<usize>); 2],
    sense: Sense,
    head: Option<BoundHead>,
}

/// A planar base's source wires around one outward wall. The wall and top are
/// unchanged, so only the base's planes enter the envelope.
struct BossedSource {
    skin: Skin,
    planes: Vec<FaceId>,
    wall: FaceId,
    /// The wall's rings, shoulder first, then top.
    rings: [BoreRing; 2],
    /// A bore through the base, if any.
    bores: Vec<SourceBore>,
    /// Whether that bore runs on through the boss and opens on its end.
    through: bool,
}

enum Cell {
    Annular(Box<AnnularCell>),
    Bored(Box<BoredCell>, Vec<BoundBore>, Vec<openings::Opening>),
    Bossed(Box<BossedCell>, Box<[BoreRing; 2]>, Vec<BoundBore>),
    Planar(PlanarCell),
    Round(Box<RoundCell>),
    Polyhedral(Box<Polyhedron>),
    Oblique(Box<ObliqueCell>),
    ObliqueAnnular(Box<ObliqueAnnularBound>),
    Capped(Box<CappedCylinder>),
}

impl Cell {
    fn contains_interior(&self, point: &Point3, dec: &mut Decider) -> Result<bool, Refusal> {
        match self {
            Self::Annular(cell) => cell.contains_interior(point, dec),
            Self::Bored(cell, _, openings) => {
                if !cell.contains_interior(point, dec)? {
                    return Ok(false);
                }
                for opening in openings {
                    if !self::openings::outside(&opening.cell, point, dec)? {
                        return Ok(false);
                    }
                }
                Ok(true)
            }
            Self::Bossed(cell, ..) => cell.contains_interior(point, dec),
            Self::Planar(cell) => cell.contains_interior(point, dec),
            Self::Round(cell) => cell.contains_interior(point, dec),
            Self::Polyhedral(cell) => cell.contains_interior(point, dec),
            Self::Capped(cell) => cell.contains_interior(point, dec),
            Self::Oblique(cell) => cell.contains_interior(point, dec),
            Self::ObliqueAnnular(cell) => cell.contains_interior(point, dec),
        }
    }

    fn anchored(&self, definition: &DraftDefinition, dec: &mut Decider) -> Result<bool, Refusal> {
        match self {
            Self::Annular(cell) => cell.anchored(&definition.neutral, dec),
            // Strict clearance leaves positive area around the removed disk.
            Self::Bored(cell, ..) => cell.outer.anchored(&definition.neutral, dec),
            Self::Bossed(cell, ..) => cell.anchored(&definition.neutral, dec),
            Self::Planar(cell) => cell.anchored(&definition.neutral, dec),
            Self::Round(cell) => cell.anchored(&definition.neutral, dec),
            Self::Polyhedral(cell) => cell.anchored(&definition.neutral, dec),
            Self::Capped(cell) => cell.anchored(&definition.neutral, dec),
            Self::Oblique(cell) => cell.anchored(&definition.neutral, dec),
            Self::ObliqueAnnular(cell) => cell.walls()[0].anchored(&definition.neutral, dec),
        }
    }

    fn origins(&self) -> BTreeSet<Origin> {
        match self {
            Self::ObliqueAnnular(cell) => cell
                .walls()
                .iter()
                .flat_map(|wall| {
                    wall.origins
                        .iter()
                        .chain(wall.caps.iter().flat_map(|(_, names)| names))
                })
                .cloned()
                .collect(),
            Self::Oblique(cell) => cell
                .origins
                .iter()
                .chain(cell.caps.iter().flat_map(|(_, names)| names))
                .cloned()
                .collect(),
            Self::Annular(cell) => cell
                .outer
                .origins
                .iter()
                .chain(&cell.inner.origins)
                .chain(
                    cell.outer
                        .caps
                        .iter()
                        .flatten()
                        .flat_map(|(_, origins)| origins),
                )
                .cloned()
                .collect(),
            Self::Bored(cell, _, openings) => Self::Planar(cell.outer.clone())
                .origins()
                .into_iter()
                .chain(
                    cell.bores
                        .iter()
                        .flat_map(|bore| bore.origins.iter().cloned()),
                )
                .chain(
                    cell.head
                        .iter()
                        .flat_map(|(head, _)| head.origins.iter().cloned()),
                )
                .chain(
                    openings
                        .iter()
                        .flat_map(|opening| &opening.cell.faces)
                        .flat_map(|face| face.origins.iter().cloned()),
                )
                .collect(),
            Self::Bossed(cell, ..) => Self::Planar(cell.outer.clone())
                .origins()
                .into_iter()
                .chain(cell.boss.origins.iter().cloned())
                .chain(cell.boss.top_origins.iter().cloned())
                .chain(
                    cell.bored
                        .iter()
                        .flat_map(|bored| &bored.bores)
                        .flat_map(|bore| bore.origins.iter().cloned()),
                )
                .collect(),
            Self::Planar(cell) => cell
                .supports
                .iter()
                .zip(&cell.cycles)
                .filter(|(_, cycle)| !cycle.is_empty())
                .flat_map(|(support, _)| support.origins.iter().cloned())
                .collect(),
            Self::Round(cell) => cell
                .origins
                .iter()
                .chain(cell.caps.iter().flatten().flat_map(|(_, origins)| origins))
                .cloned()
                .collect(),
            Self::Polyhedral(cell) => cell
                .faces
                .iter()
                .flat_map(|f| f.origins.iter().cloned())
                .collect(),
            Self::Capped(cell) => cell
                .origins
                .iter()
                .chain(cell.caps.iter().flat_map(|(_, names)| names))
                .cloned()
                .collect(),
        }
    }

    fn radius(&self, dec: &mut Decider) -> Result<Rational, Refusal> {
        let point_bound = |point: &Point3, dec: &mut Decider| -> Result<Rational, Refusal> {
            [&point.x, &point.y, &point.z]
                .into_iter()
                .try_fold(Rational::zero(), |sum, x| {
                    let interval = dec.enclose_at(x, 128)?;
                    Ok(sum + interval.lo().abs().max(interval.hi().abs()))
                })
        };
        match self {
            Self::Oblique(cell) => cell.bound_radius(dec),
            Self::ObliqueAnnular(cell) => cell.walls()[0].bound_radius(dec),
            Self::Annular(cell) => Self::Round(Box::new(cell.outer.clone())).radius(dec),
            Self::Bored(cell, ..) => Self::Planar(cell.outer.clone()).radius(dec),
            Self::Bossed(cell, ..) => {
                // The shoulder ring lies in the base's hull. Only the top reaches out.
                let boss = &cell.boss;
                let centre = bored::axis_point(&boss.cylinder, &boss.top);
                let radius = dec.enclose_at(&boss.cylinder.radius_sq.sqrt(), 128)?.hi();
                Ok(Self::Planar(cell.outer.clone())
                    .radius(dec)?
                    .max(point_bound(&centre, dec)? + Rational::from_i64(3) * radius))
            }
            Self::Planar(cell) => cell
                .vertices
                .iter()
                .try_fold(Rational::zero(), |bound, point| {
                    Ok(bound.max(point_bound(point, dec)?))
                }),
            Self::Polyhedral(cell) => cell
                .vertices
                .iter()
                .try_fold(Rational::zero(), |bound, point| {
                    Ok(bound.max(point_bound(point, dec)?))
                }),
            Self::Round(cell) => {
                let mut bound = Rational::zero();
                for i in 0..2 {
                    // Each coordinate's radial excursion is at most the radius.
                    let radius = dec.enclose_at(&cell.radii[i], 128)?.hi();
                    bound = bound
                        .max(point_bound(&cell.centre(i), dec)? + Rational::from_i64(3) * radius);
                }
                Ok(bound)
            }
            Self::Capped(cell) => cell.bound_radius(dec),
        }
    }

    fn assemble(&self, model: &mut Model, dec: &mut Decider) -> Result<BodyId, Refusal> {
        Ok(match self {
            Self::Annular(cell) => assemble_annular(model, cell),
            Self::Bored(cell, bores, openings) => assemble_bored(model, cell, bores, openings),
            Self::Bossed(cell, rings, bores) => assemble_bossed(model, cell, rings, bores),
            Self::Planar(cell) => assemble(model, cell, &[], Vec::new()),
            Self::Round(cell) => assemble_round(model, cell),
            Self::Polyhedral(cell) => assemble_polyhedral(model, cell, dec)?,
            Self::Capped(cell) => assemble_capped(model, cell, dec)?,
            Self::Oblique(cell) => oblique_build::assemble(model, cell, dec)?,
            Self::ObliqueAnnular(cell) => oblique_build::assemble_annular(model, cell, dec)?,
        })
    }
}

fn round(
    model: &Model,
    faces: &[FaceId],
    chosen: &BTreeSet<FaceId>,
    definition: &DraftDefinition,
    dec: &mut Decider,
) -> Result<Cell, Refusal> {
    if faces
        .iter()
        .filter(|f| {
            matches!(
                model.geom().surface(model.face(**f).surface),
                Surface::Cylinder(_)
            )
        })
        .count()
        == 2
    {
        return annular(model, faces, chosen, definition, dec);
    }
    let mut cylinder = None;
    let mut caps = Vec::new();
    for face in faces {
        let f = model.face(*face);
        match model.geom().surface(f.surface) {
            Surface::Cylinder(c) if cylinder.is_none() && f.sense == Sense::Same => {
                cylinder = Some((c, model.face_origins(*face).to_vec(), chosen.contains(face)));
            }
            Surface::Plane(p) => {
                let mut p = if chosen.contains(face) {
                    let support = definition.support(
                        &Surface::Plane(p.clone()),
                        f.sense == Sense::Same,
                        dec,
                    )?;
                    let Surface::Plane(mut plane) = support.surface else {
                        unreachable!("a drafted plane is planar")
                    };
                    if !support.same_sense {
                        plane.normal = plane.normal.scaled(&Real::from_i64(-1));
                    }
                    caps.push((plane, model.face_origins(*face).to_vec()));
                    continue;
                } else {
                    p.clone()
                };
                if f.sense == Sense::Reversed {
                    p.normal = p.normal.scaled(&Real::from_i64(-1));
                }
                caps.push((p, model.face_origins(*face).to_vec()));
            }
            _ => {
                return Err(Refusal::new(
                    "draft.unsupported-arrangement",
                    "round-cell construction needs one cylindrical side and two planar caps",
                ));
            }
        }
    }
    let (cylinder, origins, move_side) = cylinder.ok_or_else(|| {
        Refusal::new(
            "draft.unsupported-arrangement",
            "no axial cylindrical support",
        )
    })?;
    let caps = caps.try_into().map_err(|_| {
        Refusal::new(
            "draft.unsupported-arrangement",
            "round-cell construction needs two complete planar caps",
        )
    })?;
    if move_side {
        if oblique::needed(definition, dec)? {
            oblique_build::check_source(model, faces)?;
            return ObliqueCell::new(cylinder, origins, caps, definition, dec)
                .map(|cell| Cell::Oblique(Box::new(cell)));
        }
        RoundCell::new(cylinder, origins, caps, definition, dec)
            .map(|cell| Cell::Round(Box::new(cell)))
    } else {
        CappedCylinder::new(cylinder.clone(), origins, caps, dec)
            .map(|cell| Cell::Capped(Box::new(cell)))
    }
}

fn annular(
    model: &Model,
    faces: &[FaceId],
    chosen: &BTreeSet<FaceId>,
    definition: &DraftDefinition,
    dec: &mut Decider,
) -> Result<Cell, Refusal> {
    let unsupported = || {
        Refusal::new(
            "draft.unsupported-arrangement",
            "annular construction needs two complete cylindrical walls and two complete annular caps",
        )
    };
    let mut walls = Vec::new();
    let mut caps = Vec::new();
    if faces.len() != 4 {
        return Err(unsupported());
    }
    for id in faces {
        let face = model.face(*id);
        if face.loops.len() != 2 {
            return Err(unsupported());
        }
        for lp in &face.loops {
            let Loop::Coedges(cs) = model.loop_(*lp) else {
                return Err(unsupported());
            };
            let [c] = cs.as_slice() else {
                return Err(unsupported());
            };
            let edge = model.edge(model.coedge(*c).edge);
            if edge.start.is_some()
                || edge.end.is_some()
                || !matches!(model.geom().curve(edge.curve), Curve::Circle(_))
            {
                return Err(unsupported());
            }
        }
        let origins = model.face_origins(*id).to_vec();
        match model.geom().surface(face.surface) {
            Surface::Cylinder(cylinder) => walls.push(AnnularWall {
                cylinder: cylinder.clone(),
                origins,
                same_sense: face.sense == Sense::Same,
                selected: chosen.contains(id),
            }),
            Surface::Plane(plane) => {
                let mut plane = plane.clone();
                if chosen.contains(id) {
                    definition.support(
                        &Surface::Plane(plane.clone()),
                        face.sense == Sense::Same,
                        dec,
                    )?;
                    return Err(unsupported());
                }
                if face.sense == Sense::Reversed {
                    plane.normal = plane.normal.scaled(&Real::from_i64(-1));
                }
                caps.push((plane, origins));
            }
            _ => return Err(unsupported()),
        }
    }
    let walls: [AnnularWall; 2] = walls.try_into().map_err(|_| unsupported())?;
    let caps = caps.try_into().map_err(|_| unsupported())?;
    if walls.iter().any(|wall| wall.selected) && oblique::needed(definition, dec)? {
        let bound = ObliqueAnnularBound::new(walls, caps, definition, dec)?;
        bound.require_separated()?;
        return Ok(Cell::ObliqueAnnular(Box::new(bound)));
    }
    AnnularCell::new(walls, caps, definition, dec).map(|cell| Cell::Annular(Box::new(cell)))
}

fn assemble_annular(model: &mut Model, cell: &AnnularCell) -> BodyId {
    let mut paths = [Vec::new(), Vec::new()];
    let mut faces = Vec::new();
    for i in 0..2 {
        let mut cap_paths = Vec::new();
        for (j, wall) in [&cell.outer, &cell.inner].into_iter().enumerate() {
            let curve = model.geom_mut().add_curve(Curve::Circle(Circle {
                center: wall.centre(i),
                normal: wall.axis.clone(),
                radius_sq: wall.radii[i].square(),
                ref_dir: wall.reference.clone(),
            }));
            let edge = model.add_edge(Edge {
                curve,
                sense: Sense::Same,
                start: None,
                end: None,
                tolerance: None,
            });
            let cap_sense = if i == j { Sense::Reversed } else { Sense::Same };
            cap_paths.push(vec![(edge, cap_sense)]);
            paths[j].push(vec![(edge, crate::extrude::reverse(cap_sense))]);
        }
        let (plane, origins) = cell.outer.caps[i]
            .as_ref()
            .expect("certified nonvanishing annular caps");
        faces.push(crate::extrude::face(
            model,
            Surface::Plane(plane.clone()),
            Sense::Same,
            cap_paths,
            None,
            origins.clone(),
        ));
    }
    for (j, (wall, paths)) in [&cell.outer, &cell.inner]
        .into_iter()
        .zip(paths)
        .enumerate()
    {
        faces.push(crate::extrude::face(
            model,
            wall.surface.clone(),
            if j == 0 { Sense::Same } else { Sense::Reversed },
            paths,
            None,
            wall.origins.clone(),
        ));
    }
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

fn assemble_round(model: &mut Model, cell: &RoundCell) -> BodyId {
    let mut paths = Vec::new();
    let mut apex = None;
    let mut faces = Vec::new();
    for i in 0..2 {
        let centre = cell.centre(i);
        if let Some((plane, origins)) = &cell.caps[i] {
            let curve = model.geom_mut().add_curve(Curve::Circle(Circle {
                center: centre,
                normal: cell.axis.clone(),
                radius_sq: cell.radii[i].square(),
                ref_dir: cell.reference.clone(),
            }));
            let edge = model.add_edge(Edge {
                curve,
                sense: Sense::Same,
                start: None,
                end: None,
                tolerance: None,
            });
            faces.push(crate::extrude::face(
                model,
                Surface::Plane(plane.clone()),
                Sense::Same,
                vec![vec![(
                    edge,
                    if i == 0 { Sense::Reversed } else { Sense::Same },
                )]],
                None,
                origins.clone(),
            ));
            paths.push(vec![(
                edge,
                if i == 0 { Sense::Same } else { Sense::Reversed },
            )]);
        } else {
            let point = model.geom_mut().add_point(PointDef::Explicit(centre));
            apex = Some(model.add_vertex(Vertex {
                point,
                tolerance: None,
            }));
        }
    }
    faces.push(crate::extrude::face(
        model,
        cell.surface.clone(),
        Sense::Same,
        paths,
        apex,
        cell.origins.clone(),
    ));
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

fn assemble_capped(
    model: &mut Model,
    cell: &CappedCylinder,
    dec: &mut Decider,
) -> Result<BodyId, Refusal> {
    use crate::draft::capped::FootprintBoundary;
    let (vertices, chord) = match cell.footprint_boundary(dec)? {
        FootprintBoundary::Closed => (None, None),
        FootprintBoundary::Chord(q) => {
            let points = q.each_ref().map(|q| cell.point(q, &cell.heights_at(q)[0]));
            let curve = model.geom_mut().add_curve(Curve::Line(Line {
                origin: points[0].clone(),
                dir: points[1].minus(&points[0]),
            }));
            let vertices = points.map(|point| {
                let point = model.geom_mut().add_point(PointDef::Explicit(point));
                model.add_vertex(Vertex {
                    point,
                    tolerance: None,
                })
            });
            let edge = model.add_edge(Edge {
                curve,
                sense: Sense::Same,
                start: Some(vertices[0]),
                end: Some(vertices[1]),
                tolerance: None,
            });
            (Some(vertices), Some(edge))
        }
        FootprintBoundary::Tangent(q) => {
            let point = cell.point(&q, &cell.heights_at(&q)[0]);
            let point = model.geom_mut().add_point(PointDef::Explicit(point));
            let vertex = model.add_vertex(Vertex {
                point,
                tolerance: None,
            });
            (Some([vertex, vertex]), None)
        }
    };
    let right_handed = crate::draft::sign(&cell.u.cross(&cell.v).dot(&cell.axis), dec)?
        == catallax_numbers::Sign::Positive;
    let mut faces = Vec::with_capacity(3);
    let mut side_arcs = Vec::with_capacity(2);
    for i in 0..2 {
        let curve = model.geom_mut().add_curve(cell.cap_curve(i, dec)?);
        let edge = model.add_edge(Edge {
            curve,
            sense: Sense::Same,
            start: vertices.map(|v| v[0]),
            end: vertices.map(|v| v[1]),
            tolerance: None,
        });
        let cap_sense = if (i == 1) == right_handed {
            Sense::Same
        } else {
            Sense::Reversed
        };
        let side_sense = if cap_sense == Sense::Same {
            Sense::Reversed
        } else {
            Sense::Same
        };
        let mut boundary = vec![(edge, cap_sense)];
        if let Some(chord) = chord {
            boundary.push((chord, side_sense));
        }
        faces.push(crate::extrude::face(
            model,
            Surface::Plane(cell.caps[i].0.clone()),
            Sense::Same,
            vec![boundary],
            None,
            cell.caps[i].1.clone(),
        ));
        side_arcs.push((edge, side_sense));
    }
    // A cap contact identifies the annulus ends: both arcs then form one wire.
    let side_loops = if vertices.is_some() {
        vec![side_arcs]
    } else {
        side_arcs.into_iter().map(|arc| vec![arc]).collect()
    };
    faces.push(crate::extrude::face(
        model,
        Surface::Cylinder(cell.cylinder.clone()),
        Sense::Same,
        side_loops,
        None,
        cell.origins.clone(),
    ));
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

fn selected(
    model: &Model,
    body: BodyId,
    refs: &[FaceRef],
    dec: &mut Decider,
) -> Result<BTreeSet<FaceId>, Refusal> {
    let faces = model.faces_of_body(body);
    let mut edges = BTreeMap::<_, Vec<FaceId>>::new();
    for face in &faces {
        for lp in &model.face(*face).loops {
            if let Loop::Coedges(cs) = model.loop_(*lp) {
                for c in cs {
                    catallax_numbers::tick();
                    edges.entry(model.coedge(*c).edge).or_default().push(*face);
                }
            }
        }
    }
    let mut result = BTreeSet::new();
    for reference in refs {
        let mut matches = Vec::new();
        for face in &faces {
            if !reference.matches_origins(model.face_origins(*face)) {
                continue;
            }
            if reference.touching.iter().all(|pattern| {
                edges.values().any(|uses| {
                    uses.contains(face)
                        && uses.iter().any(|f| {
                            *f != *face && model.face_origins(*f).iter().any(|o| pattern.matches(o))
                        })
                })
            }) {
                matches.push(*face);
            }
        }
        if matches.is_empty() {
            return Err(Refusal::new(
                "recipe.missing-reference",
                format!("no input face resolves {reference:?}"),
            ));
        }
        if let Some(near) = &reference.near
            && matches.len() > 1
        {
            matches = vec![nearest_axial(model, &faces, &matches, near, dec)?];
        }
        result.extend(matches);
    }
    Ok(result)
}

/// Picks the uniquely nearest closed trimmed face of a plane-capped axial
/// cylinder, or of a coaxial annulus with two walls and two annular caps.
fn nearest_axial(
    model: &Model,
    faces: &[FaceId],
    matches: &[FaceId],
    near: &catallax_recipe::Point3,
    dec: &mut Decider,
) -> Result<FaceId, Refusal> {
    let unsupported = || {
        Refusal::new(
            "draft.unsupported-near",
            "nearest-face draft selection needs one or two coaxial cylindrical sides and two planar caps",
        )
    };
    let mut cylinders = Vec::new();
    let mut caps = Vec::new();
    for face in faces {
        match model.geom().surface(model.face(*face).surface) {
            Surface::Cylinder(c) if cylinders.len() < 2 => cylinders.push(c),
            Surface::Plane(p) => caps.push(p),
            _ => return Err(unsupported()),
        }
    }
    let [first, second] = caps.as_slice() else {
        return Err(unsupported());
    };
    let walls = match cylinders.as_slice() {
        [_] => None,
        [a, b] => Some(near::annulus_walls(a, b, dec)?),
        _ => return Err(unsupported()),
    };
    let [x, y, z] = near.0.each_ref().map(|n| n.value().clone().into());
    let point = Point3::new(x, y, z);
    let mut distances = Vec::with_capacity(matches.len());
    for face in matches {
        distances.push(match model.geom().surface(model.face(*face).surface) {
            Surface::Plane(cap) => match walls {
                Some(walls) => near::annular_cap_distance_squared(walls, cap, &point, dec)?,
                None => near::cap_distance_squared(cylinders[0], cap, &point, dec)?,
            },
            Surface::Cylinder(wall) => {
                near::wall_distance_squared(wall, [first, second], &point, dec)?
            }
            _ => return Err(unsupported()),
        });
    }
    Ok(matches[near::unique_nearest(&distances, dec)?])
}

pub(crate) fn planar_skin(
    model: &Model,
    faces: &[FaceId],
    holes: &BTreeSet<LoopId>,
) -> Result<Skin, Refusal> {
    let mut vertices = BTreeSet::new();
    for face in faces {
        for lp in &model.face(*face).loops {
            if holes.contains(lp) {
                continue;
            }
            if let Loop::Coedges(cs) = model.loop_(*lp) {
                for c in cs {
                    catallax_numbers::tick();
                    let edge = model.edge(model.coedge(*c).edge);
                    vertices.extend([edge.start, edge.end].into_iter().flatten());
                }
            }
        }
    }
    let indices: BTreeMap<_, _> = vertices.iter().enumerate().map(|(i, v)| (*v, i)).collect();
    let points = vertices
        .iter()
        .map(|v| model.geom().position(model.vertex(*v).point))
        .collect();
    let mut patches = Vec::with_capacity(faces.len());
    for face in faces {
        let f = model.face(*face);
        let Surface::Plane(plane) = model.geom().surface(f.surface) else {
            return Err(Refusal::new(
                "draft.unsupported-arrangement",
                "planar construction needs planar carriers",
            ));
        };
        let mut plane = plane.clone();
        if f.sense == Sense::Reversed {
            plane.normal = plane.normal.scaled(&Real::from_i64(-1));
        }
        let mut loops = Vec::new();
        for lp in &f.loops {
            if holes.contains(lp) {
                continue;
            }
            let Loop::Coedges(cs) = model.loop_(*lp) else {
                return Err(Refusal::new(
                    "draft.unsupported-arrangement",
                    "planar skin requires finite straight wires",
                ));
            };
            let mut cycle = Vec::with_capacity(cs.len());
            for c in cs {
                catallax_numbers::tick();
                let coedge = model.coedge(*c);
                let edge = model.edge(coedge.edge);
                if !matches!(model.geom().curve(edge.curve), Curve::Line(_)) {
                    return Err(Refusal::new(
                        "draft.unsupported-arrangement",
                        "planar skin requires line intersections",
                    ));
                }
                let vertex = if coedge.sense == Sense::Same {
                    edge.start
                } else {
                    edge.end
                };
                let Some(vertex) = vertex else {
                    return Err(Refusal::new(
                        "draft.nonclosing-boundary",
                        "planar skin wire has no endpoint",
                    ));
                };
                cycle.push(indices[&vertex]);
            }
            loops.push(cycle);
        }
        patches.push(Patch {
            plane,
            origins: model.face_origins(*face).to_vec(),
            loops,
        });
    }
    Ok(Skin {
        vertices: points,
        patches,
    })
}

fn convex_cell(
    skin: &Skin,
    chosen: &BTreeSet<usize>,
    definition: &DraftDefinition,
    dec: &mut Decider,
) -> Result<PlanarCell, Refusal> {
    let mut original = Vec::with_capacity(skin.patches.len());
    for (index, patch) in skin.patches.iter().enumerate() {
        let plane = if chosen.contains(&index) {
            let Surface::Plane(plane) = definition
                .support(&Surface::Plane(patch.plane.clone()), true, dec)?
                .surface
            else {
                unreachable!("plane draft remains planar")
            };
            plane
        } else {
            patch.plane.clone()
        };
        original.push(PlanePatch {
            plane,
            origins: patch.origins.clone(),
        });
    }
    PlanarCell::new(original, dec)?.ok_or_else(|| {
        Refusal::new(
            "draft.reversed-solid",
            "replaced boundary has no full-dimensional material cell",
        )
    })
}

fn planar(
    skin: &Skin,
    chosen: &BTreeSet<usize>,
    definition: &DraftDefinition,
    dec: &mut Decider,
) -> Result<Vec<Cell>, Refusal> {
    if skin.is_convex(dec)? {
        return Ok(vec![Cell::Planar(convex_cell(
            skin, chosen, definition, dec,
        )?)]);
    }
    skin.draft(chosen, definition, dec).map(|cells| {
        cells
            .into_iter()
            .map(|c| Cell::Polyhedral(Box::new(c)))
            .collect()
    })
}

/// A wall's two complete rings, each with the one neighbouring loop that shares it.
/// `None` when the wall has any other boundary.
fn wall_rings(
    model: &Model,
    wall: FaceId,
    neighbours: &[FaceId],
) -> Option<[(BoreRing, LoopId); 2]> {
    let mut rings = Vec::with_capacity(2);
    for lp in &model.face(wall).loops {
        let Loop::Coedges(cs) = model.loop_(*lp) else {
            return None;
        };
        let [coedge] = cs.as_slice() else {
            return None;
        };
        let coedge = model.coedge(*coedge);
        let edge = model.edge(coedge.edge);
        let curve = model.geom().curve(edge.curve);
        if edge.start.is_some() || edge.end.is_some() || !matches!(curve, Curve::Circle(_)) {
            return None;
        }
        let mut uses = neighbours.iter().flat_map(|face| {
            model
                .face(*face)
                .loops
                .iter()
                .filter_map(|lp| match model.loop_(*lp) {
                    Loop::Coedges(cs) => match cs.as_slice() {
                        [c] if model.coedge(*c).edge == coedge.edge => {
                            Some((*face, *lp, model.coedge(*c).sense))
                        }
                        _ => None,
                    },
                    Loop::Vertex(_) => None,
                })
        });
        let (Some((cap, hole, cap_sense)), None) = (uses.next(), uses.next()) else {
            return None;
        };
        rings.push((
            BoreRing {
                curve: curve.clone(),
                edge_sense: edge.sense,
                cap_sense,
                wall_sense: coedge.sense,
                cap,
            },
            hole,
        ));
    }
    rings.try_into().ok()
}

/// Reads one inward cone and wall that share a ring and each end on a plane, as the
/// wall's rings on those planes and its head. Any other chain returns `None`.
fn countersunk_rings(
    model: &Model,
    wall: FaceId,
    cone: FaceId,
    planes: &[FaceId],
) -> Option<([(BoreRing, LoopId); 2], SourceHead)> {
    let beside = |other: FaceId| [planes, &[other]].concat();
    let [a, b] = wall_rings(model, wall, &beside(cone))?;
    let [c, d] = wall_rings(model, cone, &beside(wall))?;
    let (seam, far) = match (a.0.cap == cone, b.0.cap == cone) {
        (true, false) => (a, b),
        (false, true) => (b, a),
        _ => return None,
    };
    let mouth = match (c.0.cap == wall, d.0.cap == wall) {
        (true, false) => d,
        (false, true) => c,
        _ => return None,
    };
    Some((
        [far, mouth],
        SourceHead {
            face: cone,
            seam: seam.0,
        },
    ))
}

/// Recognises planar faces around inward walls, each trimmed by two complete
/// rings, or around one wall opened by one inward cone through a shared ring. Any
/// other shape returns `None`, keeping its established route.
fn bored_source(
    model: &Model,
    faces: &[FaceId],
    dec: &mut Decider,
) -> Result<Option<BoredSource>, Refusal> {
    let unsupported = || {
        Refusal::new(
            "draft.unsupported-arrangement",
            "a preserved bore needs one wall between two complete cap rings",
        )
    };
    let mut walls = Vec::new();
    let mut cones = Vec::new();
    let mut planes = Vec::new();
    for face in faces {
        let inward = model.face(*face).sense == Sense::Reversed;
        match model.geom().surface(model.face(*face).surface) {
            Surface::Cylinder(_) if inward => walls.push(*face),
            Surface::Cone(_) if inward => cones.push(*face),
            Surface::Plane(_) => planes.push(*face),
            _ => return Ok(None),
        }
    }
    if walls.is_empty() || (!cones.is_empty() && (walls.len(), cones.len()) != (1, 1)) {
        return Ok(None);
    }
    let mut holes = BTreeSet::new();
    let mut caps = BTreeSet::new();
    let mut bores = Vec::with_capacity(walls.len());
    for wall in walls {
        let ([(a, a_hole), (b, b_hole)], head) = match cones.first() {
            Some(cone) => match countersunk_rings(model, wall, *cone, &planes) {
                Some((rings, head)) => (rings, Some(head)),
                None => return Ok(None),
            },
            None => (
                wall_rings(model, wall, &planes).ok_or_else(unsupported)?,
                None,
            ),
        };
        if a.cap == b.cap {
            return Err(unsupported());
        }
        holes.extend([a_hole, b_hole]);
        caps.extend([a.cap, b.cap]);
        bores.push(SourceBore {
            wall,
            rings: [a, b],
            head,
        });
    }
    // Every bore shares the same two caps. Additional polygonal cap holes must
    // match complete prismatic voids before their walls leave the outer skin.
    if caps.len() != 2
        || caps
            .iter()
            .any(|cap| model.face(*cap).loops.len() < bores.len() + 1)
    {
        return Err(unsupported());
    }
    let mut openings = Vec::new();
    if caps
        .iter()
        .any(|cap| model.face(*cap).loops.len() > bores.len() + 1)
    {
        if !cones.is_empty() {
            return Err(unsupported());
        }
        let Surface::Cylinder(cylinder) = model.geom().surface(model.face(bores[0].wall).surface)
        else {
            unreachable!("bore walls are cylinders")
        };
        let caps: Vec<_> = caps.into_iter().collect();
        (planes, openings) = openings::extract(
            model,
            &planes,
            [caps[0], caps[1]],
            &mut holes,
            &cylinder.axis,
            dec,
        )?;
    }
    let skin = planar_skin(model, &planes, &holes)?;
    Ok(Some(BoredSource {
        skin,
        planes,
        bores,
        openings,
    }))
}

/// Reuses the physical through-bore inventory for distance construction. The
/// filled planar skin is convex; every bore is finite, internal and separated.
pub(crate) struct BoredDistanceSource {
    pub skin: Skin,
    pub bores: Vec<Bore>,
    pub openings: Vec<ConvexCell>,
}

pub(crate) fn bored_distance_skin(
    model: &Model,
    faces: &[FaceId],
    dec: &mut Decider,
) -> Result<Option<BoredDistanceSource>, Refusal> {
    if !faces.iter().any(|face| {
        model.face(*face).sense == Sense::Reversed
            && matches!(
                model.geom().surface(model.face(*face).surface),
                Surface::Cylinder(_)
            )
    }) {
        return Ok(None);
    }
    let Some(source) = bored_source(model, faces, dec)? else {
        return Ok(None);
    };
    if source.bores.iter().any(|bore| bore.head.is_some()) {
        return Ok(None);
    }
    if !source.skin.is_convex(dec)? {
        return Err(Refusal::new(
            "distance.unsupported-envelope",
            "a bored shell needs a convex planar outer envelope",
        ));
    }
    let bores = preserved_bores(model, &source.bores, &[])?;
    let cylinders: Vec<_> = bores.iter().map(|bore| &bore.cylinder).collect();
    bored::certify_bores(
        source.skin.patches.iter().map(|patch| &patch.plane),
        &cylinders,
        dec,
    )?;
    Ok(Some(BoredDistanceSource {
        skin: source.skin,
        bores,
        openings: source
            .openings
            .into_iter()
            .map(|opening| opening.cell)
            .collect(),
    }))
}

/// Recognises planar faces around one outward wall that rises from a hole in one
/// face to the end wire of another, and at most one inward wall between a third
/// face and either the first, beside the boss, or the second, through it. Any other
/// shape returns `None`, keeping its established route and refusal.
fn bossed_source(model: &Model, faces: &[FaceId]) -> Result<Option<BossedSource>, Refusal> {
    let mut wall = None;
    let mut bore = None;
    let mut planes = Vec::new();
    for face in faces {
        let sense = model.face(*face).sense;
        match model.geom().surface(model.face(*face).surface) {
            Surface::Cylinder(_) if sense == Sense::Same && wall.is_none() => wall = Some(*face),
            Surface::Cylinder(_) if sense == Sense::Reversed && bore.is_none() => {
                bore = Some(*face);
            }
            Surface::Plane(_) => planes.push(*face),
            _ => return Ok(None),
        }
    }
    let Some(wall) = wall else {
        return Ok(None);
    };
    let Some([a, b]) = wall_rings(model, wall, &planes) else {
        return Ok(None);
    };
    let mouths = match bore {
        Some(bore) => match wall_rings(model, bore, &planes) {
            Some(mouths) => Some((bore, mouths)),
            None => return Ok(None),
        },
        None => None,
    };
    let opens = |ring: &(BoreRing, LoopId)| {
        mouths
            .iter()
            .any(|(_, mouths)| mouths.iter().any(|mouth| mouth.0.cap == ring.0.cap))
    };
    let wires = 2 + usize::from(mouths.is_some());
    let loops = |ring: &(BoreRing, LoopId)| model.face(ring.0.cap).loops.len();
    // Through the boss, the bore leaves the shoulder alone and rings the end.
    let ((shoulder, hole), (top, _), through) = match (loops(&a), loops(&b)) {
        (n, 1) if n == wires => (a, b, false),
        (1, n) if n == wires => (b, a, false),
        (2, 2) if opens(&a) => (b, a, true),
        (2, 2) if opens(&b) => (a, b, true),
        _ => return Ok(None),
    };
    let mut holes = BTreeSet::from([hole]);
    let mut bores = Vec::new();
    if let Some((bore, [(c, c_hole), (d, d_hole)])) = mouths {
        // One mouth opens there and the other on a separate cap.
        let opening = if through { top.cap } else { shoulder.cap };
        let floor = match (c.cap == opening, d.cap == opening) {
            (true, false) => d.cap,
            (false, true) => c.cap,
            _ => return Ok(None),
        };
        if floor == shoulder.cap || model.face(floor).loops.len() != 2 {
            return Ok(None);
        }
        holes.extend([c_hole, d_hole]);
        bores.push(SourceBore {
            wall: bore,
            rings: [c, d],
            head: None,
        });
    }
    planes.retain(|face| *face != top.cap);
    let skin = planar_skin(model, &planes, &holes)?;
    Ok(Some(BossedSource {
        skin,
        planes,
        wall,
        rings: [shoulder, top],
        bores,
        through,
    }))
}

/// The unchanged definition of an unselected source cone.
fn preserved_head(model: &Model, source: &SourceHead, refs: &[FaceRef]) -> Result<Head, Refusal> {
    let origins = model.face_origins(source.face).to_vec();
    if refs.iter().any(|r| r.matches_origins(&origins)) {
        return Err(Refusal::new(
            "draft.unsupported-arrangement",
            "a selected countersink needs a curved arrangement",
        ));
    }
    let Surface::Cone(cone) = model.geom().surface(model.face(source.face).surface) else {
        unreachable!("source heads keep a conical wall")
    };
    Ok(Head {
        cone: cone.clone(),
        origins,
    })
}

/// The unchanged definitions of unselected source bores.
fn preserved_bores(
    model: &Model,
    source: &[SourceBore],
    refs: &[FaceRef],
) -> Result<Vec<Bore>, Refusal> {
    let mut bores = Vec::with_capacity(source.len());
    for bore in source {
        let origins = model.face_origins(bore.wall).to_vec();
        if refs.iter().any(|r| r.matches_origins(&origins)) {
            return Err(Refusal::new(
                "draft.unsupported-arrangement",
                "a selected bore needs a curved arrangement",
            ));
        }
        let Surface::Cylinder(cylinder) = model.geom().surface(model.face(bore.wall).surface)
        else {
            unreachable!("bored sources keep a cylindrical wall")
        };
        bores.push(Bore {
            cylinder: cylinder.clone(),
            origins,
        });
    }
    Ok(bores)
}

/// Binds each source bore's rings to the certified cell's cap supports, or to `end`,
/// the boss's end face of a bore running through it.
fn bind_bores(
    model: &Model,
    source: &[SourceBore],
    cell: &BoredCell,
    end: Option<FaceId>,
) -> Result<Vec<BoundBore>, Refusal> {
    let lost = || {
        Refusal::new(
            "draft.unsupported-arrangement",
            "a bore ring lost its cap support",
        )
    };
    let mut bound = Vec::with_capacity(source.len());
    for bore in source {
        let mut rings = bore.rings.clone().map(|ring| {
            let support = cell.outer.supports.iter().position(|support| {
                Some(ring.cap) != end
                    && model
                        .face_origins(ring.cap)
                        .iter()
                        .all(|origin| support.origins.contains(origin))
            });
            (ring, support)
        });
        rings.sort_by_key(|(_, support)| *support);
        let held = |(ring, support): &(BoreRing, Option<usize>)| match support {
            Some(support) => cell.caps.contains(support),
            None => Some(ring.cap) == end,
        };
        if rings[0].1 == rings[1].1 || !rings.iter().all(held) {
            return Err(lost());
        }
        let head = bore.head.as_ref().map(|head| BoundHead {
            sense: model.face(head.face).sense,
            mouth: bore.rings[1].cap,
            seam: head.seam.clone(),
        });
        // The definition's mouth and the shared ring's topology must name one cap.
        if let (Some(head), Some((_, mouth))) = (&head, &cell.head)
            && !rings
                .iter()
                .any(|(ring, support)| ring.cap == head.mouth && *support == Some(*mouth))
        {
            return Err(lost());
        }
        bound.push(BoundBore {
            rings,
            sense: model.face(bore.wall).sense,
            head,
        });
    }
    Ok(bound)
}

/// The drafted envelope minus its unchanged bores, proved before any topology.
fn bored_cell(
    model: &Model,
    source: &BoredSource,
    refs: &[FaceRef],
    definition: &DraftDefinition,
    dec: &mut Decider,
) -> Result<(BTreeSet<FaceId>, Cell), Refusal> {
    let unsupported = |detail| Refusal::new("draft.unsupported-arrangement", detail);
    let mut bores = preserved_bores(model, &source.bores, refs)?;
    let heads = source
        .bores
        .iter()
        .filter_map(|bore| bore.head.as_ref())
        .map(|head| preserved_head(model, head, refs))
        .collect::<Result<Vec<_>, _>>()?;
    let selected = source.skin.resolve_faces(refs, dec)?;
    let chosen = selected.iter().map(|i| source.planes[*i]).collect();
    if !source.skin.is_convex(dec)? {
        return Err(unsupported(
            "a preserved bore needs a convex planar envelope",
        ));
    }
    let planes = source.skin.patches.iter().map(|patch| &patch.plane);
    let cylinders: Vec<_> = bores.iter().map(|bore| &bore.cylinder).collect();
    let caps = bored::certify_bores(planes.clone(), &cylinders, dec)?;
    if let [head] = heads.as_slice() {
        bored::certify_head(planes, cylinders[0], &head.cone, caps, dec)?;
    }
    if caps.iter().any(|cap| selected.contains(cap)) {
        return Err(unsupported("a selected bore cap moves the cap-hole trim"));
    }
    let outer = convex_cell(&source.skin, &selected, definition, dec)?;
    let cell = match heads.into_iter().next() {
        Some(head) => {
            let bore = bores.pop().expect("a head opens the source's only bore");
            BoredCell::countersunk(outer, bore, head, definition, dec)?
        }
        None => BoredCell::new(outer, bores, definition, dec)?,
    };
    openings::certify(
        cell.outer
            .supports
            .iter()
            .map(|support| support.plane.clone()),
        &cell.bores[0].cylinder.axis,
        &source.openings,
        dec,
    )?;
    let bound = bind_bores(model, &source.bores, &cell, None)?;
    Ok((
        chosen,
        Cell::Bored(Box::new(cell), bound, source.openings.clone()),
    ))
}

/// The planar base under an unchanged boss and with any unchanged bore, proved
/// before any topology.
fn bossed_cell(
    model: &Model,
    source: &BossedSource,
    refs: &[FaceRef],
    definition: &DraftDefinition,
    dec: &mut Decider,
) -> Result<(BTreeSet<FaceId>, Cell), Refusal> {
    let unsupported = |detail| Refusal::new("draft.unsupported-arrangement", detail);
    let [shoulder, end] = &source.rings;
    let origins = model.face_origins(source.wall).to_vec();
    let top_origins = model.face_origins(end.cap).to_vec();
    if refs.iter().any(|r| {
        origins
            .iter()
            .chain(&top_origins)
            .any(|origin| r.matches(origin))
    }) {
        return Err(unsupported("a selected boss needs a curved arrangement"));
    }
    let bores = preserved_bores(model, &source.bores, refs)?;
    let selected = source.skin.resolve_faces(refs, dec)?;
    let chosen = selected.iter().map(|i| source.planes[*i]).collect();
    if !source.skin.is_convex(dec)? {
        return Err(unsupported(
            "a preserved boss needs a convex planar envelope",
        ));
    }
    let top = model.face(end.cap);
    let (Surface::Cylinder(cylinder), Surface::Plane(plane)) = (
        model.geom().surface(model.face(source.wall).surface),
        model.geom().surface(top.surface),
    ) else {
        unreachable!("bossed sources keep a cylindrical wall and a planar top")
    };
    let mut plane = plane.clone();
    if top.sense == Sense::Reversed {
        plane.normal = plane.normal.scaled(&Real::from_i64(-1));
    }
    let boss = Boss {
        cylinder: cylinder.clone(),
        origins,
        top: plane,
        top_origins,
    };
    let cap = bossed::certify_footprint(
        source.skin.patches.iter().map(|patch| &patch.plane),
        &boss,
        dec,
    )?;
    if source.planes[cap] != shoulder.cap {
        return Err(unsupported("a boss ring lost its cap support"));
    }
    if selected.contains(&cap) {
        return Err(unsupported("a selected shoulder moves the boss's ring"));
    }
    if !bores.is_empty() {
        let cylinders: Vec<_> = bores.iter().map(|bore| &bore.cylinder).collect();
        let caps = bored::certify_bores(
            source.skin.patches.iter().map(|patch| &patch.plane),
            &cylinders,
            dec,
        )?;
        if caps.iter().any(|cap| selected.contains(cap)) {
            return Err(unsupported("a selected bore cap moves the cap-hole trim"));
        }
    }
    let outer = convex_cell(&source.skin, &selected, definition, dec)?;
    let arrange = if source.through {
        BossedCell::through
    } else {
        BossedCell::new
    };
    let cell = arrange(outer, boss, bores, definition, dec)?;
    let bound = match &cell.bored {
        Some(bored) => bind_bores(
            model,
            &source.bores,
            bored,
            source.through.then_some(end.cap),
        )?,
        None => Vec::new(),
    };
    Ok((
        chosen,
        Cell::Bossed(Box::new(cell), Box::new(source.rings.clone()), bound),
    ))
}

fn ring_edge(model: &mut Model, ring: &BoreRing) -> EdgeId {
    let curve = model.geom_mut().add_curve(ring.curve.clone());
    model.add_edge(Edge {
        curve,
        sense: ring.edge_sense,
        start: None,
        end: None,
        tolerance: None,
    })
}

/// Each bore's wall, its rings as holes in the two caps, and any cone between the
/// wall and one of them, joined to the wall by one shared ring.
fn bore_faces(
    model: &mut Model,
    bores: &[Bore],
    head: Option<&Head>,
    bound: &[BoundBore],
) -> (Vec<HolePath>, Vec<WallFace>) {
    let mut holes = Vec::with_capacity(2 * bound.len());
    let mut walls = Vec::with_capacity(bound.len() + 1);
    for (bore, bound) in bores.iter().zip(bound) {
        let mut paths = Vec::with_capacity(2);
        let mut cone_paths = Vec::with_capacity(2);
        for (ring, support) in &bound.rings {
            let edge = ring_edge(model, ring);
            holes.push((*support, vec![(edge, ring.cap_sense)]));
            let opened = bound.head.as_ref().is_some_and(|h| h.mouth == ring.cap);
            let path = if opened { &mut cone_paths } else { &mut paths };
            path.push(vec![(edge, ring.wall_sense)]);
        }
        if let Some(BoundHead { seam, .. }) = &bound.head {
            let edge = ring_edge(model, seam);
            paths.push(vec![(edge, seam.wall_sense)]);
            cone_paths.push(vec![(edge, seam.cap_sense)]);
        }
        walls.push((
            Surface::Cylinder(bore.cylinder.clone()),
            bound.sense,
            paths,
            bore.origins.clone(),
        ));
        if let (Some(head), Some(bound)) = (head, &bound.head) {
            walls.push((
                Surface::Cone(head.cone.clone()),
                bound.sense,
                cone_paths,
                head.origins.clone(),
            ));
        }
    }
    (holes, walls)
}

fn assemble_bossed(
    model: &mut Model,
    cell: &BossedCell,
    rings: &[BoreRing; 2],
    bound: &[BoundBore],
) -> BodyId {
    let [lower, upper] = rings.each_ref().map(|ring| ring_edge(model, ring));
    let [shoulder, end] = rings;
    let boss = &cell.boss;
    let bores = cell.bored.as_ref().map_or(&[][..], |bored| &bored.bores);
    let (mut holes, bore_walls) = bore_faces(model, bores, None, bound);
    let mut wires = vec![vec![(upper, end.cap_sense)]];
    wires.extend(
        holes
            .iter()
            .filter(|(cap, _)| cap.is_none())
            .map(|(_, hole)| hole.clone()),
    );
    let mut walls = vec![
        (
            Surface::Cylinder(boss.cylinder.clone()),
            Sense::Same,
            vec![
                vec![(lower, shoulder.wall_sense)],
                vec![(upper, end.wall_sense)],
            ],
            boss.origins.clone(),
        ),
        (
            Surface::Plane(boss.top.clone()),
            Sense::Same,
            wires,
            boss.top_origins.clone(),
        ),
    ];
    walls.extend(bore_walls);
    holes.push((Some(cell.shoulder), vec![(lower, shoulder.cap_sense)]));
    assemble(model, &cell.outer, &holes, walls)
}

fn assemble_bored(
    model: &mut Model,
    cell: &BoredCell,
    bound: &[BoundBore],
    openings: &[openings::Opening],
) -> BodyId {
    let head = cell.head.as_ref().map(|(head, _)| head);
    let (mut holes, mut walls) = bore_faces(model, &cell.bores, head, bound);
    for opening in openings {
        openings::append(model, opening, &bound[0], &mut holes, &mut walls);
    }
    assemble(model, &cell.outer, &holes, walls)
}

fn assemble_polyhedral(
    model: &mut Model,
    cell: &Polyhedron,
    dec: &mut Decider,
) -> Result<BodyId, Refusal> {
    let vertices: Vec<_> = cell
        .vertices
        .iter()
        .map(|point| {
            let point = model
                .geom_mut()
                .add_point(PointDef::Explicit(point.clone()));
            model.add_vertex(Vertex {
                point,
                tolerance: None,
            })
        })
        .collect();
    let mut carriers = BTreeMap::<_, BTreeSet<_>>::new();
    for face in &cell.faces {
        for cycle in &face.loops {
            for i in 0..cycle.len() {
                catallax_numbers::tick();
                let (a, b) = (cycle[i], cycle[(i + 1) % cycle.len()]);
                carriers
                    .entry((a.min(b), a.max(b)))
                    .or_default()
                    .insert(face.support);
            }
        }
    }
    let mut edges = BTreeMap::new();
    let mut lines = BTreeMap::new();
    let mut faces = Vec::new();
    for face in &cell.faces {
        let mut paths = Vec::new();
        for cycle in &face.loops {
            let mut path = Vec::with_capacity(cycle.len());
            for i in 0..cycle.len() {
                catallax_numbers::tick();
                let (a, b) = (cycle[i], cycle[(i + 1) % cycle.len()]);
                let pair = (a.min(b), a.max(b));
                let edge = if let Some(edge) = edges.get(&pair) {
                    *edge
                } else {
                    let line = Vec::from_iter(carriers[&pair].iter().copied());
                    let curve = model.geom_mut().add_curve(Curve::Line(Line {
                        origin: cell.vertices[pair.0].clone(),
                        dir: edge_direction(cell, pair, &line, dec)?,
                    }));
                    // Distinct carriers that share a segment share only its line.
                    if let [first, second] = line.as_slice()
                        && let Some(known) = lines.insert((*first, *second), curve)
                    {
                        model.geom_mut().record_fact(Fact {
                            kind: FactKind::Coincident,
                            a: GeomKey::Curve(known),
                            b: GeomKey::Curve(curve),
                            at: None,
                            origin: FactOrigin::Construction("draft.polyhedron-edge"),
                        });
                    }
                    let edge = model.add_edge(Edge {
                        curve,
                        sense: Sense::Same,
                        start: Some(vertices[pair.0]),
                        end: Some(vertices[pair.1]),
                        tolerance: None,
                    });
                    edges.insert(pair, edge);
                    edge
                };
                path.push((edge, if a < b { Sense::Same } else { Sense::Reversed }));
            }
            paths.push(path);
        }
        faces.push(crate::extrude::face(
            model,
            Surface::Plane(cell.plane(face)),
            Sense::Same,
            paths,
            None,
            face.origins.clone(),
        ));
    }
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

/// The cross product of an edge's two carriers keeps their exact zero components,
/// which a difference of its constructed end points would have to prove.
fn edge_direction(
    cell: &Polyhedron,
    (start, end): (usize, usize),
    carriers: &[usize],
    dec: &mut Decider,
) -> Result<Vector3, Refusal> {
    let chord = cell.vertices[end].minus(&cell.vertices[start]);
    let [first, second] = carriers else {
        return Ok(chord);
    };
    let line = cell.planes[*first]
        .normal
        .cross(&cell.planes[*second].normal);
    Ok(match crate::draft::sign(&line.dot(&chord), dec)? {
        catallax_numbers::Sign::Negative => line.scaled(&Real::from_i64(-1)),
        _ => line,
    })
}

type HolePath = (Option<usize>, Vec<(EdgeId, Sense)>);
type WallFace = (Surface, Sense, Vec<Vec<(EdgeId, Sense)>>, Vec<Origin>);

fn assemble(
    model: &mut Model,
    cell: &PlanarCell,
    holes: &[HolePath],
    walls: Vec<WallFace>,
) -> BodyId {
    let vertices: Vec<_> = cell
        .vertices
        .iter()
        .map(|point| {
            let point = model
                .geom_mut()
                .add_point(PointDef::Explicit(point.clone()));
            model.add_vertex(Vertex {
                point,
                tolerance: None,
            })
        })
        .collect();
    let mut edges = BTreeMap::new();
    let mut faces = Vec::new();
    for (index, (support, cycle)) in cell.supports.iter().zip(&cell.cycles).enumerate() {
        if cycle.is_empty() {
            continue;
        }
        let mut path = Vec::with_capacity(cycle.len());
        for i in 0..cycle.len() {
            let (a, b) = (cycle[i], cycle[(i + 1) % cycle.len()]);
            let pair = (a.min(b), a.max(b));
            let edge = *edges.entry(pair).or_insert_with(|| {
                let curve = model.geom_mut().add_curve(Curve::Line(Line {
                    origin: cell.vertices[pair.0].clone(),
                    dir: cell.vertices[pair.1].minus(&cell.vertices[pair.0]),
                }));
                model.add_edge(Edge {
                    curve,
                    sense: Sense::Same,
                    start: Some(vertices[pair.0]),
                    end: Some(vertices[pair.1]),
                    tolerance: None,
                })
            });
            path.push((edge, if a < b { Sense::Same } else { Sense::Reversed }));
        }
        let mut paths = vec![path];
        paths.extend(
            holes
                .iter()
                .filter(|(cap, _)| *cap == Some(index))
                .map(|(_, hole)| hole.clone()),
        );
        faces.push(crate::extrude::face(
            model,
            Surface::Plane(support.plane.clone()),
            Sense::Same,
            paths,
            None,
            support.origins.clone(),
        ));
    }
    for (surface, sense, paths, origins) in walls {
        faces.push(crate::extrude::face(
            model, surface, sense, paths, None, origins,
        ));
    }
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

pub(crate) fn build(
    model: &mut Model,
    body: BodyId,
    refs: &[FaceRef],
    definition: &DraftDefinition,
    keep_regions: Option<&[catallax_recipe::Point3]>,
    step: &StepId,
    dec: &mut Decider,
) -> Result<(BodyId, Vec<ConsumedFace>, Rational), Refusal> {
    let source_faces = model.faces_of_body(body);
    // The boundaries that several parts may come from.
    let mut sources = Vec::new();
    let (chosen, mut components) = if !source_faces.is_empty()
        && source_faces.iter().all(|f| {
            matches!(
                model.geom().surface(model.face(*f).surface),
                Surface::Plane(_)
            )
        }) {
        let skin = planar_skin(model, &source_faces, &BTreeSet::new())?;
        let selected = skin.resolve_faces(refs, dec)?;
        let chosen = selected.iter().map(|i| source_faces[*i]).collect();
        sources = skin.boundaries();
        (chosen, planar(&skin, &selected, definition, dec)?)
    } else if let Some(source) = bored_source(model, &source_faces, dec)? {
        let (chosen, cell) = bored_cell(model, &source, refs, definition, dec)?;
        (chosen, vec![cell])
    } else if let Some(source) = bossed_source(model, &source_faces)? {
        let (chosen, cell) = bossed_cell(model, &source, refs, definition, dec)?;
        (chosen, vec![cell])
    } else {
        (selected(model, body, refs, dec)?, Vec::new())
    };
    let input = model.body(body).clone();
    if components.is_empty() && !source_faces.is_empty() {
        for lump in &input.lumps {
            let shells = &model.lump(*lump).shells;
            if shells.len() != 1 {
                return Err(Refusal::new(
                    "draft.unsupported-arrangement",
                    "mixed curved shells require oriented curved cells",
                ));
            }
            let faces = &model.shell(shells[0]).faces;
            components.push(round(model, faces, &chosen, definition, dec)?);
        }
    }
    if components.len() > 1
        && components.iter().any(|c| {
            matches!(
                c,
                Cell::Capped(_) | Cell::Annular(_) | Cell::Oblique(_) | Cell::ObliqueAnnular(_)
            )
        })
    {
        return Err(Refusal::new(
            "draft.unsupported-arrangement",
            "several plane-capped cylinders need a certified curved component arrangement",
        ));
    }
    for (i, component) in components.iter().enumerate() {
        let Cell::Round(a) = component else {
            continue;
        };
        for other in &components[..i] {
            if let Cell::Round(b) = other
                && !a.certified_disjoint(b, dec)?
            {
                return Err(Refusal::new(
                    "draft.unsupported-arrangement",
                    "intersecting round cells need reconstructed curved boundary patches",
                ));
            }
        }
    }
    let needs_maximal = components.iter().any(|c| matches!(c, Cell::Polyhedral(_)));
    let mut keep = vec![false; components.len()];
    if let Some(points) = keep_regions {
        for point in points {
            let [x, y, z] = point.0.each_ref().map(|n| n.value().clone().into());
            let point = Point3::new(x, y, z);
            let mut found = false;
            for (i, cell) in components.iter().enumerate() {
                if cell.contains_interior(&point, dec)? {
                    keep[i] = true;
                    found = true;
                }
            }
            if !found {
                return Err(Refusal::new(
                    "draft.invalid-keep-region",
                    "saved region point is on a boundary or outside all candidate material",
                ));
            }
        }
    } else {
        for (i, cell) in components.iter().enumerate() {
            keep[i] = cell.anchored(definition, dec)?;
        }
        let origins: Vec<BTreeSet<Origin>> = components.iter().map(Cell::origins).collect();
        keep = crate::draft::arrangement::retained(&keep, &origins, &sources)?;
    }
    let mut result = input;
    result.lumps.clear();
    let mut consumed = Vec::new();
    let by: Vec<_> = chosen
        .iter()
        .flat_map(|f| model.face_origins(*f).iter().cloned())
        .collect::<BTreeSet<_>>()
        .into_iter()
        .collect();
    let mut radius = Rational::zero();
    let mut surviving = BTreeSet::new();
    for (cell, keep) in components.into_iter().zip(keep) {
        if keep {
            surviving.extend(cell.origins());
        }
        if !keep {
            continue;
        }
        radius = radius.max(cell.radius(dec)?);
        let component = cell.assemble(model, dec)?;
        result.lumps.extend_from_slice(&model.body(component).lumps);
        result.marks.extend(&model.body(component).marks);
    }
    for face in source_faces {
        let source = model.face_origins(face);
        if source.iter().all(|o| !surviving.contains(o)) {
            consumed.push(ConsumedFace {
                step: step.clone(),
                source: source.to_vec(),
                by: by.clone(),
            });
        }
    }
    result.kind = if result.lumps.is_empty() {
        BodyKind::Empty
    } else {
        BodyKind::Solid
    };
    let result = model.add_body(result);
    let result = if needs_maximal {
        catallax_boolean::make_maximal(model, result, dec)?.value
    } else {
        result
    };
    let faults = model.check(result);
    if !faults.is_empty() {
        return Err(Refusal::new(
            "draft.invalid-topology",
            format!("{faults:?}"),
        ));
    }
    consumed.sort_by(|a, b| a.source.cmp(&b.source));
    consumed.dedup_by(|a, b| a.source == b.source);
    Ok((result, consumed, radius))
}
