//! Copies topology and remaps all defining geometry through an exact isometry,
//! or keeps it apart from listed replacements. Every copied vertex, edge and
//! face keeps its tolerance, unless the copy is made to give it another.

use crate::*;
use catallax_numbers::{Fact, FactKind, FactOrigin};
use catallax_recipe::{EdgeName, Origin};
use catallax_shapes::{
    Curve, CurveId, GeomKey, Isometry, Meet, MeetOf, Mover, PointDef, PointId, Position,
    SplineSupport, Surface, SurfaceId,
};
use std::collections::{BTreeMap, BTreeSet};

struct Copy<'a, F> {
    model: &'a mut Model,
    // `None` keeps every defining object not already listed in the maps below.
    mover: Option<Mover<'a>>,
    origin: F,
    surfaces: BTreeMap<SurfaceId, SurfaceId>,
    curves: BTreeMap<CurveId, CurveId>,
    points: BTreeMap<PointId, PointId>,
    vertices: BTreeMap<VertexId, VertexId>,
    edges: BTreeMap<EdgeId, EdgeId>,
    // Replaced edges whose replacement runs against the source edge.
    reversed: BTreeSet<EdgeId>,
    faces: BTreeMap<FaceId, FaceId>,
    // Curves, surfaces and edges the caller put in the place of others. What
    // was stored in the parameters of the others does not hold on them.
    replaced: Replaced,
    // Names that take the place of the source's own.
    names: Names,
    // Tolerances that take the place of the source's own.
    tolerances: Tolerances,
}

/// Source objects that a copy has others for.
#[derive(Default)]
struct Replaced {
    surfaces: BTreeSet<SurfaceId>,
    curves: BTreeSet<CurveId>,
    edges: BTreeSet<EdgeId>,
}

/// Names by source face and edge.
#[derive(Default)]
struct Names {
    faces: BTreeMap<FaceId, Vec<Origin>>,
    edges: BTreeMap<EdgeId, Vec<EdgeName>>,
}

/// Tolerances by source vertex and edge.
#[derive(Default)]
pub(crate) struct Tolerances {
    pub(crate) vertices: BTreeMap<VertexId, Tolerance>,
    pub(crate) edges: BTreeMap<EdgeId, Tolerance>,
}

/// A copy of a body, with the copy of each of its entities.
pub(crate) struct Copied {
    pub(crate) body: BodyId,
    pub(crate) vertices: BTreeMap<VertexId, VertexId>,
    pub(crate) edges: BTreeMap<EdgeId, EdgeId>,
    pub(crate) faces: BTreeMap<FaceId, FaceId>,
}

fn reverse(sense: Sense) -> Sense {
    match sense {
        Sense::Same => Sense::Reversed,
        Sense::Reversed => Sense::Same,
    }
}

impl<F: FnMut(&Origin) -> Origin> Copy<'_, F> {
    fn reversing(&self) -> bool {
        self.mover.as_ref().is_some_and(|m| m.map().reversing())
    }
    fn incidence(&mut self, a: GeomKey, b: GeomKey, mapped_a: GeomKey, mapped_b: GeomKey) {
        if (mapped_a, mapped_b) != (a, b)
            && self.model.geom().facts().holds(FactKind::Incident, a, b)
        {
            self.model.geom_mut().record_fact(Fact {
                kind: FactKind::Incident,
                a: mapped_a,
                b: mapped_b,
                at: None,
                origin: FactOrigin::Construction("topology.isometry"),
            });
        }
    }
    fn surface(&mut self, id: SurfaceId) -> SurfaceId {
        if let Some(mapped) = self.surfaces.get(&id) {
            return *mapped;
        }
        let Some(mover) = &mut self.mover else {
            return id;
        };
        let surface = mover.surface(self.model.geom().surface(id));
        let mapped = self.model.geom_mut().add_surface(surface);
        self.surfaces.insert(id, mapped);
        mapped
    }
    fn point(&mut self, id: PointId) -> PointId {
        if let Some(mapped) = self.points.get(&id) {
            return *mapped;
        }
        let Some(mover) = &self.mover else {
            return id;
        };
        let definition = self.model.geom().point(id).clone();
        let point = mover.map().apply_point(&self.model.geom().position(id));
        let definition = match definition {
            PointDef::Explicit(_) => PointDef::Explicit(point),
            PointDef::Meet(meet) => {
                let of = match meet.of {
                    MeetOf::Surfaces(ids) => {
                        MeetOf::Surfaces(ids.into_iter().map(|s| self.surface(s)).collect())
                    }
                    MeetOf::CurveSurface(c, s) => {
                        MeetOf::CurveSurface(self.curve(c), self.surface(s))
                    }
                    MeetOf::Curves(a, b) => MeetOf::Curves(self.curve(a), self.curve(b)),
                };
                PointDef::Meet(Meet {
                    of,
                    position: Position::Closed(point),
                })
            }
        };
        let mapped = self.model.geom_mut().add_point(definition);
        self.points.insert(id, mapped);
        mapped
    }
    fn curve(&mut self, id: CurveId) -> CurveId {
        if let Some(mapped) = self.curves.get(&id) {
            return *mapped;
        }
        let Some(mover) = &mut self.mover else {
            return id;
        };
        let curve = match mover.curve(self.model.geom().curve(id)) {
            Ok(curve) => curve,
            Err(mut c) => {
                c.surfaces = c.surfaces.map(|s| self.surface(s));
                if self.reversing() {
                    c.surfaces.swap(0, 1);
                }
                c.witness = self.point(c.witness);
                Curve::Intersection(c)
            }
        };
        let mapped = self.model.geom_mut().add_curve(curve);
        if self.model.geom().is_shared_sphere_ellipse(id) {
            self.model.geom_mut().mark_shared_sphere_ellipse(mapped);
        }
        self.curves.insert(id, mapped);
        mapped
    }
    fn vertex(&mut self, id: VertexId) -> VertexId {
        if let Some(mapped) = self.vertices.get(&id) {
            return *mapped;
        }
        let source = self.model.vertex(id).clone();
        let point = self.point(source.point);
        // An isometry keeps every distance, so a tolerance moves unchanged.
        let tolerance = self.tolerances.vertices.remove(&id).or(source.tolerance);
        let mapped = self.model.add_vertex(Vertex { point, tolerance });
        if let Some(key) = self.model.vertex_key(id).map(str::to_owned) {
            self.model.set_vertex_key(mapped, &key);
        }
        self.vertices.insert(id, mapped);
        mapped
    }
    fn edge(&mut self, id: EdgeId) -> EdgeId {
        if let Some(mapped) = self.edges.get(&id) {
            return *mapped;
        }
        let edge = self.model.edge(id).clone();
        let curve = self.curve(edge.curve);
        let start = edge.start.map(|v| self.vertex(v));
        let end = edge.end.map(|v| self.vertex(v));
        for (source, mapped) in edge.start.zip(start).into_iter().chain(edge.end.zip(end)) {
            self.incidence(
                GeomKey::Point(self.model.vertex(source).point),
                GeomKey::Curve(edge.curve),
                GeomKey::Point(self.model.vertex(mapped).point),
                GeomKey::Curve(curve),
            );
        }
        let tolerance = self.tolerances.edges.remove(&id).or(edge.tolerance);
        let mapped = self.model.add_edge(Edge {
            curve,
            sense: edge.sense,
            start,
            end,
            tolerance,
        });
        if !self.replaced.curves.contains(&edge.curve)
            && let Some(range) = self.model.edge_range(id).cloned()
        {
            self.model.store_edge_range(mapped, range);
        }
        if let Some(key) = self.model.edge_key(id).map(str::to_owned) {
            self.model.set_edge_key(mapped, &key);
        }
        let constructions = match self.names.edges.remove(&id) {
            Some(names) => names,
            None => self
                .model
                .edge_constructions(id)
                .iter()
                .filter_map(|name| {
                    let [a, b] = name.between();
                    EdgeName::new((self.origin)(a), (self.origin)(b)).ok()
                })
                .collect(),
        };
        self.model.record_edge_constructions(mapped, constructions);
        self.edges.insert(id, mapped);
        mapped
    }
    /// The copy of a trace for the image of the surface it is drawn on.
    fn trace(&self, id: CoedgeId, surface: SurfaceId) -> Option<Trace> {
        let edge = self.model.coedge(id).edge;
        if self.replaced.surfaces.contains(&surface)
            || self.replaced.edges.contains(&edge)
            || self.replaced.curves.contains(&self.model.edge(edge).curve)
        {
            return None;
        }
        let trace = self.model.trace(id)?;
        Some(match &self.mover {
            Some(mover) => trace.moved(self.model.geom().surface(surface), mover.map()),
            None => trace.clone(),
        })
    }
    /// Where the copy of a use starts and ends, as [`Self::trace`] has its path.
    fn ends(&self, id: CoedgeId, surface: SurfaceId) -> Option<UseEnds> {
        let edge = self.model.coedge(id).edge;
        if self.replaced.surfaces.contains(&surface)
            || self.replaced.edges.contains(&edge)
            || self.replaced.curves.contains(&self.model.edge(edge).curve)
        {
            return None;
        }
        let ends = self.model.use_ends(id)?.clone();
        Some(match &self.mover {
            Some(mover) => {
                crate::trace::moved_ends(ends, self.model.geom().surface(surface), mover.map())
            }
            None => ends,
        })
    }
    fn loop_(&mut self, id: LoopId, surface: SurfaceId) -> LoopId {
        let lp = self.model.loop_(id).clone();
        let lp = match lp {
            Loop::Vertex(v) => Loop::Vertex(self.vertex(v)),
            Loop::Coedges(mut ids) => {
                if self.reversing() {
                    ids.reverse();
                }
                Loop::Coedges(
                    ids.into_iter()
                        .map(|id| {
                            let coedge = self.model.coedge(id).clone();
                            let edge = self.edge(coedge.edge);
                            let sense = if self.reversing() != self.reversed.contains(&coedge.edge)
                            {
                                reverse(coedge.sense)
                            } else {
                                coedge.sense
                            };
                            let trace = self.trace(id, surface);
                            let ends = self.ends(id, surface);
                            let mapped = self.model.add_coedge(Coedge { edge, sense });
                            if let Some(trace) = trace {
                                self.model.store_trace(mapped, trace);
                            }
                            if let Some(ends) = ends {
                                self.model.set_use_ends(mapped, ends);
                            }
                            mapped
                        })
                        .collect(),
                )
            }
        };
        self.model.add_loop(lp)
    }
    fn face(&mut self, id: FaceId) -> FaceId {
        if let Some(mapped) = self.faces.get(&id) {
            return *mapped;
        }
        let face = self.model.face(id).clone();
        let origins = match self.names.faces.remove(&id) {
            Some(names) => names,
            None => self
                .model
                .face_origins(id)
                .iter()
                .map(&mut self.origin)
                .collect(),
        };
        let surface = self.surface(face.surface);
        let loops = face
            .loops
            .iter()
            .map(|l| self.loop_(*l, face.surface))
            .collect();
        for lp in &face.loops {
            match self.model.loop_(*lp).clone() {
                Loop::Vertex(v) => {
                    let point = self.model.vertex(v).point;
                    let mapped = self.point(point);
                    self.incidence(
                        GeomKey::Point(point),
                        GeomKey::Surface(face.surface),
                        GeomKey::Point(mapped),
                        GeomKey::Surface(surface),
                    );
                }
                Loop::Coedges(coedges) => {
                    for coedge in coedges {
                        let curve = self.model.edge(self.model.coedge(coedge).edge).curve;
                        let mapped = self.curve(curve);
                        self.incidence(
                            GeomKey::Curve(curve),
                            GeomKey::Surface(face.surface),
                            GeomKey::Curve(mapped),
                            GeomKey::Surface(surface),
                        );
                    }
                }
            }
        }
        // This band's normal follows its tensor chart, which reflection
        // reverses. Reverse the face sense to retain its material-outward side.
        let turns = match self.model.geom().surface(face.surface) {
            Surface::BSpline(
                SplineSupport::LinearFillet(_)
                | SplineSupport::BezierExtrusion(_)
                | SplineSupport::RationalPatch(_)
                | SplineSupport::RationalAtlas(_),
            ) => true,
            given @ Surface::Charted(_) => given.mirrored_parameters() == [false; 2],
            _ => false,
        };
        let sense = if self.reversing() && turns {
            reverse(face.sense)
        } else {
            face.sense
        };
        let mapped = self.model.add_named_face(
            Face {
                surface,
                sense,
                loops,
                tolerance: face.tolerance,
            },
            origins,
        );
        self.faces.insert(id, mapped);
        if let Some(key) = self.model.face_key(id).map(str::to_owned) {
            self.model.set_face_key(mapped, &key);
        }
        if let Some(cover) = self.model.face_chart_cover(id).map(<[FaceId]>::to_vec) {
            let cover: Vec<_> = cover.into_iter().map(|face| self.face(face)).collect();
            self.model.not_journaled("a chart expansion");
            self.model.face_expansions.insert(mapped, cover.into());
        }
        mapped
    }

    fn body(&mut self, body: BodyId) -> BodyId {
        let source = self.model.body(body).clone();
        self.model
            .read(|| crate::model::TopoRead::ChartExpansion(body));
        let expansion = self.model.chart_expansions.get(&body).cloned();
        let mut lumps = Vec::with_capacity(source.lumps.len());
        for lump in source.lumps {
            let ids = self.model.lump(lump).shells.clone();
            let mut shells = Vec::with_capacity(ids.len());
            for shell in ids {
                let ids = self.model.shell(shell).faces.clone();
                let faces = ids.into_iter().map(|face| self.face(face)).collect();
                shells.push(self.model.add_shell(Shell { faces }));
            }
            lumps.push(self.model.add_lump(Lump { shells }));
        }
        let wires = source
            .wires
            .into_iter()
            .map(|wire| {
                let coedges = wire
                    .coedges
                    .into_iter()
                    .map(|id| {
                        let coedge = self.model.coedge(id).clone();
                        let edge = self.edge(coedge.edge);
                        self.model.add_coedge(Coedge {
                            edge,
                            sense: coedge.sense,
                        })
                    })
                    .collect();
                crate::Wire { coedges }
            })
            .collect();
        let mapped = self.model.add_body(Body {
            kind: source.kind,
            lumps,
            wires,
            marks: source.marks,
        });
        if let Some(expansion) = expansion {
            let body = self.body(expansion.body);
            let faces = expansion
                .faces
                .iter()
                .map(|(cell, logical)| (self.faces[cell], self.faces[logical]))
                .collect();
            let edges = expansion
                .edges
                .iter()
                .map(|(logical, pieces)| {
                    (
                        self.edges[logical],
                        pieces
                            .iter()
                            .map(|(cell, forward)| (self.edges[cell], *forward))
                            .collect(),
                    )
                })
                .collect();
            self.model.not_journaled("a chart expansion");
            self.model.chart_expansions.insert(
                mapped,
                std::sync::Arc::new(crate::ChartExpansion {
                    body,
                    faces,
                    edges,
                    needs_cells: expansion.needs_cells,
                }),
            );
        }
        mapped
    }
}

/// Copies a body by an exact isometry and maps every face origin.
/// Source entities remain immutable; shared edges and defining objects stay shared
/// within the copy. Reflection reverses loop traversal but preserves outward normals.
///
/// A saddle blend takes its base along, because measurement reads it as that body
/// plus the band's exact change, and both move together.
pub fn transformed_body(
    model: &mut Model,
    body: BodyId,
    map: &Isometry,
    mut origin: impl FnMut(&Origin) -> Origin,
) -> BodyId {
    let saddle = model.faces_of_body(body).into_iter().any(|face| {
        matches!(
            model.geom().surface(model.face(face).surface),
            Surface::BSpline(SplineSupport::RollingSaddle(_) | SplineSupport::RollingSphere(_))
        )
    });
    let base = model.blend_base(body).filter(|_| saddle);
    let copy = copied(model, body, map, &mut origin);
    // A turn is kept, so that a question about two copies can leave out what
    // both share.
    if !crate::placement::keeps_axes(map) || model.placement(body).is_some() {
        model.record_placement(
            copy,
            crate::Placement {
                source: body,
                map: map.clone(),
            },
        );
    }
    if let Some(base) = base {
        let base = copied(model, base, map, &mut origin);
        model.record_blend_base(copy, base);
    }
    copy
}

fn copied(
    model: &mut Model,
    body: BodyId,
    map: &Isometry,
    origin: impl FnMut(&Origin) -> Origin,
) -> BodyId {
    model.body(body);
    let mut copy = Copy {
        model,
        mover: Some(Mover::new(map)),
        origin,
        surfaces: BTreeMap::new(),
        curves: BTreeMap::new(),
        points: BTreeMap::new(),
        vertices: BTreeMap::new(),
        edges: BTreeMap::new(),
        reversed: BTreeSet::new(),
        faces: BTreeMap::new(),
        replaced: Replaced::default(),
        names: Names::default(),
        tolerances: Tolerances::default(),
    };
    copy.body(body)
}

/// Copies a body with the listed surfaces, curves and points replaced, keeping
/// every other defining object, each face origin and each edge name. All
/// topology is new, so the source body is unchanged. The caller proves that
/// every replacement still meets what its source met: an incidence recorded
/// on a source pair is recorded again on its replacement.
pub fn substituted_body(
    model: &mut Model,
    body: BodyId,
    surfaces: BTreeMap<SurfaceId, SurfaceId>,
    curves: BTreeMap<CurveId, CurveId>,
    points: BTreeMap<PointId, PointId>,
) -> BodyId {
    model.body(body);
    let replaced = Replaced {
        surfaces: surfaces.keys().copied().collect(),
        curves: curves.keys().copied().collect(),
        edges: BTreeSet::new(),
    };
    let mut copy = Copy {
        model,
        mover: None,
        origin: Origin::clone,
        surfaces,
        curves,
        points,
        vertices: BTreeMap::new(),
        edges: BTreeMap::new(),
        reversed: BTreeSet::new(),
        faces: BTreeMap::new(),
        replaced,
        names: Names::default(),
        tolerances: Tolerances::default(),
    };
    copy.body(body)
}

/// Copies a body onto existing boundary entities. Each listed vertex and edge
/// of the source is replaced by the given existing one, and each listed curve
/// by its replacement, so the copy shares that boundary with another body.
/// Coedges on an edge in `reversed` run the other way, because its
/// replacement runs against it. Every other defining object, face origin and
/// edge name is kept, and the source body is unchanged. Returns the copy and
/// the copy of each source face.
///
/// The caller proves that each replacement is the same point set, with the
/// stated direction, as what it replaces. A body with a chart expansion is not
/// supported.
pub fn rejoined_body(
    model: &mut Model,
    body: BodyId,
    vertices: BTreeMap<VertexId, VertexId>,
    edges: BTreeMap<EdgeId, EdgeId>,
    reversed: BTreeSet<EdgeId>,
    curves: BTreeMap<CurveId, CurveId>,
) -> (BodyId, BTreeMap<FaceId, FaceId>) {
    assert!(
        model.chart_expansion(body).is_none(),
        "a rejoined copy keeps no chart expansion"
    );
    let replaced = Replaced {
        surfaces: BTreeSet::new(),
        curves: curves.keys().copied().collect(),
        edges: edges.keys().copied().collect(),
    };
    let mut copy = Copy {
        model,
        mover: None,
        origin: Origin::clone,
        surfaces: BTreeMap::new(),
        curves,
        points: BTreeMap::new(),
        vertices,
        edges,
        reversed,
        faces: BTreeMap::new(),
        replaced,
        names: Names::default(),
        tolerances: Tolerances::default(),
    };
    let copied = copy.body(body);
    (copied, copy.faces)
}

/// Copies a body and gives the listed vertices and edges these tolerances in
/// place of their own. Every defining object, range, trace, face origin and edge
/// name is kept, and the source body is unchanged.
///
/// The caller has measured what each tolerance speaks of.
pub(crate) fn toleranced_body(model: &mut Model, body: BodyId, tolerances: Tolerances) -> Copied {
    model.body(body);
    let mut copy = Copy {
        model,
        mover: None,
        origin: Origin::clone,
        surfaces: BTreeMap::new(),
        curves: BTreeMap::new(),
        points: BTreeMap::new(),
        vertices: BTreeMap::new(),
        edges: BTreeMap::new(),
        reversed: BTreeSet::new(),
        faces: BTreeMap::new(),
        replaced: Replaced::default(),
        names: Names::default(),
        tolerances,
    };
    let body = copy.body(body);
    Copied {
        body,
        vertices: copy.vertices,
        edges: copy.edges,
        faces: copy.faces,
    }
}

/// The faces and the edges of one body with those in the same places of another
/// that is a moved copy of the same body. `reversed` says that the loops of the two
/// run opposite ways.
pub fn counterparts(
    model: &Model,
    from: BodyId,
    to: BodyId,
    reversed: bool,
) -> (BTreeMap<FaceId, FaceId>, BTreeMap<EdgeId, EdgeId>) {
    let mut faces = BTreeMap::new();
    let mut edges = BTreeMap::new();
    let pairs = model.faces_of_body(from).into_iter();
    for (a, b) in pairs.zip(model.faces_of_body(to)) {
        faces.insert(a, b);
        for (p, q) in model.face(a).loops.iter().zip(&model.face(b).loops) {
            let (Loop::Coedges(p), Loop::Coedges(q)) = (model.loop_(*p), model.loop_(*q)) else {
                continue;
            };
            let last = q.len().saturating_sub(1);
            for (i, coedge) in p.iter().enumerate() {
                if let Some(other) = q.get(if reversed { last - i } else { i }) {
                    edges.insert(model.coedge(*coedge).edge, model.coedge(*other).edge);
                }
            }
        }
    }
    (faces, edges)
}

/// A moved copy of a source body that keeps the names of `named`, itself a copy of
/// the same source whose loops run the other way when the flag says so.
pub(crate) fn placed_copy(
    model: &mut Model,
    (source, map): (BodyId, &Isometry),
    (named, reversed): (BodyId, bool),
) -> BodyId {
    let (faces, edges) = counterparts(model, source, named, reversed);
    let names = Names {
        faces: faces
            .into_iter()
            .map(|(own, face)| (own, model.face_origins(face).to_vec()))
            .collect(),
        edges: edges
            .into_iter()
            .map(|(own, edge)| (own, model.edge_constructions(edge).to_vec()))
            .collect(),
    };
    let mut copy = Copy {
        model,
        mover: Some(Mover::new(map)),
        origin: Origin::clone,
        surfaces: BTreeMap::new(),
        curves: BTreeMap::new(),
        points: BTreeMap::new(),
        vertices: BTreeMap::new(),
        edges: BTreeMap::new(),
        reversed: BTreeSet::new(),
        faces: BTreeMap::new(),
        replaced: Replaced::default(),
        names,
        tolerances: Tolerances::default(),
    };
    copy.body(source)
}
