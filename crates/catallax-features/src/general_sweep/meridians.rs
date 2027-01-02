//! Meridian cuts of a cylinder face that has no single sheet of parameters.
//!
//! The numerical B-rep lays the trims of every face out in one sheet of its
//! surface's parameters. A plain band between two rings gets one seam from
//! the embedding. A cylinder face with rings and further loops, such as a
//! boss wall around a thread of several turns, has no straight seam: a path
//! from ring to ring has to follow the thread round. Two meridian cuts through
//! vertices the face already has divide it into pieces that each span less
//! than a turn, and divide its rings with them. Every decision is an exact
//! sign of rational arithmetic on the face's own points.

use catallax_numbers::{
    Decider, Fact, FactKind, FactOrigin, Outcome, Real, Refusal, Sign, StrictSign,
};
use catallax_shapes::{
    Curve, CurveId, Cylinder, GeomKey, Line, Point3, PointDef, Surface, Vector3,
};
use catallax_topology::{
    Body, BodyId, BodyKind, Coedge, Edge, EdgeId, Face, FaceId, Loop, Lump, Model, Sense, Shell,
    Vertex, VertexId,
};
use std::collections::BTreeMap;

fn refusal(detail: &str) -> Refusal {
    Refusal::new("sweep.meridian-cut", detail)
}

/// Records an incidence that holds by the cut's own construction.
fn incident(model: &mut Model, a: GeomKey, b: GeomKey) {
    model.geom_mut().record_fact(Fact {
        kind: FactKind::Incident,
        a,
        b,
        at: None,
        origin: FactOrigin::Construction("meridian cut"),
    });
}

fn sign(value: &Real, dec: &mut Decider) -> Result<Sign, Refusal> {
    match dec.sign(value) {
        Outcome::Proven(StrictSign::Positive) => Ok(Sign::Positive),
        Outcome::Proven(StrictSign::Negative) => Ok(Sign::Negative),
        Outcome::ProvenCoincident(_) => Ok(Sign::Zero),
        Outcome::NotExact(error) => Err(Refusal::from(error)),
        Outcome::Refused(error) => Err(error),
    }
}

/// One directed use of an edge with the face on its left.
#[derive(Clone, Copy, PartialEq, Eq)]
struct Half {
    edge: EdgeId,
    sense: Sense,
}

fn ends(model: &Model, half: Half) -> Option<[VertexId; 2]> {
    let edge = model.edge(half.edge);
    let (start, end) = (edge.start?, edge.end?);
    Some(if half.sense == Sense::Same {
        [start, end]
    } else {
        [end, start]
    })
}

fn place(model: &Model, vertex: VertexId) -> Point3 {
    model.geom().position(model.vertex(vertex).point)
}

/// The directions of travel where a half leaves its first vertex and where
/// it arrives at its last.
fn directions(model: &Model, half: Half) -> Result<[Vector3; 2], Refusal> {
    let edge = model.edge(half.edge);
    let [from, to] = ends(model, half).ok_or_else(|| refusal("a cut face keeps a ring"))?;
    let forward = edge.sense == half.sense;
    match model.geom().curve(edge.curve) {
        Curve::Line(_) => {
            let along = place(model, to).minus(&place(model, from));
            Ok([along.clone(), along])
        }
        Curve::Circle(circle) => {
            let turn = |at: VertexId| {
                let natural = circle.normal.cross(&place(model, at).minus(&circle.center));
                if forward {
                    natural
                } else {
                    natural.scaled(&Real::from_i64(-1))
                }
            };
            Ok([turn(from), turn(to)])
        }
        Curve::BSpline(curve) => {
            let controls: Vec<&Point3> = curve.controls().collect();
            let last = controls.len() - 1;
            if last == 0 {
                return Err(refusal("a boundary spline has one control"));
            }
            Ok(if forward {
                [
                    controls[1].minus(controls[0]),
                    controls[last].minus(controls[last - 1]),
                ]
            } else {
                [
                    controls[last - 1].minus(controls[last]),
                    controls[0].minus(controls[1]),
                ]
            })
        }
        _ => Err(refusal("a boundary curve of this kind is not cut")),
    }
}

struct Frame<'a> {
    cylinder: &'a Cylinder,
}

impl Frame<'_> {
    /// The part of the vector from the axis to a point that is square to the axis.
    fn radial(&self, point: &Point3) -> Vector3 {
        let from = point.minus(&self.cylinder.origin);
        let along = &from.dot(&self.cylinder.axis) / &self.cylinder.axis.norm_squared();
        from.minus(&self.cylinder.axis.scaled(&along))
    }
    fn height(&self, point: &Point3) -> Real {
        point.minus(&self.cylinder.origin).dot(&self.cylinder.axis)
    }
}

/// A meridian through one vertex: the half plane from the axis through it.
struct Meridian {
    /// From the axis to the vertex.
    out: Vector3,
    /// Normal of the plane.
    normal: Vector3,
}

impl Meridian {
    fn new(frame: &Frame<'_>, through: &Point3) -> Self {
        let out = frame.radial(through);
        Self {
            normal: frame.cylinder.axis.cross(&out),
            out,
        }
    }
    fn side(&self, frame: &Frame<'_>, point: &Point3, dec: &mut Decider) -> Result<Sign, Refusal> {
        sign(&self.normal.dot(&point.minus(&frame.cylinder.origin)), dec)
    }
    fn ahead(&self, frame: &Frame<'_>, point: &Point3, dec: &mut Decider) -> Result<Sign, Refusal> {
        sign(&self.out.dot(&point.minus(&frame.cylinder.origin)), dec)
    }
    fn holds(&self, frame: &Frame<'_>, point: &Point3, dec: &mut Decider) -> Result<bool, Refusal> {
        Ok(self.side(frame, point, dec)? == Sign::Zero
            && self.ahead(frame, point, dec)? == Sign::Positive)
    }

    /// Whether the edge meets the meridian at its vertices only.
    fn clears(
        &self,
        model: &Model,
        frame: &Frame<'_>,
        curve: CurveId,
        ends: [VertexId; 2],
        dec: &mut Decider,
    ) -> Result<bool, Refusal> {
        let controls: Vec<Point3> = match model.geom().curve(curve) {
            Curve::Line(_) => ends.iter().map(|vertex| place(model, *vertex)).collect(),
            Curve::BSpline(spline) => spline.controls().cloned().collect(),
            _ => return Ok(false),
        };
        let mut sides = Vec::with_capacity(controls.len());
        for control in &controls {
            sides.push(self.side(frame, control, dec)?);
        }
        let last = sides.len() - 1;
        // The controls strictly between the ends, and an end that is off the
        // plane, must all lie on one side: then the curve, which stays in the
        // hull of its controls, meets the plane at its ends at most.
        let mut seen = None;
        let mut crossing = false;
        for (index, side) in sides.iter().enumerate() {
            let end = index == 0 || index == last;
            match (*side, seen) {
                (Sign::Zero, _) if end => {}
                (Sign::Zero, _) => crossing = true,
                (side, None) => seen = Some(side),
                (side, Some(old)) if side != old => crossing = true,
                _ => {}
            }
        }
        if seen.is_none() {
            // The whole edge lies in the plane: on this meridian or opposite it.
            for control in &controls {
                if self.ahead(frame, control, dec)? != Sign::Negative {
                    return Ok(false);
                }
            }
            return Ok(true);
        }
        if !crossing {
            return Ok(true);
        }
        // It may cross the plane, but only on the far side of the axis.
        for control in &controls {
            if self.ahead(frame, control, dec)? != Sign::Negative {
                return Ok(false);
            }
        }
        Ok(true)
    }
}

/// A place where a meridian meets the face's boundary.
#[derive(Clone)]
struct Crossing {
    height: Real,
    vertex: VertexId,
    /// Whether the boundary passes from one side of the meridian to the other.
    passes: bool,
}

fn order(a: &Real, b: &Real, dec: &mut Decider) -> Result<std::cmp::Ordering, Refusal> {
    Ok(match sign(&(a - b), dec)? {
        Sign::Negative => std::cmp::Ordering::Less,
        Sign::Zero => std::cmp::Ordering::Equal,
        Sign::Positive => std::cmp::Ordering::Greater,
    })
}

fn is_ring(model: &Model, edge: EdgeId) -> bool {
    let edge = model.edge(edge);
    edge.start.is_none()
        && edge.end.is_none()
        && matches!(model.geom().curve(edge.curve), Curve::Circle(_))
}

fn needs_cut(model: &Model, face: FaceId) -> bool {
    let face = model.face(face);
    matches!(model.geom().surface(face.surface), Surface::Cylinder(_))
        && face.loops.len() >= 3
        && face.loops.iter().any(|id| {
            matches!(model.loop_(*id), Loop::Coedges(uses)
                if matches!(uses.as_slice(), [only] if is_ring(model, model.coedge(*only).edge)))
        })
}

/// The pieces of one face, and the two arcs that now stand for each ring.
fn cut_face(
    model: &mut Model,
    face: FaceId,
    rings: &mut BTreeMap<EdgeId, [EdgeId; 2]>,
    dec: &mut Decider,
) -> Result<Vec<FaceId>, Refusal> {
    let definition = model.face(face).clone();
    let Surface::Cylinder(cylinder) = model.geom().surface(definition.surface).clone() else {
        unreachable!("checked by needs_cut");
    };
    let frame = Frame {
        cylinder: &cylinder,
    };
    let mut halves: Vec<Half> = Vec::new();
    let mut ring_uses: Vec<Half> = Vec::new();
    for id in &definition.loops {
        let Loop::Coedges(uses) = model.loop_(*id) else {
            return Err(refusal("a face with a vertex loop is not cut"));
        };
        for id in uses {
            let coedge = model.coedge(*id);
            let half = Half {
                edge: coedge.edge,
                sense: coedge.sense,
            };
            if is_ring(model, coedge.edge) {
                if rings.contains_key(&coedge.edge) {
                    return Err(refusal("two cut faces share a ring"));
                }
                ring_uses.push(half);
            } else if ends(model, half).is_some() {
                halves.push(half);
            } else {
                return Err(refusal(
                    "a closed boundary edge other than a ring is not cut",
                ));
            }
        }
    }
    // The vertices of the loops, in loop order, each once.
    let mut vertices: Vec<VertexId> = Vec::new();
    for half in &halves {
        let [from, _] = ends(model, *half).expect("checked above");
        if !vertices.contains(&from) {
            vertices.push(from);
        }
    }
    let clear = |model: &Model, meridian: &Meridian, dec: &mut Decider| -> Result<bool, Refusal> {
        for half in &halves {
            dec.charge_work(1)?;
            let edge = model.edge(half.edge);
            let ends = [edge.start.expect("checked"), edge.end.expect("checked")];
            if !meridian.clears(model, &frame, edge.curve, ends, dec)? {
                return Ok(false);
            }
        }
        Ok(true)
    };
    // The first meridian that clears the edges, then the clear one most
    // nearly opposite it.
    let mut first: Option<(VertexId, Meridian)> = None;
    for &vertex in &vertices {
        let meridian = Meridian::new(&frame, &place(model, vertex));
        if clear(model, &meridian, dec)? {
            first = Some((vertex, meridian));
            break;
        }
    }
    let Some((_, first)) = first else {
        return Err(refusal(
            "no meridian through a vertex clears the face's edges",
        ));
    };
    let mut second: Option<(Real, Meridian)> = None;
    for &vertex in &vertices {
        let at = place(model, vertex);
        if first.ahead(&frame, &at, dec)? != Sign::Negative {
            continue;
        }
        let reach = first.out.dot(&at.minus(&cylinder.origin));
        if let Some((best, _)) = &second
            && order(&reach, best, dec)? != std::cmp::Ordering::Less
        {
            continue;
        }
        let meridian = Meridian::new(&frame, &at);
        if clear(model, &meridian, dec)? {
            second = Some((reach, meridian));
        }
    }
    let Some((_, second)) = second else {
        return Err(refusal("no second meridian clears the face's edges"));
    };
    // Where each meridian meets the boundary, from the lowest up.
    let mut cut_edges: Vec<EdgeId> = Vec::new();
    let mut ring_points: Vec<[VertexId; 2]> = Vec::new();
    for half in &ring_uses {
        let Curve::Circle(circle) = model.geom().curve(model.edge(half.edge).curve).clone() else {
            unreachable!("a ring is a circle");
        };
        let mut pair = Vec::with_capacity(2);
        for meridian in [&first, &second] {
            // The centre moved out by the cylinder's radius, square to the axis.
            let point = model
                .geom_mut()
                .add_point(PointDef::Explicit(circle.center.plus(&meridian.out)));
            let ring = model.edge(half.edge).curve;
            incident(model, GeomKey::Point(point), GeomKey::Curve(ring));
            pair.push(model.add_vertex(Vertex {
                point,
                tolerance: None,
            }));
        }
        ring_points.push([pair[0], pair[1]]);
    }
    for (which, meridian) in [&first, &second].into_iter().enumerate() {
        let mut crossings: Vec<Crossing> = Vec::new();
        for points in &ring_points {
            crossings.push(Crossing {
                height: frame.height(&place(model, points[which])),
                vertex: points[which],
                passes: true,
            });
        }
        for &vertex in &vertices {
            let at = place(model, vertex);
            if !meridian.holds(&frame, &at, dec)? {
                continue;
            }
            // The side of the meridian on which the boundary arrives and leaves.
            let mut sides = Vec::with_capacity(2);
            for half in &halves {
                catallax_numbers::tick();
                let [from, to] = ends(model, *half).expect("checked");
                let toward = if to == vertex {
                    directions(model, *half)?[1].scaled(&Real::from_i64(-1))
                } else if from == vertex {
                    directions(model, *half)?[0].clone()
                } else {
                    continue;
                };
                sides.push(sign(&meridian.normal.dot(&toward), dec)?);
            }
            let [a, b] = sides.as_slice() else {
                return Err(refusal("a boundary vertex has other than two uses"));
            };
            if *a == Sign::Zero || *b == Sign::Zero {
                return Err(refusal("the boundary runs along a meridian at a vertex"));
            }
            crossings.push(Crossing {
                height: frame.height(&at),
                vertex,
                passes: a != b,
            });
        }
        let mut sorted: Vec<Crossing> = Vec::with_capacity(crossings.len());
        for crossing in crossings {
            let mut index = sorted.len();
            for (i, other) in sorted.iter().enumerate() {
                catallax_numbers::tick();
                match order(&crossing.height, &other.height, dec)? {
                    std::cmp::Ordering::Less => {
                        index = i;
                        break;
                    }
                    std::cmp::Ordering::Equal => {
                        return Err(refusal("two boundary points share a place on a meridian"));
                    }
                    std::cmp::Ordering::Greater => {}
                }
            }
            sorted.insert(index, crossing);
        }
        let mut inside = false;
        for pair in sorted.windows(2) {
            if pair[0].passes {
                inside = !inside;
            }
            if !inside {
                continue;
            }
            let (from, to) = (place(model, pair[0].vertex), place(model, pair[1].vertex));
            let curve = model.geom_mut().add_curve(Curve::Line(Line::new(
                from.clone(),
                to.minus(&from),
                dec,
            )?));
            // A line through two points of one generator is that generator.
            incident(
                model,
                GeomKey::Curve(curve),
                GeomKey::Surface(definition.surface),
            );
            for end in [pair[0].vertex, pair[1].vertex] {
                catallax_numbers::tick();
                let point = model.vertex(end).point;
                incident(model, GeomKey::Point(point), GeomKey::Curve(curve));
            }
            cut_edges.push(model.add_edge(Edge {
                curve,
                sense: Sense::Same,
                start: Some(pair[0].vertex),
                end: Some(pair[1].vertex),
                tolerance: None,
            }));
        }
        if sorted.last().is_some_and(|last| last.passes) {
            inside = !inside;
        }
        if inside {
            return Err(refusal("a meridian leaves the face without a boundary"));
        }
    }
    // Each ring becomes two arcs between its two meridian points.
    for (half, points) in ring_uses.iter().zip(&ring_points) {
        let edge = model.edge(half.edge).clone();
        let arcs = [[points[0], points[1]], [points[1], points[0]]].map(|[start, end]| {
            model.add_edge(Edge {
                start: Some(start),
                end: Some(end),
                ..edge.clone()
            })
        });
        rings.insert(half.edge, arcs);
        for arc in arcs {
            halves.push(Half {
                edge: arc,
                sense: half.sense,
            });
        }
    }
    let boundary = halves.len();
    for &edge in &cut_edges {
        halves.push(Half {
            edge,
            sense: Sense::Same,
        });
        halves.push(Half {
            edge,
            sense: Sense::Reversed,
        });
    }
    // Walk the pieces: at the end of each half, take the half that leaves
    // first when turning clockwise from the way back, as seen from the side
    // the face's normal points to. That keeps the piece on the left.
    let mut leaving: BTreeMap<VertexId, Vec<usize>> = BTreeMap::new();
    for (index, half) in halves.iter().enumerate() {
        let [from, _] = ends(model, *half).expect("every half now has two ends");
        leaving.entry(from).or_default().push(index);
    }
    let outward = if definition.sense == Sense::Same {
        1
    } else {
        -1
    };
    let mut next = Vec::with_capacity(halves.len());
    for half in &halves {
        dec.charge_work(1)?;
        let [_, to] = ends(model, *half).expect("every half now has two ends");
        let back = directions(model, *half)?[1].scaled(&Real::from_i64(-1));
        let normal = frame
            .radial(&place(model, to))
            .scaled(&Real::from_i64(outward));
        // Counter-clockwise angle from the way back, as a class and a vector.
        let mut best: Option<(u8, Vector3, usize)> = None;
        for &candidate in leaving.get(&to).map(Vec::as_slice).unwrap_or(&[]) {
            let along = directions(model, halves[candidate])?[0].clone();
            let turn = sign(&back.cross(&along).dot(&normal), dec)?;
            let class = match (turn, sign(&back.dot(&along), dec)?) {
                (Sign::Positive, _) => 1,
                (Sign::Zero, Sign::Negative) => 2,
                (Sign::Negative, _) => 3,
                (Sign::Zero, _) => 0,
            };
            let better = match &best {
                None => true,
                Some((old, _, _)) if class != *old => class > *old,
                Some((_, old, _)) => match sign(&old.cross(&along).dot(&normal), dec)? {
                    Sign::Positive => true,
                    Sign::Negative => false,
                    Sign::Zero => {
                        return Err(refusal("two boundary edges leave a vertex together"));
                    }
                },
            };
            if better {
                best = Some((class, along, candidate));
            }
        }
        let Some((_, _, chosen)) = best else {
            return Err(refusal("a boundary walk has nowhere to go"));
        };
        next.push(chosen);
    }
    let origins = model.face_origins(face).to_vec();
    let mut visited = vec![false; halves.len()];
    let mut pieces = Vec::new();
    for seed in 0..halves.len() {
        if visited[seed] {
            continue;
        }
        let mut walk = Vec::new();
        let mut cut = false;
        let mut at = seed;
        while !visited[at] {
            catallax_numbers::tick();
            visited[at] = true;
            cut |= at >= boundary;
            walk.push(model.add_coedge(Coedge {
                edge: halves[at].edge,
                sense: halves[at].sense,
            }));
            at = next[at];
        }
        if at != seed {
            return Err(refusal("a boundary walk does not close"));
        }
        if !cut {
            return Err(refusal("a loop of the face meets neither meridian"));
        }
        let boundary = model.add_loop(Loop::Coedges(walk));
        pieces.push(model.add_named_face(
            Face {
                loops: vec![boundary],
                ..definition.clone()
            },
            origins.clone(),
        ));
    }
    Ok(pieces)
}

/// The body with every cylinder face of rings and further loops cut along
/// two meridians, or the body itself when it has no such face.
pub(super) fn split(model: &mut Model, body: BodyId, dec: &mut Decider) -> Result<BodyId, Refusal> {
    let faces = model.faces_of_body(body);
    if !faces.iter().any(|face| needs_cut(model, *face)) {
        return Ok(body);
    }
    let [lump] = model.body(body).lumps.as_slice() else {
        return Ok(body);
    };
    let [shell] = model.lump(*lump).shells.as_slice() else {
        return Ok(body);
    };
    let order = model.shell(*shell).faces.clone();
    let mut rings = BTreeMap::new();
    let mut pieces: BTreeMap<FaceId, Vec<FaceId>> = BTreeMap::new();
    for &face in &order {
        if needs_cut(model, face) {
            let cut = cut_face(model, face, &mut rings, dec)?;
            pieces.insert(face, cut);
        }
    }
    let mut kept = Vec::with_capacity(order.len());
    for face in order {
        if let Some(cut) = pieces.remove(&face) {
            kept.extend(cut);
            continue;
        }
        let definition = model.face(face).clone();
        let mut changed = false;
        let mut loops = Vec::with_capacity(definition.loops.len());
        for id in &definition.loops {
            let Loop::Coedges(uses) = model.loop_(*id).clone() else {
                loops.push(*id);
                continue;
            };
            if !uses
                .iter()
                .any(|id| rings.contains_key(&model.coedge(*id).edge))
            {
                loops.push(*id);
                continue;
            }
            changed = true;
            let mut walk = Vec::with_capacity(uses.len() + 1);
            for id in uses {
                let coedge = model.coedge(id).clone();
                match rings.get(&coedge.edge) {
                    Some(arcs) => {
                        // The two arcs in the order this use travels them.
                        let arcs = if coedge.sense == Sense::Same {
                            [arcs[0], arcs[1]]
                        } else {
                            [arcs[1], arcs[0]]
                        };
                        for edge in arcs {
                            catallax_numbers::tick();
                            walk.push(model.add_coedge(Coedge {
                                edge,
                                sense: coedge.sense,
                            }));
                        }
                    }
                    None => walk.push(model.add_coedge(coedge)),
                }
            }
            loops.push(model.add_loop(Loop::Coedges(walk)));
        }
        if changed {
            let origins = model.face_origins(face).to_vec();
            kept.push(model.add_named_face(
                Face {
                    loops,
                    ..definition
                },
                origins,
            ));
        } else {
            kept.push(face);
        }
    }
    let shell = model.add_shell(Shell { faces: kept });
    let lump = model.add_lump(Lump {
        shells: vec![shell],
    });
    let marks = model.body(body).marks.clone();
    let cut = model.add_body(Body {
        kind: BodyKind::Solid,
        lumps: vec![lump],
        wires: Vec::new(),
        marks,
    });
    if let Some(fault) = model.check(cut).into_iter().next() {
        return Err(Refusal::new(fault.code, fault.detail));
    }
    Ok(cut)
}
