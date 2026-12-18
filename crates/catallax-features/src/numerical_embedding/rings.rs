//! Explicit numerical vertices and seam cells for retained circular ring bands.

use super::*;
use catallax_shapes::{Circle, Line};

pub(super) fn is_ring(model: &Model, id: EdgeId) -> bool {
    let edge = model.edge(id);
    edge.start.is_none()
        && edge.end.is_none()
        && match model.geom().curve(edge.curve) {
            Curve::Circle(_) => true,
            // A closed spline ring, such as a lofted band's own rim, starts
            // and ends at its first control point.
            Curve::BSpline(curve) => curve.is_closed() == Some(true),
            // A closed pair curve rings a closed spline band
            // ([`super::bands`]).
            Curve::PatchPair(curve) => curve.is_closed(),
            _ => false,
        }
}

/// The closed spline band beside a ring, if one of the ring's faces is one.
fn ring_band(
    model: &Model,
    body: BodyId,
    id: EdgeId,
    dec: &mut Decider,
) -> Result<Option<super::bands::BandCarrier>, Refusal> {
    for face in model.faces_of_body(body) {
        let uses_ring = model.face(face).loops.iter().any(|boundary| {
            matches!(model.loop_(*boundary), Loop::Coedges(uses)
                if uses.iter().any(|coedge| model.coedge(*coedge).edge == id))
        });
        if !uses_ring {
            continue;
        }
        if let Some(band) =
            super::bands::band_carrier(model.geom().surface(model.face(face).surface), dec)?
        {
            return Ok(Some(band));
        }
    }
    Ok(None)
}

fn root(parents: &mut [usize], mut index: usize) -> usize {
    while parents[index] != index {
        parents[index] = parents[parents[index]];
        index = parents[index];
    }
    index
}

fn meridians(
    model: &Model,
    body: BodyId,
    dec: &mut Decider,
) -> Result<BTreeMap<EdgeId, [f64; 3]>, Refusal> {
    let ids: Vec<_> = model
        .edges_of_body(body)
        .into_iter()
        .filter(|id| is_ring(model, *id))
        .collect();
    if ids.is_empty() {
        return Ok(BTreeMap::new());
    }
    let index: BTreeMap<_, _> = ids.iter().enumerate().map(|(i, id)| (*id, i)).collect();
    let mut parents: Vec<_> = (0..ids.len()).collect();
    let mut anchors = Vec::new();
    for id in model.faces_of_body(body) {
        let face = model.face(id);
        if !matches!(
            model.geom().surface(face.surface),
            Surface::Cylinder(_) | Surface::Cone(_) | Surface::Torus(_)
        ) {
            continue;
        }
        let mut members = Vec::new();
        let mut anchor = None;
        for lp in &face.loops {
            let Loop::Coedges(uses) = model.loop_(*lp) else {
                continue;
            };
            for coedge in uses {
                dec.charge_work(1)?;
                let coedge = model.coedge(*coedge);
                if let Some(member) = index.get(&coedge.edge) {
                    members.push(*member);
                } else if anchor.is_none() {
                    let edge = model.edge(coedge.edge);
                    let vertex = if coedge.sense == Sense::Same {
                        edge.start
                    } else {
                        edge.end
                    };
                    if let Some(vertex) = vertex {
                        anchor = Some(f64_point(
                            &model.geom().position(model.vertex(vertex).point),
                            dec,
                        )?);
                    }
                }
            }
        }
        let Some(first) = members.first().copied() else {
            continue;
        };
        for member in &members[1..] {
            let a = root(&mut parents, first);
            let b = root(&mut parents, *member);
            parents[b] = a;
        }
        if let Some(anchor) = anchor {
            anchors.push((first, anchor));
        }
    }
    let mut groups = BTreeMap::new();
    for (member, anchor) in anchors {
        groups.entry(root(&mut parents, member)).or_insert(anchor);
    }
    Ok(ids
        .into_iter()
        .enumerate()
        .filter_map(|(member, id)| {
            groups
                .get(&root(&mut parents, member))
                .map(|anchor| (id, *anchor))
        })
        .collect())
}

pub(super) fn vertices(
    model: &Model,
    body: BodyId,
    selected: &BTreeSet<EdgeId>,
    vertices: &mut Vec<NumericalVertex>,
    dec: &mut Decider,
) -> Result<(BTreeMap<EdgeId, usize>, bool), Refusal> {
    let mut rings = BTreeMap::new();
    let mut inside_quadrant = false;
    let meridians = meridians(model, body, dec)?;
    for id in model.edges_of_body(body) {
        if !is_ring(model, id) {
            continue;
        }
        dec.charge_work(1)?;
        // A closed spline ring's vertex is where its own parameter starts.
        // Beside a closed band that must be on the band's seam.
        if let Curve::BSpline(spline) = model.geom().curve(model.edge(id).curve) {
            let position = spline_start(spline)?;
            if let Some((surface, region, axis)) = ring_band(model, body, id, dec)? {
                let point = position.each_ref().map(Rational::to_f64_nearest);
                let at = surface.invert(point, region, None, dec)?;
                let [lo, hi] = region[axis];
                let noise = 1e-9 * (hi - lo);
                if (at[axis] - lo).abs() > noise && (at[axis] - hi).abs() > noise {
                    return Err(unsupported(
                        "a closed spline ring must start on the seam of the closed band beside it",
                    ));
                }
            }
            rings.insert(id, vertices.len());
            vertices.push(NumericalVertex {
                key: format!("{id:?}:ring-vertex"),
                position,
            });
            continue;
        }
        // Beside a closed spline band, the vertex is where the ring crosses
        // the band's seam.
        if let Some((surface, region, axis)) = ring_band(model, body, id, dec)? {
            let band = super::bands::Band {
                surface: &surface,
                region,
                axis,
            };
            let start = super::bands::ring_start(model, id, &band, f64::INFINITY, dec)?;
            rings.insert(id, vertices.len());
            vertices.push(NumericalVertex {
                key: format!("{id:?}:ring-vertex"),
                position: start.point,
            });
            continue;
        }
        let Curve::Circle(circle) = model.geom().curve(model.edge(id).curve) else {
            return Err(unsupported(
                "a ring that is not a circle needs a closed spline band beside it",
            ));
        };
        let frame = Circle64::new(circle, dec)?;
        let n = f64_point(
            &Point3::new(
                circle.normal.x.clone(),
                circle.normal.y.clone(),
                circle.normal.z.clone(),
            ),
            dec,
        )?;
        let n = n.map(|v| v / dot(n, n).sqrt());
        // A finite rim chooses the band's seam. Otherwise coaxial rings use
        // one common world meridian independently of their stored frames.
        let delta = match meridians.get(&id) {
            Some(anchor) => sub(*anchor, frame.center),
            None => {
                let axis = usize::from(n[0].abs() >= 0.9);
                std::array::from_fn(|i| if i == axis { 1.0 } else { 0.0 })
            }
        };
        let axial = dot(delta, n);
        let radial = std::array::from_fn(|i| delta[i] - axial * n[i]);
        let phase = libm::atan2(dot(radial, frame.y), dot(radial, frame.x));
        // An interior start requires splitting a native guide segment.
        // If a step hides the seam, defer that work until after embedding.
        let quarter = phase / std::f64::consts::FRAC_PI_2;
        inside_quadrant |=
            selected.contains(&id) && (quarter - quarter.round()).abs() > SAME_MERIDIAN;
        let point = frame.point(phase);
        let position = [exact(point[0])?, exact(point[1])?, exact(point[2])?];
        rings.insert(id, vertices.len());
        vertices.push(NumericalVertex {
            key: format!("{id:?}:ring-vertex"),
            position,
        });
    }
    Ok((rings, inside_quadrant))
}

/// The exact start of a clamped spline: its first control point.
fn spline_start(spline: &BSplineCurve) -> Result<[Rational; 3], Refusal> {
    let degree = spline.degree();
    let knots = spline.knots();
    let first = spline.controls().next();
    match first {
        Some(p) if knots.len() > degree && knots[..=degree].iter().all(|k| *k == knots[0]) => {
            match (p.x.as_rational(), p.y.as_rational(), p.z.as_rational()) {
                (Some(x), Some(y), Some(z)) => Ok([x, y, z]),
                _ => Err(unsupported(
                    "a closed spline ring starts at an irrational point",
                )),
            }
        }
        _ => Err(unsupported(
            "a closed spline ring must be clamped at its start",
        )),
    }
}

fn position(vertex: &NumericalVertex) -> Point3 {
    let [x, y, z] = vertex.position.clone();
    Point3::new(x.into(), y.into(), z.into())
}

fn angular_direction(
    surface: &Surface,
    trim: &NumericalTrim,
    edge: &NumericalEdge,
    dec: &mut Decider,
) -> Result<f64, Refusal> {
    let Curve::Circle(circle) = &edge.curve else {
        return Err(unsupported(
            "a periodic band boundary must be a circular ring",
        ));
    };
    let frame = Circle64::new(circle, dec)?;
    let parameter = if trim.sense == Sense::Same {
        &edge.parameters[0]
    } else {
        &edge.parameters[1]
    };
    let (sin, cos) = libm::sincos(parameter.to_f64_nearest());
    let tangent = std::array::from_fn(|i| -sin * frame.x[i] + cos * frame.y[i]);
    let at = trim.uv[0].each_ref().map(|q| Ball::from_rational(q, BITS));
    let du = surface.derivatives(&at[0], &at[1], dec)?[0]
        .each_ref()
        .map(|v| v.mid().to_f64_nearest());
    let travel = if trim.sense == Sense::Same { 1.0 } else { -1.0 };
    Ok(dot(tangent, du) * (&edge.parameters[1] - &edge.parameters[0]).to_f64_nearest() * travel)
}

/// The rim of a band whose usual seam would meet that rim again, if there
/// is one: the index of the rim's loop.
///
/// [`close_band`] runs the seam of a cylinder band with one complete ring
/// from the ring down the meridian of the rim's first vertex, and ends it
/// there. A rim edge along the axis, such as the line where a block's side
/// meets a cylinder's wall, can put a second rim vertex on that segment, and
/// then the seam would run through that vertex and along that edge. A rim
/// that turns back over itself can pass over the segment between two of its
/// vertices. Admission refuses such a seam. A rim vertex on the same
/// meridian beyond the seam's end does not count: the seam does not reach
/// it, and the body is left as it is.
pub(super) fn seam_meets_rim(face: &NumericalFace, edges: &[NumericalEdge]) -> Option<usize> {
    if !matches!(face.surface, Surface::Cylinder(_)) {
        return None;
    }
    let closed = |trim: &NumericalTrim| {
        let edge = &edges[trim.edge];
        edge.vertices[0] == edge.vertices[1] && matches!(edge.curve, Curve::Circle(_))
    };
    let [first, second] = face.loops.as_slice() else {
        return None;
    };
    let rim = match (first.as_slice(), second.as_slice()) {
        ([a], other) if closed(a) && !other.iter().any(closed) => 1,
        (other, [a]) if closed(a) && !other.iter().any(closed) => 0,
        _ => return None,
    };
    let row = &face.loops[rim];
    // The seam's segment: from the ring's height to the rim's first vertex.
    let [seam, end] = &row.first()?.uv[0];
    let ring = &face.loops[1 - rim].first()?.uv[0][1];
    seam_meets(row, seam.to_f64_nearest(), [ring, end]).then_some(rim)
}

/// Whether a seam on the meridian `seam`, between the two heights `ends`,
/// meets the rim `row` anywhere but at those heights: at a rim vertex,
/// along a rim edge on its meridian, or across a rim edge that passes over
/// it. A rim edge is taken as straight in u and v, which a cylinder's
/// circles, its level lines, and its lines along the axis, its meridians,
/// are. Two u values count as one meridian within 2^-40 of a turn's angle:
/// rule T1's floor is 1e-11 of the body's size at least, so admission refuses
/// a seam that passes a vertex that closely.
pub(super) fn seam_meets(row: &[NumericalTrim], seam: f64, ends: [&Rational; 2]) -> bool {
    let [low, high] = if ends[0] < ends[1] {
        ends
    } else {
        [ends[1], ends[0]]
    };
    let inside = |v: &Rational| v > low && v < high;
    let (low64, high64) = (low.to_f64_nearest(), high.to_f64_nearest());
    let turn = std::f64::consts::TAU;
    row.iter().any(|trim| {
        let [[u0, v0], [u1, v1]] = &trim.uv;
        let (a, b) = (u0.to_f64_nearest() - seam, u1.to_f64_nearest() - seam);
        let on = [a, b].map(|gap| turn_gap(gap) <= SAME_MERIDIAN);
        if on[0] && inside(v0) || on[1] && inside(v1) {
            return true;
        }
        if on[0] && on[1] && (b - a).abs() <= SAME_MERIDIAN {
            // An edge along the meridian, where its heights and the seam's
            // overlap.
            let (bottom, top) = if v0 < v1 { (v0, v1) } else { (v1, v0) };
            return bottom.max(low) < top.min(high);
        }
        // Where the edge passes over the meridian between its own ends.
        let (from, to) = (a.min(b), a.max(b));
        let mut pass = ((from + SAME_MERIDIAN) / turn).ceil() * turn;
        while pass < to - SAME_MERIDIAN {
            let share = (pass - a) / (b - a);
            let (v0, v1) = (v0.to_f64_nearest(), v1.to_f64_nearest());
            let height = v0 + share * (v1 - v0);
            if height > low64 && height < high64 {
                return true;
            }
            pass += turn;
        }
        false
    })
}

/// The angle between two meridians whose u values differ by `delta`.
pub(super) fn turn_gap(delta: f64) -> f64 {
    (delta - (delta / std::f64::consts::TAU).round() * std::f64::consts::TAU).abs()
}

/// See [`seam_meets`].
const SAME_MERIDIAN: f64 = 1.0 / (1u64 << 40) as f64;

pub(super) fn close_band(
    face: &mut NumericalFace,
    vertices: &[NumericalVertex],
    edges: &mut Vec<NumericalEdge>,
    dec: &mut Decider,
) -> Result<(), Refusal> {
    if matches!(face.surface, Surface::Plane(_) | Surface::BSpline(_)) {
        return Ok(());
    }
    let closed = |trim: &NumericalTrim| {
        let edge = &edges[trim.edge];
        edge.vertices[0] == edge.vertices[1] && matches!(edge.curve, Curve::Circle(_))
    };
    if !face.loops.iter().flatten().any(closed) {
        return Ok(());
    }
    let [first, second] = face.loops.as_slice() else {
        return Err(unsupported(
            "a complete native band needs two winding boundaries",
        ));
    };
    let (a, mut rim) = match (first.as_slice(), second.as_slice()) {
        ([a], other) if closed(a) => (a.clone(), other.to_vec()),
        (other, [a]) if closed(a) => (a.clone(), other.to_vec()),
        _ => {
            return Err(unsupported(
                "a periodic band needs one retained circular ring at its seam",
            ));
        }
    };
    let mut a = a;
    let direction = angular_direction(&face.surface, &a, &edges[a.edge], dec)?;
    let period = Ball::pi(BITS).mid().mul_pow2(1);
    if let [b] = rim.as_mut_slice()
        && closed(b)
    {
        let other = angular_direction(&face.surface, b, &edges[b.edge], dec)?;
        if !direction.is_finite() || !other.is_finite() || direction * other >= 0.0 {
            return Err(fit_failure(
                "complete band rings have inconsistent angular traversal",
            ));
        }
        let turn = if direction > 0.0 {
            period.clone()
        } else {
            -&period
        };
        a.uv[1][0] = &a.uv[0][0] + &turn;
        b.uv[0][0] = a.uv[1][0].clone();
        b.uv[1][0] = a.uv[0][0].clone();
    } else {
        let first = rim
            .first()
            .ok_or_else(|| unsupported("a periodic rim is empty"))?;
        let last = rim.last().unwrap();
        let turn = &last.uv[1][0] - &first.uv[0][0];
        if turn.abs() != period || direction * turn.to_f64_nearest() >= 0.0 {
            return Err(fit_failure(
                "a finite periodic rim must wind once opposite its ring",
            ));
        }
        a.uv[0][0] = last.uv[1][0].clone();
        a.uv[1][0] = first.uv[0][0].clone();
    }
    let first = rim.first().unwrap();
    let last = rim.last().unwrap();
    let rim_vertex = edges[first.edge].vertices[usize::from(first.sense == Sense::Reversed)];
    let rim_end = edges[last.edge].vertices[usize::from(last.sense == Sense::Same)];
    if rim_vertex != rim_end {
        return Err(fit_failure(
            "a periodic rim does not close at its seam vertex",
        ));
    }
    let ends = [edges[a.edge].vertices[0], rim_vertex];
    let from = position(&vertices[ends[0]]);
    let to = position(&vertices[ends[1]]);
    let (curve, parameters) = match &face.surface {
        Surface::Cylinder(_) | Surface::Cone(_) => (
            Curve::Line(Line::new(from.clone(), to.minus(&from), dec)?),
            [Rational::zero(), Rational::one()],
        ),
        Surface::Torus(torus) => {
            let delta = from.minus(&torus.center);
            let axial = torus
                .axis
                .scaled(&(delta.dot(&torus.axis) / torus.axis.norm_squared()));
            let radial = delta.minus(&axial);
            let radial = radial.scaled(&(Real::one() / radial.norm_squared().sqrt()));
            let center = torus.center.plus(&radial.scaled(&torus.major));
            let normal = radial.cross(&torus.axis);
            let circle = Circle::new(center, normal, torus.minor.square(), radial, dec)?;
            (
                Curve::Circle(circle),
                [a.uv[1][1].clone(), first.uv[0][1].clone()],
            )
        }
        _ => {
            return Err(unsupported(
                "complete rings need a regular cylinder, cone or torus band",
            ));
        }
    };
    let seam = edges.len();
    edges.push(NumericalEdge {
        key: format!("{}:periodic-seam", face.key),
        curve,
        vertices: ends,
        parameters,
    });
    let forward = NumericalTrim {
        tag: catallax_topology::numerical::CopyTag::Independent,
        edge: seam,
        sense: Sense::Same,
        uv: [a.uv[1].clone(), first.uv[0].clone()],
    };
    let reverse = NumericalTrim {
        tag: catallax_topology::numerical::CopyTag::Independent,
        edge: seam,
        sense: Sense::Reversed,
        uv: [last.uv[1].clone(), a.uv[0].clone()],
    };
    let mut boundary = Vec::with_capacity(rim.len() + 3);
    boundary.push(a);
    boundary.push(forward);
    boundary.append(&mut rim);
    boundary.push(reverse);
    face.loops = vec![boundary];
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use catallax_shapes::{Cone, Cylinder, Vector3};
    use catallax_topology::numerical::CopyTag;
    use std::f64::consts::{PI, TAU};

    fn real(n: i64) -> Real {
        Real::from_rational(Rational::from_i64(n))
    }

    /// A wall about the z axis with its closed ring at height 30 and a rim
    /// through `legs`, each a u and a height: an arc to the next leg where
    /// the two heights are equal, a line along the axis otherwise. The last
    /// edge ends where the first starts, one turn on. Edge `i` leaves leg
    /// `i`, and the ring is the last edge.
    fn band(surface: Surface, legs: &[(f64, i64)]) -> (NumericalFace, Vec<NumericalEdge>) {
        let axis = || Vector3::new(real(0), real(0), real(1));
        let circle = |height: i64| {
            Curve::Circle(Circle {
                center: Point3::new(real(0), real(0), real(height)),
                normal: axis(),
                radius_sq: real(1),
                ref_dir: Vector3::new(real(1), real(0), real(0)),
            })
        };
        let line = Curve::Line(Line {
            origin: Point3::new(real(1), real(0), real(0)),
            dir: axis(),
        });
        let count = legs.len();
        let at = |(u, height): (f64, i64)| [exact(u).unwrap(), Rational::from_i64(height)];
        let mut edges = Vec::with_capacity(count + 1);
        let mut rim = Vec::with_capacity(count);
        for (index, leg) in legs.iter().enumerate() {
            let next = match legs.get(index + 1) {
                Some(next) => *next,
                None => (legs[0].0 + TAU, legs[0].1),
            };
            let arc = leg.1 == next.1;
            let reversed = arc && leg.0 > next.0;
            edges.push(NumericalEdge {
                key: String::new(),
                curve: if arc { circle(leg.1) } else { line.clone() },
                vertices: if reversed {
                    [(index + 1) % count, index]
                } else {
                    [index, (index + 1) % count]
                },
                parameters: if arc {
                    [leg.0.min(next.0), leg.0.max(next.0)].map(|u| exact(u).unwrap())
                } else {
                    [leg.1, next.1].map(Rational::from_i64)
                },
            });
            rim.push(NumericalTrim {
                edge: index,
                sense: if reversed {
                    Sense::Reversed
                } else {
                    Sense::Same
                },
                uv: [at(*leg), at(next)],
                tag: CopyTag::Independent,
            });
        }
        edges.push(NumericalEdge {
            key: String::new(),
            curve: circle(30),
            vertices: [count, count],
            parameters: [Rational::zero(), exact(TAU).unwrap()],
        });
        let ring = NumericalTrim {
            edge: count,
            sense: Sense::Same,
            uv: [at((0.0, 30)), at((TAU, 30))],
            tag: CopyTag::Independent,
        };
        let face = NumericalFace {
            key: String::new(),
            surface,
            sense: Sense::Same,
            loops: vec![vec![ring], rim],
        };
        (face, edges)
    }

    /// An arc at height 0 over half a turn, a line up to 15, the arc back at
    /// 15 and a line down again on the meridian the rim started on, with
    /// the rim's loop started at its edge `start`.
    fn stepped(start: usize) -> Vec<(f64, i64)> {
        let legs = [(0.0, 0), (PI, 0), (PI, 15), (TAU, 15)];
        legs[start..]
            .iter()
            .copied()
            .chain(legs[..start].iter().map(|(u, height)| (u + TAU, *height)))
            .collect()
    }

    /// A rim that turns back over itself: its arc at height 20 runs back
    /// from u = 3 to u = -1, over the arc at height 0 the rim starts on and
    /// over the middle of its widest arc, at height 10.
    const OVERHUNG: [(f64, i64); 7] = [
        (0.0, 0),
        (3.0, 0),
        (3.0, 20),
        (-1.0, 20),
        (-1.0, 10),
        (5.0, 10),
        (5.0, 0),
    ];

    fn cylinder() -> Surface {
        Surface::Cylinder(Cylinder {
            origin: Point3::new(real(0), real(0), real(0)),
            axis: Vector3::new(real(0), real(0), real(1)),
            radius_sq: real(1),
            ref_dir: Vector3::new(real(1), real(0), real(0)),
        })
    }

    /// The edge [`super::super::seams::plan`] cuts for the band's seam, with
    /// `kept` edges left whole.
    fn cut(
        face: &NumericalFace,
        edges: &[NumericalEdge],
        kept: &[usize],
    ) -> Option<(usize, [f64; 3])> {
        // Handles for the band's edges and its face, from a model that
        // holds nothing else.
        let mut model = Model::new();
        let ids: Vec<EdgeId> = edges
            .iter()
            .map(|edge| {
                let curve = model.geom_mut().add_curve(edge.curve.clone());
                model.add_edge(catallax_topology::Edge {
                    curve,
                    sense: Sense::Same,
                    start: None,
                    end: None,
                    tolerance: None,
                })
            })
            .collect();
        let surface = model.geom_mut().add_surface(face.surface.clone());
        let id = model.add_face(catallax_topology::Face {
            surface,
            sense: Sense::Same,
            loops: Vec::new(),
            tolerance: None,
        });
        let keep = kept.iter().map(|index| ids[*index]).collect();
        super::super::seams::plan(id, face, 1, edges, &ids, &keep, &mut Decider::default())
            .unwrap()
            .map(|cut| {
                (
                    ids.iter().position(|id| *id == cut.edge()).unwrap(),
                    cut.point(),
                )
            })
    }

    #[test]
    fn a_seam_is_cut_only_where_its_own_segment_meets_the_rim() {
        // From the ring at 30 down to a rim that starts at 0, the seam passes
        // the upper end of the line on its meridian, at 15.
        for start in [0, 1] {
            let (face, edges) = band(cylinder(), &stepped(start));
            assert_eq!(seam_meets_rim(&face, &edges), Some(1), "start {start}");
        }
        // Started at a line's upper end, the seam stops at 15. The line's
        // lower end is on the same meridian beyond it: the seam is clear and
        // the band is left as it is.
        for start in [2, 3] {
            let (face, edges) = band(cylinder(), &stepped(start));
            assert_eq!(seam_meets_rim(&face, &edges), None, "start {start}");
        }
        // Only cylinders are looked at.
        let cone = Surface::Cone(Cone {
            apex: Point3::new(real(0), real(0), real(-1)),
            axis: Vector3::new(real(0), real(0), real(1)),
            slope: real(1),
            ref_dir: Vector3::new(real(1), real(0), real(0)),
        });
        let (face, edges) = band(cone, &stepped(0));
        assert_eq!(seam_meets_rim(&face, &edges), None);
    }

    #[test]
    fn a_seam_that_a_rim_arc_passes_over_is_cut_where_none_does() {
        // No vertex of the rim lies on the seam's meridian between the
        // ring and the rim's start, but two of its arcs pass over it.
        let (face, edges) = band(cylinder(), &OVERHUNG);
        assert_eq!(seam_meets_rim(&face, &edges), Some(1));
        // Only the interval from 3 to 5 of the widest arc clears both
        // the upper arc and the rotated chart. Its midpoint at 2 does not.
        let (edge, [x, y, z]) = cut(&face, &edges, &[]).unwrap();
        assert_eq!(edge, 4);
        assert_eq!(z, 10.0);
        assert!((3.0..5.0).contains(&y.atan2(x).rem_euclid(TAU)));

        // Here the widest arc's middle is clear at its own height, but
        // the rim at height zero would leave the rotated chart. The last
        // arc's midpoint admits the whole rim.
        let legs = [
            (0.0, 0),
            (2.0, 0),
            (2.0, 5),
            (-1.0, 5),
            (-1.0, 10),
            (3.0, 10),
            (3.0, 0),
        ];
        let (face, edges) = band(cylinder(), &legs);
        assert_eq!(seam_meets_rim(&face, &edges), Some(1));
        let (edge, [x, y, z]) = cut(&face, &edges, &[]).unwrap();
        assert_eq!(edge, 6);
        assert_eq!(z, 0.0);
        assert!((y.atan2(x).rem_euclid(TAU) - (3.0 + TAU) / 2.0).abs() < 1e-12);
    }

    #[test]
    fn the_seam_cut_spares_an_edge_the_caller_keeps_whole() {
        let (face, edges) = band(cylinder(), &stepped(0));
        // The rim's two arcs turn equally far, so the cut goes on the first.
        assert_eq!(cut(&face, &edges, &[]).map(|(edge, _)| edge), Some(0));
        // Kept whole, that arc is passed over for the other.
        assert_eq!(cut(&face, &edges, &[0]).map(|(edge, _)| edge), Some(2));
        // With both kept there is no arc to cut.
        assert_eq!(cut(&face, &edges, &[0, 2]), None);
    }
}
