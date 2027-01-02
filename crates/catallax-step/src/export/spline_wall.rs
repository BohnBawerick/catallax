//! Extruded polynomial walls and their edges, in any solid.
//!
//! A wall is a Bezier span `B(u)` swept along `D`. It is written as one
//! B-spline surface of degree one along the sweep. Its first parameter is the
//! span's own, and its second runs from zero to the written length of `D`, so
//! a line along the sweep has one parameter in space and on the wall.
//!
//! Every coordinate is rounded by itself. A point of the wall blends its
//! controls convexly, so the largest move of a control bounds the whole face,
//! and a common edge of two walls keeps its shared controls.
//!
//! An edge whose curve is `B(u) + h(u) D` lies on the wall at `(u, h(u))`. It
//! is written as the part of its own polynomial between its two vertices, and
//! so is its place on the wall. A cut across the sweep gives such a curve, level
//! or tilted. A cut along the sweep gives a line, which stays a line.

use super::*;
use crate::graph::Field;
use catallax_shapes::{BSplineCurve, BezierExtrusion, SplineSupport, restricted_controls};

pub(super) struct Wall {
    id: Id,
    /// The written length of the sweep, where the second parameter ends.
    length: Number,
    /// The largest move of a point of the wall.
    error: Rational,
    /// The largest move of a point for a unit change of each parameter.
    speeds: [Rational; 2],
}

/// How a polynomial edge runs on a wall.
struct Place {
    surface: SurfaceId,
    /// Each control's height over the span, as a part of the sweep.
    heights: Vec<Real>,
    /// Whether the edge's curve runs with the wall's first parameter.
    forward: bool,
}

/// A wall this writer has no form for. The code is the one callers already
/// answer with another writer.
fn bad(detail: &str) -> Refusal {
    Refusal::new("step.unsupported-geometry", detail)
}

fn wall_of(model: &Model, surface: SurfaceId) -> Option<&BezierExtrusion> {
    match model.geom().surface(surface) {
        Surface::BSpline(SplineSupport::BezierExtrusion(wall)) => Some(wall),
        _ => None,
    }
}

pub(super) fn zero(value: &Real, dec: &mut Decider) -> Result<bool, Refusal> {
    if let Some(value) = value.plain_rational() {
        return Ok(value.is_zero());
    }
    match dec.sign(value) {
        Outcome::Proven(_) => Ok(false),
        Outcome::ProvenCoincident(_) => Ok(true),
        Outcome::NotExact(error) => Err(Refusal::from(error)),
        Outcome::Refused(error) => Err(error),
    }
}

/// Whether two vectors are parallel.
fn parallel(a: &Vector3, b: &Vector3, dec: &mut Decider) -> Result<bool, Refusal> {
    let cross = a.cross(b);
    Ok(zero(&cross.x, dec)? && zero(&cross.y, dec)? && zero(&cross.z, dec)?)
}

/// The curve's heights over the wall's span when the curve is that span moved
/// along the sweep, control by control, in either direction.
fn heights(
    wall: &BezierExtrusion,
    curve: &BSplineCurve,
    dec: &mut Decider,
) -> Result<Option<(Vec<Real>, bool)>, Refusal> {
    let controls = wall.controls();
    if curve.control_count() != controls.len()
        || curve.degree() + 1 != controls.len()
        || !curve
            .weights()
            .all(|weight| weight.rational_ref() == Some(&Rational::one()))
    {
        return Ok(None);
    }
    let length = wall.direction().norm_squared();
    'ways: for forward in [true, false] {
        let mut row = Vec::with_capacity(controls.len());
        for (index, control) in curve.controls().enumerate() {
            let under = if forward {
                &controls[index]
            } else {
                &controls[controls.len() - 1 - index]
            };
            let lift = control.minus(under);
            if !parallel(&lift, wall.direction(), dec)? {
                continue 'ways;
            }
            row.push(&lift.dot(wall.direction()) / &length);
        }
        return Ok(Some((row, forward)));
    }
    Ok(None)
}

fn distance(a: &[Rational; 3], b: &[Rational; 3]) -> Rational {
    (0..3).fold(Rational::zero(), |sum, axis| {
        sum + (&a[axis] - &b[axis]).abs()
    })
}

impl Exporter<'_> {
    /// Records which walls each edge bounds.
    pub(super) fn plan_walls(&mut self, bodies: impl Iterator<Item = BodyId>) {
        for body in bodies {
            for face in self.model.faces_of_body(body) {
                let face = self.model.face(face);
                if wall_of(self.model, face.surface).is_none() {
                    continue;
                }
                for lp in &face.loops {
                    let Loop::Coedges(coedges) = self.model.loop_(*lp) else {
                        continue;
                    };
                    for coedge in coedges {
                        let walls = self
                            .wall_edges
                            .entry(self.model.coedge(*coedge).edge)
                            .or_default();
                        if !walls.contains(&face.surface) {
                            walls.push(face.surface);
                        }
                    }
                }
            }
        }
    }

    /// One point entity for each written position, shared by the walls and
    /// curves that meet there.
    fn shared_point(&mut self, point: &Point) -> Id {
        let key = point.xyz.each_ref().map(|n| n.text.clone());
        if let Some(id) = self.wall_points.get(&key) {
            return *id;
        }
        let id = self.point_entity(point);
        self.wall_points.insert(key, id);
        id
    }

    pub(super) fn wall(&mut self, surface: SurfaceId) -> Result<Rc<Wall>, Refusal> {
        if let Some(wall) = self.walls.get(&surface) {
            return Ok(wall.clone());
        }
        let support = wall_of(self.model, surface).ok_or_else(unsupported)?;
        let digits = self.digits();
        let length = number::real(
            &number::sqrt_real(&support.direction().norm_squared()),
            digits,
            self.dec,
        )?;
        if length.value <= Rational::zero() {
            return Err(number::budget("a rounded wall has no height"));
        }
        let mut rows = Vec::with_capacity(support.controls().len());
        for pair in support.carrier().controls().chunks(2) {
            rows.push([
                number::point(&pair[0], digits, self.dec)?,
                number::point(&pair[1], digits, self.dec)?,
            ]);
        }
        let error = rows
            .iter()
            .flatten()
            .map(Point::error)
            .max()
            .ok_or_else(unsupported)?;
        let values: Vec<[[Rational; 3]; 2]> = rows
            .iter()
            .map(|row| {
                row.each_ref()
                    .map(|point| point.xyz.each_ref().map(|n| n.value.clone()))
            })
            .collect();
        let degree = values.len() - 1;
        // A polynomial's derivative blends its control differences, times its
        // degree. The exact differences are within two moves of the written.
        let slack = error.mul_pow2(1);
        let along = (0..degree)
            .flat_map(|i| [0, 1].map(|row| distance(&values[i][row], &values[i + 1][row])))
            .max()
            .ok_or_else(unsupported)?;
        let rise = values
            .iter()
            .map(|row| distance(&row[0], &row[1]))
            .max()
            .ok_or_else(unsupported)?;
        let speeds = [
            &(&along + &slack) * &Rational::from_i64(degree as i64),
            &(&rise + &slack) / &length.value,
        ];
        let mut bounds = None;
        let mut net = Vec::with_capacity(rows.len());
        for row in &rows {
            let ids = row.each_ref().map(|point| self.shared_point(point));
            net.push(refs(ids));
            for point in row {
                include_bounds(&mut bounds, &point_bounds(point));
            }
        }
        let ends = (degree + 1).to_string();
        let id = self.graph.add(
            "B_SPLINE_SURFACE_WITH_KNOTS",
            vec![
                text("''"),
                text(degree.to_string()),
                text("1"),
                Field::List(net),
                text(".UNSPECIFIED."),
                boolean(false),
                boolean(false),
                boolean(false),
                text(format!("({ends},{ends})")),
                text("(2,2)"),
                text("(0.,1.)"),
                text(format!("(0.,{})", length.text)),
                text(".UNSPECIFIED."),
            ],
        );
        self.surfaces.insert(
            surface,
            SurfaceGeometry {
                id,
                origin: bounds.ok_or_else(unsupported)?,
                base_error: error.clone(),
                extent_error: Rational::zero(),
            },
        );
        let wall = Rc::new(Wall {
            id,
            length,
            error,
            speeds,
        });
        self.walls.insert(surface, wall.clone());
        Ok(wall)
    }

    /// The wall's first parameter at a vertex on it. The span advances along
    /// its chord, so a vertex in line with an end of the chord is at that end.
    fn wall_parameter(&mut self, surface: SurfaceId, vertex: VertexId) -> Result<Number, Refusal> {
        if let Some(value) = self.wall_parameters.get(&(surface, vertex)) {
            return Ok(value.clone());
        }
        let digits = self.digits();
        let support = wall_of(self.model, surface).ok_or_else(unsupported)?;
        let point = self
            .model
            .geom()
            .position(self.model.vertex(vertex).point)
            .plain();
        let controls = support.controls();
        let ends = [&controls[0], &controls[controls.len() - 1]];
        let mut found = None;
        for (end, value) in ends.into_iter().zip([Rational::zero(), Rational::one()]) {
            if zero(&point.minus(end).dot(support.chord()), self.dec)? {
                found = Some(number::rational(&value, digits));
                break;
            }
        }
        let found = if let Some(found) = found {
            found
        } else {
            let height = &point.minus(ends[0]).dot(support.direction())
                / &support.direction().norm_squared();
            let foot = point.plus(&support.direction().scaled(&-height)).plain();
            let span = support.lower_edge();
            let value = span
                .parameter_on(&foot, self.dec)?
                .ok_or_else(|| bad("a vertex of a spline wall is not on the wall"))?
                .value()
                .clone();
            let mut value = number::real(&value, digits, self.dec)?;
            if value.value < Rational::zero() || value.value > Rational::one() {
                value = Number {
                    error: value.error.mul_pow2(1),
                    ..number::rational(
                        &value.value.max(Rational::zero()).min(Rational::one()),
                        digits,
                    )
                };
            }
            value
        };
        self.wall_parameters
            .insert((surface, vertex), found.clone());
        Ok(found)
    }

    fn wall_pcurve(&mut self, wall: &Wall, curve: Id) -> Id {
        let context = match self.wall_context {
            Some(context) => context,
            None => {
                let context = self.parameter_context();
                self.wall_context = Some(context);
                context
            }
        };
        let representation = self.graph.add(
            "DEFINITIONAL_REPRESENTATION",
            vec![text("''"), refs([curve]), context.into()],
        );
        self.graph.add(
            "PCURVE",
            vec![text("''"), wall.id.into(), representation.into()],
        )
    }

    /// Writes an edge that runs across the sweep. `None` leaves a line, or an
    /// edge that bounds no wall, to the ordinary writer. Any other edge of a
    /// wall has no place on it here, and is refused.
    pub(super) fn wall_edge(
        &mut self,
        id: EdgeId,
        topology: &mut Topology,
    ) -> Result<Option<Rc<Edge>>, Refusal> {
        let Some(surfaces) = self.wall_edges.get(&id).cloned() else {
            return Ok(None);
        };
        let model = self.model;
        let source = model.edge(id);
        let curve = match model.geom().curve(source.curve) {
            catallax_shapes::Curve::Line(_) => return Ok(None),
            catallax_shapes::Curve::BSpline(curve) => curve,
            _ => return Err(bad("an edge of a spline wall is no part of its span")),
        };
        let (Some(from), Some(to)) = (source.start, source.end) else {
            return Err(bad("an edge of a spline wall has no ends"));
        };
        let mut places = Vec::with_capacity(surfaces.len());
        for surface in surfaces {
            let support = wall_of(model, surface).ok_or_else(unsupported)?;
            let (heights, forward) = heights(support, curve, self.dec)?
                .ok_or_else(|| bad("an edge of a spline wall is not its span moved along it"))?;
            places.push(Place {
                surface,
                heights,
                forward,
            });
        }
        let first = places.first().ok_or_else(unsupported)?;
        let digits = self.digits();
        // The curve's parameters at the edge's two ends.
        let mut ends = [
            self.wall_parameter(first.surface, from)?,
            self.wall_parameter(first.surface, to)?,
        ];
        if !first.forward {
            for end in &mut ends {
                end.value = &Rational::one() - &end.value;
            }
        }
        if ends[0].value == ends[1].value {
            return Err(number::budget("a rounded spline edge has no length"));
        }
        let mut rounding = Rational::zero();
        let mut controls = Vec::with_capacity(curve.control_count());
        for control in curve.controls() {
            let point = number::point(control, digits, self.dec)?;
            rounding = rounding.max(point.error());
            controls.push(point.xyz.map(|n| n.value));
        }
        let degree = controls.len() - 1;
        let speed = &(0..degree)
            .map(|i| distance(&controls[i], &controls[i + 1]))
            .max()
            .ok_or_else(unsupported)?
            * &Rational::from_i64(degree as i64);
        let slip = ends[0].error.clone().max(ends[1].error.clone());
        let part = restricted_controls(&controls, &ends[0].value, &ends[1].value);
        let start = self.vertex(from, topology)?;
        let end = self.vertex(to, topology)?;
        let mut moved = Rational::zero();
        let mut bounds = None;
        let mut points = Vec::with_capacity(part.len());
        for (index, ideal) in part.iter().enumerate() {
            // The curve ends where the file puts its vertices.
            let point = match index {
                0 => start.point.clone(),
                index if index == degree => end.point.clone(),
                _ => Point {
                    xyz: ideal
                        .each_ref()
                        .map(|value| number::rational(value, digits)),
                },
            };
            let gap = distance(ideal, &point.xyz.each_ref().map(|n| n.value.clone()));
            if (index == 0 || index == degree) && gap > self.options.curve_tolerance {
                return Err(number::budget(
                    "a rounded spline edge ends off its vertex by more than the file's tolerance",
                ));
            }
            moved = moved.max(gap);
            include_bounds(&mut bounds, &point_bounds(&point));
            points.push(self.shared_point(&point));
        }
        // The controls' rounding, the ends' slip along the curve and the
        // written controls' distance from the part's own.
        let error = &(&rounding + &(&speed * &slip)) + &moved;
        self.deviation(error.clone());
        let knots = || vec!["0.".to_owned(), "1.".to_owned()];
        let entity = self.spline_entity(degree, points, None, vec![degree + 1; 2], knots());
        let mut pcurves = Vec::with_capacity(places.len());
        for place in &places {
            let wall = self.wall(place.surface)?;
            let across = |t: &Rational| {
                if place.forward {
                    t.clone()
                } else {
                    &Rational::one() - t
                }
            };
            let level = place.heights.iter().all(|h| {
                h.rational_ref().is_some() && h.rational_ref() == place.heights[0].rational_ref()
            });
            let count = if level { 1 } else { degree };
            let mut heights = Vec::with_capacity(degree + 1);
            let mut height_error = Rational::zero();
            for height in &place.heights {
                let height = number::real(height, digits, self.dec)?;
                height_error = height_error.max(&height.error * &wall.length.value);
                heights.push([&height.value * &wall.length.value]);
            }
            let heights = restricted_controls(&heights, &ends[0].value, &ends[1].value);
            let (from, to) = (across(&ends[0].value), across(&ends[1].value));
            let mut rounded = [Rational::zero(), Rational::zero()];
            let points: Vec<Id> = (0..=count)
                .map(|k| {
                    let share = Rational::from_ratio(k as i64, count as i64).expect("a count");
                    let u = number::rational(&(&from + &(&share * &(&to - &from))), digits);
                    let v = number::rational(&heights[k][0], digits);
                    rounded[0] = rounded[0].clone().max(u.error.clone());
                    rounded[1] = rounded[1].clone().max(v.error.clone());
                    self.graph.add(
                        "CARTESIAN_POINT",
                        vec![text("''"), text(format!("({},{})", u.text, v.text))],
                    )
                })
                .collect();
            let chart = self.spline_entity(count, points, None, vec![count + 1; 2], knots());
            let pcurve = self.wall_pcurve(&wall, chart);
            pcurves.push(pcurve);
            let off = &(&(&slip + &rounded[0]) * &wall.speeds[0])
                + &(&(&height_error + &rounded[1]) * &wall.speeds[1]);
            self.deviation(&(&error + &wall.error) + &off);
        }
        let bounded = self.graph.add(
            "SURFACE_CURVE",
            vec![text("''"), entity.into(), refs(pcurves), text(".CURVE_3D.")],
        );
        let edge = Rc::new(Edge {
            rest: None,
            id: self.edge_entity(start.id, end.id, bounded, true),
            bounds: bounds.ok_or_else(unsupported)?,
        });
        topology.edges.insert(id, edge.clone());
        Ok(Some(edge))
    }

    /// The places on their walls of a line along the sweep. The line's
    /// parameter is its length, and so is the wall's second.
    pub(super) fn wall_generators(
        &mut self,
        id: EdgeId,
        curve: &Curve,
        extent: &Rational,
    ) -> Result<Vec<Id>, Refusal> {
        let Some(surfaces) = self.wall_edges.get(&id).cloned() else {
            return Ok(Vec::new());
        };
        let model = self.model;
        let source = model.edge(id);
        let catallax_shapes::Curve::Line(line) = model.geom().curve(source.curve) else {
            return Ok(Vec::new());
        };
        let vertex = source
            .start
            .ok_or_else(|| bad("a line of a spline wall has no ends"))?;
        let digits = self.digits();
        let mut pcurves = Vec::with_capacity(surfaces.len());
        for surface in surfaces {
            let support = wall_of(model, surface).ok_or_else(unsupported)?;
            if !parallel(&line.dir, support.direction(), self.dec)? {
                return Err(bad("a line of a spline wall is not along its sweep"));
            }
            let up = match self.dec.sign(&line.dir.dot(support.direction())) {
                Outcome::Proven(sign) => sign == StrictSign::Positive,
                Outcome::ProvenCoincident(_) => return Err(unsupported()),
                Outcome::NotExact(error) => return Err(Refusal::from(error)),
                Outcome::Refused(error) => return Err(error),
            };
            let height = &line
                .origin
                .minus(&support.controls()[0])
                .dot(support.direction())
                / &number::sqrt_real(&support.direction().norm_squared());
            let v = number::real(&height, digits, self.dec)?;
            let u = self.wall_parameter(surface, vertex)?;
            let wall = self.wall(surface)?;
            let point = self.graph.add(
                "CARTESIAN_POINT",
                vec![text("''"), text(format!("({},{})", u.text, v.text))],
            );
            let direction = self.graph.add(
                "DIRECTION",
                vec![text("''"), text(if up { "(0.,1.)" } else { "(0.,-1.)" })],
            );
            let vector = self
                .graph
                .add("VECTOR", vec![text("''"), direction.into(), text("1.")]);
            let chart = self
                .graph
                .add("LINE", vec![text("''"), point.into(), vector.into()]);
            pcurves.push(self.wall_pcurve(&wall, chart));
            // Along the line, the wall's written sweep and the line's written
            // direction part by a share of the length. The origin's height is
            // measured with the exact length, not the written one.
            let reach = extent + &(&v.value.abs() + &wall.length.value);
            let share = &(&(&wall.error.mul_pow2(1) + &(&wall.speeds[1] * &wall.length.error))
                / &wall.length.value)
                + &curve.aspect;
            let off = &(&(&u.error * &wall.speeds[0]) + &(&v.error * &wall.speeds[1]))
                + &(&reach * &share);
            self.deviation(&(&curve.error + &wall.error) + &off);
        }
        Ok(pcurves)
    }
}
