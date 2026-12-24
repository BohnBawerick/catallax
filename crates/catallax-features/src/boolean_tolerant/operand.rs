//! The two operands as tables the construction reads: every edge with its
//! curve, range and tolerance, and every face with its surface, its loops
//! and a chart to place a point in.

use std::collections::{BTreeMap, BTreeSet};

use catallax_numbers::{Decider, Rational, Refusal};
use catallax_shapes::{Curve, GeomStore, ParamKind, Point3, Surface};
use catallax_topology::{
    Sense,
    numerical::{NumericalDefinition, NumericalNativeTrim},
};

use super::geometry::{Implicit, Path, V, Winding, cross, dot, sub, unit, vector64};
use super::{CHART_JOIN, refuse};
use crate::numerical_embedding::nurbs::Curve64;

/// One edge of an operand.
pub(super) struct OperandEdge {
    pub key: String,
    /// The key of the edge of the body this edge is, or is a half of.
    pub origin: String,
    pub curve: Curve,
    pub path: Path,
    /// The parameters at the two ends, in vertex order.
    pub parameters: [Rational; 2],
    pub range: [f64; 2],
    pub ends: [usize; 2],
    /// The stored tolerance in millimetres, zero for an exact edge.
    pub tolerance: f64,
    pub chart_only: bool,
    /// Every use of the edge: face, loop and place in the loop.
    pub uses: Vec<(usize, usize, usize)>,
}

/// One piece of a face's boundary in the coordinates of its chart.
#[derive(Clone)]
pub(super) enum Trim {
    Straight([f64; 2], [f64; 2]),
    Curved { curve: Curve64, from: f64, to: f64 },
}

impl Trim {
    fn ends(&self) -> [[f64; 2]; 2] {
        match self {
            Self::Straight(a, b) => [*a, *b],
            Self::Curved { curve, from, to } => [*from, *to].map(|t| {
                let at = curve.point(t);
                [at[0], at[1]]
            }),
        }
    }

    /// The two parts of the trim either side of the share `share` of its
    /// edge's range, in the trim's own direction.
    fn halves(&self, share: f64) -> [Self; 2] {
        match self {
            Self::Straight(a, b) => {
                let middle = [a[0] + share * (b[0] - a[0]), a[1] + share * (b[1] - a[1])];
                [Self::Straight(*a, middle), Self::Straight(middle, *b)]
            }
            Self::Curved { curve, from, to } => {
                let middle = from + share * (to - from);
                [
                    Self::Curved {
                        curve: curve.clone(),
                        from: *from,
                        to: middle,
                    },
                    Self::Curved {
                        curve: curve.clone(),
                        from: middle,
                        to: *to,
                    },
                ]
            }
        }
    }
}

/// The parameters of a point of a cylinder or a torus in binary64.
///
/// The frame is read from the kernel's own chart at three parameter pairs,
/// and the reading is kept only where it gives back the parameters of
/// points the kernel's chart made. Any other surface, and a surface whose
/// reading does not check, goes through the kernel's chart inverse.
#[derive(Clone, Debug)]
pub(super) enum Reading {
    Cylinder {
        /// The point of the axis where the second parameter is zero.
        base: V,
        axis: V,
        /// Unit directions across the axis at a quarter turn.
        across: [V; 2],
        /// What the second parameter gains per millimetre along the axis.
        rate: f64,
        radius: f64,
    },
    Torus {
        centre: V,
        /// The unit axis, turned so that the tube parameter rises toward it.
        axis: V,
        across: [V; 2],
        major: f64,
        minor: f64,
    },
}

impl Reading {
    fn of(
        surface: &Surface,
        implicit: &Implicit,
        dec: &mut Decider,
    ) -> Result<Option<Self>, Refusal> {
        let at = |u: f64, v: f64, dec: &mut Decider| -> Result<Option<V>, Refusal> {
            let (Some(u), Some(v)) = (Rational::from_f64_exact(u), Rational::from_f64_exact(v))
            else {
                return Ok(None);
            };
            dec.charge_work(1)?;
            Ok(Some(
                surface
                    .evaluate(
                        &catallax_numbers::Ball::from_rational(&u, 64),
                        &catallax_numbers::Ball::from_rational(&v, 64),
                        dec,
                    )?
                    .map(|value| value.mid().to_f64_nearest()),
            ))
        };
        let quarter = std::f64::consts::FRAC_PI_2;
        let (Some(zero), Some(turned), Some(raised)) = (
            at(0.0, 0.0, dec)?,
            at(quarter, 0.0, dec)?,
            at(
                0.0,
                if matches!(implicit, Implicit::Torus { .. }) {
                    quarter
                } else {
                    1.0
                },
                dec,
            )?,
        ) else {
            return Ok(None);
        };
        let across_axis = |origin: V, axis: V, p: V| {
            let from = sub(p, origin);
            sub(from, super::geometry::mul(axis, dot(from, axis)))
        };
        let reading = match implicit {
            Implicit::Cylinder {
                origin,
                axis,
                radius,
            } => {
                let (Some(first), Some(second)) = (
                    unit(across_axis(*origin, *axis, zero)),
                    unit(across_axis(*origin, *axis, turned)),
                ) else {
                    return Ok(None);
                };
                let height = dot(sub(zero, *origin), *axis);
                let rise = dot(sub(raised, zero), *axis);
                if rise == 0.0 {
                    return Ok(None);
                }
                Self::Cylinder {
                    base: super::geometry::add(*origin, super::geometry::mul(*axis, height)),
                    axis: *axis,
                    across: [first, second],
                    rate: 1.0 / rise,
                    radius: *radius,
                }
            }
            Implicit::Torus {
                centre,
                axis,
                major,
                minor,
            } => {
                let (Some(first), Some(second)) = (
                    unit(across_axis(*centre, *axis, zero)),
                    unit(across_axis(*centre, *axis, turned)),
                ) else {
                    return Ok(None);
                };
                let up = dot(sub(raised, *centre), *axis);
                Self::Torus {
                    centre: *centre,
                    axis: if up >= 0.0 {
                        *axis
                    } else {
                        super::geometry::mul(*axis, -1.0)
                    },
                    across: [first, second],
                    major: *major,
                    minor: *minor,
                }
            }
            _ => return Ok(None),
        };
        // The reading is kept only if it finds the parameters of points the
        // kernel's chart made.
        for (u, v) in [(0.3, 0.7), (2.1, -1.3), (-1.9, 2.6)] {
            let Some(p) = at(u, v, dec)? else {
                return Ok(None);
            };
            let found = reading.parameters(p);
            if super::geometry::distance(reading.point(found), p) > 1e-9 {
                return Ok(None);
            }
            let periodic = [true, matches!(reading, Self::Torus { .. })];
            for (axis, (given, read)) in [(u, found[0]), (v, found[1])].into_iter().enumerate() {
                let mut gap = read - given;
                if periodic[axis] {
                    gap -= (gap / std::f64::consts::TAU).round() * std::f64::consts::TAU;
                }
                if gap.abs() > 1e-9 {
                    return Ok(None);
                }
            }
        }
        Ok(Some(reading))
    }

    /// The point of the surface at two parameters.
    fn point(&self, [u, v]: [f64; 2]) -> V {
        use super::geometry::{add, mul};
        let (sin, cos) = libm::sincos(u);
        match self {
            Self::Cylinder {
                base,
                axis,
                across,
                rate,
                radius,
            } => add(
                add(*base, mul(*axis, v / rate)),
                mul(add(mul(across[0], cos), mul(across[1], sin)), *radius),
            ),
            Self::Torus {
                centre,
                axis,
                across,
                major,
                minor,
            } => {
                let (tube_sin, tube_cos) = libm::sincos(v);
                add(
                    add(
                        *centre,
                        mul(
                            add(mul(across[0], cos), mul(across[1], sin)),
                            major + minor * tube_cos,
                        ),
                    ),
                    mul(*axis, minor * tube_sin),
                )
            }
        }
    }

    fn parameters(&self, p: V) -> [f64; 2] {
        match self {
            Self::Cylinder {
                base,
                axis,
                across,
                rate,
                ..
            } => {
                let from = sub(p, *base);
                [
                    libm::atan2(dot(from, across[1]), dot(from, across[0])),
                    dot(from, *axis) * rate,
                ]
            }
            Self::Torus {
                centre,
                axis,
                across,
                major,
                ..
            } => {
                let from = sub(p, *centre);
                let (x, y) = (dot(from, across[0]), dot(from, across[1]));
                [
                    libm::atan2(y, x),
                    libm::atan2(dot(from, *axis), libm::hypot(x, y) - major),
                ]
            }
        }
    }
}

/// The coordinates a face's points are placed in.
pub(super) enum Chart {
    /// A plane, read along two unit directions across its normal.
    Flat { origin: V, across: [V; 2] },
    /// The surface's own parameters, with the face's boundary in them.
    Parameters {
        /// The binary64 reading of the surface's chart, where it has one.
        reading: Option<Reading>,
        periodic: [bool; 2],
        /// The box of the boundary.
        span: [[f64; 2]; 2],
        trims: Vec<Vec<Trim>>,
    },
}

/// One face of an operand.
pub(super) struct OperandFace {
    pub key: String,
    /// The key of the face of the body this face is, or is a half of.
    pub origin: String,
    pub surface: Surface,
    /// The signed distance of the surface, where it has a closed one.
    pub implicit: Option<Implicit>,
    /// A local reading of a spline carrier whose sections a certified
    /// record supplies. Used only to step beside those sections.
    pub local: Option<Implicit>,
    /// One when the material is behind the signed distance's gradient,
    /// minus one when it is in front of it.
    pub outward: f64,
    pub sense: Sense,
    /// Each loop as edge uses: the edge and its direction of travel.
    pub loops: Vec<Vec<(usize, Sense)>>,
    pub chart: Chart,
    /// A box that holds the face.
    pub bounds: [V; 2],
}

/// Where a point of a face's surface is in the face.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Place {
    Inside,
    Outside,
    /// Within the tolerances of a boundary edge.
    Boundary,
}

#[derive(Clone, Copy)]
pub(super) enum ChartJoins {
    CylinderRulings,
    Periodic,
}

/// One body as the construction reads it.
pub(super) struct Operand {
    pub vertices: Vec<V>,
    pub positions: Vec<[Rational; 3]>,
    pub vertex_keys: Vec<String>,
    pub edges: Vec<OperandEdge>,
    pub faces: Vec<OperandFace>,
    groups: Vec<Vec<usize>>,
    pub group_of: Vec<usize>,
}

fn exact_point(p: V) -> Result<Point3, Refusal> {
    let q = |value: f64| {
        Rational::from_f64_exact(value)
            .ok_or_else(|| refuse("boolean.tolerant-range", "a coordinate is not finite"))
    };
    Ok(Point3::new(
        q(p[0])?.into(),
        q(p[1])?.into(),
        q(p[2])?.into(),
    ))
}

impl Operand {
    /// Reads a definition with its retained u/v curves and edge bounds.
    pub(super) fn read(
        definition: &NumericalDefinition,
        native_trims: &[NumericalNativeTrim],
        tolerance: &dyn Fn(&str) -> f64,
        joins: ChartJoins,
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        dec.charge_work(
            (definition.vertices.len() + definition.edges.len() + definition.faces.len()) as u64,
        )?;
        let vertices: Vec<V> = definition
            .vertices
            .iter()
            .map(|vertex| vertex.position.each_ref().map(Rational::to_f64_nearest))
            .collect();
        let mut edges = Vec::with_capacity(definition.edges.len());
        for edge in &definition.edges {
            let path = Path::read(&edge.curve, dec)?.ok_or_else(|| {
                refuse(
                    "boolean.tolerant-curve",
                    format!("edge {} is not a line, a circle or a spline", edge.key),
                )
            })?;
            edges.push(OperandEdge {
                origin: edge.key.clone(),
                key: edge.key.clone(),
                curve: edge.curve.clone(),
                path,
                parameters: edge.parameters.clone(),
                range: edge.parameters.each_ref().map(Rational::to_f64_nearest),
                ends: edge.vertices,
                tolerance: tolerance(&edge.key),
                chart_only: false,
                uses: Vec::new(),
            });
        }
        let mut natives: BTreeMap<(&str, usize, usize), &NumericalNativeTrim> = BTreeMap::new();
        for native in native_trims {
            natives.insert(
                (native.face.as_str(), native.boundary, native.use_index),
                native,
            );
        }
        let mut faces = Vec::with_capacity(definition.faces.len());
        for (index, face) in definition.faces.iter().enumerate() {
            let implicit = Implicit::read(&face.surface, dec)?;
            let mut loops = Vec::with_capacity(face.loops.len());
            for (boundary, row) in face.loops.iter().enumerate() {
                let mut uses = Vec::with_capacity(row.len());
                for (place, trim) in row.iter().enumerate() {
                    edges[trim.edge].uses.push((index, boundary, place));
                    uses.push((trim.edge, trim.sense));
                }
                loops.push(uses);
            }
            // The side the material is on: the kernel's own normal at a
            // vertex of the face against the gradient read here.
            let mut outward = if face.sense == Sense::Same { 1.0 } else { -1.0 };
            if let Some(implicit) = &implicit {
                let first = face
                    .loops
                    .first()
                    .and_then(|row| row.first())
                    .map(|trim| definition.edges[trim.edge].vertices[0])
                    .ok_or_else(|| {
                        refuse(
                            "boolean.tolerant-face",
                            format!("face {} has no boundary", face.key),
                        )
                    })?;
                let [x, y, z] = definition.vertices[first].position.clone();
                let at = Point3::new(x.into(), y.into(), z.into());
                let natural = face
                    .surface
                    .gradient(&at)
                    .map(|normal| vector64(&normal, dec))
                    .transpose()?
                    .and_then(unit);
                let agreement = natural
                    .zip(implicit.gradient(vertices[first]))
                    .map(|(a, b)| dot(a, b));
                match agreement {
                    Some(value) if value > 0.5 => {}
                    Some(value) if value < -0.5 => outward = -outward,
                    _ => {
                        return Err(refuse(
                            "boolean.tolerant-face",
                            format!("face {} has no normal at its first vertex", face.key),
                        ));
                    }
                }
            }
            let chart = match &implicit {
                Some(Implicit::Plane { origin, normal }) => {
                    // Any direction that is not along the normal gives one
                    // across it.
                    let least = (0..3)
                        .min_by(|a, b| normal[*a].abs().total_cmp(&normal[*b].abs()))
                        .expect("three axes");
                    let mut seed = [0.0; 3];
                    seed[least] = 1.0;
                    let first = unit(cross(*normal, seed)).expect("a unit normal");
                    Chart::Flat {
                        origin: *origin,
                        across: [first, cross(*normal, first)],
                    }
                }
                _ => {
                    let kinds = face.surface.domain();
                    let mut span = [[f64::INFINITY, f64::NEG_INFINITY]; 2];
                    let mut widen = |uv: [f64; 2]| {
                        for axis in 0..2 {
                            span[axis][0] = span[axis][0].min(uv[axis]);
                            span[axis][1] = span[axis][1].max(uv[axis]);
                        }
                    };
                    let mut trims = Vec::with_capacity(face.loops.len());
                    for (boundary, row) in face.loops.iter().enumerate() {
                        let mut pieces = Vec::with_capacity(row.len());
                        for (place, trim) in row.iter().enumerate() {
                            let ends = trim
                                .uv
                                .each_ref()
                                .map(|uv| uv.each_ref().map(Rational::to_f64_nearest));
                            widen(ends[0]);
                            widen(ends[1]);
                            let edge = &edges[trim.edge];
                            let (from, to) = if trim.sense == Sense::Same {
                                (edge.range[0], edge.range[1])
                            } else {
                                (edge.range[1], edge.range[0])
                            };
                            pieces.push(match natives.get(&(face.key.as_str(), boundary, place)) {
                                Some(native) => {
                                    let curve = Curve64::new(&native.curve, dec)?;
                                    for i in 0..=16 {
                                        let at = curve.point(from + (to - from) * i as f64 / 16.0);
                                        widen([at[0], at[1]]);
                                    }
                                    Trim::Curved { curve, from, to }
                                }
                                None => Trim::Straight(ends[0], ends[1]),
                            });
                        }
                        trims.push(pieces);
                    }
                    Chart::Parameters {
                        reading: match &implicit {
                            Some(implicit) => Reading::of(&face.surface, implicit, dec)?,
                            None => None,
                        },
                        periodic: kinds.map(|kind| kind == ParamKind::Periodic),
                        span,
                        trims,
                    }
                }
            };
            // A box round the face. A plane's face is in the box of its
            // edges. Any other is read on a grid over the box of its
            // boundary's parameters, and no point of it is farther from a
            // grid point than two neighbours of the grid are from each other.
            let mut bounds = [[f64::INFINITY; 3], [f64::NEG_INFINITY; 3]];
            let mut hold = |p: V, by: f64| {
                for axis in 0..3 {
                    bounds[0][axis] = bounds[0][axis].min(p[axis] - by);
                    bounds[1][axis] = bounds[1][axis].max(p[axis] + by);
                }
            };
            for trim in face.loops.iter().flatten() {
                let edge = &edges[trim.edge];
                const PIECES: usize = 32;
                let bulge = 0.5 * edge.path.speed() * (edge.range[1] - edge.range[0]).abs()
                    / PIECES as f64
                    + edge.tolerance;
                for i in 0..=PIECES {
                    let t =
                        edge.range[0] + (edge.range[1] - edge.range[0]) * i as f64 / PIECES as f64;
                    hold(edge.path.point(t), bulge);
                }
            }
            if let Chart::Parameters { span, .. } = &chart {
                let side = if implicit.is_some() { 8 } else { 16 };
                dec.charge_work(((side + 1) * (side + 1)) as u64)?;
                let mut grid = Vec::with_capacity((side + 1) * (side + 1));
                for i in 0..=side {
                    for j in 0..=side {
                        let at = [0, 1].map(|axis| {
                            let share = [i, j][axis] as f64 / side as f64;
                            Rational::from_f64_exact(
                                span[axis][0] + (span[axis][1] - span[axis][0]) * share,
                            )
                            .map(|value| catallax_numbers::Ball::from_rational(&value, 64))
                        });
                        let [Some(u), Some(v)] = at else {
                            return Err(refuse(
                                "boolean.tolerant-range",
                                format!("face {} has no finite parameter box", face.key),
                            ));
                        };
                        grid.push(
                            face.surface
                                .evaluate(&u, &v, dec)?
                                .map(|value| value.mid().to_f64_nearest()),
                        );
                    }
                }
                let mut spacing = 0.0f64;
                for i in 0..=side {
                    for j in 0..=side {
                        let here = grid[i * (side + 1) + j];
                        if i < side {
                            spacing = spacing.max(super::geometry::distance(
                                here,
                                grid[(i + 1) * (side + 1) + j],
                            ));
                        }
                        if j < side {
                            spacing = spacing.max(super::geometry::distance(
                                here,
                                grid[i * (side + 1) + j + 1],
                            ));
                        }
                    }
                }
                for p in grid {
                    hold(p, spacing);
                }
            }
            faces.push(OperandFace {
                bounds,
                origin: face.key.clone(),
                key: face.key.clone(),
                surface: face.surface.clone(),
                implicit,
                local: None,
                outward,
                sense: face.sense,
                loops,
                chart,
            });
        }
        let mut operand = Self {
            vertex_keys: definition
                .vertices
                .iter()
                .map(|vertex| vertex.key.clone())
                .collect(),
            positions: definition
                .vertices
                .iter()
                .map(|vertex| vertex.position.clone())
                .collect(),
            vertices,
            edges,
            faces,
            groups: Vec::new(),
            group_of: Vec::new(),
        };
        operand.index_uses(joins, dec);
        Ok(operand)
    }

    /// The vertex a use of an edge starts at.
    fn tail(&self, (edge, sense): (usize, Sense)) -> usize {
        self.edges[edge].ends[usize::from(sense == Sense::Reversed)]
    }

    /// Cuts one edge in two at a parameter. Every use of it becomes two
    /// uses, and the edge itself is left in the table with none.
    fn halve_edge(&mut self, edge: usize, at: f64, dec: &mut Decider) -> Result<usize, Refusal> {
        let point = self.edges[edge].path.point(at);
        let exact = |value: f64| {
            Rational::from_f64_exact(value)
                .ok_or_else(|| refuse("boolean.tolerant-range", "a coordinate is not finite"))
        };
        let vertex = self.vertices.len();
        self.vertices.push(point);
        self.positions
            .push([exact(point[0])?, exact(point[1])?, exact(point[2])?]);
        self.vertex_keys
            .push(format!("{}:half", self.edges[edge].key));
        let parameter = exact(at)?;
        let old = &self.edges[edge];
        let share = (at - old.range[0]) / (old.range[1] - old.range[0]);
        let first = self.edges.len();
        for half in 0..2 {
            let old = &self.edges[edge];
            let path = Path::read(&old.curve, dec)?.expect("the edge was read before");
            let (parameters, range, ends) = if half == 0 {
                (
                    [old.parameters[0].clone(), parameter.clone()],
                    [old.range[0], at],
                    [old.ends[0], vertex],
                )
            } else {
                (
                    [parameter.clone(), old.parameters[1].clone()],
                    [at, old.range[1]],
                    [vertex, old.ends[1]],
                )
            };
            self.edges.push(OperandEdge {
                key: format!("{}:{}", old.key, if half == 0 { "a" } else { "b" }),
                origin: old.origin.clone(),
                curve: old.curve.clone(),
                path,
                parameters,
                range,
                ends,
                tolerance: old.tolerance,
                chart_only: old.chart_only,
                uses: Vec::new(),
            });
        }
        for face in &mut self.faces {
            for (boundary, uses) in face.loops.iter_mut().enumerate() {
                let mut place = 0;
                while place < uses.len() {
                    let (used, sense) = uses[place];
                    if used != edge {
                        place += 1;
                        continue;
                    }
                    let (order, trim_share) = if sense == Sense::Same {
                        ([first, first + 1], share)
                    } else {
                        ([first + 1, first], 1.0 - share)
                    };
                    uses.splice(place..=place, order.map(|half| (half, sense)));
                    if let Chart::Parameters { trims, .. } = &mut face.chart {
                        let halves = trims[boundary][place].halves(trim_share);
                        trims[boundary].splice(place..=place, halves);
                    }
                    place += 2;
                }
            }
        }
        Ok(vertex)
    }

    /// Cuts a full cylinder in two along a second ruling, opposite the seam
    /// or close to that where the opposite ruling meets a
    /// vertex. The Boolean uses this split so that each output chart uses an
    /// edge at most once.
    ///
    /// The tolerant hole does the same with its four quarter cylinders
    /// (`hole::through_tolerant`).
    pub(super) fn unseamed(mut self, floor: f64, dec: &mut Decider) -> Result<Self, Refusal> {
        let mut face = 0;
        while face < self.faces.len() {
            dec.charge_work(1)?;
            let mut seen = BTreeMap::new();
            let mut seam = None;
            for (boundary, uses) in self.faces[face].loops.iter().enumerate() {
                for (place, (edge, _)) in uses.iter().enumerate() {
                    if let Some(first) = seen.insert(*edge, (boundary, place)) {
                        seam = Some((first, (boundary, place)));
                    }
                }
            }
            if let Some(((0, first), (0, second))) = seam
                && self.faces[face].loops.len() == 1
            {
                self.halve_face(face, [first, second], floor, dec)?;
            } else if seam.is_some() {
                return Err(self.no_seam(face));
            }
            face += 1;
        }
        self.index_uses(ChartJoins::CylinderRulings, dec);
        Ok(self)
    }

    fn index_uses(&mut self, joins: ChartJoins, dec: &mut Decider) {
        for edge in &mut self.edges {
            edge.uses.clear();
        }
        for (index, face) in self.faces.iter().enumerate() {
            for (boundary, uses) in face.loops.iter().enumerate() {
                for (place, (edge, _)) in uses.iter().enumerate() {
                    self.edges[*edge].uses.push((index, boundary, place));
                }
            }
        }
        for edge in &mut self.edges {
            let [(a, ..), (b, ..)] = edge.uses.as_slice() else {
                continue;
            };
            let (a, b) = (&self.faces[*a], &self.faces[*b]);
            edge.chart_only = a.sense == b.sense
                && match joins {
                    ChartJoins::CylinderRulings => {
                        matches!(edge.path, Path::Line { .. })
                            && matches!(a.implicit, Some(Implicit::Cylinder { .. }))
                            && a.surface.same_definition(&b.surface)
                    }
                    ChartJoins::Periodic => {
                        a.surface.kind() == b.surface.kind()
                            && a.surface.domain().into_iter().any(|kind| {
                                matches!(kind, ParamKind::Periodic | ParamKind::PeriodicFinite)
                            })
                            && (a.surface.same_definition(&b.surface) || {
                                let mut geometry = GeomStore::default();
                                let first = geometry.add_surface(a.surface.clone());
                                let second = geometry.add_surface(b.surface.clone());
                                geometry.same_surface(first, second, dec).is_coincident()
                            })
                    }
                };
        }
        fn root(groups: &mut [usize], mut face: usize) -> usize {
            while groups[face] != face {
                groups[face] = groups[groups[face]];
                face = groups[face];
            }
            face
        }

        self.group_of = (0..self.faces.len()).collect();
        for edge in self.edges.iter().filter(|edge| edge.chart_only) {
            let [(a, ..), (b, ..)] = edge.uses.as_slice() else {
                continue;
            };
            let a = root(&mut self.group_of, *a);
            let b = root(&mut self.group_of, *b);
            self.group_of[a.max(b)] = a.min(b);
        }
        self.groups = vec![Vec::new(); self.faces.len()];
        for face in 0..self.faces.len() {
            let group = root(&mut self.group_of, face);
            self.group_of[face] = group;
            self.groups[group].push(face);
        }
    }

    fn no_seam(&self, face: usize) -> Refusal {
        refuse(
            "boolean.tolerant-seam",
            format!(
                "face {} goes all the way round its surface, and only a cylinder with one boundary at each end is cut in two for the Boolean",
                self.faces[face].key
            ),
        )
    }

    fn halve_face(
        &mut self,
        face: usize,
        [first, second]: [usize; 2],
        floor: f64,
        dec: &mut Decider,
    ) -> Result<(), Refusal> {
        let (origin, axis) = match &self.faces[face].implicit {
            Some(Implicit::Cylinder { origin, axis, .. }) => (*origin, *axis),
            _ => return Err(self.no_seam(face)),
        };
        let across = |p: V| {
            let from = sub(p, origin);
            sub(from, super::geometry::mul(axis, dot(from, axis)))
        };
        let uses = self.faces[face].loops[0].clone();
        let seam = &self.edges[uses[first].0];
        let Some(toward) = unit(across(
            seam.path.point(0.5 * (seam.range[0] + seam.range[1])),
        )) else {
            return Err(self.no_seam(face));
        };
        // The two chains of the boundary between the two uses of the seam.
        let count = uses.len();
        let chains = [
            (first + 1..second).collect::<Vec<_>>(),
            (second + 1..first + count)
                .map(|i| i % count)
                .collect::<Vec<_>>(),
        ];
        // The half plane through the axis at an angle from the seam: where
        // each chain goes through it, away from every vertex.
        let side = cross(axis, toward);
        let mut cut = None;
        'angles: for degrees in [180.0f64, 150.0, 210.0, 120.0, 240.0] {
            let (sin, cos) = libm::sincos(degrees.to_radians());
            let ray = super::geometry::add(
                super::geometry::mul(toward, cos),
                super::geometry::mul(side, sin),
            );
            let normal = cross(axis, ray);
            let mut found = [None, None];
            for (chain, places) in chains.iter().enumerate() {
                for place in places {
                    let edge = &self.edges[uses[*place].0];
                    let margin = floor + 2.0 * edge.tolerance;
                    let plane = Implicit::Plane { origin, normal };
                    let met = super::geometry::meetings(
                        &edge.path,
                        edge.range,
                        &plane,
                        margin,
                        super::FLATTEST,
                        dec,
                    )?;
                    for meeting in met {
                        let at = match meeting {
                            super::geometry::Meeting::Through { at } => at,
                            super::geometry::Meeting::Along { from, to } => 0.5 * (from + to),
                        };
                        let point = edge.path.point(at);
                        if dot(across(point), ray) <= 0.0 {
                            continue;
                        }
                        let clear = edge.range.iter().all(|end| {
                            super::geometry::distance(point, edge.path.point(*end)) > 64.0 * margin
                        });
                        if !matches!(meeting, super::geometry::Meeting::Through { .. })
                            || !clear
                            || found[chain].replace((uses[*place].0, at)).is_some()
                        {
                            continue 'angles;
                        }
                    }
                }
            }
            if let [Some(a), Some(b)] = found {
                cut = Some([a, b]);
                break;
            }
        }
        let Some([(first_edge, first_at), (second_edge, second_at)]) = cut else {
            return Err(self.no_seam(face));
        };
        let seam_edge = uses[first].0;
        let between = self.halve_edge(first_edge, first_at, dec)?;
        let outside = self.halve_edge(second_edge, second_at, dec)?;
        // The loop again, from the seam's first use: the seam, the chain
        // between its two uses, the seam back, and the chain outside them.
        let uses = self.faces[face].loops[0].clone();
        let start = uses
            .iter()
            .position(|(edge, _)| *edge == seam_edge)
            .expect("the seam is still in the loop");
        let turned: Vec<usize> = (0..uses.len()).map(|i| (start + i) % uses.len()).collect();
        let back = turned
            .iter()
            .skip(1)
            .position(|place| uses[*place].0 == seam_edge)
            .expect("the seam is used twice")
            + 1;
        let at_between = turned
            .iter()
            .position(|place| self.tail(uses[*place]) == between)
            .ok_or_else(|| self.no_seam(face))?;
        let at_outside = turned
            .iter()
            .position(|place| self.tail(uses[*place]) == outside)
            .ok_or_else(|| self.no_seam(face))?;
        if !(at_between > 0 && at_between < back && at_outside > back) {
            return Err(self.no_seam(face));
        }
        // The new ruling, from the cut of the chain between the seam's uses
        // to the cut of the chain outside them.
        let positions = [&self.positions[between], &self.positions[outside]];
        let [x, y, z] = positions[0].clone();
        let direction: [Rational; 3] = std::array::from_fn(|i| &positions[1][i] - &positions[0][i]);
        let [dx, dy, dz] = direction;
        let curve = Curve::Line(catallax_shapes::Line {
            origin: Point3::new(x.into(), y.into(), z.into()),
            dir: catallax_shapes::Vector3::new(dx.into(), dy.into(), dz.into()),
        });
        let ruling = self.edges.len();
        let tolerance = self.edges[first_edge]
            .tolerance
            .max(self.edges[second_edge].tolerance);
        self.edges.push(OperandEdge {
            key: format!("{}:seam", self.faces[face].key),
            origin: format!("{}:seam", self.faces[face].key),
            path: Path::Line {
                origin: self.vertices[between],
                direction: sub(self.vertices[outside], self.vertices[between]),
            },
            curve,
            parameters: [Rational::zero(), Rational::one()],
            range: [0.0, 1.0],
            ends: [between, outside],
            tolerance,
            chart_only: true,
            uses: Vec::new(),
        });
        // One half: the seam, the chain between as far as its cut, and the
        // ruling back, then the chain outside from its cut. The other: the
        // rest of the chain between, the seam back, the chain outside as
        // far as its cut, and the ruling.
        let halves: [Vec<Option<usize>>; 2] = [
            turned[..at_between]
                .iter()
                .map(|place| Some(*place))
                .chain([None])
                .chain(turned[at_outside..].iter().map(|place| Some(*place)))
                .collect(),
            turned[at_between..at_outside]
                .iter()
                .map(|place| Some(*place))
                .chain([None])
                .collect(),
        ];
        let senses = [Sense::Same, Sense::Reversed];
        let old = &self.faces[face];
        let mut made = Vec::with_capacity(2);
        for (half, places) in halves.iter().enumerate() {
            let loops = vec![
                places
                    .iter()
                    .map(|place| match place {
                        Some(place) => uses[*place],
                        None => (ruling, senses[half]),
                    })
                    .collect::<Vec<_>>(),
            ];
            let chart = match &old.chart {
                Chart::Flat { .. } => return Err(self.no_seam(face)),
                Chart::Parameters {
                    reading,
                    periodic,
                    trims,
                    ..
                } => {
                    let mut row = Vec::with_capacity(places.len());
                    for (index, place) in places.iter().enumerate() {
                        row.push(match place {
                            Some(place) => trims[0][*place].clone(),
                            None => {
                                // The ruling joins the end of the trim
                                // before it to the start of the one after.
                                let before = places[(index + places.len() - 1) % places.len()]
                                    .expect("one ruling in a half");
                                let after = places[(index + 1) % places.len()]
                                    .expect("one ruling in a half");
                                Trim::Straight(
                                    trims[0][before].ends()[1],
                                    trims[0][after].ends()[0],
                                )
                            }
                        });
                    }
                    let mut span = [[f64::INFINITY, f64::NEG_INFINITY]; 2];
                    for trim in &row {
                        let mut points = trim.ends().to_vec();
                        if let Trim::Curved { curve, from, to } = trim {
                            for i in 1..16 {
                                let at = curve.point(from + (to - from) * i as f64 / 16.0);
                                points.push([at[0], at[1]]);
                            }
                        }
                        for uv in points {
                            for axis in 0..2 {
                                span[axis][0] = span[axis][0].min(uv[axis]);
                                span[axis][1] = span[axis][1].max(uv[axis]);
                            }
                        }
                    }
                    Chart::Parameters {
                        reading: reading.clone(),
                        periodic: *periodic,
                        span,
                        trims: vec![row],
                    }
                }
            };
            made.push(OperandFace {
                key: if half == 0 {
                    old.key.clone()
                } else {
                    format!("{}:half", old.key)
                },
                origin: old.origin.clone(),
                surface: old.surface.clone(),
                implicit: old.implicit.clone(),
                local: old.local.clone(),
                outward: old.outward,
                sense: old.sense,
                loops,
                chart,
                bounds: old.bounds,
            });
        }
        let second_half = made.pop().expect("two halves");
        self.faces[face] = made.pop().expect("two halves");
        self.faces.push(second_half);
        Ok(())
    }

    /// The unit normal of a face at a point of its surface, out of the
    /// material.
    pub(super) fn normal(&self, face: usize, p: V) -> Option<V> {
        let face = &self.faces[face];
        face.implicit
            .as_ref()
            .or(face.local.as_ref())?
            .gradient(p)
            .map(|gradient| super::geometry::mul(gradient, face.outward))
    }

    /// The surface a face is stepped on: its closed signed distance, or its
    /// local carrier reading.
    pub(super) fn surface_of(&self, face: usize) -> Option<&Implicit> {
        let face = &self.faces[face];
        face.implicit.as_ref().or(face.local.as_ref())
    }

    /// Gives each named spline face a local carrier reading, oriented by the
    /// face's sense against the carrier's natural normal.
    pub(super) fn localise(
        &mut self,
        definition: &NumericalDefinition,
        keys: &BTreeSet<String>,
        radius: f64,
        dec: &mut Decider,
    ) -> Result<(), Refusal> {
        for face in &definition.faces {
            if !keys.contains(&face.key) {
                continue;
            }
            let Surface::BSpline(support) = &face.surface else {
                return Err(refuse(
                    "boolean.tolerant-face",
                    format!("face {} has no spline carrier to read locally", face.key),
                ));
            };
            let local = Implicit::Local(std::sync::Arc::new(super::geometry::Local::of(
                support, radius, dec,
            )?));
            // The reading's gradient is the carrier's natural normal, the one
            // the face's sense is stated against.
            let outward = if face.sense == Sense::Same { 1.0 } else { -1.0 };
            let slot = self
                .faces
                .iter_mut()
                .find(|f| f.key == face.key && f.implicit.is_none())
                .ok_or_else(|| {
                    refuse(
                        "boolean.tolerant-face",
                        format!("face {} is not a fitted face of this operand", face.key),
                    )
                })?;
            slot.local = Some(local);
            slot.outward = outward;
        }
        Ok(())
    }

    /// Which of a face's chart coordinates are periodic, and the middle of
    /// its boundary's box in them.
    pub(super) fn turn(&self, face: usize) -> ([bool; 2], [f64; 2]) {
        match &self.faces[face].chart {
            Chart::Flat { .. } => ([false; 2], [0.0; 2]),
            Chart::Parameters { periodic, span, .. } => (
                *periodic,
                [
                    0.5 * (span[0][0] + span[0][1]),
                    0.5 * (span[1][0] + span[1][1]),
                ],
            ),
        }
    }

    /// The parameters at which a use of an edge starts and ends.
    pub(super) fn travel(&self, edge: usize, sense: Sense) -> (f64, f64) {
        let range = self.edges[edge].range;
        if sense == Sense::Same {
            (range[0], range[1])
        } else {
            (range[1], range[0])
        }
    }

    /// The point of a chart a point of the face's surface is at. A periodic
    /// parameter is taken in the turn nearest the middle of the boundary.
    pub(super) fn chart_point(
        &self,
        face: usize,
        p: V,
        tolerance: &Rational,
        dec: &mut Decider,
    ) -> Result<[f64; 2], Refusal> {
        let face = &self.faces[face];
        match &face.chart {
            Chart::Flat { origin, across } => {
                let from = sub(p, *origin);
                Ok([dot(from, across[0]), dot(from, across[1])])
            }
            Chart::Parameters {
                reading,
                periodic,
                span,
                ..
            } => {
                let local = match &face.local {
                    Some(Implicit::Local(local)) => local.foot(p).map(|(uv, ..)| uv),
                    _ => None,
                };
                let mut uv = match (reading, local) {
                    (Some(reading), _) => reading.parameters(p),
                    // A face with a local reading is placed by its foot.
                    (None, Some(uv)) => {
                        dec.charge_work(4)?;
                        uv
                    }
                    (None, None) => {
                        dec.charge_work(4)?;
                        crate::numerical_embedding::surface_parameters(
                            &face.surface,
                            &exact_point(p)?,
                            tolerance,
                            dec,
                        )?
                        .each_ref()
                        .map(Rational::to_f64_nearest)
                    }
                };
                for axis in 0..2 {
                    if periodic[axis] {
                        let middle = 0.5 * (span[axis][0] + span[axis][1]);
                        let turns = ((middle - uv[axis]) / std::f64::consts::TAU).round();
                        uv[axis] += turns * std::f64::consts::TAU;
                    }
                }
                Ok(uv)
            }
        }
    }

    /// The signed turns of a face's whole boundary round a point of its
    /// chart: not zero inside the face, zero outside it and in its holes.
    pub(super) fn turns(
        &self,
        face: usize,
        q: [f64; 2],
        dec: &mut Decider,
    ) -> Result<i64, Refusal> {
        dec.charge_traversal(1)?;
        let mut winding = Winding::round(q);
        let operand_face = &self.faces[face];
        match &operand_face.chart {
            Chart::Flat { origin, across } => {
                let flat = |p: V| {
                    let from = sub(p, *origin);
                    [dot(from, across[0]), dot(from, across[1])]
                };
                for (edge, sense) in operand_face.loops.iter().flatten() {
                    let (from, to) = self.travel(*edge, *sense);
                    let path = &self.edges[*edge].path;
                    match path {
                        Path::Line { .. } => {
                            winding.chord(flat(path.point(from)), flat(path.point(to)))
                        }
                        _ => winding.piece(&|t| flat(path.point(t)), from, to, dec)?,
                    }
                }
            }
            Chart::Parameters { trims, .. } => {
                for trim in trims.iter().flatten() {
                    match trim {
                        Trim::Straight(a, b) => winding.chord(*a, *b),
                        Trim::Curved { curve, from, to } => winding.piece(
                            &|t| {
                                let at = curve.point(t);
                                [at[0], at[1]]
                            },
                            *from,
                            *to,
                            dec,
                        )?,
                    }
                }
            }
        }
        Ok(winding.turns())
    }

    /// Whether a face is a plane or has a binary64 reading of its chart: a
    /// curve on such a face needs no fit by the embedding, or gets its u/v
    /// curve from [`Self::uv_curve`].
    pub(super) fn read_fast(&self, face: usize) -> bool {
        match &self.faces[face].chart {
            Chart::Flat { .. } => true,
            Chart::Parameters { reading, .. } => reading.is_some(),
        }
    }

    /// The u/v curve of a path on a face that has a binary64 reading of its
    /// chart, over the path's own parameter between `parameters`, to
    /// `bound`. `None` for a face with no reading, and where no fit is
    /// within the bound.
    ///
    /// This is the fit the embedding makes of every edge on a curved face:
    /// the path's points are read into the chart at even parameters, a
    /// spline is interpolated through them, and the surface point of the
    /// spline is held against the path at seven places of every span, with
    /// the parameters doubled until it holds. Here the chart is read in
    /// binary64, the bound is the caller's, and the spline is a quintic, so
    /// it holds at far fewer spans than the embedding's cubic and admission
    /// has that many fewer pieces to measure.
    pub(super) fn uv_curve(
        &self,
        face: usize,
        path: &Path,
        parameters: &[Rational; 2],
        bound: f64,
        dec: &mut Decider,
    ) -> Result<Option<catallax_shapes::BSplineCurve>, Refusal> {
        let Chart::Parameters {
            reading: Some(reading),
            periodic,
            span,
            ..
        } = &self.faces[face].chart
        else {
            return Ok(None);
        };
        let (low, high) = if parameters[0] <= parameters[1] {
            (&parameters[0], &parameters[1])
        } else {
            (&parameters[1], &parameters[0])
        };
        let range = [low.to_f64_nearest(), high.to_f64_nearest()];
        if range[1].partial_cmp(&range[0]) != Some(std::cmp::Ordering::Greater) {
            return Ok(None);
        }
        for density in [8usize, 16, 32, 64, 128, 256] {
            dec.charge_work(density as u64)?;
            let ts: Vec<f64> = (0..=density)
                .map(|i| {
                    if i == density {
                        range[1]
                    } else {
                        range[0] + (range[1] - range[0]) * i as f64 / density as f64
                    }
                })
                .collect();
            let mut uvs: Vec<[f64; 2]> = Vec::with_capacity(ts.len());
            for t in &ts {
                let mut uv = reading.parameters(path.point(*t));
                for axis in 0..2 {
                    if periodic[axis] {
                        // The first point is in the turn of the face's
                        // boundary, and each next one follows the one
                        // before it.
                        let toward = match uvs.last() {
                            Some(last) => last[axis],
                            None => 0.5 * (span[axis][0] + span[axis][1]),
                        };
                        uv[axis] += ((toward - uv[axis]) / std::f64::consts::TAU).round()
                            * std::f64::consts::TAU;
                    }
                }
                uvs.push(uv);
            }
            let (knots, controls) =
                crate::numerical_embedding::nurbs::interpolate_quintic(&ts, &uvs, dec)?;
            let fits = ts.windows(2).all(|pair| {
                [0.125, 0.25, 0.375, 0.5, 0.625, 0.75, 0.875]
                    .iter()
                    .all(|share| {
                        let t = pair[0] + share * (pair[1] - pair[0]);
                        let uv = crate::numerical_embedding::nurbs::evaluate(&knots, &controls, t);
                        super::geometry::distance(reading.point(uv), path.point(t)) <= bound
                    })
            });
            if fits {
                let exact = |uv: [f64; 2]| -> Option<[Rational; 3]> {
                    Some([
                        Rational::from_f64_exact(uv[0])?,
                        Rational::from_f64_exact(uv[1])?,
                        Rational::zero(),
                    ])
                };
                let (Some(first), Some(last)) = (exact(uvs[0]), exact(uvs[density])) else {
                    return Ok(None);
                };
                return crate::numerical_embedding::uv_curve(
                    &knots,
                    &controls,
                    [low, high],
                    [first, last],
                    dec,
                )
                .map(Some);
            }
        }
        Ok(None)
    }

    pub(super) fn chart_edge(&self, face: usize, p: V, floor: f64) -> Option<(usize, f64)> {
        self.faces[face]
            .loops
            .iter()
            .flatten()
            .find_map(|(index, _)| {
                let edge = &self.edges[*index];
                if !edge.chart_only {
                    return None;
                }
                let (gap, at) = edge.path.nearest(p, edge.range);
                (gap <= floor).then_some((*index, at))
            })
    }

    pub(super) fn inward(&self, face: usize, edge: usize, p: V, at: f64) -> Option<V> {
        let edge = &self.edges[edge];
        let &(_, row, slot) = edge.uses.iter().find(|(index, ..)| *index == face)?;
        let sense = self.faces[face].loops[row][slot].1;
        let travel = edge.path.tangent(at, edge.range);
        let normal = self.normal(face, p)?;
        let inward = cross(normal, travel);
        Some(
            if (sense == Sense::Reversed) != (edge.range[1] < edge.range[0]) {
                super::geometry::mul(inward, -1.0)
            } else {
                inward
            },
        )
    }

    pub(super) fn charts(&self, face: usize) -> &[usize] {
        &self.groups[self.group_of[face]]
    }

    /// The chart rulings of a physical face.
    pub(super) fn rulings(&self, face: usize) -> BTreeSet<usize> {
        self.charts(face)
            .iter()
            .flat_map(|&chart| self.faces[chart].loops.iter().flatten())
            .filter_map(|(edge, _)| self.edges[*edge].chart_only.then_some(*edge))
            .collect()
    }

    /// Whether a physical face can go all the way round its surface: it has
    /// a chart ruling, or a chart with more than one boundary.
    pub(super) fn goes_round(&self, face: usize) -> bool {
        !self.rulings(face).is_empty()
            || self
                .charts(face)
                .iter()
                .any(|&chart| self.faces[chart].loops.len() > 1)
    }

    pub(super) fn physical_faces(&self) -> impl Iterator<Item = usize> + '_ {
        self.groups
            .iter()
            .filter_map(|group| group.first().copied())
    }

    pub(super) fn physical_bounds(&self, face: usize) -> [V; 2] {
        self.charts(face)
            .iter()
            .fold(self.faces[face].bounds, |bounds, &chart| {
                let other = self.faces[chart].bounds;
                [
                    std::array::from_fn(|i| bounds[0][i].min(other[0][i])),
                    std::array::from_fn(|i| bounds[1][i].max(other[1][i])),
                ]
            })
    }

    pub(super) fn physical_place(
        &self,
        face: usize,
        p: V,
        margin: f64,
        tolerance: &Rational,
        dec: &mut Decider,
    ) -> Result<Place, Refusal> {
        let mut place = Place::Outside;
        for &chart in self.charts(face) {
            match self.place(chart, p, margin, tolerance, dec)? {
                Place::Boundary => return Ok(Place::Boundary),
                Place::Inside => place = Place::Inside,
                Place::Outside => {}
            }
        }
        Ok(place)
    }

    /// The least distance from a point to the boundary edges of a face.
    pub(super) fn clearance(&self, face: usize, p: V) -> f64 {
        self.charts(face)
            .iter()
            .flat_map(|&chart| self.faces[chart].loops.iter().flatten())
            .filter_map(|(edge, _)| {
                let edge = &self.edges[*edge];
                (!edge.chart_only).then(|| edge.path.nearest(p, edge.range).0)
            })
            .fold(f64::INFINITY, f64::min)
    }

    /// Where a point of a face's surface is in the face. `margin` is what
    /// the point's own tolerance and the floor add to each edge's.
    pub(super) fn place(
        &self,
        face: usize,
        p: V,
        margin: f64,
        tolerance: &Rational,
        dec: &mut Decider,
    ) -> Result<Place, Refusal> {
        for (edge, _) in self.faces[face].loops.iter().flatten() {
            dec.charge_work(1)?;
            let edge = &self.edges[*edge];
            if edge.chart_only {
                continue;
            }
            let (away, _) = edge.path.nearest(p, edge.range);
            if away <= margin + 2.0 * edge.tolerance {
                return Ok(Place::Boundary);
            }
        }
        if let Some((edge, _)) = self.chart_edge(face, p, margin.min(CHART_JOIN)) {
            return Ok(
                if self.edges[edge].uses.iter().map(|(index, ..)| *index).min() == Some(face) {
                    Place::Inside
                } else {
                    Place::Outside
                },
            );
        }
        if let Chart::Parameters { periodic, span, .. } = &self.faces[face].chart {
            let q = self.chart_point(face, p, tolerance, dec)?;
            for axis in 0..2 {
                // Outside the box of the boundary is outside the face. A
                // periodic parameter was already brought to the box's turn.
                let slack = if periodic[axis] { 1e-9 } else { 0.0 };
                if q[axis] < span[axis][0] - slack || q[axis] > span[axis][1] + slack {
                    return Ok(Place::Outside);
                }
            }
            return Ok(if self.turns(face, q, dec)? != 0 {
                Place::Inside
            } else {
                Place::Outside
            });
        }
        let q = self.chart_point(face, p, tolerance, dec)?;
        Ok(if self.turns(face, q, dec)? != 0 {
            Place::Inside
        } else {
            Place::Outside
        })
    }
}
