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
    Cone {
        apex: V,
        axis: V,
        across: [V; 2],
        /// The radius gained per millimetre along the axis.
        slope: f64,
    },
    Sphere {
        centre: V,
        axis: V,
        across: [V; 2],
        radius: f64,
    },
    Elliptic {
        origin: V,
        axis: V,
        across: [V; 2],
        half: [f64; 2],
    },
}

/// A binary64 reading of a face's chart, both ways.
#[derive(Clone, Copy)]
pub(super) enum Sheet<'a> {
    Analytic(&'a Reading),
    Patch(&'a super::geometry::Local),
}

impl Sheet<'_> {
    pub(super) fn parameters(self, p: V) -> Option<[f64; 2]> {
        match self {
            Self::Analytic(reading) => Some(reading.parameters(p)),
            Self::Patch(local) => local.foot(p).map(|(uv, ..)| uv),
        }
    }

    pub(super) fn point(self, uv: [f64; 2]) -> V {
        match self {
            Self::Analytic(reading) => reading.point(uv),
            Self::Patch(local) => local.point(uv),
        }
    }
}

impl Reading {
    /// The reading of a cone, a sphere or an elliptical wall, from its own
    /// frame: the first parameter turns from the reference direction, and the
    /// second is the distance along the axis, or the latitude.
    fn round(surface: &Surface, dec: &mut Decider) -> Result<Option<Self>, Refusal> {
        let frame = |axis: &catallax_shapes::Vector3,
                     reference: &catallax_shapes::Vector3|
         -> Result<Option<(V, [V; 2])>, Refusal> {
            let axis = unit(vector64(axis, dec)?);
            let first = unit(vector64(reference, dec)?);
            Ok(axis
                .zip(first)
                .map(|(axis, first)| (axis, [first, cross(axis, first)])))
        };
        Ok(match surface {
            Surface::Cone(cone) => match frame(&cone.axis, &cone.ref_dir)? {
                Some((axis, across)) => Some(Self::Cone {
                    apex: super::geometry::point64(&cone.apex, dec)?,
                    axis,
                    across,
                    slope: super::geometry::number(&cone.slope, dec)?,
                }),
                None => None,
            },
            Surface::Sphere(sphere) => match frame(&sphere.axis, &sphere.ref_dir)? {
                Some((axis, across)) => Some(Self::Sphere {
                    centre: super::geometry::point64(&sphere.center, dec)?,
                    axis,
                    across,
                    radius: super::geometry::number(&sphere.radius, dec)?,
                }),
                None => None,
            },
            Surface::EllipticCylinder(wall) => match frame(&wall.axis, &wall.major_dir)? {
                Some((axis, across)) => Some(Self::Elliptic {
                    origin: super::geometry::point64(&wall.origin, dec)?,
                    axis,
                    across,
                    half: [
                        super::geometry::number(&wall.major_sq, dec)?.sqrt(),
                        super::geometry::number(&wall.minor_sq, dec)?.sqrt(),
                    ],
                }),
                None => None,
            },
            _ => None,
        })
    }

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
            Self::Cone {
                apex,
                axis,
                across,
                slope,
            } => add(
                add(*apex, mul(*axis, v)),
                mul(add(mul(across[0], cos), mul(across[1], sin)), v * slope),
            ),
            Self::Elliptic {
                origin,
                axis,
                across,
                half,
            } => add(
                add(*origin, mul(*axis, v)),
                add(mul(across[0], half[0] * cos), mul(across[1], half[1] * sin)),
            ),
            Self::Sphere {
                centre,
                axis,
                across,
                radius,
            } => {
                let (up, out) = libm::sincos(v);
                add(
                    add(
                        *centre,
                        mul(add(mul(across[0], cos), mul(across[1], sin)), radius * out),
                    ),
                    mul(*axis, radius * up),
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
            Self::Cone {
                apex, axis, across, ..
            } => {
                let from = sub(p, *apex);
                [
                    libm::atan2(dot(from, across[1]), dot(from, across[0])),
                    dot(from, *axis),
                ]
            }
            Self::Elliptic {
                origin,
                axis,
                across,
                half,
            } => {
                let from = sub(p, *origin);
                [
                    libm::atan2(
                        dot(from, across[1]) / half[1],
                        dot(from, across[0]) / half[0],
                    ),
                    dot(from, *axis),
                ]
            }
            Self::Sphere {
                centre,
                axis,
                across,
                ..
            } => {
                let from = sub(p, *centre);
                let (x, y) = (dot(from, across[0]), dot(from, across[1]));
                [
                    libm::atan2(y, x),
                    libm::atan2(dot(from, *axis), libm::hypot(x, y)),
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
    /// Whether the other body does not come near the face. Nothing of such a
    /// face is read but its box and its edges.
    pub far: bool,
}

impl OperandFace {
    /// The binary64 reading of the face's chart, where it has one.
    pub(super) fn sheet(&self) -> Option<Sheet<'_>> {
        if let Some(Implicit::Patch(local)) = &self.implicit {
            return Some(Sheet::Patch(local));
        }
        match &self.chart {
            Chart::Parameters {
                reading: Some(reading),
                ..
            } => Some(Sheet::Analytic(reading)),
            _ => None,
        }
    }

    /// The u/v ends of one use of the face's boundary.
    pub(super) fn trim_ends(&self, row: usize, slot: usize) -> Option<[[f64; 2]; 2]> {
        match &self.chart {
            Chart::Parameters { trims, .. } => Some(trims.get(row)?.get(slot)?.ends()),
            Chart::Flat { .. } => None,
        }
    }

    /// What one of the face's parameters gains in a whole turn, where it
    /// comes back.
    pub(super) fn turn(&self, axis: usize) -> Option<f64> {
        if let Some(Implicit::Patch(local)) = &self.implicit {
            let [low, high] = local.domain()[axis];
            return Some(high - low);
        }
        match &self.chart {
            Chart::Parameters { periodic, .. } if periodic[axis] => Some(std::f64::consts::TAU),
            _ => None,
        }
    }

    /// Whether a point is the apex of the cone the face is on, where the
    /// first parameter has no value.
    pub(super) fn at_apex(&self, p: V) -> bool {
        matches!(&self.implicit, Some(Implicit::Cone { apex, .. })
            if super::geometry::distance(*apex, p) <= CHART_JOIN)
    }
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
    /// The seams of every surface, and the rulings between two charts of one
    /// cylinder or cone. The mode of a cut in a body whose edges were
    /// measured, which reads cones, spheres and spline faces too.
    Seams,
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
        Self::read_near(definition, native_trims, tolerance, joins, None, dec)
    }

    /// The faces of a definition that stay clear of a box, by their own
    /// boxes, and those boxes. A plane, a cylinder and a cone lie in the box
    /// of their edges, because each point is on a straight line between two
    /// boundary points.
    fn far_faces(
        definition: &NumericalDefinition,
        edges: &[OperandEdge],
        near: Option<&[V; 2]>,
        dec: &mut Decider,
    ) -> Result<(Vec<bool>, Vec<[V; 2]>), Refusal> {
        let edge_boxes: Vec<[V; 2]> = edges
            .iter()
            .map(|edge| super::section::path_box(&edge.path, edge.range, edge.tolerance))
            .collect();
        dec.charge_work(edges.len() as u64)?;
        let mut boxes = Vec::with_capacity(definition.faces.len());
        for face in &definition.faces {
            let mut bounds = [[f64::INFINITY; 3], [f64::NEG_INFINITY; 3]];
            let mut hold = |low: V, high: V| {
                for axis in 0..3 {
                    bounds[0][axis] = bounds[0][axis].min(low[axis]);
                    bounds[1][axis] = bounds[1][axis].max(high[axis]);
                }
            };
            for trim in face.loops.iter().flatten() {
                let [low, high] = edge_boxes[trim.edge];
                hold(low, high);
            }
            let mut ball = |centre: V, radius: f64| {
                hold(centre.map(|c| c - radius), centre.map(|c| c + radius));
            };
            match &face.surface {
                Surface::Sphere(sphere) => ball(
                    super::geometry::point64(&sphere.center, dec)?,
                    super::geometry::number(&sphere.radius, dec)?,
                ),
                Surface::Torus(torus) => ball(
                    super::geometry::point64(&torus.center, dec)?,
                    super::geometry::number(&torus.major, dec)?
                        + super::geometry::number(&torus.minor, dec)?,
                ),
                Surface::BSpline(support) => {
                    dec.charge_work(support.carrier().controls().len() as u64)?;
                    for control in support.carrier().controls() {
                        ball(super::geometry::point64(control, dec)?, 0.0);
                    }
                }
                _ => {}
            }
            boxes.push(bounds);
        }
        let mut far: Vec<bool> = boxes
            .iter()
            .map(|bounds| near.is_some_and(|near| super::section::boxes_apart(bounds, near)))
            .collect();
        // The charts of one face are all read or none is.
        let mut users = vec![Vec::new(); edges.len()];
        for (index, face) in definition.faces.iter().enumerate() {
            for trim in face.loops.iter().flatten() {
                users[trim.edge].push(index);
            }
        }
        loop {
            let mut changed = false;
            for pair in &users {
                if let [a, b] = pair[..]
                    && far[a] != far[b]
                    && definition.faces[a]
                        .surface
                        .same_definition(&definition.faces[b].surface)
                {
                    far[a] = false;
                    far[b] = false;
                    changed = true;
                }
            }
            if !changed {
                break;
            }
        }
        Ok((far, boxes))
    }

    /// [`Self::read`], where only the faces that reach into the box `near`
    /// are read in full.
    pub(super) fn read_near(
        definition: &NumericalDefinition,
        native_trims: &[NumericalNativeTrim],
        tolerance: &dyn Fn(&str) -> f64,
        joins: ChartJoins,
        near: Option<&[V; 2]>,
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        let seams = matches!(joins, ChartJoins::Seams);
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
            let path = Path::read(&edge.curve, dec)?
                .filter(|path| seams || !matches!(path, Path::Ellipse { .. }))
                .ok_or_else(|| {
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
        let rough = if seams {
            Some(Self::far_faces(definition, &edges, near, dec)?)
        } else {
            None
        };
        let mut faces = Vec::with_capacity(definition.faces.len());
        for (index, face) in definition.faces.iter().enumerate() {
            let far = rough.as_ref().is_some_and(|(far, _)| far[index]);
            let mut implicit = if far {
                None
            } else if seams {
                Implicit::read_any(&face.surface, dec)?
            } else {
                Implicit::read(&face.surface, dec)?
            };
            // The smallest radius of a cone's face is on its boundary. A
            // face that goes to the apex is stepped on from a sixteenth of
            // its largest one.
            if let Some(Implicit::Cone {
                apex, axis, least, ..
            }) = &mut implicit
            {
                let mut radii = [f64::INFINITY, 0.0f64];
                for trim in face.loops.iter().flatten() {
                    let edge = &edges[trim.edge];
                    for i in 0..=8 {
                        let t =
                            edge.range[0] + (edge.range[1] - edge.range[0]) * f64::from(i) / 8.0;
                        let from = sub(edge.path.point(t), *apex);
                        let radius = super::geometry::norm(sub(
                            from,
                            super::geometry::mul(*axis, dot(from, *axis)),
                        ));
                        radii = [radii[0].min(radius), radii[1].max(radius)];
                    }
                }
                *least = radii[0].max(radii[1] / 16.0);
            }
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
            if far {
                let sides = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0]];
                faces.push(OperandFace {
                    bounds: rough.as_ref().expect("a far face has a box").1[index],
                    origin: face.key.clone(),
                    key: face.key.clone(),
                    surface: face.surface.clone(),
                    implicit: None,
                    local: None,
                    outward,
                    sense: face.sense,
                    loops,
                    chart: Chart::Flat {
                        origin: [0.0; 3],
                        across: sides,
                    },
                    far: true,
                });
                continue;
            }
            // A carrier's reading has the natural normal the sense is
            // stated against.
            if let Some(implicit) = implicit
                .as_ref()
                .filter(|implicit| !matches!(implicit, Implicit::Patch(_)))
            {
                let first = face
                    .loops
                    .iter()
                    .flatten()
                    .flat_map(|trim| definition.edges[trim.edge].vertices)
                    // A cone has no normal at its apex.
                    .find(|vertex| {
                        !matches!(implicit, Implicit::Cone { apex, .. }
                            if super::geometry::distance(*apex, vertices[*vertex]) <= CHART_JOIN)
                    })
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
                            Some(
                                Implicit::Cone { .. }
                                | Implicit::Sphere { .. }
                                | Implicit::Elliptic { .. },
                            ) => Reading::round(&face.surface, dec)?,
                            Some(Implicit::Patch(_)) | None => None,
                            Some(implicit) => Reading::of(&face.surface, implicit, dec)?,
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
            if let Some((_, boxes)) = &rough {
                let [low, high] = boxes[index];
                hold(low, 0.0);
                hold(high, 0.0);
            } else if let Chart::Parameters { span, .. } = &chart {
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
                far: false,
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
    ///
    /// With `touched`, only those faces are cut, whatever surface they go
    /// round ([`Self::split_face`]); every other face keeps its seam.
    pub(super) fn unseamed(
        mut self,
        mut touched: Option<BTreeSet<usize>>,
        floor: f64,
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        let mut face = 0;
        while face < self.faces.len() {
            dec.charge_work(1)?;
            if touched.as_ref().is_some_and(|faces| !faces.contains(&face)) {
                face += 1;
                continue;
            }
            let mut seen = BTreeMap::new();
            let mut seam = None;
            for (boundary, uses) in self.faces[face].loops.iter().enumerate() {
                for (place, (edge, _)) in uses.iter().enumerate() {
                    if let Some(first) = seen.insert(*edge, (boundary, place)) {
                        seam = Some((first, (boundary, place)));
                    }
                }
            }
            if let Some(faces) = &mut touched {
                match seam {
                    Some(((0, first), (0, second))) => {
                        self.split_face(face, [first, second], floor, dec)?;
                        // A whole torus has a second seam: both halves are
                        // looked at again.
                        faces.insert(self.faces.len() - 1);
                        continue;
                    }
                    Some(_) => return Err(self.no_seam(face)),
                    None => {}
                }
            } else if let Some(((0, first), (0, second))) = seam
                && self.faces[face].loops.len() == 1
            {
                self.halve_face(face, [first, second], floor, dec)?;
            } else if seam.is_some() {
                return Err(self.no_seam(face));
            }
            face += 1;
        }
        self.index_uses(
            if touched.is_some() {
                ChartJoins::Seams
            } else {
                ChartJoins::CylinderRulings
            },
            dec,
        );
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
            let same_face = a == b;
            let known = edge.chart_only;
            let (a, b) = (&self.faces[*a], &self.faces[*b]);
            edge.chart_only = a.sense == b.sense
                && match joins {
                    ChartJoins::Seams => {
                        same_face
                            || known
                            || (matches!(edge.path, Path::Line { .. })
                                && matches!(
                                    a.surface,
                                    Surface::Cylinder(_)
                                        | Surface::Cone(_)
                                        | Surface::EllipticCylinder(_)
                                )
                                && a.surface.same_definition(&b.surface))
                    }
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
        let Some(cut) = cut else {
            return Err(self.no_seam(face));
        };
        self.cut_apart(face, uses[first].0, cut, None, &[], dec)
    }

    /// Cuts a face that goes all the way round in two, along a line of its
    /// own chart between the two uses of its seam. The line is a ruling of a
    /// cylinder or a cone, and an arc of a torus or a sphere. A hole of the
    /// face goes to the half it is in, and no hole is cut.
    fn split_face(
        &mut self,
        face: usize,
        [first, second]: [usize; 2],
        floor: f64,
        dec: &mut Decider,
    ) -> Result<(), Refusal> {
        use super::geometry::{add, distance, mul};
        let uses = self.faces[face].loops[0].clone();
        let count = uses.len();
        let chains = [
            (first + 1..second).collect::<Vec<_>>(),
            (second + 1..first + count)
                .map(|i| i % count)
                .collect::<Vec<_>>(),
        ];
        let Chart::Parameters { trims, .. } = &self.faces[face].chart else {
            return Err(self.no_seam(face));
        };
        // The two uses of the seam are a turn apart in one parameter.
        let (one, two) = (trims[0][first].ends()[0], trims[0][second].ends()[1]);
        let axis = usize::from((one[1] - two[1]).abs() > (one[0] - two[0]).abs());
        let low = one[axis].min(two[axis]);
        let turn = (one[axis] - two[axis]).abs();
        const PIECES: usize = 32;
        let along = |trim: &Trim, share: f64| -> [f64; 2] {
            match trim {
                Trim::Straight(a, b) => [0, 1].map(|k| a[k] + share * (b[k] - a[k])),
                Trim::Curved { curve, from, to } => {
                    let at = curve.point(from + share * (to - from));
                    [at[0], at[1]]
                }
            }
        };
        let mut chosen = None;
        'shares: for share in [0.5, 0.42, 0.58, 0.33, 0.67, 0.25, 0.75] {
            let at = low + share * turn;
            let mut inner = Vec::with_capacity(trims.len() - 1);
            for row in &trims[1..] {
                dec.charge_work(row.len() as u64)?;
                let values = row.iter().flat_map(|trim| {
                    (0..=PIECES).map(|i| along(trim, i as f64 / PIECES as f64)[axis])
                });
                let (least, most) = values.fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), v| {
                    (a.min(v), b.max(v))
                });
                if least < at + 1e-6 * turn && most > at - 1e-6 * turn {
                    continue 'shares;
                }
                inner.push(least > at);
            }
            let mut found = [None, None];
            for (chain, places) in chains.iter().enumerate() {
                for &place in places {
                    let trim = &trims[0][place];
                    let (edge, sense) = uses[place];
                    let (from, to) = self.travel(edge, sense);
                    dec.charge_work(1)?;
                    for i in 0..PIECES {
                        let (mut a, mut b) =
                            (i as f64 / PIECES as f64, (i + 1) as f64 / PIECES as f64);
                        let side = |share: f64| along(trim, share)[axis] > at;
                        let before = side(a);
                        if before == side(b) {
                            continue;
                        }
                        for _ in 0..60 {
                            let middle = 0.5 * (a + b);
                            if side(middle) == before {
                                a = middle;
                            } else {
                                b = middle;
                            }
                        }
                        let share = 0.5 * (a + b);
                        let own = &self.edges[edge];
                        let t = from + share * (to - from);
                        let point = own.path.point(t);
                        let margin = floor + 2.0 * own.tolerance;
                        let clear = own
                            .range
                            .iter()
                            .all(|end| distance(point, own.path.point(*end)) > 8.0 * margin);
                        if !clear
                            || found[chain]
                                .replace((edge, t, along(trim, share)[1 - axis]))
                                .is_some()
                        {
                            continue 'shares;
                        }
                    }
                }
            }
            if let [Some(a), Some(b)] = found {
                chosen = Some((at, [a, b], inner));
                break;
            }
        }
        let Some((at, [a, b], inner)) = chosen else {
            return Err(self.no_seam(face));
        };
        // The half between the seam's two uses starts where the first use
        // ends, so it is the low half when that use is on the low side.
        let between_is_low = one[axis] < two[axis];
        let inner: Vec<bool> = inner
            .into_iter()
            .map(|high| high == between_is_low)
            .collect();
        let sheet = self.faces[face].sheet();
        let circle = |centre: V, normal: V, reference: V, radius: f64| -> Result<Curve, Refusal> {
            let [x, y, z] = centre.map(Rational::from_f64_exact);
            let (Some(x), Some(y), Some(z), Some(radius)) =
                (x, y, z, Rational::from_f64_exact(radius))
            else {
                return Err(refuse(
                    "boolean.tolerant-range",
                    "a coordinate is not finite",
                ));
            };
            let normal = crate::fillet::numerical::native::exact_vector(normal)?;
            Ok(Curve::Circle(catallax_shapes::Circle {
                center: Point3::new(x.into(), y.into(), z.into()),
                radius_sq: catallax_numbers::Real::from_rational(&radius * &radius),
                ref_dir: crate::fillet::numerical::native::perpendicular(&normal, reference)?,
                normal: crate::fillet::numerical::native::real_vector(normal),
            }))
        };
        let curve = match (sheet, axis) {
            (
                Some(Sheet::Analytic(
                    Reading::Cylinder { .. } | Reading::Cone { .. } | Reading::Elliptic { .. },
                )),
                0,
            ) => None,
            (
                Some(Sheet::Analytic(Reading::Torus {
                    centre,
                    axis: pole,
                    across,
                    major,
                    minor,
                })),
                0,
            ) => {
                let (sin, cos) = libm::sincos(at);
                let out = add(mul(across[0], cos), mul(across[1], sin));
                Some(circle(
                    add(*centre, mul(out, *major)),
                    cross(out, *pole),
                    out,
                    *minor,
                )?)
            }
            (
                Some(Sheet::Analytic(Reading::Torus {
                    centre,
                    axis: pole,
                    across,
                    major,
                    minor,
                })),
                1,
            ) => {
                let (sin, cos) = libm::sincos(at);
                Some(circle(
                    add(*centre, mul(*pole, minor * sin)),
                    cross(across[0], across[1]),
                    across[0],
                    major + minor * cos,
                )?)
            }
            (
                Some(Sheet::Analytic(Reading::Sphere {
                    centre,
                    axis: pole,
                    across,
                    radius,
                })),
                0,
            ) => {
                let (sin, cos) = libm::sincos(at);
                let out = add(mul(across[0], cos), mul(across[1], sin));
                Some(circle(*centre, cross(out, *pole), out, *radius)?)
            }
            _ => return Err(self.no_seam(face)),
        };
        let ruling = curve.map(|curve| (curve, [a.2, b.2]));
        self.cut_apart(
            face,
            uses[first].0,
            [(a.0, a.1), (b.0, b.1)],
            ruling,
            &inner,
            dec,
        )
    }

    /// Cuts a face in two between a point of each of the two chains of its
    /// outer boundary, along `ruling` over its two parameters, or along the
    /// straight line between the two points. `between` says of each hole
    /// whether it is in the half that holds the rest of the chain between the
    /// seam's two uses.
    fn cut_apart(
        &mut self,
        face: usize,
        seam_edge: usize,
        [(first_edge, first_at), (second_edge, second_at)]: [(usize, f64); 2],
        ruling: Option<(Curve, [f64; 2])>,
        between_holes: &[bool],
        dec: &mut Decider,
    ) -> Result<(), Refusal> {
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
        let (curve, path, parameters, range) = match ruling {
            Some((curve, range)) => {
                let path = Path::read(&curve, dec)?.ok_or_else(|| self.no_seam(face))?;
                let [Some(from), Some(to)] = range.map(Rational::from_f64_exact) else {
                    return Err(self.no_seam(face));
                };
                (curve, path, [from, to], range)
            }
            None => {
                let [x, y, z] = positions[0].clone();
                let direction: [Rational; 3] =
                    std::array::from_fn(|i| &positions[1][i] - &positions[0][i]);
                let [dx, dy, dz] = direction;
                (
                    Curve::Line(catallax_shapes::Line {
                        origin: Point3::new(x.into(), y.into(), z.into()),
                        dir: catallax_shapes::Vector3::new(dx.into(), dy.into(), dz.into()),
                    }),
                    Path::Line {
                        origin: self.vertices[between],
                        direction: sub(self.vertices[outside], self.vertices[between]),
                    },
                    [Rational::zero(), Rational::one()],
                    [0.0, 1.0],
                )
            }
        };
        let ruling = self.edges.len();
        let tolerance = self.edges[first_edge]
            .tolerance
            .max(self.edges[second_edge].tolerance);
        self.edges.push(OperandEdge {
            key: format!("{}:seam", self.faces[face].key),
            origin: format!("{}:seam", self.faces[face].key),
            path,
            curve,
            parameters,
            range,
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
            let mut loops = vec![
                places
                    .iter()
                    .map(|place| match place {
                        Some(place) => uses[*place],
                        None => (ruling, senses[half]),
                    })
                    .collect::<Vec<_>>(),
            ];
            // The second half holds the rest of the chain between.
            let holes: Vec<usize> = (0..old.loops.len() - 1)
                .filter(|hole| between_holes.get(*hole) == Some(&(half == 1)))
                .map(|hole| hole + 1)
                .collect();
            loops.extend(holes.iter().map(|hole| old.loops[*hole].clone()));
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
                        trims: std::iter::once(row)
                            .chain(holes.iter().map(|hole| trims[*hole].clone()))
                            .collect(),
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
                far: false,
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
                let local = match (&face.local, &face.implicit) {
                    (Some(Implicit::Local(local)), _) | (_, Some(Implicit::Patch(local))) => {
                        local.foot(p).map(|(uv, ..)| uv)
                    }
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
                    // Two edges that meet are read at one point there. Each
                    // one's own end is a rounding away from the other's, and
                    // a ray between the two would count wrong.
                    let ends = self.edges[*edge].ends.map(|end| flat(self.vertices[end]));
                    let [first, last] = if *sense == Sense::Same {
                        ends
                    } else {
                        [ends[1], ends[0]]
                    };
                    match path {
                        Path::Line { .. } => winding.chord(first, last),
                        _ => winding.piece(
                            &|t| {
                                if t.total_cmp(&from).is_eq() {
                                    first
                                } else if t.total_cmp(&to).is_eq() {
                                    last
                                } else {
                                    flat(path.point(t))
                                }
                            },
                            from,
                            to,
                            dec,
                        )?,
                    }
                }
            }
            Chart::Parameters { trims, .. } => {
                for row in trims {
                    let ends: Vec<_> = row.iter().map(Trim::ends).collect();
                    for (place, trim) in row.iter().enumerate() {
                        // One point for both trims at a corner, as above. At
                        // the apex of a cone the two are different points.
                        let before = ends[(place + row.len() - 1) % row.len()][1];
                        let [own, last] = ends[place];
                        let first = if (0..2).all(|k| (before[k] - own[k]).abs() < 1e-6) {
                            before
                        } else {
                            own
                        };
                        match trim {
                            Trim::Straight(..) => winding.chord(first, last),
                            Trim::Curved { curve, from, to } => winding.piece(
                                &|t| {
                                    if t.total_cmp(from).is_eq() {
                                        first
                                    } else if t.total_cmp(to).is_eq() {
                                        last
                                    } else {
                                        let at = curve.point(t);
                                        [at[0], at[1]]
                                    }
                                },
                                *from,
                                *to,
                                dec,
                            )?,
                        }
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
            Chart::Parameters { .. } => self.faces[face].sheet().is_some(),
        }
    }

    /// The u/v curve of a path on a curved face between two given u/v
    /// points, all in the edge's own direction. `None` where the straight
    /// line between them is the path's own copy to `bound`.
    ///
    /// The ends are the values the loop's corners have. A corner taken over
    /// from an old edge is off this path by that edge's own gap, and the
    /// bound here gives way by twice that; admission measures what is left.
    pub(super) fn uv_between(
        &self,
        face: usize,
        path: &Path,
        parameters: &[Rational; 2],
        ends: &[[Rational; 2]; 2],
        bound: f64,
        dec: &mut Decider,
    ) -> Result<Option<catallax_shapes::BSplineCurve>, Refusal> {
        use super::geometry::distance;
        let failed = || {
            refuse(
                "boolean.tolerant-fit",
                format!("a new edge has no copy on face {}", self.faces[face].key),
            )
        };
        let sheet = self.faces[face].sheet().ok_or_else(failed)?;
        let rising = parameters[0] < parameters[1];
        let order = if rising { [0, 1] } else { [1, 0] };
        let [low, high] = order.map(|i| &parameters[i]);
        let ends = order.map(|i| &ends[i]);
        let range = [low.to_f64_nearest(), high.to_f64_nearest()];
        let near = ends.map(|uv| uv.each_ref().map(Rational::to_f64_nearest));
        // No copy is nearer the path than the face itself is.
        let mut off = 0.0f64;
        for i in 0..=32 {
            let p = path.point(range[0] + (range[1] - range[0]) * f64::from(i) / 32.0);
            if let Some(uv) = sheet.parameters(p) {
                off = off.max(distance(sheet.point(uv), p));
            }
        }
        dec.charge_work(4)?;
        let bound = bound
            + 2.0 * off
            + 2.0
                * (0..2)
                    .map(|i| distance(sheet.point(near[i]), path.point(range[i])))
                    .fold(0.0, f64::max);
        let at = |share: f64| range[0] + share * (range[1] - range[0]);
        dec.charge_work(2)?;
        let straight = (1..16).all(|i| {
            let share = f64::from(i) / 16.0;
            let uv = [0, 1].map(|k| near[0][k] + share * (near[1][k] - near[0][k]));
            distance(sheet.point(uv), path.point(at(share))) <= bound
        });
        // An atlas face keeps a curve for every use of its boundary.
        let atlas = matches!(
            self.faces[face].surface,
            Surface::BSpline(catallax_shapes::SplineSupport::RationalAtlas(_))
        );
        if straight && !atlas {
            return Ok(None);
        }
        let periodic = match &self.faces[face].chart {
            Chart::Parameters { periodic, .. } => *periodic,
            Chart::Flat { .. } => [false; 2],
        };
        let domain = match sheet {
            Sheet::Patch(local) => Some(local.domain()),
            Sheet::Analytic(_) => None,
        };
        // A fitted path is smooth between its knots and less so at them, so
        // the copy is fitted knot span by knot span.
        let mut cuts = vec![range[0]];
        if let Path::Spline { curve, .. } = path {
            cuts.extend(
                curve
                    .internal_knots()
                    .iter()
                    .copied()
                    .filter(|knot| range[0] < *knot && *knot < range[1]),
            );
            cuts.dedup();
        }
        cuts.push(range[1]);
        // One quartic for each interval. An interval that does not hold is
        // halved, so a copy that turns fast in one place is cut finely there
        // only.
        const PIECES: usize = 4;
        for _ in 0..24 {
            let density = PIECES * (cuts.len() - 1);
            if density > 4096 {
                break;
            }
            dec.charge_work(density as u64)?;
            let mut ts = vec![range[0]];
            let mut breaks = vec![0];
            for pair in cuts.windows(2) {
                for i in 1..=PIECES {
                    ts.push(if i == PIECES {
                        pair[1]
                    } else {
                        pair[0] + (pair[1] - pair[0]) * i as f64 / PIECES as f64
                    });
                }
                breaks.push(ts.len() - 1);
            }
            let mut uvs = Vec::with_capacity(ts.len());
            uvs.push(near[0]);
            for t in &ts[1..density] {
                let mut uv = sheet.parameters(path.point(*t)).ok_or_else(failed)?;
                let last = uvs[uvs.len() - 1];
                for axis in 0..2 {
                    if periodic[axis] {
                        uv[axis] += ((last[axis] - uv[axis]) / std::f64::consts::TAU).round()
                            * std::f64::consts::TAU;
                    }
                }
                uvs.push(uv);
            }
            uvs.push(near[1]);
            let (knots, mut controls) =
                crate::numerical_embedding::piecewise_quartic(&ts, &uvs, &breaks, dec)?;
            if let Some(domain) = domain {
                for control in &mut controls {
                    for axis in 0..2 {
                        control[axis] = control[axis].clamp(domain[axis][0], domain[axis][1]);
                    }
                }
            }
            let holds = |pair: &[f64]| {
                (1..16).all(|i| {
                    let t = pair[0] + f64::from(i) / 16.0 * (pair[1] - pair[0]);
                    let uv = crate::numerical_embedding::nurbs::evaluate(&knots, &controls, t);
                    distance(sheet.point(uv), path.point(t)) <= bound
                })
            };
            let mut finer = vec![range[0]];
            for pair in cuts.windows(2) {
                let middle = 0.5 * (pair[0] + pair[1]);
                if !holds(pair) && pair[0] < middle && middle < pair[1] {
                    finer.push(middle);
                }
                finer.push(pair[1]);
            }
            if std::env::var_os("BORE_DEBUG").is_some() && finer.len() != cuts.len() {
                let bad: Vec<_> = cuts
                    .windows(2)
                    .filter(|p| !holds(p))
                    .map(|p| {
                        let t = 0.5 * (p[0] + p[1]);
                        let uv = crate::numerical_embedding::nurbs::evaluate(&knots, &controls, t);
                        (p[0], p[1], uv, distance(sheet.point(uv), path.point(t)))
                    })
                    .take(3)
                    .collect();
                eprintln!(
                    "DEBUG fit {} cuts {} bound {bound:e} ends {near:?} bad {bad:?}",
                    self.faces[face].key,
                    cuts.len()
                );
            }
            if finer.len() == cuts.len() {
                let [first, last] = ends.map(|uv| [uv[0].clone(), uv[1].clone(), Rational::zero()]);
                return crate::numerical_embedding::uv_curve(
                    &knots,
                    &controls,
                    [low, high],
                    [first, last],
                    dec,
                )
                .map(Some);
            }
            cuts = finer;
        }
        Err(failed())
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
