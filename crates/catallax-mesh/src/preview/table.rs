//! Every turning surface, bounded at every side of its chart's start, by rims
//! that run either way, with its sense flag right and wrong, read by every route
//! and drawn at the usual chord target and at one 64 times coarser: each drawn
//! area and enclosed volume is compared with the true one.
//!
//! The true ones come from the outline of the solid in a half plane through its
//! axis. Where the flag is wrong, that outline also says whether the file
//! describes another solid: if the other part of the surface closes the shell
//! without crossing it, with its inside inside, then that is what the file says
//! and what must be drawn.
use std::f64::consts::TAU;

use catallax_import::{
    sha256_hex,
    tolerant::opened::{self, BodyView, OpenedStep},
};
use catallax_numbers::{Decider, Rational, with_operation_budget};
use catallax_recipe::StepId;

use super::{numerical, preview_step, preview_tolerant_body};
use crate::{
    PreviewMesh, PreviewOptions,
    float::{
        DISPLAY_DESCRIPTION_VERSION, DisplayDescription, DisplayEdge, DisplayEdgeUse, DisplayFace,
        DisplayFrame, DisplayLoop, DisplaySpline, DisplaySurface, DisplayTrimSample,
    },
};

type P = [f64; 3];
type Mesh = PreviewMesh<String, String>;

/// The outline that is turned round the axis.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Outline {
    /// Straight, by its radius at the start and its widening: a cylinder or a
    /// cone.
    Line { radius: f64, slope: f64 },
    /// A circle about a centre some way from the axis: a ball or a ring.
    Circle { major: f64, minor: f64 },
}

/// How a file writes the surface.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Form {
    Plain,
    Revolved,
    Spline,
}

#[derive(Clone, Copy, Debug, PartialEq)]
enum Route {
    Native,
    File,
    Fitted,
}

/// What bounds the face.
#[derive(Clone, Copy, Debug)]
enum Rims {
    /// Two parallels, or one where the other end is a pole, by their places
    /// along the outline: millimetres, or degrees.
    Parallels(f64, f64),
    /// Two meridian circles of a ring, by their longitudes in degrees.
    Meridians(f64, f64),
}

impl Outline {
    fn at(self, v: f64) -> [f64; 2] {
        match self {
            Self::Line { radius, slope } => [radius + slope * v, v],
            Self::Circle { major, minor } => {
                let (sin, cos) = v.to_radians().sin_cos();
                [major + minor * cos, minor * sin]
            }
        }
    }
    /// Whether the outline meets the axis at a place.
    fn pole(self, v: f64) -> bool {
        self.at(v)[0].abs() < 1e-9
    }
    /// The way along the outline between two places, all the way or the other
    /// way round.
    fn way(self, from: f64, to: f64) -> Vec<[f64; 2]> {
        const STEPS: u32 = 720;
        (0..=STEPS)
            .map(|i| self.at(from + (to - from) * f64::from(i) / f64::from(STEPS)))
            .collect()
    }
}

/// Whether an outline in the half plane crosses itself.
fn simple(outline: &[[f64; 2]]) -> bool {
    let count = outline.len();
    let turn = |a: [f64; 2], b: [f64; 2], c: [f64; 2]| {
        (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])
    };
    for i in 0..count {
        for j in i + 2..count {
            if (j + 1) % count == i {
                continue;
            }
            let [a, b] = [outline[i], outline[(i + 1) % count]];
            let [c, d] = [outline[j], outline[(j + 1) % count]];
            if turn(a, b, c) * turn(a, b, d) < -1e-9 && turn(c, d, a) * turn(c, d, b) < -1e-9 {
                return false;
            }
        }
    }
    true
}

/// The volume an outline sweeps round the axis, above zero where it runs
/// anticlockwise.
fn swept(outline: &[[f64; 2]]) -> f64 {
    let count = outline.len();
    let sum: f64 = (0..count)
        .map(|i| {
            let [a, b] = [outline[i], outline[(i + 1) % count]];
            (a[0] * b[1] - b[0] * a[1]) * (a[0] + b[0])
        })
        .sum();
    sum * TAU / 6.0
}

/// The area a way along an outline sweeps.
fn swept_area(way: &[[f64; 2]]) -> f64 {
    way.windows(2)
        .map(|pair| {
            let [a, b] = [pair[0], pair[1]];
            (a[0] + b[0]) * 0.5 * (a[0] - b[0]).hypot(a[1] - b[1]) * TAU
        })
        .sum()
}

/// One solid of the table.
#[derive(Clone, Copy, Debug)]
struct Cell {
    outline: Outline,
    form: Form,
    rims: Rims,
    /// Whether the edges run with their first face, or against it.
    along: bool,
    /// Whether the face has the right sense flag.
    right: bool,
    route: Route,
    coarse: bool,
}

/// A rim as the solid needs it.
struct Circle {
    centre: P,
    /// The turning face runs round this direction.
    axis: P,
    start: P,
    radius: f64,
}

fn cross(a: P, b: P) -> P {
    std::array::from_fn(|i| a[(i + 1) % 3] * b[(i + 2) % 3] - a[(i + 2) % 3] * b[(i + 1) % 3])
}
fn add(a: P, b: P, by: f64) -> P {
    std::array::from_fn(|i| a[i] + b[i] * by)
}

/// What closes a solid beside its turning face.
#[derive(Clone, Copy, PartialEq)]
enum Closing {
    Discs,
    /// A cylinder between two rims of one radius.
    Wall,
}

/// The solid's true area on the turning face, its volume and its flag.
struct Truth {
    area: f64,
    volume: f64,
    whole_area: f64,
    flag: bool,
}

impl Cell {
    fn closing(&self) -> Closing {
        match (self.outline, self.rims) {
            (Outline::Circle { major, .. }, Rims::Parallels(low, high))
                if major > 0.0 && high - low > 180.0 =>
            {
                Closing::Wall
            }
            _ => Closing::Discs,
        }
    }
    fn truth(&self) -> Truth {
        let (low, high) = match self.rims {
            Rims::Meridians(low, high) => {
                let Outline::Circle { major, minor } = self.outline else {
                    panic!("only a ring has meridian circles");
                };
                let turn = (high - low).to_radians();
                let area = turn * TAU * minor * major;
                let disc = TAU * 0.5 * minor * minor;
                return Truth {
                    area,
                    volume: turn * major * disc,
                    whole_area: area + 2.0 * disc,
                    flag: true,
                };
            }
            Rims::Parallels(low, high) => (low, high),
        };
        // The way along the face, then back over what closes it.
        let closed = |way: &[[f64; 2]]| {
            let mut outline = way.to_vec();
            if self.closing() == Closing::Discs {
                outline.push([0.0, way[way.len() - 1][1]]);
                outline.push([0.0, way[0][1]]);
            }
            outline
        };
        let others = |way: &[[f64; 2]]| -> f64 {
            let [first, last] = [way[0], way[way.len() - 1]];
            if self.closing() == Closing::Discs {
                TAU * 0.5 * (first[0].powi(2) + last[0].powi(2))
            } else {
                TAU * first[0] * (first[1] - last[1]).abs()
            }
        };
        let way = self.outline.way(low, high);
        let volume = swept(&closed(&way));
        let flag = volume > 0.0;
        let truth = |way: &[[f64; 2]], volume: f64| Truth {
            area: swept_area(way),
            volume,
            whole_area: swept_area(way) + others(way),
            flag,
        };
        if !self.right {
            // The other part of the surface, from the same first rim back.
            let other = match self.outline {
                Outline::Line { .. } => None,
                Outline::Circle { major, .. } if major > 0.0 => {
                    Some(self.outline.way(low, high - 360.0))
                }
                Outline::Circle { .. } if self.outline.pole(high) => {
                    Some(self.outline.way(low, -90.0))
                }
                Outline::Circle { .. } if self.outline.pole(low) => {
                    Some(self.outline.way(90.0, high))
                }
                Outline::Circle { .. } => None,
            };
            if let Some(other) = other {
                let outline = closed(&other);
                let volume = swept(&outline) * if flag { 1.0 } else { -1.0 };
                if volume > 0.0 && simple(&outline) {
                    return truth(&other, volume);
                }
            }
        }
        truth(&way, volume.abs())
    }

    /// The rims, each run the way the turning face runs it.
    fn circles(&self, flag: bool) -> Vec<Circle> {
        match self.rims {
            Rims::Parallels(low, high) => [low, high]
                .into_iter()
                .enumerate()
                .filter(|(_, v)| !self.outline.pole(*v))
                .map(|(i, v)| {
                    let [radius, z] = self.outline.at(v);
                    // The rims start at different places round.
                    let (sin, cos) = [0.0f64, 2.1][i].sin_cos();
                    Circle {
                        centre: [0.0, 0.0, z],
                        axis: [0.0, 0.0, if (i == 0) == flag { 1.0 } else { -1.0 }],
                        start: [cos, sin, 0.0],
                        radius,
                    }
                })
                .collect(),
            Rims::Meridians(low, high) => {
                let Outline::Circle { major, minor } = self.outline else {
                    panic!("only a ring has meridian circles");
                };
                [low, high]
                    .into_iter()
                    .enumerate()
                    .map(|(i, u)| {
                        let (sin, cos) = u.to_radians().sin_cos();
                        // Seen with the face on its left, the first one runs
                        // down the tube.
                        let up = if i == 0 { 1.0 } else { -1.0 };
                        Circle {
                            centre: [major * cos, major * sin, 0.0],
                            axis: [-sin * up, cos * up, 0.0],
                            start: [cos, sin, 0.0],
                            radius: minor,
                        }
                    })
                    .collect()
            }
        }
    }
}

impl Circle {
    fn at(&self, turn: f64) -> P {
        let (sin, cos) = (turn * TAU).sin_cos();
        let beside = cross(self.axis, self.start);
        let p = add(self.centre, self.start, self.radius * cos);
        add(p, beside, self.radius * sin)
    }
}

/// A control point in a half plane, or across the axis, with its weight.
type Weighted = ([f64; 2], f64);

/// The control points of an outline and their weights and knots, over the whole
/// surface.
fn profile(outline: Outline, rims: Rims) -> (Vec<Weighted>, usize, Vec<f64>) {
    match outline {
        Outline::Line { .. } => {
            let Rims::Parallels(low, high) = rims else {
                panic!("a line has parallels");
            };
            let ends = [low - 2.0, high + 3.0].map(|v| {
                // A cone's lines end at its point.
                let v = match outline {
                    Outline::Line { radius, slope } if slope != 0.0 => v.max(-radius / slope),
                    _ => v,
                };
                (outline.at(v), 1.0)
            });
            (ends.to_vec(), 1, vec![0.0, 0.0, 1.0, 1.0])
        }
        Outline::Circle { major, minor } => {
            let (from, quarters) = if major == 0.0 { (-90.0, 2) } else { (0.0, 4) };
            let points = (0..=2 * quarters)
                .map(|i| {
                    let angle = (from + 45.0 * f64::from(i)).to_radians();
                    let corner = i % 2 == 1;
                    let reach = if corner { minor * 2f64.sqrt() } else { minor };
                    let r = major + reach * angle.cos();
                    let weight = if corner { 0.5f64.sqrt() } else { 1.0 };
                    (
                        [if r.abs() < 1e-12 { 0.0 } else { r }, reach * angle.sin()],
                        weight,
                    )
                })
                .collect();
            (points, 2, arc_knots(quarters))
        }
    }
}

fn arc_knots(quarters: i32) -> Vec<f64> {
    let mut knots = vec![0.0];
    for i in 0..=quarters {
        knots.extend([f64::from(i); 2]);
    }
    knots.push(f64::from(quarters));
    knots
}

/// The control points of a full circle about the axis, of radius one.
fn round() -> Vec<Weighted> {
    (0..=8)
        .map(|i| {
            let (sin, cos) = (f64::from(i) * TAU / 8.0).sin_cos();
            if i % 2 == 1 {
                let out = 2f64.sqrt();
                ([out * cos, out * sin], 0.5f64.sqrt())
            } else {
                ([cos.round(), sin.round()], 1.0)
            }
        })
        .collect()
}

/// The parameter of a quarter's rational arc at a part of its angle.
fn arc_parameter(degrees: f64) -> f64 {
    let quarter = (degrees / 90.0).floor();
    let angle = (degrees - quarter * 90.0).to_radians();
    let (mut low, mut high) = (0.0, 1.0);
    for _ in 0..60 {
        let t: f64 = (low + high) * 0.5;
        let w = 0.5f64.sqrt();
        let [a, b, c] = [(1.0 - t).powi(2), 2.0 * w * t * (1.0 - t), t * t];
        if (b + c).atan2(a + b) < angle {
            low = t;
        } else {
            high = t;
        }
    }
    quarter + (low + high) * 0.5
}

/// STEP text for a few entities, numbered in the order they are added.
#[derive(Default)]
struct Step(Vec<String>);
impl Step {
    fn add(&mut self, entity: String) -> usize {
        self.0.push(entity);
        self.0.len()
    }
    fn point(&mut self, p: P) -> usize {
        self.add(format!(
            "CARTESIAN_POINT('',({:?},{:?},{:?}))",
            p[0], p[1], p[2]
        ))
    }
    fn direction(&mut self, p: P) -> usize {
        self.add(format!("DIRECTION('',({:?},{:?},{:?}))", p[0], p[1], p[2]))
    }
    fn placement(&mut self, [origin, axis, reference]: [P; 3]) -> usize {
        let origin = self.point(origin);
        let [axis, reference] = [axis, reference].map(|p| self.direction(p));
        self.add(format!(
            "AXIS2_PLACEMENT_3D('',#{origin},#{axis},#{reference})"
        ))
    }
    fn bound(&mut self, uses: &[(usize, bool)], outer: bool) -> usize {
        let uses: Vec<String> = uses
            .iter()
            .map(|(edge, forward)| {
                let flag = if *forward { "T" } else { "F" };
                format!(
                    "#{}",
                    self.add(format!("ORIENTED_EDGE('',*,*,#{edge},.{flag}.)"))
                )
            })
            .collect();
        let ring = self.add(format!("EDGE_LOOP('',({}))", uses.join(",")));
        let kind = if outer {
            "FACE_OUTER_BOUND"
        } else {
            "FACE_BOUND"
        };
        self.add(format!("{kind}('',#{ring},.T.)"))
    }
    fn face(&mut self, bounds: &[usize], surface: usize, flag: bool) -> usize {
        let bounds: Vec<String> = bounds.iter().map(|id| format!("#{id}")).collect();
        let flag = if flag { "T" } else { "F" };
        self.add(format!(
            "ADVANCED_FACE('',({}),#{surface},.{flag}.)",
            bounds.join(",")
        ))
    }
    fn curve(&mut self, points: &[(P, f64)], degree: usize, knots: &[f64]) -> usize {
        let ids: Vec<String> = points
            .iter()
            .map(|(p, _)| format!("#{}", self.point(*p)))
            .collect();
        let weights: Vec<String> = points.iter().map(|(_, w)| format!("{w:?}")).collect();
        let (counts, knots) = knot_text(knots);
        self.add(format!(
            "( BOUNDED_CURVE() B_SPLINE_CURVE({degree},({}),.UNSPECIFIED.,.F.,.F.) B_SPLINE_CURVE_WITH_KNOTS({counts},{knots},.UNSPECIFIED.) CURVE() GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_CURVE(({})) REPRESENTATION_ITEM('') )",
            ids.join(","),
            weights.join(",")
        ))
    }
    fn surface(&mut self, cell: &Cell) -> usize {
        let z = [0.0, 0.0, 1.0];
        let x = [1.0, 0.0, 0.0];
        match (cell.form, cell.outline) {
            (Form::Plain, Outline::Line { radius, slope }) => {
                let place = self.placement([[0.0; 3], z, x]);
                if slope == 0.0 {
                    self.add(format!("CYLINDRICAL_SURFACE('',#{place},{radius:?})"))
                } else {
                    let angle = slope.atan();
                    self.add(format!("CONICAL_SURFACE('',#{place},{radius:?},{angle:?})"))
                }
            }
            (Form::Plain, Outline::Circle { major, minor }) => {
                let place = self.placement([[0.0; 3], z, x]);
                if major == 0.0 {
                    self.add(format!("SPHERICAL_SURFACE('',#{place},{minor:?})"))
                } else {
                    self.add(format!("TOROIDAL_SURFACE('',#{place},{major:?},{minor:?})"))
                }
            }
            (Form::Revolved, outline) => {
                let (points, degree, knots) = profile(outline, cell.rims);
                let points: Vec<_> = points
                    .into_iter()
                    .map(|([r, z], w)| ([r, 0.0, z], w))
                    .collect();
                let curve = self.curve(&points, degree, &knots);
                let origin = self.point([0.0; 3]);
                let axis = self.direction(z);
                let axis = self.add(format!("AXIS1_PLACEMENT('',#{origin},#{axis})"));
                self.add(format!("SURFACE_OF_REVOLUTION('',#{curve},#{axis})"))
            }
            (Form::Spline, outline) => {
                let (points, degree, knots) = profile(outline, cell.rims);
                let mut rows = Vec::new();
                let mut weights = Vec::new();
                for ([x, y], w) in round() {
                    let row: Vec<String> = points
                        .iter()
                        .map(|([r, z], _)| format!("#{}", self.point([x * r, y * r, *z])))
                        .collect();
                    rows.push(format!("({})", row.join(",")));
                    let row: Vec<String> =
                        points.iter().map(|(_, v)| format!("{:?}", v * w)).collect();
                    weights.push(format!("({})", row.join(",")));
                }
                let (first, first_knots) = knot_text(&arc_knots(4));
                let (second, second_knots) = knot_text(&knots);
                self.add(format!(
                    "( BOUNDED_SURFACE() B_SPLINE_SURFACE(2,{degree},({}),.UNSPECIFIED.,.F.,.F.,.F.) B_SPLINE_SURFACE_WITH_KNOTS({first},{second},{first_knots},{second_knots},.UNSPECIFIED.) GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_SURFACE(({})) REPRESENTATION_ITEM('') SURFACE() )",
                    rows.join(","),
                    weights.join(",")
                ))
            }
        }
    }
}

fn knot_text(knots: &[f64]) -> (String, String) {
    let (mut counts, mut values) = (Vec::new(), Vec::new());
    for run in knots.chunk_by(|a, b| a.to_bits() == b.to_bits()) {
        counts.push(run.len().to_string());
        values.push(format!("{:?}", run[0]));
    }
    (
        format!("({})", counts.join(",")),
        format!("({})", values.join(",")),
    )
}

/// Which way the wall between two rims of one radius faces, from the way it runs
/// them.
fn wall_flag(circles: &[Circle]) -> bool {
    let lower = usize::from(circles[1].centre[2] < circles[0].centre[2]);
    // The wall runs each rim against the turning face.
    circles[lower].axis[2] < 0.0
}

fn step_text(cell: &Cell, flag: bool) -> String {
    let mut step = Step::default();
    let circles = cell.circles(flag);
    let edges: Vec<usize> = circles
        .iter()
        .map(|circle| {
            let axis = if cell.along {
                circle.axis
            } else {
                circle.axis.map(|v| -v)
            };
            let place = step.placement([circle.centre, axis, circle.start]);
            let curve = step.add(format!("CIRCLE('',#{place},{:?})", circle.radius));
            let start = step.point(circle.at(0.0));
            let vertex = step.add(format!("VERTEX_POINT('',#{start})"));
            step.add(format!("EDGE_CURVE('',#{vertex},#{vertex},#{curve},.T.)"))
        })
        .collect();
    let surface = step.surface(cell);
    let bounds: Vec<usize> = edges
        .iter()
        .enumerate()
        .map(|(i, edge)| step.bound(&[(*edge, cell.along)], i == 0))
        .collect();
    let mut faces = vec![step.face(&bounds, surface, flag == cell.right)];
    if cell.closing() == Closing::Discs {
        for (circle, edge) in circles.iter().zip(&edges) {
            let place = step.placement([circle.centre, circle.axis.map(|v| -v), circle.start]);
            let plane = step.add(format!("PLANE('',#{place})"));
            let bound = step.bound(&[(*edge, !cell.along)], true);
            faces.push(step.face(&[bound], plane, true));
        }
    } else {
        let place = step.placement([[0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]]);
        let wall = step.add(format!(
            "CYLINDRICAL_SURFACE('',#{place},{:?})",
            circles[0].radius
        ));
        let bounds: Vec<usize> = edges
            .iter()
            .enumerate()
            .map(|(i, edge)| step.bound(&[(*edge, !cell.along)], i == 0))
            .collect();
        faces.push(step.face(&bounds, wall, wall_flag(&circles)));
    }
    let faces: Vec<String> = faces.iter().map(|id| format!("#{id}")).collect();
    let shell = step.add(format!("CLOSED_SHELL('',({}))", faces.join(",")));
    let solid = step.add(format!("MANIFOLD_SOLID_BREP('',#{shell})"));
    let length = step.add("( LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.) )".into());
    let angle = step.add("( NAMED_UNIT(*) PLANE_ANGLE_UNIT() SI_UNIT($,.RADIAN.) )".into());
    let context = step.add(format!(
        "( GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNIT_ASSIGNED_CONTEXT((#{length},#{angle})) REPRESENTATION_CONTEXT('','') )"
    ));
    step.add(format!(
        "ADVANCED_BREP_SHAPE_REPRESENTATION('',(#{solid}),#{context})"
    ));
    let mut text = String::from(
        "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\nFILE_NAME('','',(''),(''),'','','');\nFILE_SCHEMA(('AUTOMOTIVE_DESIGN'));\nENDSEC;\nDATA;\n",
    );
    for (i, entity) in step.0.iter().enumerate() {
        text.push_str(&format!("#{}={entity};\n", i + 1));
    }
    text.push_str("ENDSEC;\nEND-ISO-10303-21;\n");
    text
}

/// The body as a fitted one is described to the drawing.
fn description(cell: &Cell, flag: bool, chord: f64) -> DisplayDescription<String, String> {
    let circles = cell.circles(flag);
    let frame = DisplayFrame {
        origin: [0.0; 3],
        x: [1.0, 0.0, 0.0],
        y: [0.0, 1.0, 0.0],
        z: [0.0, 0.0, 1.0],
    };
    let mut result = DisplayDescription {
        version: DISPLAY_DESCRIPTION_VERSION,
        origin: [0.0; 3],
        edges: Vec::new(),
        faces: Vec::new(),
    };
    for (i, circle) in circles.iter().enumerate() {
        let step = (chord / circle.radius).sqrt().min(TAU / 8.0);
        let count = (TAU / step).ceil() as usize;
        let mut points: Vec<P> = (0..count)
            .map(|k| circle.at(k as f64 / count as f64))
            .collect();
        points.push(points[0]);
        if !cell.along {
            points.reverse();
        }
        result.edges.push(DisplayEdge {
            edge: format!("rim-{i}"),
            points,
        });
    }
    // Every face runs an edge from its start, in its own direction.
    let uses = |edge: usize, forward: bool, uv: &dyn Fn(f64) -> [f64; 2]| {
        let count = result.edges[edge].points.len() - 1;
        let samples = (0..=count).map(|k| DisplayTrimSample {
            point: if forward == cell.along { k } else { count - k },
            uv: {
                let along = k as f64 / count as f64;
                uv(if forward { along } else { 1.0 - along })
            },
        });
        DisplayLoop {
            uses: vec![DisplayEdgeUse {
                edge,
                samples: samples.collect(),
            }],
            vertex: None,
        }
    };
    // The place of each rim's point in the chart of the turning face.
    let place = |circle: usize, turn: f64| -> [f64; 2] {
        let whole = match cell.rims {
            Rims::Parallels(low, high) => {
                let v = if cell.outline.pole(low) || circle == 1 {
                    high
                } else {
                    low
                };
                let rim = &circles[circle];
                let start = rim.start[1].atan2(rim.start[0]).to_degrees();
                [start + 360.0 * turn * rim.axis[2], v]
            }
            // About the axis that has the face on its left it runs down the tube.
            Rims::Meridians(low, high) => {
                let sign = if circle == 0 { -1.0 } else { 1.0 };
                [[low, high][circle], 360.0 * turn * sign]
            }
        };
        if cell.form == Form::Plain {
            let v = match cell.outline {
                Outline::Line { radius, slope } if slope != 0.0 => whole[1] + radius / slope,
                Outline::Line { .. } => whole[1],
                Outline::Circle { .. } => whole[1] / 360.0,
            };
            [whole[0] / 360.0, v]
        } else {
            let v = match cell.outline {
                Outline::Line { .. } => {
                    let (ends, _, _) = profile(cell.outline, cell.rims);
                    let [low, high] = [ends[0].0[1], ends[1].0[1]];
                    (whole[1] - low) / (high - low)
                }
                Outline::Circle { major: 0.0, .. } => arc_parameter(whole[1] + 90.0),
                Outline::Circle { .. } => arc_parameter(whole[1]),
            };
            [arc_parameter(whole[0]), v]
        }
    };
    let (surface, periods) = match (cell.form, cell.outline) {
        (Form::Plain, Outline::Line { radius, slope: 0.0 }) => (
            DisplaySurface::Cylinder { frame, radius },
            [Some(1.0), None],
        ),
        (Form::Plain, Outline::Line { radius, slope }) => (
            DisplaySurface::Cone {
                frame: DisplayFrame {
                    origin: [0.0, 0.0, -radius / slope],
                    ..frame
                },
                slope,
            },
            [Some(1.0), None],
        ),
        (Form::Plain, Outline::Circle { major: 0.0, minor }) => (
            DisplaySurface::Sphere {
                frame,
                radius: minor,
            },
            [Some(1.0), None],
        ),
        (Form::Plain, Outline::Circle { major, minor }) => (
            DisplaySurface::Torus {
                frame,
                major,
                minor,
            },
            [Some(1.0); 2],
        ),
        _ => {
            let (points, degree, knots) = profile(cell.outline, cell.rims);
            let net = points
                .iter()
                .flat_map(|([r, z], v)| {
                    round()
                        .into_iter()
                        .map(move |([x, y], w)| ([x * r, y * r, *z], v * w))
                })
                .collect::<Vec<_>>();
            (
                DisplaySurface::BSpline(DisplaySpline {
                    degree: [2, degree],
                    knots: [arc_knots(4), knots],
                    size: [9, points.len()],
                    points: net.iter().map(|(p, _)| *p).collect(),
                    weights: Some(net.iter().map(|(_, w)| *w).collect()),
                }),
                [None; 2],
            )
        }
    };
    let turning = DisplayFace {
        face: "turning".into(),
        reversed: flag != cell.right,
        surface,
        bounds: [[0.0, 1.0]; 2],
        periods,
        loops: (0..circles.len())
            .map(|i| uses(i, true, &|turn| place(i, turn)))
            .collect(),
    };
    let mut faces = vec![turning];
    if cell.closing() == Closing::Discs {
        for (i, circle) in circles.iter().enumerate() {
            let out = circle.axis.map(|v| -v);
            let (x, y) = (circle.start, cross(out, circle.start));
            let reach = circle.radius;
            faces.push(DisplayFace {
                face: format!("disc-{i}"),
                reversed: false,
                surface: DisplaySurface::Plane(DisplayFrame {
                    origin: circle.centre,
                    x,
                    y,
                    z: out,
                }),
                bounds: [[-reach, reach]; 2],
                periods: [None; 2],
                loops: vec![uses(i, false, &|turn| {
                    let (sin, cos) = (turn * TAU).sin_cos();
                    [reach * cos, -reach * sin]
                })],
            });
        }
    } else {
        faces.push(DisplayFace {
            face: "wall".into(),
            reversed: !wall_flag(&circles),
            surface: DisplaySurface::Cylinder {
                frame,
                radius: circles[0].radius,
            },
            bounds: [[0.0, 1.0]; 2],
            periods: [Some(1.0), None],
            loops: (0..2)
                .map(|i| {
                    uses(i, false, &|turn| {
                        let rim = &circles[i];
                        let start = rim.start[1].atan2(rim.start[0]) / TAU;
                        [start + turn * rim.axis[2], rim.centre[2]]
                    })
                })
                .collect(),
        });
    }
    result.faces = faces;
    result
}

/// The area of the first face and the volume a mesh encloses.
fn measure(mesh: &Mesh) -> (f64, f64) {
    let corners = |vertices: [usize; 3]| vertices.map(|at| mesh.positions[at]);
    let area = mesh.triangles[mesh.faces[0].triangles.clone()]
        .iter()
        .map(|triangle| {
            let [a, b, c] = corners(triangle.vertices);
            let n = cross(add(b, a, -1.0), add(c, a, -1.0));
            n[0].hypot(n[1]).hypot(n[2]) * 0.5
        })
        .sum();
    let volume = mesh
        .triangles
        .iter()
        .map(|triangle| {
            let [a, b, c] = corners(triangle.vertices);
            let n = cross(b, c);
            (a[0] * n[0] + a[1] * n[1] + a[2] * n[2]) / 6.0
        })
        .sum();
    (area, volume)
}

/// Opens a file as the app does, with no work left for a proof, so that what
/// opens is the tolerant solid.
fn open(source: &[u8]) -> Result<OpenedStep, String> {
    let under = |allowance: u64| {
        let step = StepId::new("cell").map_err(|error| format!("{error:?}"))?;
        let dec = &mut Decider::default();
        with_operation_budget(allowance, || {
            opened::open_step(source, &sha256_hex(source), &step, Default::default(), dec)
                .map_err(|error| format!("open: {error:?}"))
        })
        .0
    };
    let whole = under(20_000_000)?;
    under(whole.read_work_used() + whole.native_admission_work_used() + 50)
}

impl Cell {
    fn draw(&self, flag: bool) -> Result<Mesh, String> {
        let chord = if self.coarse { "0.64" } else { "0.01" };
        let options = PreviewOptions {
            chord_tolerance: Rational::parse(chord).unwrap(),
            ..PreviewOptions::default()
        };
        let dec = &mut Decider::default();
        match self.route {
            Route::Native => {
                let source = step_text(self, flag);
                let opened = open(source.as_bytes())?;
                let Some(BodyView::Tolerant { import, body }) = opened.body(0) else {
                    return Err(format!(
                        "opens as no tolerant body: {:?}",
                        opened.first_refusal()
                    ));
                };
                preview_tolerant_body(import, body, &options, dec)
                    .map_err(|error| format!("{error:?}"))
            }
            Route::File => preview_step(step_text(self, flag).as_bytes(), &options, dec)
                .map(|preview| preview.mesh)
                .map_err(|error| format!("{error:?}")),
            Route::Fitted => {
                let chord = options.chord_tolerance.to_f64_nearest();
                numerical::pass(&description(self, flag, chord), (false, 0.0), &options, dec)
                    .map_err(|error| format!("{error:?}"))?
                    .ok_or_else(|| "left for a finer pass".into())
            }
        }
    }

    /// What is wrong with the drawing, if anything.
    fn fault(&self) -> Option<String> {
        let truth = self.truth();
        let mesh = match self.draw(truth.flag) {
            Ok(mesh) => mesh,
            Err(reason) => return Some(reason),
        };
        if !mesh.omitted.is_empty() {
            return Some(format!("left out {:?}", mesh.omitted));
        }
        let (area, volume) = measure(&mesh);
        let chord = if self.coarse { 0.64 } else { 0.01 };
        // A chord of some sag loses that part of its arc's length over its
        // radius, and every triangle lies within the target of its face.
        let bend = match (self.outline, self.rims) {
            (Outline::Circle { minor, .. }, _) => minor,
            (Outline::Line { .. }, _) => 5.0,
        };
        let off_area = (area - truth.area).abs();
        let off_volume = (volume - truth.volume).abs();
        (off_area > truth.area * chord / bend + 1e-6 || off_volume > truth.whole_area * chord).then(
            || {
                format!(
                    "area {area:.3} of {:.3}, volume {volume:.3} of {:.3}",
                    truth.area, truth.volume
                )
            },
        )
    }
}

/// The shapes: each outline with rims on both sides of its chart's start.
fn shapes() -> Vec<(Outline, Vec<Rims>)> {
    use Rims::{Meridians, Parallels};
    let cylinder = Outline::Line {
        radius: 10.0,
        slope: 0.0,
    };
    let cone = Outline::Line {
        radius: 10.0,
        slope: 0.5,
    };
    let ball = Outline::Circle {
        major: 0.0,
        minor: 10.0,
    };
    let ring = Outline::Circle {
        major: 20.0,
        minor: 5.0,
    };
    let line = [(-9.0, -2.0), (-3.0, 4.0), (0.0, 5.0), (2.0, 9.0)];
    vec![
        (cylinder, line.map(|(a, b)| Parallels(a, b)).to_vec()),
        (
            cone,
            line.into_iter()
                .chain([(-20.0, -4.0), (-20.0, 0.0), (-20.0, 6.0)])
                .map(|(a, b)| Parallels(a, b))
                .collect(),
        ),
        (
            ball,
            [
                (-60.0, -20.0),
                (-30.0, 45.0),
                (0.0, 50.0),
                (53.0, 90.0),
                (-40.0, 90.0),
                (0.0, 90.0),
                (-90.0, -53.0),
                (-90.0, 40.0),
            ]
            .map(|(a, b)| Parallels(a, b))
            .to_vec(),
        ),
        (
            ring,
            [
                (-90.0, 0.0),
                (0.0, 90.0),
                (-90.0, 90.0),
                (-30.0, 30.0),
                (10.0, 70.0),
                (90.0, 270.0),
                (150.0, 210.0),
                (190.0, 260.0),
                (-150.0, 150.0),
                (30.0, 330.0),
            ]
            .map(|(a, b)| Parallels(a, b))
            .into_iter()
            .chain(
                [
                    (-30.0, 30.0),
                    (30.0, 90.0),
                    (150.0, 210.0),
                    (270.0, 330.0),
                    (0.0, 90.0),
                    (200.0, 500.0),
                ]
                .map(|(a, b)| Meridians(a, b)),
            )
            .collect(),
        ),
    ]
}

/// Every cell of a route.
fn cells(route: Route) -> Vec<Cell> {
    let mut cells = Vec::new();
    for (outline, rims) in shapes() {
        for form in [Form::Plain, Form::Revolved, Form::Spline] {
            // A fitted body has no surface of revolution. Its splines stand for
            // both.
            if route == Route::Fitted && form == Form::Revolved {
                continue;
            }
            for &rims in &rims {
                for n in 0..8 {
                    cells.push(Cell {
                        outline,
                        form,
                        rims,
                        along: n & 1 == 0,
                        right: n & 2 == 0,
                        route,
                        coarse: n & 4 != 0,
                    });
                }
            }
        }
    }
    cells
}

/// The cells every run draws. A surface the file writes as a spline or a turned
/// curve takes seconds a cell at the usual chord target when it is read from the
/// file's own definition, so there each place of the rims gets one of its four
/// directions and flags, a different one from its neighbours. All else is drawn
/// whole.
fn usual(route: Route) -> Vec<Cell> {
    let slow = |cell: &Cell| cell.form != Form::Plain && route != Route::Fitted && !cell.coarse;
    let mut cells = cells(route);
    let mut number = 0;
    cells.retain(|cell| {
        number += 1;
        let (place, combination) = ((number - 1) / 8, (number - 1) % 4);
        !slow(cell) || place % 4 == combination
    });
    cells
}

/// Draws some cells and lists those that came out wrong.
fn drawn_right(cells: &[Cell]) {
    let next = std::sync::atomic::AtomicUsize::new(0);
    let wrong = std::sync::Mutex::new(Vec::new());
    let threads = std::thread::available_parallelism().map_or(4, usize::from);
    std::thread::scope(|scope| {
        for _ in 0..threads.min(8) {
            scope.spawn(|| {
                loop {
                    let i = next.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                    let Some(cell) = cells.get(i) else { break };
                    if let Some(fault) = cell.fault() {
                        wrong
                            .lock()
                            .unwrap()
                            .push((i, format!("{cell:?}: {fault}")));
                    }
                }
            });
        }
    });
    let mut wrong = wrong.into_inner().unwrap();
    wrong.sort();
    let lines: Vec<String> = wrong.into_iter().map(|(_, line)| line).collect();
    assert!(
        lines.is_empty(),
        "{} of {} cells:\n{}",
        lines.len(),
        cells.len(),
        lines.join("\n")
    );
}

#[test]
fn every_turning_face_is_drawn_as_its_part_by_the_native_route() {
    drawn_right(&usual(Route::Native));
}
#[test]
fn every_turning_face_is_drawn_as_its_part_from_its_file() {
    drawn_right(&usual(Route::File));
}
#[test]
fn every_turning_face_is_drawn_as_its_part_by_the_fitted_route() {
    drawn_right(&usual(Route::Fitted));
}

/// The whole table, 2,240 cells: some minutes on eight cores.
#[test]
#[ignore = "takes minutes; every_turning_face_* draw all but the slow cells"]
fn every_cell_of_the_table_is_drawn_right() {
    for (route, count) in [
        (Route::Native, 840),
        (Route::File, 840),
        (Route::Fitted, 560),
    ] {
        let cells = cells(route);
        assert_eq!(cells.len(), count);
        drawn_right(&cells);
    }
}

/// The table's own truths, where a hand calculation gives them.
#[test]
fn the_table_knows_its_solids() {
    let ring = Outline::Circle {
        major: 20.0,
        minor: 5.0,
    };
    let cell = |rims, right| Cell {
        outline: ring,
        form: Form::Plain,
        rims,
        along: true,
        right,
        route: Route::File,
        coarse: false,
    };
    // The lower fillet and the full rounded edge of the review.
    for (rims, area, volume) in [
        (Rims::Parallels(-90.0, 0.0), 1144.0, 9012.0),
        (Rims::Parallels(-90.0, 90.0), 2288.0, 18025.0),
        (Rims::Meridians(-30.0, 30.0), 658.0, 1645.0),
    ] {
        let truth = cell(rims, true).truth();
        assert!((truth.area - area).abs() < 1.0, "{rims:?}: {}", truth.area);
        assert!(
            (truth.volume - volume).abs() < 1.0,
            "{rims:?}: {}",
            truth.volume
        );
    }
    // With the wrong flag the rounded edge is the edge of a pulley, which is a
    // solid of its own, and the fillet is not.
    let pulley = cell(Rims::Parallels(-90.0, 90.0), false).truth();
    assert!((pulley.volume - 8155.0).abs() < 1.0, "{}", pulley.volume);
    let fillet = cell(Rims::Parallels(-90.0, 0.0), false).truth();
    assert!((fillet.volume - 9012.0).abs() < 1.0, "{}", fillet.volume);
}
