//! IGES of a body known only within a tolerance.
//!
//! [`crate::write_iges`] proves a bound on what it writes. A body with stored
//! tolerances has no exact definition to prove one against, so this writer
//! takes binary64 geometry, writes it as given and says in the file that the
//! deviation is not established. The file's resolution (global parameter 19)
//! is the body's tolerance, which its caller gives: no narrower than the widest
//! gap among its faces, edges and corners.

use std::io::Write;

use catallax_numbers::Rational;
use catallax_topology::FaceStyle;

use crate::{
    IgesError, Units,
    format::{Graph, Heading, Value, text},
};

/// Three coordinates, in millimetres for a point.
pub type Vector = [f64; 3];

/// An origin with unit axes; `z` is the axis or the normal.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Frame {
    /// The origin.
    pub origin: Vector,
    /// The reference direction.
    pub x: Vector,
    /// The direction that completes a right hand frame.
    pub y: Vector,
    /// The axis.
    pub z: Vector,
}

/// The curve of an edge. Its parameters run over the edge's range.
#[derive(Clone, Debug, PartialEq)]
pub enum Curve {
    /// A straight line between two points.
    Line([Vector; 2]),
    /// A circle, by the angle from `x` in radians.
    Circle {
        /// The centre and the circle's plane.
        frame: Frame,
        /// The radius.
        radius: f64,
    },
    /// A spline with every knot written out.
    Spline {
        /// The degree.
        degree: usize,
        /// The knots, repeated by multiplicity.
        knots: Vec<f64>,
        /// The control points.
        controls: Vec<Vector>,
        /// One weight for each control, or none for a polynomial.
        weights: Option<Vec<f64>>,
    },
}

/// The surface of a face. The normal of a round surface points away from its
/// axis, centre or tube.
#[derive(Clone, Debug, PartialEq)]
pub enum Surface {
    /// A plane with normal `z`.
    Plane(Frame),
    /// A cylinder about `z`.
    Cylinder(Frame, f64),
    /// A cone about `z`: the radius at the origin, not negative, and the
    /// half angle in radians by which it opens along the axis.
    Cone(Frame, f64, f64),
    /// A sphere.
    Sphere(Frame, f64),
    /// A ring torus about `z`: the major radius and the smaller minor one.
    Torus(Frame, f64, f64),
    /// A tensor product spline; its normal is the first direction's
    /// derivative crossed with the second's.
    Patch {
        /// The two degrees.
        degree: [usize; 2],
        /// The two knot vectors, repeated by multiplicity.
        knots: [Vec<f64>; 2],
        /// The controls, one row for each index of the first direction.
        controls: Vec<Vec<Vector>>,
        /// A weight for each control, or none for a polynomial.
        weights: Option<Vec<Vec<f64>>>,
    },
}

/// An edge from the vertex `ends[0]` at `range[0]` to `ends[1]`.
#[derive(Clone, Debug, PartialEq)]
pub struct Edge {
    /// The curve.
    pub curve: Curve,
    /// The parameters at the two ends, ascending.
    pub range: [f64; 2],
    /// The vertices at the two ends; a closed edge has one twice.
    pub ends: [usize; 2],
}

/// Where an edge runs in the parameters of a face's surface as IGES has them, over
/// the edge's own range: angles in degrees, lengths in millimetres, and a cone's
/// second parameter along its slant.
#[derive(Clone, Debug, PartialEq)]
pub struct Path {
    /// The degree.
    pub degree: usize,
    /// The knots, repeated by multiplicity.
    pub knots: Vec<f64>,
    /// The control points.
    pub controls: Vec<[f64; 2]>,
}

/// One use of an edge by a face.
#[derive(Clone, Debug, PartialEq)]
pub struct Use {
    /// The edge.
    pub edge: usize,
    /// Whether it is travelled forward.
    pub forward: bool,
    /// Its path on the surface, along the edge and not the use; none on a plane, and
    /// none where it is not known for sure.
    pub path: Option<Path>,
}

/// A face, with its material on the left of each loop as seen from outside
/// the body.
#[derive(Clone, Debug, PartialEq)]
pub struct Face {
    /// The surface.
    pub surface: Surface,
    /// Whether the surface's normal points out of the body.
    pub outward: bool,
    /// The loops.
    pub loops: Vec<Vec<Use>>,
    /// The loop round the outside, where one is.
    pub outer: Option<usize>,
    /// Loops of one vertex each: the tip of a cone, or the pole that a
    /// closed face with no edge is given.
    pub points: Vec<usize>,
    /// The colour and layer.
    pub style: Option<FaceStyle>,
}

/// One body: separate solids, each a shell and the hollows in it.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Body {
    /// The body's name.
    pub name: Option<String>,
    /// The vertices.
    pub vertices: Vec<Vector>,
    /// The edges.
    pub edges: Vec<Edge>,
    /// The faces.
    pub faces: Vec<Face>,
    /// For each solid, its shells as face indices, the outer one first.
    pub solids: Vec<Vec<Vec<usize>>>,
}

/// What a file holds. There is no deviation in it, because none is
/// established.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Report {
    /// The tolerance the file states as its resolution, in millimetres.
    pub tolerance_mm: f64,
    /// Manifold solids.
    pub solids: usize,
    /// Faces.
    pub faces: usize,
    /// Edges.
    pub edges: usize,
    /// Vertices.
    pub vertices: usize,
}

/// Writes bodies in millimetres. Nothing reaches `out` when a body cannot be
/// written.
pub fn write<W: Write>(
    bodies: &[Body],
    tolerance_mm: f64,
    out: &mut W,
) -> Result<Report, IgesError> {
    let finite = tolerance_mm.is_finite() && tolerance_mm > 0.0;
    if !finite {
        return Err(IgesError::InvalidOptions);
    }
    let mut graph = Graph::default();
    let mut report = Report {
        tolerance_mm,
        ..Report::default()
    };
    for body in bodies {
        write_body(&mut graph, body, &mut report)?;
    }
    // Every number of a tolerant body is written as text, so no length is
    // rounded here.
    let (file, _) = graph.file(
        &Heading {
            start: "Catallax B-rep of a tolerant body; deviation not established",
            resolution: number(tolerance_mm)?,
        },
        &Rational::one(),
        Units::Millimetres,
    )?;
    out.write_all(file.as_bytes()).map_err(IgesError::Io)?;
    Ok(report)
}

/// The shortest decimal that reads back as the same binary64 number.
fn number(x: f64) -> Result<String, IgesError> {
    if !x.is_finite() {
        return Err(IgesError::UnrepresentableDefinition(
            "a coordinate is not finite",
        ));
    }
    let s = format!("{:?}", x + 0.0);
    Ok(match s.split_once('e') {
        Some((mantissa, power)) if mantissa.contains('.') => format!("{mantissa}E{power}"),
        Some((mantissa, power)) => format!("{mantissa}.0E{power}"),
        None => s,
    })
}

fn numbers<'a>(all: impl IntoIterator<Item = &'a f64>) -> Result<Vec<Value>, IgesError> {
    all.into_iter().map(|x| Ok(text(number(*x)?))).collect()
}

fn index(id: usize) -> usize {
    (id - 1) / 2
}

fn write_body(graph: &mut Graph, body: &Body, report: &mut Report) -> Result<(), IgesError> {
    let mut rows = vec![body.vertices.len().into()];
    rows.extend(numbers(body.vertices.iter().flatten())?);
    let vertices = graph.add(502, 1, rows);
    let mut rows = vec![body.edges.len().into()];
    for edge in &body.edges {
        let id = curve(graph, edge)?;
        rows.push(id.into());
        for end in edge.ends {
            rows.extend([vertices.into(), (end + 1).into()]);
        }
    }
    let edges = graph.add(504, 1, rows);
    let mut faces = Vec::with_capacity(body.faces.len());
    for face in &body.faces {
        // A face of an IGES solid has at least one loop. A whole ball or
        // ring that its file gives neither an edge nor a pole has none, and
        // this writer makes none up.
        if face.loops.is_empty() && face.points.is_empty() {
            return Err(IgesError::UnrepresentableDefinition(
                "a closed face with no edge and no corner, such as a whole ball or ring, \
                 has no boundary to write",
            ));
        }
        let support = surface(graph, &face.surface)?;
        let mut order: Vec<usize> = face.outer.into_iter().collect();
        order.extend((0..face.loops.len()).filter(|k| Some(*k) != face.outer));
        let mut rows = vec![
            support.into(),
            (order.len() + face.points.len()).into(),
            usize::from(face.outer.is_some()).into(),
        ];
        for k in order {
            // IGES turns a loop about the surface's own normal.
            let mut uses = face.loops[k].clone();
            if !face.outward {
                uses.reverse();
                for used in &mut uses {
                    used.forward = !used.forward;
                }
            }
            let mut row = vec![uses.len().into()];
            for used in uses {
                row.extend([
                    0usize.into(),
                    edges.into(),
                    (used.edge + 1).into(),
                    usize::from(used.forward).into(),
                ]);
                match &used.path {
                    None => row.push(0usize.into()),
                    Some(path) => {
                        let (along, id) = flat(graph, path, &body.edges[used.edge], used.forward)?;
                        row.extend([1usize.into(), usize::from(along).into(), id.into()]);
                    }
                }
            }
            rows.push(graph.add(508, 1, row).into());
        }
        for point in &face.points {
            // A loop of one vertex: its kind, the vertex list and the place
            // in it, and no curve in the surface's parameters.
            let row = vec![
                1usize.into(),
                1usize.into(),
                vertices.into(),
                (point + 1).into(),
                1usize.into(),
                0usize.into(),
            ];
            rows.push(graph.add(508, 1, row).into());
        }
        let id = graph.add(510, 1, rows);
        if let Some(style) = &face.style {
            graph.style(id, style)?;
        }
        faces.push(id);
    }
    for shells in &body.solids {
        let mut rows: Vec<Value> = Vec::new();
        for (k, shell) in shells.iter().enumerate() {
            let mut row = vec![shell.len().into()];
            for &face in shell {
                row.extend([
                    faces[face].into(),
                    usize::from(body.faces[face].outward).into(),
                ]);
            }
            let id = graph.add(514, 1, row);
            rows.extend([id.into(), 1usize.into()]);
            if k == 0 {
                rows.push((shells.len() - 1).into());
            }
        }
        let id = graph.add(186, 0, rows);
        graph.entities[index(id)].root = true;
        graph.name(id, body.name.as_ref())?;
    }
    report.solids += body.solids.len();
    report.faces += body.faces.len();
    report.edges += body.edges.len();
    report.vertices += body.vertices.len();
    Ok(())
}

fn curve(graph: &mut Graph, edge: &Edge) -> Result<usize, IgesError> {
    let [from, to] = edge.range;
    Ok(match &edge.curve {
        Curve::Line(ends) => {
            let rows = numbers(ends.iter().flatten())?;
            graph.add(110, 0, rows)
        }
        Curve::Circle { frame, radius } => {
            // The arc starts on the reference direction, so that its start
            // gives the radius as it is.
            let (s, c) = from.sin_cos();
            let mut rows = Vec::with_capacity(12);
            for i in 0..3 {
                let (x, y) = (frame.x[i], frame.y[i]);
                rows.extend(numbers(&[
                    c * x + s * y,
                    c * y - s * x,
                    frame.z[i],
                    frame.origin[i],
                ])?);
            }
            let placed = graph.add(124, 0, rows);
            let end = if edge.ends[0] == edge.ends[1] {
                [*radius, 0.0]
            } else {
                let (s, c) = (to - from).sin_cos();
                [radius * c, radius * s]
            };
            let rows = numbers(&[0.0, 0.0, 0.0, *radius, 0.0, end[0], end[1]])?;
            let id = graph.add(100, 0, rows);
            graph.entities[index(id)].transform = placed;
            id
        }
        Curve::Spline {
            degree,
            knots,
            controls,
            weights,
        } => {
            let mut rows = vec![
                (controls.len() - 1).into(),
                (*degree).into(),
                0usize.into(),
                usize::from(edge.ends[0] == edge.ends[1]).into(),
                usize::from(weights.is_none()).into(),
                0usize.into(),
            ];
            rows.extend(numbers(knots)?);
            match weights {
                Some(weights) => rows.extend(numbers(weights)?),
                None => rows.extend(numbers(&vec![1.0; controls.len()])?),
            }
            rows.extend(numbers(controls.iter().flatten())?);
            rows.extend(numbers(&[from, to, 0.0, 0.0, 0.0])?);
            graph.add(126, 0, rows)
        }
    })
}

/// The path of a use, and whether it keeps to one parameter.
/// It runs the way the use does, and backwards over the edge's range where that is
/// against the edge.
fn flat(
    graph: &mut Graph,
    path: &Path,
    edge: &Edge,
    forward: bool,
) -> Result<(bool, usize), IgesError> {
    // An arc is written from its own start, and so is its path.
    let start = match edge.curve {
        Curve::Circle { .. } => edge.range[0],
        _ => 0.0,
    };
    let [from, to] = edge.range.map(|t| t - start);
    let count = path.controls.len();
    let mut rows = vec![
        (count - 1).into(),
        path.degree.into(),
        1usize.into(),
        0usize.into(),
        1usize.into(),
        0usize.into(),
    ];
    let mut knots: Vec<f64> = path.knots.iter().map(|t| t - start).collect();
    let mut controls = path.controls.clone();
    if !forward {
        controls.reverse();
        knots.reverse();
        for knot in &mut knots {
            *knot = from + (to - *knot);
        }
    }
    rows.extend(numbers(&knots)?);
    rows.extend(numbers(&vec![1.0; count])?);
    for [u, v] in controls {
        rows.extend(numbers(&[u, v, 0.0])?);
    }
    rows.extend(numbers(&[from, to, 0.0, 0.0, 1.0])?);
    let first = path.controls[0];
    let along = (0..2).any(|i| {
        let same = |p: &[f64; 2]| p[i].total_cmp(&first[i]).is_eq();
        path.controls.iter().all(same)
    });
    Ok((along, graph.add(126, 0, rows)))
}

fn surface(graph: &mut Graph, surface: &Surface) -> Result<usize, IgesError> {
    let placed = |graph: &mut Graph, f: &Frame| -> Result<[Value; 3], IgesError> {
        let point = numbers(&f.origin)?;
        let (axis, reference) = (numbers(&f.z)?, numbers(&f.x)?);
        Ok([
            graph.add(116, 0, point_rows(point)).into(),
            graph.add(123, 0, axis).into(),
            graph.add(123, 0, reference).into(),
        ])
    };
    let one = |x: f64| Ok::<_, IgesError>(text(number(x)?));
    Ok(match surface {
        Surface::Plane(f) => {
            let [o, z, x] = placed(graph, f)?;
            graph.add(190, 1, vec![o, z, x])
        }
        Surface::Cylinder(f, r) => {
            let [o, z, x] = placed(graph, f)?;
            graph.add(192, 1, vec![o, z, one(*r)?, x])
        }
        Surface::Cone(f, r, angle) => {
            let [o, z, x] = placed(graph, f)?;
            graph.add(194, 1, vec![o, z, one(*r)?, one(angle.to_degrees())?, x])
        }
        Surface::Sphere(f, r) => {
            let [o, z, x] = placed(graph, f)?;
            graph.add(196, 1, vec![o, one(*r)?, z, x])
        }
        Surface::Torus(f, major, minor) => {
            let [o, z, x] = placed(graph, f)?;
            graph.add(198, 1, vec![o, z, one(*major)?, one(*minor)?, x])
        }
        Surface::Patch {
            degree,
            knots,
            controls,
            weights,
        } => {
            let count = [controls.len(), controls[0].len()];
            let mut rows = vec![
                (count[0] - 1).into(),
                (count[1] - 1).into(),
                degree[0].into(),
                degree[1].into(),
                0usize.into(),
                0usize.into(),
                usize::from(weights.is_none()).into(),
                0usize.into(),
                0usize.into(),
            ];
            rows.extend(numbers(knots.iter().flatten())?);
            // The first index runs fastest.
            for j in 0..count[1] {
                for i in 0..count[0] {
                    rows.push(one(weights.as_ref().map_or(1.0, |w| w[i][j]))?);
                }
            }
            for j in 0..count[1] {
                for row in controls {
                    rows.extend(numbers(&row[j])?);
                }
            }
            for i in 0..2 {
                rows.extend(numbers(&[knots[i][degree[i]], knots[i][count[i]]])?);
            }
            graph.add(128, 0, rows)
        }
    })
}

/// A point has no display symbol.
fn point_rows(mut point: Vec<Value>) -> Vec<Value> {
    point.push(0usize.into());
    point
}

#[cfg(test)]
mod tests {
    use super::*;

    fn frame() -> Frame {
        Frame {
            origin: [0.0; 3],
            x: [1.0, 0.0, 0.0],
            y: [0.0, 1.0, 0.0],
            z: [0.0, 0.0, 1.0],
        }
    }

    fn ball(points: Vec<usize>) -> Body {
        Body {
            name: None,
            vertices: vec![[0.0, 0.0, 2.0]],
            edges: Vec::new(),
            faces: vec![Face {
                surface: Surface::Sphere(frame(), 2.0),
                outward: true,
                loops: Vec::new(),
                outer: None,
                points,
                style: None,
            }],
            solids: vec![vec![vec![0]]],
        }
    }

    /// A closed face is hung from a loop of one vertex, as a cone's face is
    /// from its tip. One that its body gives no vertex is refused in words,
    /// and nothing is written.
    #[test]
    fn a_face_with_no_edge_needs_a_vertex() {
        let mut file = Vec::new();
        let report = write(&[ball(vec![0])], 1e-3, &mut file).unwrap();
        assert_eq!((report.solids, report.faces, report.vertices), (1, 1, 1));
        let text = String::from_utf8(file).unwrap();
        // One loop, of the kind that is a vertex.
        assert!(text.contains("508,1,1,"), "{text}");
        let mut file = Vec::new();
        let refused = write(&[ball(Vec::new())], 1e-3, &mut file).unwrap_err();
        let IgesError::UnrepresentableDefinition(why) = refused else {
            panic!("{refused:?}");
        };
        assert!(why.contains("whole ball"), "{why}");
        assert!(file.is_empty());
    }

    /// A path follows its loop (IGES 5.3, entity 508): where the loop runs against the
    /// edge, so does the path, over the same parameters. A reader finds out by itself on
    /// an edge with two ends, and cannot on a closed one.
    #[test]
    fn a_path_runs_the_way_its_loop_does() {
        let path = Path {
            degree: 1,
            knots: vec![1.0, 1.0, 2.0, 4.0, 4.0],
            controls: vec![[0.0, 5.0], [90.0, 5.0], [360.0, 5.0]],
        };
        let edge = Edge {
            curve: Curve::Circle {
                frame: frame(),
                radius: 2.0,
            },
            range: [1.0, 4.0],
            ends: [0, 0],
        };
        let written = |forward| {
            let mut graph = Graph::default();
            let (along, id) = flat(&mut graph, &path, &edge, forward).unwrap();
            assert!(along);
            let rows = graph.entities[index(id)]
                .values
                .iter()
                .map(|value| match value {
                    Value::Text(text) => text.parse::<f64>().unwrap(),
                    _ => f64::NAN,
                });
            let rows: Vec<f64> = rows.collect();
            (rows[6..11].to_vec(), rows[14..23].to_vec())
        };
        // The arc is written from its own start.
        let there = [0.0, 5.0, 0.0, 90.0, 5.0, 0.0, 360.0, 5.0, 0.0];
        let back = [360.0, 5.0, 0.0, 90.0, 5.0, 0.0, 0.0, 5.0, 0.0];
        assert_eq!(
            written(true),
            (vec![0.0, 0.0, 1.0, 3.0, 3.0], there.to_vec())
        );
        assert_eq!(
            written(false),
            (vec![0.0, 0.0, 2.0, 3.0, 3.0], back.to_vec())
        );
    }
}
