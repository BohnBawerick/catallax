//! A binary64 solid as the one solid.

use std::sync::Arc;

use catallax_numbers::{Decider, MarkLog, Rational, Real, Refusal};
use catallax_shapes::{
    BSplineCurve, BSplineSurface, ChartedCurve, ChartedSurface, Circle, Cone, Curve as Shape,
    CurveId, Cylinder, Ellipse, Hyperbola, Line, Parabola, Plane, Point3, PointDef,
    RevolvedSurface, Sphere, Surface as Side, Torus, Vector3,
};
use catallax_topology::{
    Body, BodyId, BodyKind, Coedge, CoedgeId, Edge, EdgeId, Face, FaceId, Loop, LoopEdge, Lump,
    Model, Sense, Shell, Tolerance, Trace as Copy, TracePath, Vertex, VertexId, follow_loop,
};

use super::geom::{Curve, Frame, Patch, Spline, Surface, Uv, V, dist};
use super::lumps::lumps;
use super::solid::{Solid, refuse};
use super::write::Trace;
use crate::Vec3;
use crate::recognize::placement_reference;

/// The least tolerance of a vertex or an edge, in millimetres. Exact is no tolerance,
/// and no edge of a binary64 solid is known to be that.
const LEAST: f64 = 1e-9;

/// A solid with the boundaries a file has, and the path of each use on its face's
/// surface, for the faces that have paths.
pub(super) struct Drawn {
    pub solid: Solid,
    /// The solid is kept as it is, to be read back: every tolerance is stored as it
    /// stands. A file's tolerances are measured, and hold what healing moved.
    pub kept: bool,
    pub paths: Vec<Option<Vec<Vec<Trace>>>>,
}

/// A body in the model, with its faces and its used edges in the solid's order.
pub(super) struct Added {
    pub body: BodyId,
    pub faces: Vec<FaceId>,
    pub edges: Vec<Option<EdgeId>>,
    /// What the second parameter of each face's surface is where the solid's is zero.
    pub ups: Vec<Rational>,
}

/// Adds a solid to a model, each number as the shortest decimal that is read as it.
/// An ellipse has its first direction along its longer half.
///
/// A tolerance is the stored one, or what is measured here where that is more. A
/// face's holds how far repair moved its corners too.
pub(super) fn add(model: &mut Model, drawn: &Drawn, dec: &mut Decider) -> Result<Added, Refusal> {
    let solid = &drawn.solid;
    let reach = Reach::of(solid, drawn.kept, dec)?;
    let mut vertices: Vec<Option<VertexId>> = vec![None; solid.vertices().len()];
    let used = (solid.faces().iter()).flat_map(|face| {
        let ends = (face.loops.iter().flatten()).flat_map(|u| solid.edges()[u.edge].ends);
        let lone = face.points.iter().filter(|_| !face.loops.is_empty());
        ends.chain(lone.copied())
    });
    for v in used {
        if vertices[v].is_none() {
            let point = PointDef::Explicit(point(solid.vertices()[v].p)?);
            let point = model.geom_mut().add_point(point);
            let tolerance = Some(tolerance(reach.vertices[v], drawn.kept)?);
            vertices[v] = Some(model.add_vertex(Vertex { point, tolerance }));
        }
    }
    let mut edges: Vec<Option<(CurveId, EdgeId)>> = vec![None; solid.edges().len()];
    for used in solid
        .faces()
        .iter()
        .flat_map(|face| face.loops.iter().flatten())
    {
        if edges[used.edge].is_some() {
            continue;
        }
        let edge = &solid.edges()[used.edge];
        let curve = shape(&edge.curve, dec)?;
        let curve = model.geom_mut().add_curve(curve);
        let stored = Edge {
            curve,
            sense: Sense::Same,
            start: vertices[edge.ends[0]],
            end: vertices[edge.ends[1]],
            tolerance: Some(tolerance(reach.edges[used.edge], drawn.kept)?),
        };
        let [low, high] = edge.range;
        let id = model.add_ranged_edge(stored, [number(low)?, number(high)?]);
        edges[used.edge] = Some((curve, id));
    }
    let mut faces = Vec::with_capacity(solid.faces().len());
    let mut ups = Vec::with_capacity(solid.faces().len());
    for (face, paths) in solid.faces().iter().zip(&drawn.paths) {
        let (surface, base) = side(&face.surface, dec)?;
        let flat = matches!(surface, Side::Plane(_));
        let surface = model.geom_mut().add_surface(surface);
        let mut loops = Vec::with_capacity(face.loops.len() + face.points.len());
        for (k, row) in face.loops.iter().enumerate() {
            let own = |edge: usize| edges[edge].expect("a used edge");
            let copies: Vec<Option<Copy>> = match paths {
                _ if flat => vec![None; row.len()],
                Some(paths) => (row.iter().zip(&paths[k]))
                    .map(|(u, path)| copy(path, solid.edges()[u.edge].range, &base, dec).map(Some))
                    .collect::<Result<_, _>>()?,
                None => {
                    let mut steps = Vec::with_capacity(row.len());
                    for u in row {
                        let curve = model.geom().curve_form(own(u.edge).0, dec)?;
                        steps.push(LoopEdge {
                            curve: curve.expect("a curve with parameters"),
                            range: solid.edges()[u.edge].range,
                            forward: u.forward,
                        });
                    }
                    let on = model.geom().surface_form(surface, dec)?;
                    follow_loop(on, [None; 2], &steps, face.same, dec)?
                        .into_iter()
                        .map(|found| Some(found.trace))
                        .collect()
                }
            };
            let uses: Vec<CoedgeId> = (row.iter().zip(copies))
                .map(|(u, copy)| {
                    let coedge = Coedge {
                        edge: own(u.edge).1,
                        sense: sense(u.forward),
                    };
                    match copy {
                        Some(copy) => model.add_traced_coedge(coedge, copy),
                        None => model.add_coedge(coedge),
                    }
                })
                .collect();
            loops.push(model.add_loop(Loop::Coedges(uses)));
        }
        // A whole ball or ring that hangs from one point has no boundary.
        for &v in face.points.iter().filter(|_| !face.loops.is_empty()) {
            loops.push(model.add_loop(Loop::Vertex(vertices[v].expect("a used vertex"))));
        }
        let off = if drawn.kept {
            face.tol
        } else {
            face.tol.max(face.moved)
        };
        let stored = Face {
            surface,
            sense: sense(face.same),
            loops,
            tolerance: (off > 0.0)
                .then(|| tolerance(off, drawn.kept))
                .transpose()?,
        };
        faces.push(model.add_named_face(stored, face.origins.clone()));
        ups.push(base);
    }
    let shells = solid.shells();
    let pieces: Vec<Vec<usize>> = if solid.sheet {
        vec![(0..shells.len()).collect()]
    } else {
        lumps(solid, &shells, dec)?
            .into_iter()
            .map(|(outer, voids)| std::iter::once(outer).chain(voids).collect())
            .collect()
    };
    let lumps = pieces
        .into_iter()
        .map(|piece| {
            let shells = piece
                .into_iter()
                .map(|shell| {
                    let faces = shells[shell].iter().map(|face| faces[*face]).collect();
                    model.add_shell(Shell { faces })
                })
                .collect();
            model.add_lump(Lump { shells })
        })
        .collect();
    let body = model.add_body(Body {
        kind: if solid.sheet {
            BodyKind::Surface
        } else {
            BodyKind::Solid
        },
        lumps,
        wires: Vec::new(),
        marks: MarkLog::new(),
    });
    Ok(Added {
        body,
        faces,
        edges: edges.into_iter().map(|e| Some(e?.1)).collect(),
        ups,
    })
}

/// How far each vertex and edge may be off, a vertex at least as far as its edges and
/// an edge at least as far as its faces.
struct Reach {
    vertices: Vec<f64>,
    edges: Vec<f64>,
}

impl Reach {
    fn of(solid: &Solid, kept: bool, dec: &mut Decider) -> Result<Self, Refusal> {
        let mut vertices: Vec<f64> = solid.vertices().iter().map(|v| v.tol.max(LEAST)).collect();
        let mut edges: Vec<f64> = solid.edges().iter().map(|e| e.tol.max(LEAST)).collect();
        if kept {
            return Ok(Self { vertices, edges });
        }
        for face in solid.faces() {
            let own = face.tol.max(face.moved);
            for &v in &face.points {
                dec.charge_work(1)?;
                let off = face.surface.foot(solid.vertices()[v].p, None).signed;
                vertices[v] = vertices[v].max(own).max(off.abs());
            }
            for u in face.loops.iter().flatten() {
                let edge = &solid.edges()[u.edge];
                let mut widest = own;
                let mut near = None;
                for t in edge.curve.samples(edge.range) {
                    dec.charge_work(8)?;
                    let foot = face.surface.foot_after(edge.curve.point(t), near);
                    widest = widest.max(foot.signed.abs());
                    near = Some(foot.uv);
                }
                edges[u.edge] = edges[u.edge].max(widest);
            }
        }
        for (edge, reach) in solid.edges().iter().zip(&edges) {
            dec.charge_work(2)?;
            for (t, v) in edge.range.into_iter().zip(edge.ends) {
                let off = dist(edge.curve.point(t), solid.vertices()[v].p);
                vertices[v] = vertices[v].max(*reach).max(off);
            }
        }
        Ok(Self { vertices, edges })
    }
}

fn number(x: f64) -> Result<Rational, Refusal> {
    Rational::parse(&format!("{x:?}"))
        .map_err(|_| refuse("tolerant.number", format!("{x} is no number of a shape")))
}

fn square(x: f64) -> Result<Real, Refusal> {
    let x = number(x)?;
    Ok((&x * &x).into())
}

fn numbers(all: &[f64]) -> Result<Vec<Rational>, Refusal> {
    all.iter().map(|x| number(*x)).collect()
}

fn reals(all: &[f64]) -> Result<Vec<Real>, Refusal> {
    all.iter().map(|x| number(*x).map(Real::from)).collect()
}

fn exact(p: V) -> Result<Vec3, Refusal> {
    Ok([number(p[0])?, number(p[1])?, number(p[2])?])
}

fn place([x, y, z]: Vec3) -> Point3 {
    Point3::new(x.into(), y.into(), z.into())
}

fn vector([x, y, z]: Vec3) -> Vector3 {
    Vector3::new(x.into(), y.into(), z.into())
}

fn point(p: V) -> Result<Point3, Refusal> {
    exact(p).map(place)
}

/// A kept body states its own tolerances, and a reader adds no room to a stated one.
fn tolerance(mm: f64, kept: bool) -> Result<Tolerance, Refusal> {
    let mm = number(mm)?;
    if kept {
        Tolerance::stated(mm)
    } else {
        Tolerance::new(mm)
    }
}

fn sense(same: bool) -> Sense {
    if same { Sense::Same } else { Sense::Reversed }
}

/// The origin, the axis and the first direction of a frame, square to each other.
fn axes(f: &Frame) -> Result<(Vec3, Vector3, Vector3), Refusal> {
    let axis = exact(f.z)?;
    let x = placement_reference(&axis, Some(exact(f.x)?))
        .ok_or_else(|| refuse("tolerant.number", "a frame with no axis"))?;
    Ok((exact(f.o)?, vector(axis), vector(x)))
}

fn shape(curve: &Curve, dec: &mut Decider) -> Result<Shape, Refusal> {
    Ok(match (curve, curve.radius()) {
        (Curve::Line { o, d }, _) => Shape::Line(Line::new(point(*o)?, vector(exact(*d)?), dec)?),
        (Curve::Ellipse { f, .. }, Some(radius)) => {
            let (o, axis, x) = axes(f)?;
            Shape::Circle(Circle::new(place(o), axis, square(radius)?, x, dec)?)
        }
        (Curve::Ellipse { f, a, b }, None) => {
            let (o, axis, x) = axes(f)?;
            let [a, b] = [square(*a)?, square(*b)?];
            Shape::Ellipse(Ellipse::new(place(o), axis, x, a, b, dec)?)
        }
        (Curve::Hyperbola { f, a, b }, _) => {
            let (o, axis, x) = axes(f)?;
            let [a, b] = [square(*a)?, square(*b)?];
            let own = Hyperbola::new(place(o), axis, x, a, b, dec)?;
            Shape::Charted(ChartedCurve::Hyperbola(own))
        }
        (Curve::Parabola { f, focal }, _) => {
            let (o, axis, x) = axes(f)?;
            let own = Parabola::new(place(o), axis, x, number(*focal)?.into(), dec)?;
            Shape::Charted(ChartedCurve::Parabola(own))
        }
        (Curve::Spline(s), _) => {
            let s = s.clone().ended();
            let controls = s.controls.iter().map(|p| point(*p));
            let controls = controls.collect::<Result<Vec<_>, _>>()?;
            let weights = match &s.weights {
                Some(weights) => reals(weights)?,
                None => vec![Real::one(); controls.len()],
            };
            let knots = numbers(&s.knots)?;
            Shape::BSpline(BSplineCurve::new(s.degree, knots, controls, weights, dec)?)
        }
    })
}

/// A surface, and what its second parameter is where the solid's is zero.
fn side(surface: &Surface, dec: &mut Decider) -> Result<(Side, Rational), Refusal> {
    let real = |x: f64| number(x).map(Real::from);
    let side = match surface {
        Surface::Plane(f) => {
            let (o, axis, x) = axes(f)?;
            Side::Plane(Plane::new(place(o), axis, x, dec)?)
        }
        Surface::Cylinder { f, r } => {
            let (o, axis, x) = axes(f)?;
            Side::Cylinder(Cylinder::new(place(o), axis, real(*r)?, x, dec)?)
        }
        Surface::Cone { f, r, slope } => {
            // The one solid has a cone from its tip up.
            let (o, axis, x) = axes(f)?;
            let up = &number(*r)? / &number(*slope)?;
            let z = exact(f.z)?;
            let tip = std::array::from_fn(|i| &o[i] - &(&z[i] * &up));
            let cone = Cone::new(place(tip), axis, real(*slope)?, x, dec)?;
            return Ok((Side::Cone(cone), up));
        }
        Surface::Sphere { f, r } => {
            let (o, axis, x) = axes(f)?;
            Side::Sphere(Sphere::new(place(o), real(*r)?, axis, x, dec)?)
        }
        Surface::Torus { f, major, minor } => {
            let (o, axis, x) = axes(f)?;
            let (major, minor) = (real(*major)?, real(*minor)?);
            Side::Torus(Torus::new(place(o), axis, major, minor, x, dec)?)
        }
        Surface::Patch(patch) => {
            let patch = spline_surface(&patch.clone().ended(), dec)?;
            Side::Charted(ChartedSurface::Spline(Arc::new(patch)))
        }
        Surface::Revolution { curve, f, range } => {
            let (own, axis) = (shape(curve, dec)?, vector(exact(f.z)?));
            let turned = RevolvedSurface::new(own, point(f.o)?, axis, dec)?;
            let range = [real(range[0])?, real(range[1])?];
            Side::Charted(ChartedSurface::Revolved(turned.over(range, dec)?))
        }
    };
    Ok((side, Rational::zero()))
}

fn spline_surface(p: &Patch, dec: &mut Decider) -> Result<BSplineSurface, Refusal> {
    let count = [p.controls.len(), p.controls[0].len()];
    let controls = p.controls.iter().flatten().map(|p| point(*p));
    let controls = controls.collect::<Result<Vec<_>, _>>()?;
    let weights = match &p.weights {
        Some(rows) => reals(&rows.concat())?,
        None => vec![Real::one(); controls.len()],
    };
    let knots = [numbers(&p.knots[0])?, numbers(&p.knots[1])?];
    BSplineSurface::new(p.degree, knots, count, controls, weights, dec)
}

/// A path over its edge's range, with `base` more in the second parameter.
fn copy(
    path: &Trace,
    range: [f64; 2],
    base: &Rational,
    dec: &mut Decider,
) -> Result<Copy, Refusal> {
    let at =
        |[u, v]: Uv| -> Result<[Rational; 2], Refusal> { Ok([number(u)?, &number(v)? + base]) };
    let path = match path {
        line @ Trace::Line { .. } => {
            let [low, high] = range.map(|t| line.at(t));
            TracePath::Straight(Arc::new([at(low)?, at(high)?]))
        }
        Trace::Fit(Spline {
            degree,
            knots,
            controls,
            ..
        }) => {
            let controls = controls.iter().map(|p| {
                let [u, v] = at(*p)?;
                Ok(place([u, v, Rational::zero()]))
            });
            let controls = controls.collect::<Result<Vec<_>, Refusal>>()?;
            let weights = vec![Real::one(); controls.len()];
            let knots = numbers(knots)?;
            TracePath::Curve(BSplineCurve::new(*degree, knots, controls, weights, dec)?)
        }
    };
    Ok(Copy::new(path))
}
