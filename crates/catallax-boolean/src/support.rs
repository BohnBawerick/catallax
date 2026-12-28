//! How far a face reaches in a direction, for asking what lies in front of a
//! place without a Boolean.

use catallax_shapes::{Curve, Surface};
use catallax_topology::{EdgeId, FaceId, Loop, Model};

type V = [f64; 3];

fn dot(a: V, b: V) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// The farthest a face of a model reaches along a unit direction, measured
/// from a point: no less than it does, to rounding, and infinite where no
/// bound is known.
///
/// A flat, cylindrical or conical face lies in the hull of its boundary and,
/// for a cone, its apex, unless it is a band between two whole rims. A ball or a ring is bounded whole, and a spline by its
/// control points. Nothing here is charged or counted.
pub fn face_reach(model: &Model, face: FaceId, from: V, way: V) -> f64 {
    catallax_numbers::uncounted_memo(|| reach(model, face, from, way))
}

/// A number that is not finite bounds nothing.
fn sure(x: f64) -> f64 {
    if x.is_finite() { x } else { f64::INFINITY }
}

fn point(p: &catallax_shapes::Point3) -> V {
    [p.x.approx().mid(), p.y.approx().mid(), p.z.approx().mid()]
}

fn vector(v: &catallax_shapes::Vector3) -> V {
    [v.x.approx().mid(), v.y.approx().mid(), v.z.approx().mid()]
}

fn unit(v: V) -> V {
    let length = dot(v, v).sqrt();
    v.map(|x| x / length)
}

fn boxed(bounds: Option<[catallax_numbers::Interval; 3]>, from: V, way: V) -> f64 {
    let Some(bounds) = bounds else {
        return f64::INFINITY;
    };
    let far = (0..3).filter(|i| way[*i] != 0.0).map(|i| {
        let end = if way[i] > 0.0 {
            bounds[i].hi()
        } else {
            bounds[i].lo()
        };
        (end - from[i]) * way[i]
    });
    sure(far.sum())
}

fn edge(model: &Model, edge: EdgeId, from: V, way: V) -> f64 {
    let e = model.edge(edge);
    let to = |p: V| sure(dot(std::array::from_fn(|i| p[i] - from[i]), way));
    match model.geom().curve(e.curve) {
        Curve::Line(_) => match (e.start, e.end) {
            (Some(a), Some(b)) => [a, b]
                .map(|v| to(point(&model.geom().position(model.vertex(v).point))))
                .into_iter()
                .fold(f64::NEG_INFINITY, f64::max),
            _ => f64::INFINITY,
        },
        Curve::Circle(c) => {
            let lean = dot(unit(vector(&c.normal)), way);
            let radius = c.radius_sq.approx().mid().max(0.0).sqrt();
            sure(to(point(&c.center)) + radius * (1.0 - lean * lean).max(0.0).sqrt())
        }
        _ => boxed(crate::graph::edge_box(model, edge), from, way),
    }
}

/// Whether a cone's face is a band between two whole rims about its axis. It
/// is then on one side of the apex and does not reach it.
fn band(model: &Model, face: FaceId, cone: &catallax_shapes::Cone) -> bool {
    let (apex, axis) = (point(&cone.apex), unit(vector(&cone.axis)));
    let mut rims: Vec<EdgeId> = Vec::new();
    for l in &model.face(face).loops {
        let Loop::Coedges(coedges) = model.loop_(*l) else {
            return false;
        };
        for coedge in coedges {
            let id = model.coedge(*coedge).edge;
            let e = model.edge(id);
            let Curve::Circle(c) = model.geom().curve(e.curve) else {
                continue;
            };
            let off: V = {
                let center = point(&c.center);
                std::array::from_fn(|i| center[i] - apex[i])
            };
            let along = dot(off, axis);
            let square = dot(unit(vector(&c.normal)), axis).abs() > 1.0 - 1e-12;
            let middle = dot(off, off) - along * along < 1e-12 * (1.0 + dot(off, off));
            if e.start == e.end && square && middle && !rims.contains(&id) {
                rims.push(id);
            }
        }
    }
    rims.len() > 1
}

fn reach(model: &Model, face: FaceId, from: V, way: V) -> f64 {
    let f = model.face(face);
    let to = |p: V| sure(dot(std::array::from_fn(|i| p[i] - from[i]), way));
    let surface = model.geom().surface(f.surface);
    match surface {
        Surface::Plane(_) | Surface::Cylinder(_) | Surface::Cone(_) => {
            let mut most = match surface {
                Surface::Cone(cone) if !band(model, face, cone) => to(point(&cone.apex)),
                _ => f64::NEG_INFINITY,
            };
            for l in &f.loops {
                match model.loop_(*l) {
                    Loop::Vertex(v) => {
                        most = most.max(to(point(&model.geom().position(model.vertex(*v).point))));
                    }
                    Loop::Coedges(coedges) => {
                        for coedge in coedges {
                            most = most.max(edge(model, model.coedge(*coedge).edge, from, way));
                        }
                    }
                }
            }
            if most == f64::NEG_INFINITY {
                f64::INFINITY
            } else {
                most
            }
        }
        Surface::Sphere(s) => sure(to(point(&s.center)) + s.radius.approx().hi()),
        Surface::Torus(s) => {
            let lean = dot(unit(vector(&s.axis)), way);
            sure(
                to(point(&s.center))
                    + s.major.approx().hi() * (1.0 - lean * lean).max(0.0).sqrt()
                    + s.minor.approx().hi(),
            )
        }
        _ => boxed(crate::graph::face_bounds(model, face), from, way),
    }
}
