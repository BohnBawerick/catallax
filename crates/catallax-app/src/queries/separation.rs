//! Two solids proven apart along an axis of a frame, before any face pair is
//! searched.
//!
//! OpenCASCADE's `BRepExtrema_DistShapeShape` prunes element pairs by their
//! boxes before it runs `Extrema`, and solidcore's `interiors_disjoint`
//! (`query/contact.rs`) tries cheap separations, among them a separating
//! plane taken from a planar face normal, before its distance bracket. Here a
//! frame is a rational rotation whose first axis is the unit normal of a
//! planar face of either solid. Each solid's proven box in that frame is the
//! box `catallax_measure::bounding_box` gives for its exact rotated copy, or
//! where that refuses, its faces' boxes joined, with an outer box for a face
//! that has none. Boxes strictly apart along any axis of any frame prove the
//! solids apart by at least the boxes' gap. A part turned by a rational rotation keeps its
//! side faces' normals rational, and its box in their frame is tight where
//! its box in the model axes is not. A relation query asks for it as soon as
//! the boxes in the model axes meet, before any Boolean. Solids whose planar
//! faces all lie along the model axes have no other frame and pay nothing.

mod passage;
pub(super) use passage::passage;
use std::collections::BTreeSet;

use catallax_measure::{Accuracy, BoundingBox};
use catallax_numbers::{Ball, Decider, Rational, Real, Refusal};
use catallax_shapes::{
    Curve, Isometry, Point3, Pose, RVector3, Rotation, SplineSupport, Surface, Vector3,
};
use catallax_topology::{BodyId, FaceId, Loop, Model, transformed_body};

/// Frames tried besides the model axes, in the order the solids' planar
/// faces give them. Each costs one proven box of each solid. Source: the
/// two side normals of a part turned about one axis share a frame, so four
/// frames cover two such parts turned in different ways.
const FRAMES: usize = 4;

/// Accuracy of the proven boxes compared: 1e-6 mm, as `super::box_accuracy`.
fn accuracy() -> Accuracy {
    super::box_accuracy()
}

/// The largest gap between two boxes along one axis, when positive.
fn gap(a: &BoundingBox, b: &BoundingBox) -> Option<Rational> {
    (0..3)
        .map(|i| (&a.min[i] - &b.max[i]).max(&b.min[i] - &a.max[i]))
        .filter(|g| *g > Rational::zero())
        .reduce(Rational::max)
}

/// Whether an answer's marks leave its box a proven box of the built faces:
/// none, or only construction distance bounds, which the caller accounts for.
fn holds(marks: &catallax_numbers::MarkLog) -> bool {
    marks
        .iter()
        .all(|m| m.kind == catallax_numbers::BoundKind::Distance)
}

/// The proven box of a body, if it has one. Where the body's box refuses,
/// the boxes of its faces are joined, and a face with no proven box of its
/// own gives an outer box from its edges and its surface ([`outer_box`]).
pub(super) fn proven_box(model: &Model, body: BodyId, dec: &mut Decider) -> Option<BoundingBox> {
    // A body built with a construction bound has fitted faces, whose proven
    // boxes refuse after much work; its faces' boxes are joined instead, and
    // a spline face or one with a spline edge gets an outer box.
    let fitted = model
        .body(body)
        .marks
        .iter()
        .any(|m| m.kind == catallax_numbers::BoundKind::Distance && !m.bound.is_zero());
    if !fitted
        && let Ok(b) = catallax_measure::bounding_box(model, body, &accuracy(), dec)
        && holds(&b.marks)
        && let Some(b) = b.value
    {
        return Some(b);
    }
    face_union(model, body, dec)
}

/// Only finite carriers bound the whole face. In particular an extruded
/// face may extend beyond its spline's native parameter rectangle.
pub(crate) fn finite(surface: &Surface) -> bool {
    match surface {
        Surface::BSpline(s) => matches!(
            s,
            SplineSupport::RollingEnvelope(_)
                | SplineSupport::RollingSaddle(_)
                | SplineSupport::RollingSphere(_)
                | SplineSupport::SplineFillet(_)
                | SplineSupport::RationalPatch(_)
                | SplineSupport::RationalAtlas(_)
        ),
        _ => true,
    }
}

/// An enclosing box, not a measurement of the six extrema. A spline trim
/// need not be a complete prism for the carrier's control hull to enclose it.
pub(crate) fn face_union(model: &Model, body: BodyId, dec: &mut Decider) -> Option<BoundingBox> {
    let mut joined = Hull::default();
    for face in model.faces_of_body(body) {
        let proven = (!spline_trimmed(model, face))
            .then(|| catallax_measure::face_bounding_box(model, face, &accuracy(), dec).ok())
            .flatten()
            .filter(|b| holds(&b.marks));
        joined.add(match proven {
            Some(b) => b.value,
            None => outer_box(model, face, dec)?,
        });
    }
    joined.0
}

/// Whether a face is a spline or has a spline edge: its proven box needs a
/// checked prism domain, which a face without one refuses only after work.
fn spline_trimmed(model: &Model, face: FaceId) -> bool {
    matches!(
        model.geom().surface(model.face(face).surface),
        Surface::BSpline(_)
    ) || model
        .face(face)
        .loops
        .iter()
        .any(|lp| match model.loop_(*lp) {
            Loop::Vertex(_) => false,
            Loop::Coedges(cs) => cs.iter().any(|c| {
                matches!(
                    model.geom().curve(model.edge(model.coedge(*c).edge).curve),
                    Curve::BSpline(_)
                )
            }),
        })
}

/// Bits of the point and radius enclosures.
const BITS: u32 = 128;

/// A box joined from points and boxes.
#[derive(Default)]
struct Hull(Option<BoundingBox>);

impl Hull {
    fn add(&mut self, b: BoundingBox) {
        self.0 = Some(match self.0.take() {
            None => b,
            Some(j) => BoundingBox {
                min: std::array::from_fn(|i| j.min[i].clone().min(b.min[i].clone())),
                max: std::array::from_fn(|i| j.max[i].clone().max(b.max[i].clone())),
            },
        });
    }

    /// A point's enclosure, widened by `pad` on every side.
    fn point(&mut self, p: &[Ball; 3], pad: &Rational) {
        self.add(BoundingBox {
            min: std::array::from_fn(|i| &p[i].lo() - pad),
            max: std::array::from_fn(|i| &p[i].hi() + pad),
        });
    }
}

fn enclose_point(p: &Point3, dec: &mut Decider) -> Option<[Ball; 3]> {
    Some([
        dec.enclose_budgeted_at(&p.x, BITS).ok()?,
        dec.enclose_budgeted_at(&p.y, BITS).ok()?,
        dec.enclose_budgeted_at(&p.z, BITS).ok()?,
    ])
}

/// An upper bound of a nonnegative real.
fn upper(value: &Real, dec: &mut Decider) -> Option<Rational> {
    Some(dec.enclose_budgeted_at(value, BITS).ok()?.hi())
}

/// An upper bound of the square root of a nonnegative real.
fn root_upper(square: &Real, dec: &mut Decider) -> Option<Rational> {
    Some(dec.enclose_budgeted_at(square, BITS).ok()?.sqrt()?.hi())
}

/// The model axis a vector lies along, when two of its components are
/// exactly zero.
pub(crate) fn axis_index(v: &Vector3) -> Option<usize> {
    let zero = [&v.x, &v.y, &v.z].map(|c| c.as_rational().is_some_and(|c| c.is_zero()));
    match zero {
        [false, true, true] => Some(0),
        [true, false, true] => Some(1),
        [true, true, false] => Some(2),
        _ => None,
    }
}

/// A box around `centre`: `along` on the coordinate of `axis` and
/// `across` on the others, or `across` on all three without an axis.
fn around(
    centre: &[Ball; 3],
    axis: Option<usize>,
    along: &Rational,
    across: &Rational,
) -> BoundingBox {
    let pad = |i: usize| if axis == Some(i) { along } else { across };
    BoundingBox {
        min: std::array::from_fn(|i| &centre[i].lo() - pad(i)),
        max: std::array::from_fn(|i| &centre[i].hi() + pad(i)),
    }
}

/// A box holding an edge: its curve's control points, its circle, or its
/// two vertices for a line, widened by its tolerance.
pub(crate) fn edge_box(
    model: &Model,
    edge: catallax_topology::EdgeId,
    dec: &mut Decider,
) -> Option<BoundingBox> {
    let e = model.edge(edge);
    let pad = e
        .tolerance
        .as_ref()
        .map_or(Rational::zero(), |t| t.mm().clone());
    let mut hull = Hull::default();
    for v in [e.start, e.end].into_iter().flatten() {
        let p = enclose_point(&model.geom().position(model.vertex(v).point), dec)?;
        hull.point(&p, &pad);
    }
    match model.geom().curve(e.curve) {
        Curve::Line(_) if e.start.is_some() && e.end.is_some() => {}
        Curve::Circle(c) => {
            let r = &root_upper(&c.radius_sq, dec)? + &pad;
            let centre = enclose_point(&c.center, dec)?;
            hull.add(around(&centre, axis_index(&c.normal), &pad, &r));
        }
        Curve::Intersection(branch)
            if branch.surfaces.iter().any(|&id| {
                matches!(
                    model.geom().surface(id),
                    Surface::BSpline(SplineSupport::SplineFillet(_))
                )
            }) =>
        {
            // A cap cut is bounded by the finite carrier it cuts. The
            // intersection's supporting plane alone has no finite box.
            let mut b = branch
                .surfaces
                .iter()
                .find_map(|&id| control_box(model.geom().surface(id), dec))?;
            for i in 0..3 {
                b.min[i] = &b.min[i] - &pad;
                b.max[i] = &b.max[i] + &pad;
            }
            hull.add(b);
        }
        Curve::BSpline(curve) => {
            for w in curve.weights() {
                if dec.enclose_budgeted_at(w, BITS).ok()?.lo() <= Rational::zero() {
                    return None;
                }
            }
            for p in curve.controls() {
                hull.point(&enclose_point(p, dec)?, &pad);
            }
        }
        _ => return None,
    }
    hull.0
}

/// An outer box of a face from its edges and its surface. A planar face lies
/// in the hull of its boundary. On a cylinder, cone or torus the coordinate
/// along the axis has no extremum inside a face, so the edges give that
/// range; across the axis the surface's radius bounds it. A spline face lies
/// in its control points' hull.
pub(crate) fn outer_box(model: &Model, face: FaceId, dec: &mut Decider) -> Option<BoundingBox> {
    let surface = model.geom().surface(model.face(face).surface);
    if let Surface::BSpline(_) = surface {
        return control_box(surface, dec);
    }
    let mut edges = Hull::default();
    for lp in &model.face(face).loops {
        match model.loop_(*lp) {
            Loop::Vertex(v) => {
                let p = enclose_point(&model.geom().position(model.vertex(*v).point), dec)?;
                edges.point(&p, &Rational::zero());
            }
            Loop::Coedges(cs) => {
                for c in cs {
                    edges.add(edge_box(model, model.coedge(*c).edge, dec)?);
                }
            }
        }
    }
    let grown = |b: &BoundingBox, by: &Rational| BoundingBox {
        min: std::array::from_fn(|i| &b.min[i] - by),
        max: std::array::from_fn(|i| &b.max[i] + by),
    };
    // On an axis along a model axis, the edges' range on that coordinate
    // and the radius across it.
    let banded = |e: &BoundingBox, centre: &[Ball; 3], k: usize, across: &Rational| BoundingBox {
        min: std::array::from_fn(|i| {
            if i == k {
                e.min[i].clone()
            } else {
                &centre[i].lo() - across
            }
        }),
        max: std::array::from_fn(|i| {
            if i == k {
                e.max[i].clone()
            } else {
                &centre[i].hi() + across
            }
        }),
    };
    match surface {
        Surface::Plane(_) => edges.0,
        Surface::Cylinder(c) => {
            let e = edges.0?;
            let r = root_upper(&c.radius_sq, dec)?;
            match axis_index(&c.axis) {
                Some(k) => Some(banded(&e, &enclose_point(&c.origin, dec)?, k, &r)),
                // The axis segment lies within r of the edges.
                None => Some(grown(&e, &(&r + &r))),
            }
        }
        Surface::Cone(c) => {
            let e = edges.0?;
            let apex = enclose_point(&c.apex, dec)?;
            // How far a corner of the edges' box lies from the apex along
            // `coordinates`: along the axis when it is a model axis, else a
            // bound of the whole distance.
            let reach = |coordinates: &[usize]| {
                coordinates.iter().fold(Rational::zero(), |sum, &i| {
                    let d = (&e.max[i] - &apex[i].lo()).max(&apex[i].hi() - &e.min[i]);
                    &sum + &d.max(Rational::zero())
                })
            };
            let slope = upper(&c.slope, dec)?;
            match axis_index(&c.axis) {
                Some(k) => Some(banded(&e, &apex, k, &(&slope * &reach(&[k])))),
                None => {
                    let rho = &slope * &reach(&[0, 1, 2]);
                    Some(grown(&e, &(&rho + &rho)))
                }
            }
        }
        Surface::Sphere(s) => {
            let r = upper(&s.radius, dec)?;
            Some(around(&enclose_point(&s.center, dec)?, None, &r, &r))
        }
        Surface::Torus(t) => {
            let minor = upper(&t.minor, dec)?;
            let outer = &upper(&t.major, dec)? + &minor;
            Some(around(
                &enclose_point(&t.center, dec)?,
                axis_index(&t.axis),
                &minor,
                &outer,
            ))
        }
        Surface::TorusSheet(t) => {
            let outer = &upper(&t.major, dec)? + &upper(&t.minor, dec)?;
            Some(around(
                &enclose_point(&t.center, dec)?,
                None,
                &outer,
                &outer,
            ))
        }
        _ => None,
    }
}

/// The box of a spline carrier's control points, when every weight is
/// proven positive.
fn control_box(surface: &Surface, dec: &mut Decider) -> Option<BoundingBox> {
    let Surface::BSpline(support) = surface else {
        return None;
    };
    let carrier = support.carrier();
    for w in carrier.weights() {
        if dec.enclose_budgeted_at(w, BITS).ok()?.lo() <= Rational::zero() {
            return None;
        }
    }
    let mut min: Option<[Rational; 3]> = None;
    let mut max: Option<[Rational; 3]> = None;
    for p in carrier.controls() {
        let c = [&p.x, &p.y, &p.z].map(|x| dec.enclose_budgeted_at(x, BITS));
        let [Ok(x), Ok(y), Ok(z)] = c else {
            return None;
        };
        let (lo, hi) = ([x.lo(), y.lo(), z.lo()], [x.hi(), y.hi(), z.hi()]);
        min = Some(match min {
            None => lo,
            Some(m) => std::array::from_fn(|i| m[i].clone().min(lo[i].clone())),
        });
        max = Some(match max {
            None => hi,
            Some(m) => std::array::from_fn(|i| m[i].clone().max(hi[i].clone())),
        });
    }
    Some(BoundingBox {
        min: min?,
        max: max?,
    })
}

/// The square root of a nonnegative rational with small terms when it is
/// rational. Face normals of rationally placed parts have small terms.
fn rational_sqrt(value: &Rational) -> Option<Rational> {
    let root = |v: i64| -> Option<i64> {
        // Exact below 2^52, where every integer and its square root's
        // neighbours are exact doubles.
        if !(0..1 << 52).contains(&v) {
            return None;
        }
        let r = (v as f64).sqrt().round() as i64;
        (r * r == v).then_some(r)
    };
    let n = root(value.numerator().to_i64()?)?;
    let d = root(value.denominator().to_i64()?)?;
    Rational::from_ratio(n, d)
}

/// The unit direction of a rational planar face normal, signed so that its
/// first nonzero component is positive. A normal along a model axis, or one
/// whose length is irrational, gives none.
fn unit_direction(surface: &Surface) -> Option<[Rational; 3]> {
    let Surface::Plane(plane) = surface else {
        return None;
    };
    let n = [&plane.normal.x, &plane.normal.y, &plane.normal.z].map(|c| c.as_rational());
    let [Some(x), Some(y), Some(z)] = n else {
        return None;
    };
    let mut n = [x, y, z];
    if n.iter().filter(|c| c.is_zero()).count() >= 2 {
        return None;
    }
    let length = rational_sqrt(
        &n.iter()
            .map(|c| c * c)
            .fold(Rational::zero(), |a, b| &a + &b),
    )?;
    if n.iter().find(|c| !c.is_zero())? < &Rational::zero() {
        n = n.map(|c| -c);
    }
    Some(n.map(|c| &c / &length))
}

/// The rotation that takes model coordinates to a frame whose first axis is
/// the unit vector `n`: the inverse of the rotation by the quaternion
/// `(1 + n.x, 0, -n.z, n.y)`, which takes the first axis to `n`. The sign
/// of `unit_direction` keeps `1 + n.x` positive.
fn frame(n: &[Rational; 3]) -> Result<Isometry, Refusal> {
    let one = Rational::one();
    let rotation = Rotation::from_quaternion(&one + &n[0], Rational::zero(), n[2].clone(), -&n[1])?;
    Ok(Isometry::from(&Pose::from_rational(
        rotation,
        RVector3::new(Rational::zero(), Rational::zero(), Rational::zero()),
    )))
}

/// A proven positive lower bound of the distance between two solids' built
/// faces from their proven boxes: in the model axes when `axes` is set, then
/// in up to [`FRAMES`] frames from planar face normals, until one sets them
/// apart. The rotated copies go into `scratch`, a copy of `model`.
pub(super) fn separation(
    model: &Model,
    scratch: &mut Model,
    first: BodyId,
    second: BodyId,
    axes: bool,
    dec: &mut Decider,
) -> Result<Option<Rational>, Refusal> {
    if axes {
        let found = match (
            proven_box(model, first, dec),
            proven_box(model, second, dec),
        ) {
            (Some(a), Some(b)) => gap(&a, &b),
            _ => None,
        };
        dec.check_deadline()?;
        if found.is_some() {
            return Ok(found);
        }
    }
    let mut directions: Vec<[Rational; 3]> = Vec::new();
    let mut seen = BTreeSet::new();
    for body in [first, second] {
        for face in model.faces_of_body(body) {
            if let Some(n) = unit_direction(model.geom().surface(model.face(face).surface))
                && seen.insert(n.clone())
            {
                directions.push(n);
            }
        }
    }
    // A frame also holds the normals its rotation takes to an axis.
    let mut covered: BTreeSet<[Rational; 3]> = BTreeSet::new();
    let mut frames = 0;
    for n in &directions {
        if frames == FRAMES {
            break;
        }
        if covered.contains(n) {
            continue;
        }
        let map = frame(n)?;
        if let Some(matrix) = map.rational_matrix() {
            for m in &directions {
                let image = matrix
                    .map(|row| (0..3).fold(Rational::zero(), |sum, j| &sum + &(row[j] * &m[j])));
                if image.iter().filter(|c| c.is_zero()).count() == 2 {
                    covered.insert(m.clone());
                }
            }
        }
        frames += 1;
        let a = transformed_body(scratch, first, &map, Clone::clone);
        let b = transformed_body(scratch, second, &map, Clone::clone);
        let found = match (proven_box(scratch, a, dec), proven_box(scratch, b, dec)) {
            (Some(x), Some(y)) => gap(&x, &y),
            _ => None,
        };
        dec.check_deadline()?;
        if found.is_some() {
            return Ok(found);
        }
    }
    Ok(None)
}
