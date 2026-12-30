//! Bounds of trimmed faces, and whether a blend stays off them.
//!
//! A face's surface runs on past its edges, so meeting the surface is no
//! proof that a blend meets the face. OpenCASCADE's BRepBndLib and SMLib's
//! SmFace bound the trimmed face in the same way.

use catallax_measure::Accuracy;
use catallax_numbers::{Decider, Real, Refusal, Sign};
use catallax_shapes::{Circle, Curve, Point3, Surface, SweptRegion};
use catallax_topology::{FaceId, Loop, Model, Sense};

use crate::{fillet::turned_points, profile::sign};

/// Whether the trimmed `face` is proved to share no point with `region`.
pub(crate) fn clear_of_face(
    model: &Model,
    face: FaceId,
    region: &SweptRegion,
    dec: &mut Decider,
) -> Result<bool, Refusal> {
    if let Surface::Plane(plane) = model.geom().surface(model.face(face).surface)
        && region.clear_of_plane(plane, dec)?
    {
        return Ok(true);
    }
    match face_region(model, face, dec)? {
        Some(bound) => region.apart(&bound, dec),
        None => Ok(false),
    }
}

/// The corners of a plane face bounded only by straight edges, whose convex
/// hull therefore holds the whole face. Corners may repeat.
pub(crate) fn polygon(model: &Model, face: FaceId) -> Option<Vec<Point3>> {
    if !matches!(
        model.geom().surface(model.face(face).surface),
        Surface::Plane(_)
    ) {
        return None;
    }
    let mut corners = Vec::new();
    for lp in &model.face(face).loops {
        let Loop::Coedges(coedges) = model.loop_(*lp) else {
            return None;
        };
        for coedge in coedges {
            let edge = model.edge(model.coedge(*coedge).edge);
            if !matches!(model.geom().curve(edge.curve), Curve::Line(_)) {
                return None;
            }
            // Coedge senses vary, so take both ends: every corner then appears.
            for end in [edge.start?, edge.end?] {
                corners.push(model.geom().position(model.vertex(end).point));
            }
        }
    }
    Some(corners)
}

/// A bound of one trimmed face: the corners of a plane face between straight
/// edges, the rims of a cylinder or cone between circles about its axis, and
/// the face's box otherwise.
fn face_region(
    model: &Model,
    face: FaceId,
    dec: &mut Decider,
) -> Result<Option<SweptRegion>, Refusal> {
    if let Some(corners) = polygon(model, face) {
        return Ok(Some(SweptRegion::hull(corners)));
    }
    if let Some(region) = turned_face(model, face, dec)? {
        return Ok(Some(region));
    }
    let bounds = match catallax_measure::face_bounding_box(model, face, &Accuracy::default(), dec) {
        Ok(answer) => answer.value,
        Err(refusal) if refusal.code.starts_with("measure.") => return Ok(None),
        Err(refusal) => return Err(refusal),
    };
    Ok(Some(SweptRegion::hull(
        (0..8_usize)
            .map(|corner| {
                let [x, y, z] = std::array::from_fn(|axis| {
                    let end = if corner & (1 << axis) == 0 {
                        &bounds.min
                    } else {
                        &bounds.max
                    };
                    Real::from(end[axis].clone())
                });
                Point3::new(x, y, z)
            })
            .collect(),
    )))
}

/// A cylinder or cone face whose edges are circles about its axis, or arcs of
/// them, and straight lines between them. Its rulings end on those circles, so
/// arcs hold it in their hull, and whole circles in theirs.
fn turned_face(
    model: &Model,
    face: FaceId,
    dec: &mut Decider,
) -> Result<Option<SweptRegion>, Refusal> {
    let axis = match model.geom().surface(model.face(face).surface) {
        Surface::Cylinder(cylinder) => &cylinder.axis,
        Surface::Cone(cone) => &cone.axis,
        _ => return Ok(None),
    };
    let mut circles: Vec<&Circle> = Vec::new();
    let mut arcs = Some(Vec::new());
    for lp in &model.face(face).loops {
        let Loop::Coedges(coedges) = model.loop_(*lp) else {
            return Ok(None);
        };
        for coedge in coedges {
            let edge = model.edge(model.coedge(*coedge).edge);
            let circle = match model.geom().curve(edge.curve) {
                Curve::Line(_) => continue,
                Curve::Circle(circle)
                    if sign(&circle.normal.cross(axis).norm_squared(), dec)? == Sign::Zero =>
                {
                    circle
                }
                _ => return Ok(None),
            };
            circles.push(circle);
            let part = match (edge.start, edge.end) {
                (Some(start), Some(end)) if start != end => {
                    let [start, end] =
                        [start, end].map(|v| model.geom().position(model.vertex(v).point));
                    let ends = if edge.sense == Sense::Same {
                        [&start, &end]
                    } else {
                        [&end, &start]
                    };
                    turned_points(circle, &[circle], ends, dec)?
                }
                _ => None,
            };
            arcs = arcs.zip(part).map(|(mut points, part)| {
                points.extend(part);
                points
            });
        }
    }
    if circles.is_empty() {
        return Ok(None);
    }
    if let Some(points) = arcs {
        return SweptRegion::arc(points, &circles, dec).map(Some);
    }
    let rims = circles
        .iter()
        .map(|circle| (circle.center.clone(), circle.radius_sq.clone()));
    SweptRegion::ring(axis.clone(), rims.collect(), dec).map(Some)
}
