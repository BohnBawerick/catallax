//! Locate a point on a trimmed cylinder by walking its generator to infinity.
//! A bounded face starts outside there. Each transverse trim crossing switches
//! sides. Leave vertex hits and tangencies to the general winding query.

use catallax_intersect::{Contact, CurveSurface, intersect_curve_surface_with_line_parameter};
use catallax_numbers::{Decider, Refusal};
use catallax_shapes::{Curve, Line, Point3, PointDef, PointId, Surface};
use catallax_topology::{EdgeId, FaceId, Loop, Model};

use crate::queries::sign;
use crate::views::{on_edge_span, same_point};

#[derive(Clone, Copy, PartialEq)]
pub(super) enum Location {
    Inside,
    Outside,
    Boundary,
}

fn vertex(model: &Model, edge: EdgeId, point: PointId, dec: &mut Decider) -> Result<bool, Refusal> {
    let edge = model.edge(edge);
    for v in [edge.start, edge.end].into_iter().flatten() {
        if same_point(model, model.vertex(v).point, point, dec)? {
            return Ok(true);
        }
    }
    Ok(false)
}

/// The caller has proved that `p` lies on the carrier.
pub(super) fn locate(
    model: &mut Model,
    face: FaceId,
    p: &Point3,
    dec: &mut Decider,
) -> Result<Option<Location>, Refusal> {
    let f = model.face(face);
    let Surface::Cylinder(cylinder) = model.geom().surface(f.surface) else {
        return Ok(None);
    };
    // Complete circular bands already have a cheap classifier.
    let mut curved_trim = false;
    for &lp in &f.loops {
        let Loop::Coedges(uses) = model.loop_(lp) else {
            return Ok(None);
        };
        for &id in uses {
            let edge = model.edge(model.coedge(id).edge);
            match model.geom().curve(edge.curve) {
                Curve::Circle(_) => {}
                Curve::Ellipse(_) => curved_trim = true,
                Curve::Intersection(branch) if branch.surfaces.contains(&f.surface) => {
                    curved_trim = true;
                }
                _ => return Ok(None),
            }
        }
    }
    if !curved_trim {
        return Ok(None);
    }
    let surface = f.surface;
    let axis = cylinder.axis.clone();
    let mut generator = None;
    let mut inside = false;
    for lp in model.face(face).loops.clone() {
        let Loop::Coedges(uses) = model.loop_(lp).clone() else {
            unreachable!();
        };
        for id in uses {
            dec.check_deadline()?;
            let edge = model.coedge(id).edge;
            let curve = model.geom().curve(model.edge(edge).curve);
            let (centre, normal) = match curve {
                Curve::Circle(c) => (&c.center, &c.normal),
                Curve::Ellipse(c) => (&c.center, &c.normal),
                Curve::Intersection(branch) => {
                    let [a, b] = branch.surfaces;
                    let other = if a == surface { b } else { a };
                    if !matches!(model.geom().surface(other), Surface::Cylinder(_)) {
                        return Ok(None);
                    }
                    let line = *generator.get_or_insert_with(|| {
                        model.geom_mut().add_curve(Curve::Line(Line {
                            origin: p.clone(),
                            dir: axis.clone(),
                        }))
                    });
                    let hits = intersect_curve_surface_with_line_parameter(
                        model.geom_mut(),
                        line,
                        other,
                        dec,
                    )?;
                    if !hits.marks.is_empty() {
                        return Ok(None);
                    }
                    let hits = match hits.value {
                        CurveSurface::Disjoint => continue,
                        CurveSurface::Contained => return Ok(None),
                        CurveSurface::Meets(hits) => hits,
                    };
                    for hit in hits {
                        let q = hit.point;
                        let height = sign(&model.geom().position(q).minus(p).dot(&axis), dec)?;
                        if height < 0 {
                            continue;
                        }
                        if hit.contact != Contact::Crossing || vertex(model, edge, q, dec)? {
                            return Ok(None);
                        }
                        if on_edge_span(model, edge, q, dec)? {
                            if height == 0 {
                                return Ok(Some(Location::Boundary));
                            }
                            inside = !inside;
                        }
                    }
                    continue;
                }
                _ => unreachable!(),
            };
            // A conic on the cylinder is the complete section by its plane.
            let slope = normal.dot(&axis);
            if sign(&slope, dec)? == 0 {
                return Ok(None);
            }
            let t = &normal.dot(&centre.minus(p)) / &slope;
            let height = sign(&t, dec)?;
            if height < 0 {
                continue;
            }
            if model.edge(edge).start.is_some() {
                let q = model
                    .geom_mut()
                    .add_point(PointDef::Explicit(p.plus(&axis.scaled(&t))));
                if vertex(model, edge, q, dec)? {
                    return Ok(None);
                }
                if !on_edge_span(model, edge, q, dec)? {
                    continue;
                }
            }
            if height == 0 {
                return Ok(Some(Location::Boundary));
            }
            inside = !inside;
        }
    }
    Ok(Some(if inside {
        Location::Inside
    } else {
        Location::Outside
    }))
}
