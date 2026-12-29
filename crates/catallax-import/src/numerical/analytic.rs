//! Retained analytic source geometry with rebuilt, checked finite parameters.

use super::*;
use catallax_numbers::Ball;
use catallax_shapes::{Circle, Cylinder};
mod arcs;
pub(super) mod constructed;
mod ellipses;
mod toroids;

const BITS: u32 = 128;
const OPTIONAL_EXACT_WORK: u64 = 1_000_000;

#[cfg(test)]
use crate::fixtures;

pub(super) fn coordinates(
    p: &Vec3,
    frame: &crate::Placement,
    dec: &mut Decider,
) -> Result<[Ball; 3], ImportError> {
    use crate::planar_arithmetic as a;
    let delta = a::sub(p, &frame.origin, dec)?;
    let y = a::cross(&frame.axis, &frame.ref_dir, dec)?;
    let mut result = Vec::new();
    for axis in [&frame.ref_dir, &y, &frame.axis] {
        let norm = Ball::from_rational(&a::dot(axis, axis, dec)?, BITS)
            .sqrt()
            .ok_or_else(|| unsupported("analytic source frame has no positive norm"))?;
        let value = Ball::from_rational(&a::dot(&delta, axis, dec)?, BITS);
        result.push(
            value
                .checked_div(&norm)
                .ok_or_else(|| unsupported("analytic source frame is degenerate"))?,
        );
    }
    Ok(result.try_into().unwrap())
}

pub(super) fn angle(x: &Ball, y: &Ball) -> Result<Rational, ImportError> {
    if y.lo().is_zero() && y.hi().is_zero() {
        if x.lo().sign() == Sign::Positive {
            return Ok(Rational::zero());
        }
        if x.hi().sign() == Sign::Negative {
            return Ok(Ball::pi(BITS).mid());
        }
    }
    let value =
        Ball::atan2(y, x).ok_or_else(|| unsupported("analytic parameter reaches its axis"))?;
    if value.hi() - value.lo() > Rational::from_ratio(1, 1 << 30).unwrap() {
        return Err(unsupported(
            "analytic angle crosses an unresolved inverse-chart seam",
        ));
    }
    Ok(value.mid())
}

pub(super) fn turn() -> Rational {
    Ball::pi(BITS).mid() * Rational::from_i64(2)
}

fn near(
    mut value: Rational,
    previous: &Rational,
    dec: &mut Decider,
) -> Result<Rational, ImportError> {
    let period = turn();
    let half = Ball::pi(BITS).mid();
    for _ in 0..4 {
        let delta = crate::planar_arithmetic::arithmetic(&value, previous, '-', dec)?;
        if delta > half {
            value = crate::planar_arithmetic::arithmetic(&value, &period, '-', dec)?;
        } else if delta < -&half {
            value = crate::planar_arithmetic::arithmetic(&value, &period, '+', dec)?;
        } else {
            return Ok(value);
        }
    }
    Err(unsupported(
        "analytic boundary requires a distant periodic chart",
    ))
}

fn surface(face: &crate::Face) -> Result<(Surface, &crate::Placement), ImportError> {
    Ok(match &face.surface {
        crate::Surface::Plane(frame) => (
            Surface::Plane(Plane {
                origin: point(&frame.origin),
                normal: vector(&frame.axis),
                ref_dir: vector(&frame.ref_dir),
            }),
            frame,
        ),
        crate::Surface::Cylinder(frame, radius) => (
            Surface::Cylinder(Cylinder {
                origin: point(&frame.origin),
                axis: vector(&frame.axis),
                radius_sq: Real::from(radius * radius),
                ref_dir: vector(&frame.ref_dir),
            }),
            frame,
        ),
        crate::Surface::Cone(frame, ..) => (cones::surface(face)?, frame),
        crate::Surface::Torus(frame, major, minor) => (
            Surface::Torus(catallax_shapes::Torus {
                center: point(&frame.origin),
                axis: vector(&frame.axis),
                major: major.clone().into(),
                minor: minor.clone().into(),
                ref_dir: vector(&frame.ref_dir),
            }),
            frame,
        ),
        _ => {
            return Err(unsupported(
                "the retained analytic source family requires planes, cylinders, fitted cones or ring tori",
            ));
        }
    })
}

fn parameters(
    p: &Vec3,
    face: &crate::Face,
    dec: &mut Decider,
) -> Result<[Rational; 2], ImportError> {
    if let crate::Surface::Torus(frame, major, _) = &face.surface {
        return toroids::parameters(p, frame, major, dec);
    }
    if matches!(face.surface, crate::Surface::Cone(..)) {
        return cones::parameters(p, face, dec);
    }
    let (_, frame) = surface(face)?;
    let [x, y, z] = coordinates(p, frame, dec)?;
    Ok(if matches!(face.surface, crate::Surface::Plane(_)) {
        [x.mid(), y.mid()]
    } else {
        [angle(&x, &y)?, z.mid()]
    })
}

fn add_vertex(
    definition: &mut n::NumericalDefinition,
    indices: &mut BTreeMap<String, usize>,
    source: &crate::Vertex,
    dec: &mut Decider,
) -> Result<usize, ImportError> {
    dec.charge_work(1)?;
    if let Some(index) = indices.get(&source.name) {
        if definition.vertices[*index].position != source.point {
            return Err(unsupported(
                "one source vertex has inconsistent definitions",
            ));
        }
        return Ok(*index);
    }
    let index = definition.vertices.len();
    indices.insert(source.name.clone(), index);
    definition.vertices.push(n::NumericalVertex {
        key: source.name.clone(),
        position: source.point.clone(),
    });
    Ok(index)
}

fn curve(
    edge: &crate::OrientedEdge,
    dec: &mut Decider,
) -> Result<(Curve, [Rational; 2]), ImportError> {
    use crate::planar_arithmetic as a;
    match &edge.curve {
        crate::Curve::Line(origin, dir) => {
            let norm = a::dot(dir, dir, dec)?;
            if norm.sign() != Sign::Positive {
                return Err(unsupported("source line has a zero direction"));
            }
            let mut ts = Vec::new();
            for p in [&edge.start.point, &edge.end.point] {
                let delta = a::sub(p, origin, dec)?;
                ts.push(a::arithmetic(&a::dot(&delta, dir, dec)?, &norm, '/', dec)?);
            }
            Ok((
                Curve::Line(Line {
                    origin: point(origin),
                    dir: vector(dir),
                }),
                ts.try_into().unwrap(),
            ))
        }
        crate::Curve::Circle(frame, radius) => {
            if edge.start.point == edge.end.point && edge.start.name != edge.end.name {
                return Err(unsupported(
                    "coincident circle endpoints need the same explicit source vertex",
                ));
            }
            let mut ts = Vec::new();
            for p in [&edge.start.point, &edge.end.point] {
                let [x, y, _] = coordinates(p, frame, dec)?;
                ts.push(angle(&x, &y)?);
            }
            if edge.curve_same_sense {
                if ts[1] <= ts[0] {
                    ts[1] = &ts[1] + &turn();
                }
            } else if ts[1] >= ts[0] {
                ts[1] = &ts[1] - &turn();
            }
            Ok((
                Curve::Circle(Circle {
                    center: point(&frame.origin),
                    normal: vector(&frame.axis),
                    radius_sq: Real::from(radius * radius),
                    ref_dir: vector(&frame.ref_dir),
                }),
                ts.try_into().unwrap(),
            ))
        }
        crate::Curve::Ellipse(..) if edge.start.point != edge.end.point => ellipses::arc(edge, dec),
        _ => Err(unsupported(
            "the retained analytic source family requires finite lines and circular arcs",
        )),
    }
}

fn definition(
    solid: &Solid,
    repairs: &mut Vec<NumericalTopologyRepair>,
    fitted: &mut Vec<n::NumericalNativeTrim>,
    options: &n::NumericalOptions,
    dec: &mut Decider,
) -> Result<n::NumericalDefinition, ImportError> {
    let mut result = n::NumericalDefinition {
        name: solid.name.clone(),
        vertices: Vec::new(),
        edges: Vec::new(),
        faces: Vec::new(),
    };
    let mut vertices = BTreeMap::new();
    let mut edges = BTreeMap::<String, usize>::new();
    let mut source_curves = BTreeMap::new();
    let mut built = Vec::with_capacity(solid.faces.len());
    let mut fits_an_arc = false;
    for face in &solid.faces {
        dec.charge_work(1)?;
        if let crate::Surface::Retained(source) = &face.surface {
            toroids::retained_refusal(source, dec)?;
        }
        let carrier = surface(face)?.0;
        let fitted_cylinder = matches!(face.surface, crate::Surface::Cylinder(..))
            && face
                .loops
                .iter()
                .flat_map(|bound| &bound.edges)
                .any(elliptic_arc);
        // STEP's elementary cylinder pcurves are recovered on [0, 2π).
        // Start the fitted curves on that same sheet. Following uses
        // stay next to their predecessor, including when a loop crosses 0.
        // A loop that starts on the seam and runs backwards would lie wholly
        // below u = 0, outside the chart's natural turn [0, 2π), where
        // OpenCASCADE's face check rejects the face. Such a face is built
        // again with each loop starting one turn up.
        let lifted = std::cell::Cell::new(false);
        let start_u = |uv: &mut [Rational; 2],
                       previous: Option<&n::NumericalTrim>,
                       dec: &mut Decider|
         -> Result<(), ImportError> {
            if let Some(previous) = previous {
                uv[0] = near(uv[0].clone(), &previous.uv[1][0], dec)?;
            } else {
                if fitted_cylinder && uv[0].sign() == Sign::Negative {
                    uv[0] = crate::planar_arithmetic::arithmetic(&uv[0], &turn(), '+', dec)?;
                }
                if lifted.get() {
                    uv[0] = crate::planar_arithmetic::arithmetic(&uv[0], &turn(), '+', dec)?;
                }
            }
            Ok(())
        };
        let natives = fitted.len();
        let mut loops;
        loop {
            loops = Vec::new();
            for bound in face.outer_first() {
                if bound.vertex.is_some() {
                    return Err(unsupported(
                        "analytic vertex-loop faces need separate singular admission",
                    ));
                }
                for chain in crate::build::chains(&face.name, bound.orientation, &bound.edges)? {
                    let mut trims = Vec::<n::NumericalTrim>::new();
                    for (source, forward) in chain {
                        let ends = [
                            add_vertex(&mut result, &mut vertices, &source.start, dec)?,
                            add_vertex(&mut result, &mut vertices, &source.end, dec)?,
                        ];
                        let (curve, ts) = curve(source, dec)?;
                        let index = if let Some(index) = edges.get(&source.edge) {
                            let prior = &result.edges[*index];
                            if prior.vertices != ends
                                || prior.parameters != ts
                                || source_curves.get(&source.edge) != Some(&source.curve)
                            {
                                return Err(unsupported(
                                    "one shared source edge has inconsistent geometry",
                                ));
                            }
                            *index
                        } else {
                            let index = result.edges.len();
                            result.edges.push(n::NumericalEdge {
                                key: source.edge.clone(),
                                curve,
                                vertices: ends,
                                parameters: ts,
                            });
                            edges.insert(source.edge.clone(), index);
                            source_curves.insert(source.edge.clone(), source.curve.clone());
                            index
                        };
                        let (a, b) = if forward {
                            (&source.start.point, &source.end.point)
                        } else {
                            (&source.end.point, &source.start.point)
                        };
                        let sense = if forward {
                            Sense::Same
                        } else {
                            Sense::Reversed
                        };
                        // An elliptic arc on a cylinder, such as the mitre where
                        // two rounds meet, gets a fitted u/v curve: its copy in
                        // the cylinder's chart is not straight. A plane takes
                        // its straight ends, as it does a circle's.
                        if elliptic_arc(source) {
                            match &face.surface {
                                crate::Surface::Cylinder(frame, radius) => {
                                    let mut start = parameters(a, face, dec)?;
                                    start_u(&mut start, trims.last(), dec)?;
                                    let end = parameters(b, face, dec)?;
                                    fits_an_arc = true;
                                    let uv = arcs::CylinderChart::new(frame, radius)?.trim(
                                        face,
                                        loops.len(),
                                        trims.len(),
                                        &result.edges[index],
                                        [start, end],
                                        sense,
                                        options,
                                        fitted,
                                        dec,
                                    )?;
                                    trims.push(n::NumericalTrim {
                                        tag: catallax_topology::numerical::CopyTag::Independent,
                                        edge: index,
                                        sense,
                                        uv,
                                    });
                                    continue;
                                }
                                crate::Surface::Plane(_) => {}
                                _ => {
                                    return Err(unsupported(
                                        "an elliptic arc needs a plane or a circular cylinder",
                                    ));
                                }
                            }
                        }
                        let mut start = parameters(a, face, dec)?;
                        let mut end = parameters(b, face, dec)?;
                        if matches!(face.surface, crate::Surface::Torus(..)) {
                            if let Some(previous) = trims.last() {
                                for axis in 0..2 {
                                    start[axis] =
                                        near(start[axis].clone(), &previous.uv[1][axis], dec)?;
                                }
                            }
                            end = toroids::unwrap_end(
                                &result.edges[index],
                                face,
                                forward,
                                &start,
                                end,
                                dec,
                            )?;
                        } else if matches!(
                            face.surface,
                            crate::Surface::Cylinder(..) | crate::Surface::Cone(..)
                        ) {
                            start_u(&mut start, trims.last(), dec)?;
                            let edge = &result.edges[index];
                            if edge.vertices[0] == edge.vertices[1] {
                                let delta =
                                    rim_delta(source, face, forward, &options.tolerance_mm, dec)?;
                                end[0] = &start[0] + &delta;
                            } else {
                                let t = (&edge.parameters[0] + &edge.parameters[1])
                                    / Rational::from_i64(2);
                                let p = edge
                                    .curve
                                    .evaluate(&Ball::from_rational(&t, BITS), dec)?
                                    .ok_or_else(|| {
                                    unsupported("analytic edge has no evaluator")
                                })?;
                                let p = p.each_ref().map(Ball::mid);
                                let middle =
                                    near(parameters(&p, face, dec)?[0].clone(), &start[0], dec)?;
                                end[0] = near(end[0].clone(), &middle, dec)?;
                            }
                        }
                        trims.push(n::NumericalTrim {
                            tag: catallax_topology::numerical::CopyTag::Independent,
                            edge: index,
                            sense: if forward {
                                Sense::Same
                            } else {
                                Sense::Reversed
                            },
                            uv: [start, end],
                        });
                    }
                    loops.push(trims);
                }
            }
            if !lifted.get()
                && matches!(
                    face.surface,
                    crate::Surface::Cylinder(..) | crate::Surface::Cone(..)
                )
                && !loops
                    .iter()
                    .flatten()
                    .flat_map(|trim: &n::NumericalTrim| &trim.uv)
                    .any(|point| point[0].sign() == Sign::Positive)
            {
                lifted.set(true);
                fitted.truncate(natives);
                continue;
            }
            break;
        }
        if matches!(
            face.surface,
            crate::Surface::Cylinder(..) | crate::Surface::Cone(..)
        ) {
            join_rims(
                &mut result,
                &mut loops,
                solid,
                face,
                &options.tolerance_mm,
                repairs,
                dec,
            )?;
        }
        if matches!(face.surface, crate::Surface::Torus(..)) {
            toroids::join_rims(&mut result, &mut loops, solid, face, repairs, dec)?;
        }
        built.push((face, carrier, loops));
    }
    if fits_an_arc
        && solid.faces.iter().any(|face| {
            matches!(
                face.surface,
                crate::Surface::Cone(..) | crate::Surface::Cone45(..)
            )
        })
    {
        return Err(unsupported(
            "cannot export an extended curved face beside a cone",
        ));
    }
    for (face, surface, loops) in built {
        result.faces.push(n::NumericalFace {
            key: face.name.clone(),
            surface,
            sense: if face.same_sense {
                Sense::Same
            } else {
                Sense::Reversed
            },
            loops,
        });
    }
    Ok(result)
}

// This first periodic family has coaxial complete circles and existing anchors
// on one cylinder generatrix. It needs neither projection nor vertex splitting.
// Rounded decimals leave a rim coaxial and of equal radius only within a
// small distance. A rim is taken where its radius, its centre and its tilt
// each move it by at most `tolerance` from the wall; numerical admission
// then measures the actual gaps.
fn rim_delta(
    edge: &crate::OrientedEdge,
    face: &crate::Face,
    forward: bool,
    tolerance: &Rational,
    dec: &mut Decider,
) -> Result<Rational, ImportError> {
    use crate::planar_arithmetic as a;
    if matches!(face.surface, crate::Surface::Cone(..)) {
        return cones::rim_delta(edge, face, forward, dec);
    }
    let (crate::Curve::Circle(circle, r), crate::Surface::Cylinder(cylinder, radius)) =
        (&edge.curve, &face.surface)
    else {
        return Err(unsupported(
            "a periodic cylindrical rim must be a complete circle",
        ));
    };
    let offset = a::sub(&circle.origin, &cylinder.origin, dec)?;
    let parallel = a::cross(&circle.axis, &cylinder.axis, dec)?;
    let centered = a::cross(&offset, &cylinder.axis, dec)?;
    let square = |q: &Rational, dec: &mut Decider| a::arithmetic(q, q, '*', dec);
    let allowed = square(tolerance, dec)?;
    let axis = a::dot(&cylinder.axis, &cylinder.axis, dec)?;
    let circle_axis = a::dot(&circle.axis, &circle.axis, dec)?;
    // |r - R|, the centre's distance from the axis, and the rim's tilt
    // times its radius, each squared against the squared tolerance.
    let radial = square(&a::arithmetic(r, radius, '-', dec)?, dec)?;
    let centre = a::arithmetic(&a::dot(&centered, &centered, dec)?, &axis, '/', dec)?;
    let tilt = a::arithmetic(
        &a::arithmetic(
            &a::dot(&parallel, &parallel, dec)?,
            &square(r, dec)?,
            '*',
            dec,
        )?,
        &a::arithmetic(&axis, &circle_axis, '*', dec)?,
        '/',
        dec,
    )?;
    if radial > allowed || centre > allowed || tilt > allowed {
        return Err(unsupported(
            "periodic rims require circles coaxial with their wall and of its radius, within the tolerance",
        ));
    }
    let aligned = a::dot(&circle.axis, &cylinder.axis, dec)?.sign() == Sign::Positive;
    Ok(if (edge.curve_same_sense == forward) == aligned {
        turn()
    } else {
        -turn()
    })
}

/// Joins a face's two complete rims by a derived seam between their
/// anchors. On a cylinder the anchors must lie on one generatrix: the part of
/// the seam across the axis may be at most `tolerance`, which rounded
/// decimals leave. Numerical admission measures the seam's actual gap.
#[allow(clippy::too_many_arguments)]
fn join_rims(
    definition: &mut n::NumericalDefinition,
    loops: &mut Vec<Vec<n::NumericalTrim>>,
    solid: &Solid,
    face: &crate::Face,
    tolerance: &Rational,
    repairs: &mut Vec<NumericalTopologyRepair>,
    dec: &mut Decider,
) -> Result<(), ImportError> {
    use crate::planar_arithmetic as a;
    // A band's two complete rims, each a whole bound of one closed conic. Any
    // other bound is a hole in the band, such as a recess cut into a bar.
    let rim = |boundary: &Vec<n::NumericalTrim>| {
        let [trim] = boundary.as_slice() else {
            return false;
        };
        let e = &definition.edges[trim.edge];
        e.vertices[0] == e.vertices[1] && matches!(e.curve, Curve::Circle(_))
    };
    let found: Vec<usize> = (0..loops.len()).filter(|&i| rim(&loops[i])).collect();
    let [lower, upper] = found[..] else {
        return Ok(());
    };
    if loops.len() == 2 && loops.iter().any(|boundary| boundary.len() != 1) {
        return Ok(());
    }
    dec.charge_work(1)?;
    let first = loops[lower][0].clone();
    let mut second = loops[upper][0].clone();
    let rims = [
        &definition.edges[first.edge],
        &definition.edges[second.edge],
    ];
    let vertices = [rims[0].vertices[0], rims[1].vertices[0]];
    let start = &definition.vertices[vertices[0]].position;
    let end = &definition.vertices[vertices[1]].position;
    let delta = a::sub(end, start, dec)?;
    let same_generator = match &face.surface {
        crate::Surface::Cylinder(frame, _) => {
            let across = a::cross(&delta, &frame.axis, dec)?;
            let across = a::arithmetic(
                &a::dot(&across, &across, dec)?,
                &a::dot(&frame.axis, &frame.axis, dec)?,
                '/',
                dec,
            )?;
            across <= a::arithmetic(tolerance, tolerance, '*', dec)?
        }
        crate::Surface::Cone(..) => cones::same_generator(face, start, end)?,
        _ => unreachable!(),
    };
    if delta.iter().all(Rational::is_zero)
        || !same_generator
        || &first.uv[1][0] - &first.uv[0][0] != &second.uv[0][0] - &second.uv[1][0]
    {
        return Err(unsupported(
            "periodic rim anchors must share one generatrix with opposite winding",
        ));
    }
    let shift = &first.uv[1][0] - &second.uv[0][0];
    for uv in &mut second.uv {
        uv[0] = &uv[0] + &shift;
    }
    let seam = definition.edges.len();
    let key = format!("derived:{}:periodic-seam", face.name);
    repairs.push(NumericalTopologyRepair {
        solid: solid.name.clone(),
        face: face.name.clone(),
        source_rim_edges: rims.map(|edge| edge.key.clone()),
        source_vertices: vertices.map(|v| definition.vertices[v].key.clone()),
        derived_seam_edge: key.clone(),
        method: if matches!(face.surface, crate::Surface::Cone(..)) {
            "paired_cone_generatrix/1"
        } else {
            "paired_cylinder_generatrix/1"
        }
        .into(),
    });
    definition.edges.push(n::NumericalEdge {
        key,
        curve: Curve::Line(Line {
            origin: point(start),
            dir: vector(&delta),
        }),
        parameters: [Rational::zero(), Rational::one()],
        vertices,
    });
    // Each hole moves by whole turns to lie strictly inside the cell between
    // the seam's two uses. A hole the seam crosses stays where it is, and the
    // admitted cell refuses it.
    let ends = [&first.uv[0][0], &first.uv[1][0]];
    let (low, high) = if ends[0] < ends[1] {
        (ends[0].clone(), ends[1].clone())
    } else {
        (ends[1].clone(), ends[0].clone())
    };
    let mut holes = Vec::new();
    for (index, mut boundary) in loops.drain(..).enumerate() {
        if index == lower || index == upper {
            continue;
        }
        let mut span: Option<(Rational, Rational)> = None;
        for uv in boundary.iter().flat_map(|trim| &trim.uv) {
            dec.charge_work(1)?;
            span = Some(match span {
                None => (uv[0].clone(), uv[0].clone()),
                Some((lo, hi)) => (lo.min(uv[0].clone()), hi.max(uv[0].clone())),
            });
        }
        if let Some((lo, hi)) = span
            && let Some(shift) = (-2..=2)
                .map(|turns| turn() * Rational::from_i64(turns))
                .find(|shift| &lo + shift > low && &hi + shift < high)
        {
            for uv in boundary.iter_mut().flat_map(|trim| &mut trim.uv) {
                uv[0] = &uv[0] + &shift;
            }
        }
        holes.push(boundary);
    }
    *loops = vec![vec![
        first.clone(),
        n::NumericalTrim {
            tag: catallax_topology::numerical::CopyTag::Independent,
            edge: seam,
            sense: Sense::Same,
            uv: [first.uv[1].clone(), second.uv[0].clone()],
        },
        second.clone(),
        n::NumericalTrim {
            tag: catallax_topology::numerical::CopyTag::Independent,
            edge: seam,
            sense: Sense::Reversed,
            uv: [second.uv[1].clone(), first.uv[0].clone()],
        },
    ]];
    loops.extend(holes);
    Ok(())
}

fn charge_face(face: &crate::Face, dec: &mut Decider) -> Result<(), ImportError> {
    dec.charge_work(1)?;
    for boundary in &face.loops {
        dec.charge_work(1 + boundary.edges.len() as u64)?;
    }
    Ok(())
}

#[derive(Debug)]
struct SourceChecks {
    pairs: Vec<NumericalSourcePairCheck>,
    summary: Vec<NumericalSourcePairSummary>,
    #[cfg(test)]
    optional_work_reserved: u64,
}

fn polygonal(face: &crate::Face) -> bool {
    matches!(face.surface, crate::Surface::Plane(_))
        && !face.loops.is_empty()
        && face
            .loops
            .iter()
            .flat_map(|boundary| &boundary.edges)
            .all(|edge| matches!(edge.curve, crate::Curve::Line(..)))
}

fn unresolved_pair(
    solid: &str,
    faces: [String; 2],
    refusal: ImportRefusal,
    work: u64,
) -> NumericalSourcePairCheck {
    NumericalSourcePairCheck::Unresolved {
        solid: solid.to_owned(),
        faces,
        refusal: Box::new(refusal),
        exact_attempt_work_used: work,
    }
}

fn optional_unresolved(
    solid: &str,
    faces: [String; 2],
    allowance: u64,
    work: u64,
) -> NumericalSourcePairCheck {
    let refusal = Refusal::new(
        "import.source-proof-work-limit",
        format!(
            "optional curved-pair proof was not completed within the collective {allowance}-work allowance"
        ),
    );
    unresolved_pair(
        solid,
        faces.clone(),
        ImportRefusal::SelfIntersectionNotVerified {
            solid: solid.to_owned(),
            faces,
            reason: refusal.to_string(),
            refusal: Some(Box::new(refusal)),
        },
        work,
    )
}

fn source_pair(
    solid: &str,
    a: &crate::Face,
    b: &crate::Face,
    built: Option<(&mut crate::curved::Scratch, [usize; 2])>,
    dec: &mut Decider,
) -> Result<(), ImportError> {
    // Charge retained tables before scratch setup. Existing exact arithmetic
    // remains on the active caller/optional-proof counter.
    charge_face(a, dec)?;
    charge_face(b, dec)?;
    crate::intersect::check_pair_by_surfaces(solid, &[a.clone(), b.clone()], built)
        .map_err(Into::into)
}

/// How the pair loop settles one within-solid face pair.
#[derive(Clone, Copy, PartialEq, Eq)]
enum PairKind {
    /// The face at this index has an incidence refusal.
    Refused(usize),
    /// Sound face boxes are strictly apart.
    Apart,
    /// Two polygons, checked exactly at once.
    Polygonal,
    /// A curved pair, left to the collective optional proof allowance.
    Curved,
}

fn pair_kind<B>(
    refused: &[bool],
    bounds: &[Option<B>],
    polygons: &[bool],
    apart: impl Fn(&B, &B) -> bool,
    i: usize,
    j: usize,
) -> PairKind {
    if let Some(face) = [i, j].into_iter().find(|&k| refused[k]) {
        PairKind::Refused(face)
    } else if let (Some(a), Some(b)) = (&bounds[i], &bounds[j])
        && apart(a, b)
    {
        PairKind::Apart
    } else if polygons[i] && polygons[j] {
        PairKind::Polygonal
    } else {
        PairKind::Curved
    }
}

/// All cheap checks run on the shared request before optional proofs. One gap
/// or expensive proof therefore cannot suppress decidable pairs in later solids.
///
/// Only pairs a check or a proof ran on are listed, in source order. The pair
/// loop counts the rest per solid, and the proof pass walks the pairs again
/// rather than keep the curved ones: both grew with the square of the face
/// count. Each pair still charges its one unit in the first walk.
fn intersection_checks(
    file: &crate::StepFile,
    optional_allowance: u64,
    dec: &mut Decider,
) -> Result<SourceChecks, ImportError> {
    // Each listed check with its place: solid, then pair.
    let mut checks: Vec<((usize, usize, usize), NumericalSourcePairCheck)> = Vec::new();
    let mut summary = Vec::new();
    let mut prepared = Vec::with_capacity(file.solids.len());
    let mut curved = 0u64;
    for (s, solid) in file.solids.iter().enumerate() {
        let mut incidence = Vec::new();
        let mut bounds = Vec::new();
        for face in &solid.faces {
            charge_face(face, dec)?;
            incidence.push(crate::intersect::planar_incidence_error(face));
            bounds.push(crate::curved::face_bounds(face));
            dec.check_deadline()?;
        }
        let refused: Vec<bool> = incidence.iter().map(Option::is_some).collect();
        let polygons: Vec<bool> = solid.faces.iter().map(polygonal).collect();
        let mut apart_pairs = 0;
        let mut unattempted_pairs = 0;
        let mut unresolved_faces: Vec<NumericalUnresolvedFace> = Vec::new();
        let mut unresolved_slot: Vec<Option<usize>> = vec![None; solid.faces.len()];
        for (i, a) in solid.faces.iter().enumerate() {
            for (j, b) in solid.faces.iter().enumerate().skip(i + 1) {
                dec.charge_work(1)?;
                match pair_kind(&refused, &bounds, &polygons, crate::curved::apart, i, j) {
                    PairKind::Refused(face) => {
                        let slot = *unresolved_slot[face].get_or_insert_with(|| {
                            unresolved_faces.push(NumericalUnresolvedFace {
                                face: solid.faces[face].name.clone(),
                                refusal: Box::new(incidence[face].clone().expect("refused face")),
                                pairs: 0,
                            });
                            unresolved_faces.len() - 1
                        });
                        unresolved_faces[slot].pairs += 1;
                    }
                    PairKind::Apart => apart_pairs += 1,
                    PairKind::Polygonal => {
                        let before = catallax_numbers::current_operation_work().used;
                        source_pair(&solid.name, a, b, None, dec)?;
                        dec.check_deadline()?;
                        checks.push((
                            (s, i, j),
                            NumericalSourcePairCheck::CheckedNoCrossing {
                                solid: solid.name.clone(),
                                faces: [a.name.clone(), b.name.clone()],
                                exact_attempt_work_used: catallax_numbers::current_operation_work()
                                    .used
                                    - before,
                            },
                        ));
                    }
                    PairKind::Curved => unattempted_pairs += 1,
                }
            }
        }
        curved += unattempted_pairs;
        summary.push(NumericalSourcePairSummary {
            solid: solid.name.clone(),
            apart_pairs,
            unresolved_faces,
            unattempted_pairs,
        });
        prepared.push((refused, bounds, polygons));
    }
    let listed = |checks: Vec<(_, NumericalSourcePairCheck)>| {
        checks.into_iter().map(|(_, check)| check).collect()
    };
    if curved == 0 || optional_allowance == 0 {
        return Ok(SourceChecks {
            pairs: listed(checks),
            summary,
            #[cfg(test)]
            optional_work_reserved: 0,
        });
    }
    // A single collective prepayment bounds costly curved proofs. Cheap pairs
    // above pay only their actual shared work, regardless of their count.
    let allowance = catallax_numbers::OperationAllowance::reserve(optional_allowance)?;
    let mut proved = Vec::new();
    let (result, _) = allowance.run(|| -> Result<(), ImportError> {
        let mut left = curved;
        'solids: for (s, solid) in file.solids.iter().enumerate() {
            let (refused, bounds, polygons) = &prepared[s];
            // The faces are built once for all the pairs of a solid.
            let mut built = None;
            for (i, a) in solid.faces.iter().enumerate() {
                for (j, b) in solid.faces.iter().enumerate().skip(i + 1) {
                    if left == 0 {
                        break 'solids;
                    }
                    if pair_kind(refused, bounds, polygons, crate::curved::apart, i, j)
                        != PairKind::Curved
                    {
                        continue;
                    }
                    if catallax_numbers::current_operation_work().exhausted {
                        break 'solids;
                    }
                    dec.check_deadline()?;
                    left -= 1;
                    summary[s].unattempted_pairs -= 1;
                    let before = catallax_numbers::current_operation_work().used;
                    let built = built
                        .get_or_insert_with(|| crate::curved::scratch(&solid.faces, None).ok());
                    let built = built.as_mut().map(|built| (built, [i, j]));
                    let result = source_pair(&solid.name, a, b, built, dec);
                    let after = catallax_numbers::current_operation_work();
                    let used = after.used - before;
                    let faces = [a.name.clone(), b.name.clone()];
                    if after.exhausted {
                        proved.push((
                            (s, i, j),
                            optional_unresolved(&solid.name, faces, optional_allowance, used),
                        ));
                        break 'solids;
                    }
                    proved.push((
                        (s, i, j),
                        match result {
                            Ok(()) => NumericalSourcePairCheck::CheckedNoCrossing {
                                solid: solid.name.clone(),
                                faces,
                                exact_attempt_work_used: used,
                            },
                            Err(ImportError::Source(
                                refusal @ ImportRefusal::SelfIntersectionNotVerified { .. },
                            )) => unresolved_pair(&solid.name, faces, refusal, used),
                            Err(error) => return Err(error),
                        },
                    ));
                }
            }
        }
        Ok(())
    });
    dec.check_deadline()?;
    result?;
    checks.extend(proved);
    checks.sort_by_key(|(place, _)| *place);
    Ok(SourceChecks {
        pairs: listed(checks),
        summary,
        #[cfg(test)]
        optional_work_reserved: optional_allowance,
    })
}

#[cfg(test)]
#[test]
fn exhausted_optional_proof_is_unresolved_and_paid_without_exhausting_the_request() {
    use catallax_numbers::{current_operation_work, with_operation_budget};
    let mut source = fixtures::Soup::new();
    source.cylinder(["0", "0", "0"], 2, "2", "1", fixtures::Caps::Both);
    let source = source.finish();
    let file = crate::read_step(source.as_bytes()).unwrap();
    let ((checks, paid), work) = with_operation_budget(100_000, || {
        let checks = intersection_checks(&file, 1, &mut Decider::default()).unwrap();
        (checks, current_operation_work().used)
    });
    assert!(!work.exhausted && paid >= 1 && paid == work.used);
    assert_eq!(checks.optional_work_reserved, 1);
    // The first proof spends the one unit and is listed. The allowance never
    // reaches the later curved pairs; they are counted, not listed.
    let faces = file.solids[0].faces.len() as u64;
    assert!(checks.summary[0].unattempted_pairs >= 1);
    assert_eq!(
        pair_count(&checks.pairs, &checks.summary),
        faces * (faces - 1) / 2
    );
    assert!(
        checks.pairs.iter().any(|check| matches!(check,
        NumericalSourcePairCheck::Unresolved { refusal, .. }
        if matches!(refusal.as_ref(), ImportRefusal::SelfIntersectionNotVerified {
            refusal: Some(reason), ..
        } if reason.code == "import.source-proof-work-limit"))),
        "{checks:?}"
    );
    let (result, work) =
        with_operation_budget(1, || intersection_checks(&file, 1, &mut Decider::default()));
    assert!(result.is_err() && work.exhausted);
}

#[cfg(test)]
#[test]
fn cheap_crossings_are_checked_before_any_optional_proof_allowance() {
    let mut source = fixtures::Soup::new();
    source.cylinder(["10", "10", "10"], 2, "2", "1", fixtures::Caps::Both);
    source.box_(["0", "0", "0"], ["2", "2", "2"]);
    source.box_(["1", "1", "1"], ["3", "3", "3"]);
    let file = crate::read_step(source.finish().as_bytes()).unwrap();
    let (result, work) = catallax_numbers::with_operation_budget(20_000_000, || {
        intersection_checks(&file, 0, &mut Decider::default())
    });
    assert!(!work.exhausted);
    assert!(matches!(
        result,
        Err(ImportError::Source(ImportRefusal::SelfIntersecting { .. }))
    ));
}

#[cfg(test)]
#[test]
fn many_planar_pairs_do_not_prepay_optional_work() {
    let points = [
        ["0", "0", "0"],
        ["1", "1", "0"],
        ["2", "4", "0"],
        ["3", "9", "0"],
        ["4", "16", "0"],
        ["5", "25", "0"],
        ["6", "36", "0"],
        ["7", "49", "0"],
        ["8", "64", "0"],
        ["9", "81", "0"],
        ["10", "100", "0"],
        ["11", "121", "0"],
        ["12", "144", "0"],
        ["13", "169", "0"],
        ["14", "196", "0"],
        ["15", "225", "0"],
        ["16", "256", "0"],
        ["17", "289", "0"],
        ["18", "324", "0"],
        ["19", "361", "0"],
        ["20", "400", "0"],
        ["21", "441", "0"],
        ["22", "484", "0"],
        ["23", "529", "0"],
        ["24", "576", "0"],
        ["25", "625", "0"],
        ["26", "676", "0"],
        ["27", "729", "0"],
    ];
    let mut faces = vec![points.into_iter().rev().collect()];
    for i in 0..points.len() {
        faces.push(vec![
            points[i],
            points[(i + 1) % points.len()],
            ["13", "260", "1"],
        ]);
    }
    let source = fixtures::polyhedra_step(&[faces]);
    let file = crate::read_step(source.as_bytes()).unwrap();
    assert_eq!(file.solids[0].faces.len(), 29);
    let (result, work) = catallax_numbers::with_operation_budget(20_000_000, || {
        intersection_checks(&file, 50_000, &mut Decider::default())
    });
    assert!(result.is_ok() && !work.exhausted, "{result:?}, {work:?}");
    let checks = result.unwrap();
    assert_eq!(pair_count(&checks.pairs, &checks.summary), 406);
    assert_eq!(checks.optional_work_reserved, 0);
}

/// Whether an edge is an arc of an ellipse between two distinct vertices,
/// which the analytic family takes on a plane or a circular cylinder.
fn elliptic_arc(edge: &crate::OrientedEdge) -> bool {
    matches!(edge.curve, crate::Curve::Ellipse(..)) && edge.start.point != edge.end.point
}
