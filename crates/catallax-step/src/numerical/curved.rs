//! Retained curved carriers and all physical loops in an approximate artifact.

use super::*;
use catallax_numbers::Ball;
use catallax_shapes::{BSplineCurve, SplineSupport};
use catallax_topology::numerical::{NumericalEdge, NumericalFace, NumericalTrim};
use std::collections::BTreeMap;

mod native;
mod payload;

#[cfg(test)]
#[path = "../../../catallax-topology/tests/common/periodic.rs"]
mod fixture;

pub(super) struct PcurveUse<'a> {
    pub face: usize,
    pub(super) boundary: usize,
    pub(super) slot: usize,
    pub trim: &'a NumericalTrim,
    native: Option<&'a BSplineCurve>,
}

pub(super) fn is_seam_curve(uses: &[PcurveUse<'_>]) -> bool {
    matches!(uses, [a, b] if a.face == b.face)
}

pub(super) fn pcurve_uses<'a>(
    faces: &'a [NumericalFace],
    native: &BTreeMap<(usize, usize, usize), &'a BSplineCurve>,
    edge_count: usize,
    dec: &mut Decider,
) -> Result<Vec<Vec<PcurveUse<'a>>>, Refusal> {
    dec.charge_work(edge_count as u64)?;
    let mut uses: Vec<Vec<PcurveUse<'_>>> = (0..edge_count).map(|_| Vec::new()).collect();
    for (index, face) in faces.iter().enumerate() {
        dec.charge_work(1)?;
        for (boundary_index, boundary) in face.loops.iter().enumerate() {
            dec.charge_work(1)?;
            for (use_index, trim) in boundary.iter().enumerate() {
                dec.charge_work(1)?;
                let curve = native.get(&(index, boundary_index, use_index)).copied();
                if !matches!(face.surface, Surface::Plane(_)) || curve.is_some() {
                    uses[trim.edge].push(PcurveUse {
                        face: index,
                        boundary: boundary_index,
                        trim,
                        slot: use_index,
                        native: curve,
                    });
                }
            }
        }
    }
    Ok(uses)
}

fn check_rim_interval(
    major_sq: &Rational,
    tolerance: &Rational,
    actual: &[[Ball; 2]; 2],
    intended: &[[Rational; 2]; 2],
) -> Result<(), Refusal> {
    let angular_limit = selector_angular_limit();
    let tol_sq = tolerance * tolerance;
    for (written, end) in actual.iter().zip(intended) {
        let [du, dv] = std::array::from_fn(|axis| {
            let gap = &written[axis] - &Ball::from_rational(&end[axis], 128);
            gap.lo().abs().max(gap.hi().abs())
        });
        if du > angular_limit || &(&du * &du) * major_sq + &dv * &dv > tol_sq {
            return Err(Refusal::new(
                super::RIM_INTERVAL,
                "written finite selectors do not cover the elliptic rim within tolerance",
            )
            .at_representation_limit());
        }
    }
    Ok(())
}

fn direction(w: &mut Writer<'_>, values: &[Rational; 3]) -> Result<Id, Refusal> {
    let tokens = values
        .iter()
        .map(|q| native::token(w, q))
        .collect::<Result<Vec<_>, _>>()?;
    Ok(w.graph
        .add("DIRECTION", vec![text("''"), Field::List(tokens)]))
}

fn plane(w: &mut Writer<'_>, values: &payload::PlaneValues, name: &str) -> Result<Id, Refusal> {
    let point = w.point(&values.origin)?;
    let normal = direction(w, &values.normal)?;
    let reference = direction(w, &values.reference)?;
    let axis = w.graph.add(
        "AXIS2_PLACEMENT_3D",
        vec![text("''"), point.into(), normal.into(), reference.into()],
    );
    Ok(w.graph.add("PLANE", vec![text(string(name)), axis.into()]))
}

fn line(w: &mut Writer<'_>, values: &payload::LineValues, name: &str) -> Result<Id, Refusal> {
    let point = w.point(&values.origin)?;
    let direction = direction(w, &values.direction)?;
    let magnitude = w.scalar(&values.magnitude)?;
    let vector = w
        .graph
        .add("VECTOR", vec![text("''"), direction.into(), magnitude]);
    Ok(w.graph.add(
        "LINE",
        vec![text(string(name)), point.into(), vector.into()],
    ))
}

pub(super) fn unproved_winding() -> Refusal {
    bad(
        "unsupported",
        "a closed circle with a fitted pcurve needs a jointly representable full-period knot domain",
    )
}

pub(super) fn build(
    body: &NumericalBody,
    options: &NumericalStepOptions,
    mode: WriteMode,
    dec: &mut Decider,
) -> Result<Option<NumericalStep>, Refusal> {
    let Some(sources) = payload::source_trims(body, dec)? else {
        return Ok(None);
    };
    let mut w = Writer {
        graph: Graph::default(),
        options,
        dec,
        error: Rational::zero(),
        direction_error: Rational::zero(),
        magnitude_error: Rational::zero(),
        mode,
    };
    let payload = payload::build(body, &sources, &mut w)?;
    let definition = &payload.definition;
    w.error = w.error.max(payload.scalar_error);
    w.direction_error = w.direction_error.max(payload.direction_error);
    w.magnitude_error = w.magnitude_error.max(payload.magnitude_error);
    let mut vertices = Vec::new();
    for vertex in &definition.vertices {
        let point = w.point(&vertex.position)?;
        vertices.push(w.graph.add(
            "VERTEX_POINT",
            vec![text(string(&vertex.key)), point.into()],
        ));
    }
    let mut surfaces = Vec::new();
    for (index, face) in definition.faces.iter().enumerate() {
        surfaces.push(match &payload.surfaces[index] {
            payload::SurfaceValues::Plane(values) => plane(&mut w, values, &face.key)?,
            payload::SurfaceValues::Native(entity) => *entity,
            payload::SurfaceValues::Spline => match &face.surface {
                Surface::BSpline(SplineSupport::RationalPatch(patch)) => {
                    native::surface(&mut w, patch.carrier())?
                }
                Surface::BSpline(SplineSupport::RationalAtlas(atlas)) => {
                    native::surface(&mut w, atlas.source())?
                }
                Surface::BSpline(SplineSupport::SplineRevolution(revolution)) => {
                    native::surface(&mut w, revolution.carrier())?
                }
                _ => return Err(bad("unsupported", "unprepared numerical STEP surface")),
            },
        });
    }
    let context = w.graph.add(
        "GEOMETRIC_REPRESENTATION_CONTEXT",
        vec![text("''"), text("''"), text("2")],
    );
    let native = payload
        .native_trims
        .iter()
        .zip(&sources.resolved)
        .map(|(trim, address)| ((address.face, trim.boundary, trim.use_index), &trim.curve))
        .collect();
    let uses = pcurve_uses(&definition.faces, &native, definition.edges.len(), w.dec)?;
    let mut edges = Vec::new();
    let mut parameter = super::analytic::ParameterRounding {
        error: Rational::zero(),
    };
    let mut parameter_checks = Vec::new();
    for (index, edge) in definition.edges.iter().enumerate() {
        let curve = match &payload.curves[index] {
            payload::CurveValues::Line(values) => line(&mut w, values, &edge.key)?,
            payload::CurveValues::Native(entity) => *entity,
            payload::CurveValues::Spline => match &edge.curve {
                Curve::BSpline(spline) => native::finite_curve(&mut w, spline, &edge.parameters)?,
                _ => return Err(bad("unsupported", "unprepared numerical STEP edge")),
            },
        };
        let mut pcurves = Vec::new();
        for usage in &uses[index] {
            w.dec.charge_work(1)?;
            let face_index = usage.face;
            let trim = usage.trim;
            if let Some(curve) = usage.native {
                pcurves.push(native::native_pcurve(
                    &mut w,
                    surfaces[face_index],
                    context,
                    edge,
                    curve,
                )?);
                continue;
            }
            let mut uv = trim.uv.clone();
            if trim.sense == Sense::Reversed {
                uv.reverse()
            }
            let surface = &definition.faces[face_index].surface;
            if matches!(
                surface,
                Surface::Cylinder(_)
                    | Surface::EllipticCylinder(_)
                    | Surface::Cone(_)
                    | Surface::Sphere(_)
                    | Surface::Torus(_)
            ) {
                let (curve, actual) = super::analytic::pcurve(
                    &mut w,
                    &mut parameter,
                    surfaces[face_index],
                    &edge.parameters,
                    &uv,
                    // The finite interval fixes the UV span of each complete elliptic rim.
                    matches!(surface, Surface::EllipticCylinder(_))
                        && matches!(edge.curve, Curve::Ellipse(_)),
                    &body.definition().faces[face_index].loops[usage.boundary][usage.slot],
                )?;
                if let (Surface::EllipticCylinder(wall), Curve::Ellipse(_)) = (surface, &edge.curve)
                {
                    // Both lines are affine. Endpoint UV bounds hold on the
                    // full interval without wrapping a lost turn back to zero.
                    let checked = check_rim_interval(
                        wall.major_sq.rational_ref().expect("written rational axis"),
                        &body.options().tolerance_mm,
                        &actual,
                        &uv,
                    );
                    #[cfg(test)]
                    let checked = checked.or_else(|e| {
                        if e.code == super::RIM_INTERVAL
                            && tests::ALLOW_SHORT_RIM.get() == Some(edge.key.as_str())
                        {
                            Ok(())
                        } else {
                            Err(e)
                        }
                    });
                    checked?;
                }
                // An audit measures the u/v line as it was written.
                if w.mode == WriteMode::Audit {
                    parameter_checks.push(super::analytic::pcurve_checks(
                        edge,
                        &definition.faces[face_index],
                        &actual,
                        None,
                        w.dec,
                    )?);
                }
                pcurves.push(curve);
            } else {
                pcurves.push(native::pcurve(
                    &mut w,
                    surfaces[face_index],
                    context,
                    &edge.parameters,
                    uv,
                )?);
            }
        }
        let geometry = if pcurves.is_empty() {
            curve
        } else {
            w.graph.add(
                if is_seam_curve(&uses[index]) {
                    "SEAM_CURVE"
                } else {
                    "SURFACE_CURVE"
                },
                vec![text("''"), curve.into(), refs(pcurves), text(".CURVE_3D.")],
            )
        };
        edges.push(w.graph.add(
            "EDGE_CURVE",
            vec![
                text(string(&edge.key)),
                vertices[edge.vertices[0]].into(),
                vertices[edge.vertices[1]].into(),
                geometry.into(),
                boolean(edge.parameters[0] < edge.parameters[1]),
            ],
        ));
    }
    let mut faces = Vec::new();
    for (index, face) in definition.faces.iter().enumerate() {
        let mut bounds = Vec::new();
        for (number, boundary) in face.loops.iter().enumerate() {
            // Main rotates when the same edge occurs twice in this loop.
            // The incidence index distinguishes two uses in separate bounds.
            let is_seam = |edge: usize| {
                matches!(&uses[edge][..], [a, b] if a.face == index && b.face == index
                    && a.boundary == number && b.boundary == number)
            };
            let start = match face.surface {
                Surface::Cylinder(_)
                | Surface::EllipticCylinder(_)
                | Surface::Cone(_)
                | Surface::Sphere(_)
                | Surface::Torus(_) => super::analytic::seam_loop_start(
                    boundary,
                    &definition.edges,
                    face.sense,
                    |_| true,
                    w.dec,
                )?,
                Surface::BSpline(_) if boundary.iter().any(|trim| is_seam(trim.edge)) => {
                    super::analytic::seam_loop_start(
                        boundary,
                        &definition.edges,
                        face.sense,
                        is_seam,
                        w.dec,
                    )?
                }
                _ => 0,
            };
            let uses = boundary
                .iter()
                .cycle()
                .skip(start)
                .take(boundary.len())
                .map(|trim| {
                    w.graph.add(
                        "ORIENTED_EDGE",
                        vec![
                            text("''"),
                            text("*"),
                            text("*"),
                            edges[trim.edge].into(),
                            boolean(trim.sense == Sense::Same),
                        ],
                    )
                })
                .collect::<Vec<_>>();
            let loop_ = w.graph.add("EDGE_LOOP", vec![text("''"), refs(uses)]);
            bounds.push(w.graph.add(
                if number == 0 {
                    "FACE_OUTER_BOUND"
                } else {
                    "FACE_BOUND"
                },
                vec![text("''"), loop_.into(), boolean(true)],
            ));
        }
        faces.push(w.graph.add(
            "ADVANCED_FACE",
            vec![
                text(string(&face.key)),
                refs(bounds),
                surfaces[index].into(),
                boolean(face.sense == Sense::Same),
            ],
        ));
    }
    let solid = w.representation(faces, body)?;
    let emitted_native_trims = payload.native_trims.clone();
    let mut checks = payload.phase_checks;
    checks.extend(parameter_checks);
    let mut spline_rounding = payload.spline_rounding;
    spline_rounding.max_parameter_error = spline_rounding.max_parameter_error.max(parameter.error);
    let mut artifact = w.finish(
        solid,
        body,
        Payload::Curved {
            definition: payload.definition,
            native_trims: payload.native_trims,
            checks,
        },
        Some(spline_rounding),
        vec![
            "source.retained-native-carriers-and-physical-loops".into(),
            "file.rounding-error-added-to-tolerance".into(),
            "file.canonical-byte-identity".into(),
            "file.curved-seam-contract".into(),
            "file.approximate-category-no-global-bound".into(),
        ],
    )?;
    artifact.report.emitted_native_trims = emitted_native_trims;
    Ok(Some(artifact))
}

fn is_full_circle(edge: &NumericalEdge) -> bool {
    matches!(edge.curve, Curve::Circle(_)) && edge.vertices[0] == edge.vertices[1]
}

#[cfg(test)]
mod tests {
    use super::*;
    use catallax_numbers::with_operation_budget;
    use catallax_shapes::{Ellipse, EllipticCylinder, Plane};
    use std::cell::Cell;

    thread_local! {
        pub(super) static ALLOW_SHORT_RIM: Cell<Option<&'static str>> = const { Cell::new(None) };
    }

    #[test]
    fn p22_review_both_elliptic_rims_refuse_a_short_written_turn_in_each_direction() {
        check_short_rims("1", "1/4");
        // Missing 2π − 6 radians on the small bore fits inside 0.01 mm.
        check_short_rims("0.02", "0.0001");
    }

    fn check_short_rims(major: &str, minor_sq: &str) {
        let mut definition = fixture::bore_with_radius(major);
        let [lower, upper] = [12, 13];
        let wall = definition.faces.last_mut().unwrap();
        let Surface::Cylinder(cylinder) = &wall.surface else {
            unreachable!()
        };
        wall.surface = Surface::EllipticCylinder(EllipticCylinder {
            origin: cylinder.origin.clone(),
            axis: cylinder.axis.clone(),
            major_dir: cylinder.ref_dir.clone(),
            major_sq: cylinder.radius_sq.clone(),
            minor_sq: fixture::q(minor_sq).into(),
        });
        for edge in &mut definition.edges[lower..=upper] {
            let Curve::Circle(circle) = &edge.curve else {
                unreachable!()
            };
            edge.curve = Curve::Ellipse(Ellipse {
                center: circle.center.clone(),
                normal: circle.normal.clone(),
                major_dir: circle.ref_dir.clone(),
                major_sq: circle.radius_sq.clone(),
                minor_sq: fixture::q(minor_sq).into(),
            });
        }

        let precise = NumericalStepOptions::default();
        let coarse = NumericalStepOptions {
            significant_digits: 1,
            ..precise.clone()
        };
        for (target, other) in [(lower, "rim-1"), (upper, "rim-0")] {
            for descending in [false, true] {
                let mut trial = definition.clone();
                if descending {
                    trial.edges[target].parameters.reverse();
                    for trim in trial
                        .faces
                        .iter_mut()
                        .flat_map(|face| face.loops.iter_mut().flatten())
                    {
                        if trim.edge == target {
                            trim.sense = match trim.sense {
                                Sense::Same => Sense::Reversed,
                                Sense::Reversed => Sense::Same,
                            };
                        }
                    }
                }
                let mut dec = Decider::default();
                let body = catallax_topology::numerical::build(
                    trial,
                    NumericalOptions {
                        tolerance_mm: fixture::q("0.01"),
                        ..Default::default()
                    },
                    &mut dec,
                )
                .unwrap();
                let edge = &body.definition().edges[target];
                let span = (&edge.parameters[1] - &edge.parameters[0]).to_f64_nearest();
                let turn = std::f64::consts::TAU;
                assert!((span - if descending { -turn } else { turn }).abs() < 1e-12);
                super::super::build(&body, &precise, &mut dec).unwrap();

                // Both pcurves reach normal dispatch. Let the other rim's
                // checked refusal pass so it cannot mask a missed target.
                ALLOW_SHORT_RIM.set(Some(other));
                let result = super::super::build(&body, &coarse, &mut dec);
                ALLOW_SHORT_RIM.set(None);
                let Err(error) = result else {
                    panic!(
                        "one-digit selectors accepted for {}, descending={descending}",
                        edge.key
                    );
                };
                assert_eq!(error.code, super::super::RIM_INTERVAL, "{error:?}");
            }
        }
    }

    #[test]
    fn pcurve_index_charges_skipped_planar_uses_once() {
        let trim = NumericalTrim {
            tag: catallax_topology::numerical::CopyTag::Independent,
            edge: 0,
            sense: Sense::Same,
            uv: std::array::from_fn(|_| std::array::from_fn(|_| Rational::zero())),
        };
        let face = NumericalFace {
            key: "planar".into(),
            surface: Surface::Plane(Plane {
                origin: Point3::new(0.into(), 0.into(), 0.into()),
                normal: Vector3::new(0.into(), 0.into(), 1.into()),
                ref_dir: Vector3::new(1.into(), 0.into(), 0.into()),
            }),
            sense: Sense::Same,
            loops: vec![vec![trim; 16]],
        };
        let faces = vec![face; 32];
        // Each explicit reservation also pays Decider's cancellation checkpoint.
        let expected = 32 + 1 + 2 * (32 + 32 + 32 * 16);
        let (result, work) = with_operation_budget(expected, || {
            pcurve_uses(&faces, &BTreeMap::new(), 32, &mut Decider::default())
        });
        assert!(result.unwrap().iter().all(Vec::is_empty));
        assert_eq!(work.used, expected);
        assert!(!work.exhausted);
        let (result, work) = with_operation_budget(expected - 1, || {
            pcurve_uses(&faces, &BTreeMap::new(), 32, &mut Decider::default())
        });
        assert!(result.is_err());
        assert!(work.exhausted);
    }
}
