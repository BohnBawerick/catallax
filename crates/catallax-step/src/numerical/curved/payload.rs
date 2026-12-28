//! Reconstruct the actual decimal carriers: the values the file holds.
//! An export writes from them; only an audit admits them.

use super::*;
use catallax_numbers::{Ball, NumericalCheck};
use catallax_shapes::{
    BSplineCurve, BSplineSurface, Line, Plane, RationalAtlas, RationalPatch, SplineSupport,
};
use catallax_topology::numerical::{CopyTag, check_native_trim_geometry, index_native_trim};

mod spline;

#[derive(Default)]
pub(super) struct SourceTrims<'a> {
    pub(super) resolved: Vec<ResolvedTrim>,
    windings: BTreeMap<usize, spline::SourceWinding<'a>>,
}

pub(super) struct ResolvedTrim {
    pub(super) face: usize,
    edge: usize,
}

/// Check every bound full-circle use before creating any decimal carrier.
/// An ineligible atlas returns no prototype, not a decimal-format refusal.
pub(super) fn source_trims<'a>(
    body: &'a NumericalBody,
    dec: &mut Decider,
) -> Result<Option<SourceTrims<'a>>, Refusal> {
    let mut sources = SourceTrims::default();
    if !body.native_trims().is_empty() {
        let d = body.definition();
        let mut edges = BTreeMap::new();
        let mut has_circle = false;
        for (i, edge) in d.edges.iter().enumerate() {
            dec.charge_work(1)?;
            edges.insert(edge.key.as_str(), i);
            has_circle |= is_full_circle(edge);
        }
        let faces = d
            .faces
            .iter()
            .enumerate()
            .map(|(i, face)| (face.key.as_str(), i))
            .collect::<BTreeMap<_, _>>();
        let mut uses = BTreeMap::new();
        for binding in body.native_trims() {
            dec.charge_work(1)?;
            let &edge = edges
                .get(binding.edge.as_str())
                .ok_or_else(|| bad("rounding-topology", "native trim lost its stable edge"))?;
            let &face = faces
                .get(binding.face.as_str())
                .ok_or_else(|| bad("rounding-topology", "native trim lost its stable face"))?;
            let trim = d.faces[face]
                .loops
                .get(binding.boundary)
                .and_then(|boundary| boundary.get(binding.use_index))
                .ok_or_else(|| {
                    bad(
                        "rounding-topology",
                        "native trim has a stale loop/use address",
                    )
                })?;
            if trim.edge != edge {
                return Err(bad(
                    "rounding-topology",
                    "native trim address names a different edge",
                ));
            }
            index_native_trim(&mut uses, face, &d.faces[face], &d.edges[edge], binding)?;
            check_native_trim_geometry(
                &d.faces[face],
                trim,
                &d.edges[edge],
                &binding.curve,
                &body.options().tolerance_mm,
                dec,
            )?;
            sources.resolved.push(ResolvedTrim { face, edge });
        }
        if !has_circle {
            return Ok(Some(sources));
        }
        for (i, (binding, address)) in body
            .native_trims()
            .iter()
            .zip(&sources.resolved)
            .enumerate()
        {
            dec.charge_work(1)?;
            let edge = &d.edges[address.edge];
            if !is_full_circle(edge) {
                continue;
            }
            let Surface::BSpline(SplineSupport::RationalAtlas(atlas)) =
                &d.faces[address.face].surface
            else {
                return Err(unproved_winding());
            };
            let Some(proof) =
                spline::source_winding(&binding.curve, &edge.parameters, atlas.source(), dec)?
            else {
                return Ok(None);
            };
            sources.windings.insert(i, proof);
        }
    }
    Ok(Some(sources))
}

pub(super) struct LineValues {
    pub origin: [Rational; 3],
    pub direction: [Rational; 3],
    pub magnitude: Rational,
}

pub(super) struct PlaneValues {
    pub origin: [Rational; 3],
    pub normal: [Rational; 3],
    pub reference: [Rational; 3],
}

// One value per edge or face of one body, built once and read once: boxing
// the common variant would only add an allocation each.
#[allow(clippy::large_enum_variant)]
pub(super) enum CurveValues {
    Line(LineValues),
    Native(Id),
    Spline,
}

#[allow(clippy::large_enum_variant)]
pub(super) enum SurfaceValues {
    Plane(PlaneValues),
    Native(Id),
    Spline,
}

#[derive(Default)]
struct Errors {
    scalar: Rational,
    direction: Rational,
    /// A line's magnitude: its length per unit of its parameter.
    magnitude: Rational,
    spline: NumericalSplineRounding,
}

pub(super) struct Payload {
    /// The decimal values of the body's tables, as the file holds them. A
    /// plane's u/v ends are filled in only for an audit: no file carries
    /// them.
    pub definition: catallax_topology::numerical::NumericalDefinition,
    /// The decimal values of the retained u/v curves.
    pub native_trims: Vec<catallax_topology::numerical::NumericalNativeTrim>,
    pub curves: Vec<CurveValues>,
    pub surfaces: Vec<SurfaceValues>,
    pub scalar_error: Rational,
    pub direction_error: Rational,
    pub magnitude_error: Rational,
    pub spline_rounding: NumericalSplineRounding,
    pub phase_checks: Vec<NumericalCheck>,
}

fn rounded(
    value: &Real,
    error: &mut Rational,
    options: &NumericalStepOptions,
    length: bool,
    dec: &mut Decider,
) -> Result<Rational, Refusal> {
    dec.charge_work(1)?;
    let bits = 128.min(dec.policy().max_precision_bits);
    let bound = match value.rational_ref() {
        Some(value) => Ball::from_rational(value, bits),
        None => dec.enclose_budgeted_at(value, bits)?,
    };
    let middle = bound.mid();
    let token = written(&middle, options)?;
    let actual = (&token - &bound.lo())
        .abs()
        .max((&bound.hi() - &token).abs());
    if length && actual > options.max_scalar_rounding_error_mm {
        return Err(unrepresentable(
            "rounding-limit",
            "written length exceeds its separate rounding limit",
        ));
    }
    *error = error.clone().max(actual);
    Ok(token)
}

fn point(
    source: &Point3,
    errors: &mut Errors,
    options: &NumericalStepOptions,
    dec: &mut Decider,
) -> Result<[Rational; 3], Refusal> {
    [&source.x, &source.y, &source.z]
        .map(|value| rounded(value, &mut errors.scalar, options, true, dec))
        .into_iter()
        .collect::<Result<Vec<_>, _>>()?
        .try_into()
        .map_err(|_| unreachable!())
}

fn direction(
    source: &Vector3,
    errors: &mut Errors,
    options: &NumericalStepOptions,
    dec: &mut Decider,
) -> Result<([Rational; 3], Vector3), Refusal> {
    let source = source.unit();
    let values: [Rational; 3] = [&source.x, &source.y, &source.z]
        .map(|value| rounded(value, &mut errors.direction, options, false, dec))
        .into_iter()
        .collect::<Result<Vec<_>, _>>()?
        .try_into()
        .expect("fixed coordinate count");
    if values.iter().all(Rational::is_zero) {
        return Err(unrepresentable(
            "rounding-topology",
            "written direction vanished",
        ));
    }
    let actual = Vector3::new(
        values[0].clone().into(),
        values[1].clone().into(),
        values[2].clone().into(),
    );
    Ok((values, actual.unit()))
}

fn parameter(
    value: &Rational,
    errors: &mut Errors,
    options: &NumericalStepOptions,
    dec: &mut Decider,
) -> Result<Rational, Refusal> {
    rounded(
        &Real::from(value.clone()),
        &mut errors.spline.max_parameter_error,
        options,
        false,
        dec,
    )
}

pub(super) fn build(
    body: &NumericalBody,
    sources: &SourceTrims<'_>,
    w: &mut Writer<'_>,
) -> Result<Payload, Refusal> {
    let options = w.options;
    let mut definition = body.definition().clone();
    // STEP carries no copy tag and both copies are rounded below, so the
    // check of the written values measures every use and every retained
    // u/v curve.
    definition.reset_copy_tags();
    definition.name.push_str(" STEP decimal payload");
    let mut errors = Errors::default();
    for vertex in &mut definition.vertices {
        vertex.position = point(&point_from(&vertex.position), &mut errors, options, w.dec)?;
    }
    let mut curves = Vec::with_capacity(definition.edges.len());
    let mut phase_checks = Vec::new();
    let mut ellipse_phase_error = Rational::zero();
    for edge in &mut definition.edges {
        if let Curve::Circle(source) = &edge.curve {
            let written = super::super::analytic::rounded_circle(
                w,
                source,
                edge,
                &definition.vertices,
                &body.definition().vertices,
            )?;
            edge.parameters = written.parameters;
            if edge.vertices[0] != edge.vertices[1] {
                for value in &mut edge.parameters {
                    *value = parameter(value, &mut errors, options, w.dec)?;
                }
            }
            edge.curve = Curve::Circle(written.circle);
            phase_checks.push(written.phase);
            curves.push(CurveValues::Native(written.entity));
            continue;
        }
        if let Curve::Ellipse(source) = &edge.curve {
            let (entity, written, parameters, shift) = super::super::analytic::rounded_ellipse(
                w,
                source,
                edge,
                &definition.vertices,
                &body.definition().vertices,
            )?;
            edge.parameters = parameters;
            if edge.vertices[0] != edge.vertices[1] {
                for value in &mut edge.parameters {
                    *value = parameter(value, &mut errors, options, w.dec)?;
                }
            }
            ellipse_phase_error = ellipse_phase_error.max(shift);
            edge.curve = Curve::Ellipse(written);
            curves.push(CurveValues::Native(entity));
            continue;
        }
        let original_parameters = edge.parameters.clone();
        for value in &mut edge.parameters {
            *value = parameter(value, &mut errors, options, w.dec)?;
        }
        if edge.parameters[0] == edge.parameters[1] {
            return Err(unrepresentable(
                "rounding-topology",
                "finite edge parameters collapsed",
            ));
        }
        match &edge.curve {
            Curve::Line(source) => {
                let origin = point(&source.origin, &mut errors, options, w.dec)?;
                let (direction, actual) = direction(&source.dir, &mut errors, options, w.dec)?;
                let mut magnitude_error = Rational::zero();
                let magnitude = rounded(
                    &source.dir.norm_squared().sqrt(),
                    &mut magnitude_error,
                    options,
                    true,
                    w.dec,
                )?;
                // A length, and the rate of the line's parameter as well.
                errors.scalar = errors.scalar.clone().max(magnitude_error.clone());
                errors.magnitude = errors.magnitude.clone().max(magnitude_error);
                if magnitude.sign() != Sign::Positive {
                    return Err(unrepresentable(
                        "rounding-topology",
                        "line magnitude vanished",
                    ));
                }
                edge.curve = Curve::Line(Line {
                    origin: point_from(&origin),
                    dir: actual.scaled(&Real::from(magnitude.clone())),
                });
                curves.push(CurveValues::Line(LineValues {
                    origin,
                    direction,
                    magnitude,
                }));
            }
            Curve::BSpline(source) => {
                edge.curve = Curve::BSpline(spline::curve(
                    source,
                    &original_parameters,
                    &mut errors,
                    options,
                    w.dec,
                )?);
                curves.push(CurveValues::Spline);
            }
            _ => {
                return Err(bad(
                    "unsupported",
                    "numerical curved STEP needs retained lines, circles or native spline edges",
                ));
            }
        }
    }
    super::super::analytic::closed_circle_parameters(&mut definition, body.definition(), w.dec)?;
    let bits = 128.min(w.dec.policy().max_precision_bits);
    let mut surfaces = Vec::with_capacity(definition.faces.len());
    for (index, (face, original)) in definition
        .faces
        .iter_mut()
        .zip(&body.definition().faces)
        .enumerate()
    {
        match &face.surface {
            Surface::Plane(source) => {
                let origin = point(&source.origin, &mut errors, options, w.dec)?;
                let (normal, n) = direction(&source.normal, &mut errors, options, w.dec)?;
                let (reference, r) = direction(&source.ref_dir, &mut errors, options, w.dec)?;
                let x = n.cross(&r).cross(&n).unit();
                face.surface = Surface::Plane(Plane {
                    origin: point_from(&origin),
                    normal: n,
                    ref_dir: x,
                });
                // A file carries no u/v ends on a plane, so only an audit's
                // admission reads these.
                let audit = w.mode == WriteMode::Audit;
                for trim in face.loops.iter_mut().flatten().filter(|_| audit) {
                    let edge = &definition.edges[trim.edge];
                    let vertices = if trim.sense == Sense::Same {
                        edge.vertices
                    } else {
                        [edge.vertices[1], edge.vertices[0]]
                    };
                    for (slot, vertex) in vertices.into_iter().enumerate() {
                        let world = definition.vertices[vertex]
                            .position
                            .each_ref()
                            .map(|q| Ball::from_rational(q, bits));
                        let uv = face.surface.parameters_of(&world, w.dec)?.ok_or_else(|| {
                            unrepresentable(
                                "rounding-topology",
                                "written plane inverse is unresolved",
                            )
                        })?;
                        trim.uv[slot] = uv.each_ref().map(Ball::mid);
                    }
                }
                surfaces.push(SurfaceValues::Plane(PlaneValues {
                    origin,
                    normal,
                    reference,
                }));
            }
            Surface::Cylinder(_)
            | Surface::EllipticCylinder(_)
            | Surface::Cone(_)
            | Surface::Sphere(_)
            | Surface::Torus(_) => {
                let (entity, surface) = if let Surface::Cone(cone) = &face.surface {
                    let (entity, surface, written) =
                        super::super::analytic::cones::rounded(w, &face.key, cone)?;
                    // The file gives a cone by its angle, which is rounded as a
                    // parameter is.
                    let error = &mut errors.spline.max_parameter_error;
                    *error = error.clone().max(written.angle_rounding_error);
                    (entity, surface)
                } else {
                    super::super::analytic::rounded_native_surface(w, &face.key, &face.surface)?
                };
                if let (Surface::EllipticCylinder(source), Surface::EllipticCylinder(written)) =
                    (&face.surface, &surface)
                {
                    let mut rims = face.loops[0].iter().filter_map(|trim| {
                        let edge = &definition.edges[trim.edge];
                        matches!(edge.curve, Curve::Ellipse(_)).then_some(edge.vertices[0])
                    });
                    let [a, b] = [(); 2].map(|()| rims.next().expect("two admitted ellipse rims"));
                    let anchors = [a, b].map(|i| &definition.vertices[i].position);
                    // Unchanged anchors and axis already carry the admission proof.
                    if anchors != [a, b].map(|i| &body.definition().vertices[i].position)
                        || source.axis.rational_components() != written.axis.rational_components()
                    {
                        catallax_topology::numerical::check_written_elliptic_generator(
                            anchors[0],
                            anchors[1],
                            &written.axis,
                            w.dec,
                        )?;
                    }
                }
                face.surface = surface;
                for trim in face.loops.iter_mut().flatten() {
                    let edge = &definition.edges[trim.edge];
                    let constant_u = trim.uv[0][0] == trim.uv[1][0];
                    let vertices = if trim.sense == Sense::Same {
                        edge.vertices
                    } else {
                        [edge.vertices[1], edge.vertices[0]]
                    };
                    for (slot, vertex) in vertices.into_iter().enumerate() {
                        let written = super::super::analytic::written_uv(
                            &face.surface,
                            &definition.vertices[vertex].position,
                            &trim.uv[slot],
                            (
                                &original.surface,
                                &body.definition().vertices[vertex].position,
                            ),
                            w,
                        )?;
                        if matches!(face.surface, Surface::EllipticCylinder(_)) {
                            for (after, before) in written.iter().zip(&trim.uv[slot]) {
                                ellipse_phase_error =
                                    ellipse_phase_error.max((after - before).abs());
                            }
                        }
                        trim.uv[slot] = written;
                    }
                    // Independently rounded vertices can tilt a generator's
                    // pcurve on a narrow cylinder. The written line itself
                    // determines one angle, on the trim's original turn.
                    if constant_u
                        && trim.uv[0][0] != trim.uv[1][0]
                        && let Surface::Cylinder(wall) = &face.surface
                        && let CurveValues::Line(line) = &curves[trim.edge]
                        && let Some(axis) = wall.axis.as_rational()
                    {
                        let [x, y, z] = &line.direction;
                        let direction =
                            catallax_shapes::RVector3::new(x.clone(), y.clone(), z.clone());
                        if axis.cross(&direction).is_zero() {
                            let [angle, _] = super::super::analytic::uv(
                                &face.surface,
                                &line.origin,
                                &trim.uv[0],
                                w.dec,
                            )?;
                            trim.uv[0][0] = angle.clone();
                            trim.uv[1][0] = angle;
                        }
                    }
                }
                super::super::analytic::normalize_cylinder_cell(face, original, w.mode, w.dec)?;
                surfaces.push(SurfaceValues::Native(entity));
            }
            // A Bezier extrusion is its exact polynomial carrier, and its trims
            // are in that carrier's parameters: it is written as a patch is.
            Surface::BSpline(
                source @ (SplineSupport::RationalPatch(_) | SplineSupport::BezierExtrusion(_)),
            ) => {
                let exact = source.carrier();
                let carrier = spline::surface(exact, &mut errors, options, w.dec)?;
                let unproven = |e: &Refusal| e.code == "shapes.rational-patch-unproven";
                let written = RationalPatch::new(carrier, w.dec);
                // No one direction sees all of a wall whose section turns
                // through half a circle, so its cover has several charts.
                let charts = match source {
                    SplineSupport::BezierExtrusion(wall)
                        if written.as_ref().err().is_some_and(unproven) =>
                    {
                        wall.atlas(w.dec)?
                    }
                    _ => None,
                };
                let written: SplineSupport = match charts {
                    Some(charts) => {
                        spline::atlas(&charts, |_| Ok(false), w.mode, &mut errors, options, w.dec)?
                            .into()
                    }
                    None => w
                        .mode
                        .checked_form(written, unproven, || {
                            RationalPatch::new(exact.clone(), w.dec).map(|_| true)
                        })?
                        .into(),
                };
                face.surface = Surface::BSpline(written);
                for trim in face.loops.iter_mut().flatten() {
                    for uv in &mut trim.uv {
                        for value in uv {
                            *value = parameter(value, &mut errors, options, w.dec)?;
                        }
                    }
                }
                surfaces.push(SurfaceValues::Spline);
            }
            Surface::BSpline(SplineSupport::RationalAtlas(source)) => {
                let has_winding_rim = |dec: &mut Decider| {
                    for &binding in sources.windings.keys() {
                        dec.charge_work(1)?;
                        if sources.resolved[binding].face == index {
                            return Ok(true);
                        }
                    }
                    Ok(false)
                };
                let written =
                    spline::atlas(source, has_winding_rim, w.mode, &mut errors, options, w.dec)
                        .map_err(|mut error| {
                            error.detail = format!("face {:?}: {}", face.key, error.detail);
                            error
                        })?;
                face.surface = Surface::BSpline(written.into());
                for trim in face.loops.iter_mut().flatten() {
                    for uv in &mut trim.uv {
                        for value in uv {
                            *value = parameter(value, &mut errors, options, w.dec)?;
                        }
                    }
                }
                surfaces.push(SurfaceValues::Spline);
            }
            Surface::BSpline(SplineSupport::SplineRevolution(source)) => {
                // Every trim is a parameter line of the carrier: the seam,
                // a ring, or the closure along a pole row, which stays one
                // point when its equal controls are rounded alike.
                let carrier = spline::surface(source.carrier(), &mut errors, options, w.dec)?;
                face.surface = Surface::BSpline(source.written(carrier, w.dec)?.into());
                for trim in face.loops.iter_mut().flatten() {
                    for uv in &mut trim.uv {
                        for value in uv {
                            *value = parameter(value, &mut errors, options, w.dec)?;
                        }
                    }
                }
                surfaces.push(SurfaceValues::Spline);
            }
            _ => {
                return Err(bad(
                    "unsupported",
                    "numerical curved STEP needs planes, cylinders, cones, spheres, ring tori, retained rational patches, Bezier extrusions or revolved splines",
                ));
            }
        }
    }
    let mut native_trims = body.native_trims().to_vec();
    for trim in &mut native_trims {
        if matches!(trim.tag, CopyTag::Derived { .. }) {
            trim.tag = CopyTag::Independent;
        }
    }
    if !native_trims.is_empty() {
        for (i, (trim, address)) in native_trims.iter_mut().zip(&sources.resolved).enumerate() {
            let edge = &definition.edges[address.edge];
            let parameters = &body.definition().edges[address.edge].parameters;
            let (mut source, mut target);
            let (from, to, winding) = if let Some(proof) = sources.windings.get(&i) {
                let Surface::BSpline(SplineSupport::RationalAtlas(atlas)) =
                    &definition.faces[address.face].surface
                else {
                    return Err(unproved_winding());
                };
                let winding = (atlas.source(), proof);
                // Increasing curve parameter describes the same oriented circle
                // on both carriers. closed_circle_parameters handles coedge sense.
                source = parameters.clone();
                target = edge.parameters.clone();
                source.sort();
                target.sort();
                (&source, &target, Some(winding))
            } else {
                (parameters, &edge.parameters, None)
            };
            trim.curve =
                spline::uv_curve(&trim.curve, from, to, winding, &mut errors, options, w.dec)?;
        }
    }
    errors.spline.max_parameter_error = &errors.spline.max_parameter_error + &ellipse_phase_error;
    Ok(Payload {
        definition,
        native_trims,
        curves,
        surfaces,
        scalar_error: errors.scalar,
        direction_error: errors.direction,
        magnitude_error: errors.magnitude,
        spline_rounding: errors.spline,
        phase_checks,
    })
}
