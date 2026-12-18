//! STEP represents an elliptic cylinder as a unit-vector extrusion of
//! its ellipse. The rounded geometry and its charts share that frame.

use super::*;
use catallax_shapes::{Ellipse, EllipticCylinder};

fn radii(major_sq: &Real, minor_sq: &Real) -> Result<[Rational; 2], Refusal> {
    let radius = |value| {
        crate::number::sqrt_real(value)
            .as_rational()
            .ok_or_else(|| bad("unsupported", "elliptic STEP needs rational semi-axes"))
    };
    Ok([radius(major_sq)?, radius(minor_sq)?])
}

fn ellipse(
    w: &mut Writer<'_>,
    key: &str,
    frame: Id,
    axes: &[Rational; 2],
) -> Result<(Id, [Real; 2]), Refusal> {
    let a = w.scalar(&axes[0])?;
    let b = w.scalar(&axes[1])?;
    let [major, minor] = [written(&axes[0], w.options)?, written(&axes[1], w.options)?];
    if minor.sign() != Sign::Positive || major <= minor {
        return Err(
            Refusal::new(ROUNDING_TOPOLOGY, "written ellipse axes collapse")
                .at_representation_limit(),
        );
    }
    let id = w
        .graph
        .add("ELLIPSE", vec![text(string(key)), frame.into(), a, b]);
    Ok((
        id,
        [Real::from(&major * &major), Real::from(&minor * &minor)],
    ))
}

fn phase(
    [x, y]: [&Ball; 2],
    axes: &[Rational; 2],
    old: &Rational,
    dec: &mut Decider,
) -> Result<Rational, Refusal> {
    let scale = |value: &Ball, radius| {
        value
            .checked_div(&Ball::from_rational(radius, BITS))
            .ok_or_else(|| bad("rounding-topology", "written ellipse phase is unresolved"))
    };
    angle(&scale(x, &axes[0])?, &scale(y, &axes[1])?, old, dec)
}

pub(super) fn uv(
    cylinder: &EllipticCylinder,
    p: &[Rational; 3],
    old: &[Rational; 2],
    dec: &mut Decider,
) -> Result<[Rational; 2], Refusal> {
    let [x, y, z] = local(&cylinder.origin, &cylinder.axis, &cylinder.major_dir, p)?;
    let u = phase(
        [&x, &y],
        &radii(&cylinder.major_sq, &cylinder.minor_sq)?,
        &old[0],
        dec,
    )?;
    Ok([u, z.mid()])
}

pub(super) fn surface(
    w: &mut Writer<'_>,
    key: &str,
    source: &EllipticCylinder,
) -> Result<(Id, Surface), Refusal> {
    let WrittenFrame {
        entity,
        origin,
        normal,
        reference,
    } = placement(w, &source.origin, &source.axis, &source.major_dir)?;
    let (profile, [major_sq, minor_sq]) =
        ellipse(w, "", entity, &radii(&source.major_sq, &source.minor_sq)?)?;
    let axis = w.direction(&rational_vector(&source.axis)?)?;
    let sweep = w
        .graph
        .add("VECTOR", vec![text("''"), axis.into(), text("1.")]);
    let id = w.graph.add(
        "SURFACE_OF_LINEAR_EXTRUSION",
        vec![text(string(key)), profile.into(), sweep.into()],
    );
    Ok((
        id,
        Surface::EllipticCylinder(EllipticCylinder {
            origin: point_from(&origin),
            axis: vector_from(&normal),
            major_dir: vector_from(&reference),
            major_sq,
            minor_sq,
        }),
    ))
}

pub(in crate::numerical) fn rounded_ellipse(
    w: &mut Writer<'_>,
    source: &Ellipse,
    edge: &n::NumericalEdge,
    vertices: &[n::NumericalVertex],
    originals: &[n::NumericalVertex],
) -> Result<(Id, Ellipse, [Rational; 2], Rational), Refusal> {
    let WrittenFrame {
        entity,
        origin,
        normal,
        reference,
    } = placement(w, &source.center, &source.normal, &source.major_dir)?;
    let (id, [major_sq, minor_sq]) = ellipse(
        w,
        &edge.key,
        entity,
        &radii(&source.major_sq, &source.minor_sq)?,
    )?;
    let output = Ellipse {
        center: point_from(&origin),
        normal: vector_from(&normal),
        major_dir: vector_from(&reference),
        major_sq,
        minor_sq,
    };
    let axes = radii(&output.major_sq, &output.minor_sq)?;
    if edge.vertices[0] != edge.vertices[1] {
        let (parameters, shift) =
            arc_interval(w, source, &output, &axes, edge, vertices, originals)?;
        return Ok((id, output, parameters, shift));
    }
    let reverse = edge.parameters[1] < edge.parameters[0];
    let old = &edge.parameters[usize::from(reverse)];
    let at = |ellipse: &Ellipse, axes: &[Rational; 2], p, dec: &mut Decider| {
        let [x, y, _] = local(&ellipse.center, &ellipse.normal, &ellipse.major_dir, p)?;
        phase([&x, &y], axes, old, dec)
    };
    let anchored = w.mode.checked_form(
        at(&output, &axes, &vertices[edge.vertices[0]].position, w.dec),
        inverse_refusal,
        || {
            at(
                source,
                &radii(&source.major_sq, &source.minor_sq)?,
                &originals[edge.vertices[0]].position,
                w.dec,
            )
            .map(|_| true)
        },
    )?;
    let shift = (&anchored - old).abs();
    let mut start = near(anchored, &Rational::zero(), w.dec)?;
    let period = Ball::pi(BITS).mid() * Rational::from_i64(2);
    if start.sign() == Sign::Negative {
        start = &start + &period;
    }
    let end = &start + &period;
    Ok((
        id,
        output,
        if reverse { [end, start] } else { [start, end] },
        shift,
    ))
}

/// The written interval of an elliptic arc, such as the mitre where two
/// rounds meet: each written end's phase on the written ellipse next to the
/// arc's parameter there, and the larger of the two phase shifts. The arc
/// keeps its direction and stays below one turn.
fn arc_interval(
    w: &mut Writer<'_>,
    source: &Ellipse,
    output: &Ellipse,
    axes: &[Rational; 2],
    edge: &n::NumericalEdge,
    vertices: &[n::NumericalVertex],
    originals: &[n::NumericalVertex],
) -> Result<([Rational; 2], Rational), Refusal> {
    let at = |ellipse: &Ellipse,
              axes: &[Rational; 2],
              p: &[Rational; 3],
              old: &Rational,
              dec: &mut Decider| {
        let [x, y, _] = local(&ellipse.center, &ellipse.normal, &ellipse.major_dir, p)?;
        phase([&x, &y], axes, old, dec)
    };
    let mut parameters = [Rational::zero(), Rational::zero()];
    let mut shift = Rational::zero();
    for (end, parameter) in parameters.iter_mut().enumerate() {
        let old = &edge.parameters[end];
        let vertex = edge.vertices[end];
        *parameter = w.mode.checked_form(
            at(output, axes, &vertices[vertex].position, old, w.dec),
            inverse_refusal,
            || {
                at(
                    source,
                    &radii(&source.major_sq, &source.minor_sq)?,
                    &originals[vertex].position,
                    old,
                    w.dec,
                )
                .map(|_| true)
            },
        )?;
        shift = shift.max((&*parameter - old).abs());
    }
    let period = Ball::pi(BITS).mid() * Rational::from_i64(2);
    let extent = &parameters[1] - &parameters[0];
    let ascending = edge.parameters[0] < edge.parameters[1];
    let sense = if ascending {
        Sign::Positive
    } else {
        Sign::Negative
    };
    if extent.sign() != sense || extent.abs() >= period {
        return Err(bad(
            "rounding-topology",
            "written distinct endpoints do not select an elliptic arc below one turn",
        ));
    }
    Ok((parameters, shift))
}
