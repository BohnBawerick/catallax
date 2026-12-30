//! Balls that a file has about another axis.
//!
//! An edge that passes a pole of a ball goes most of the way round in its parameters within
//! a hair of the pole. Where two edges meet beside one, on purpose or not, a reader that
//! works in the parameters has them cross, and takes the wrong side for the face.
//!
//! An edge that goes right through a pole has no path at all there.
//!
//! A ball is the same about every axis. So a face with such an edge is written on the ball
//! turned until its poles are as far from the boundary as they go. Curves in the
//! old parameters are left out, and a reader finds its own.
use super::*;
use crate::tolerant::admission::{NativeTrim, TolerantImport};
use crate::tolerant::native::NativeCurve;
use crate::tolerant::{TolerantBody, TolerantFace};
use catallax_shapes::binary64::vector::{V, add, cross, dot, length, scaled, sub, unit};

/// How near a corner is to a pole for the ball to be turned, against its radius.
const BESIDE: f64 = 0.1;

/// A corner this near to a pole is on it, against the radius. The edges have paths there.
const ON: f64 = 1e-9;

/// How near an edge that goes through a pole comes to it, against the radius.
const THROUGH: f64 = 1e-6;

/// Whether an edge goes through a pole between its corners.
fn passes(
    curve: &NativeCurve,
    trim: &NativeTrim,
    far: impl Fn(V) -> f64,
    dec: &mut Decider,
) -> Result<bool, Error> {
    let curve = curve.binary64();
    dec.charge_work(curve.work() * trim.samples.len() as u64)?;
    let at = |t: f64| far(curve.evaluate([t, 0.0]).0);
    let times: Vec<f64> = (trim.samples.iter())
        .map(|sample| sample.curve.parameters[0])
        .collect();
    let nearest =
        (1..times.len().saturating_sub(1)).min_by(|&i, &j| at(times[i]).total_cmp(&at(times[j])));
    let Some(nearest) = nearest else {
        return Ok(false);
    };
    let (mut low, mut high) = (times[nearest - 1], times[nearest + 1]);
    const STEPS: u8 = 64;
    dec.charge_work(2 * u64::from(STEPS) * curve.work())?;
    for _ in 0..STEPS {
        let third = (high - low) / 3.0;
        if at(low + third) < at(high - third) {
            high -= third;
        } else {
            low += third;
        }
    }
    let ends = at(times[0]).min(at(times[times.len() - 1]));
    Ok(at(0.5 * (low + high)) < THROUGH && ends > BESIDE)
}

/// The surface to write a face on in place of its own, where that is a ball to be turned.
pub(super) fn turned(
    builder: &mut Builder<'_>,
    import: &TolerantImport,
    body: &TolerantBody,
    face: &TolerantFace,
    trims: &BTreeMap<&str, Vec<&NativeTrim>>,
    dec: &mut Decider,
) -> Result<Option<u64>, Error> {
    let Some(source) = builder.source_surface(&face.name, dec)? else {
        return Ok(None);
    };
    let Some(surface) = import.native_surface(source) else {
        return Ok(None);
    };
    let Some((centre, radius, axis)) = surface.ball() else {
        return Ok(None);
    };
    let uses = face.loops.iter().flat_map(|boundary| &boundary.edges);
    // The point where the surface closes is no edge of the file.
    let mut edges: Vec<usize> = (uses.map(|usage| usage.edge))
        .filter(|&edge| !body.edges[edge].degenerate)
        .collect();
    let count = edges.len();
    edges.sort_unstable();
    edges.dedup();
    // A seam follows the axis that the file has.
    if edges.len() < count {
        return Ok(None);
    }
    let out = |place: V| scaled(sub(place, centre), 1.0 / radius);
    let from = |place: V, axis: V| length(sub(place, axis)).min(length(add(place, axis)));
    let corners = edges.iter().flat_map(|&edge| body.edges[edge].vertices);
    let beside = corners.map(|corner| {
        let point = &body.vertices[corner].source.point;
        from(out(point.each_ref().map(Rational::to_f64_nearest)), axis)
    });
    let beside = beside.into_iter().any(|far| far > ON && far < BESIDE);
    let mut through = false;
    for &edge in edges.iter().filter(|_| !beside) {
        let Some(curve) = body.edges[edge].source_curve(builder.parsed, dec)? else {
            continue;
        };
        let own = trims.get(body.edges[edge].name.as_str());
        let own = own.and_then(|own| own.iter().find(|trim| trim.face == face.name));
        if let (Some(curve), Some(trim)) = (import.native_curve(curve), own) {
            let far = |place: V| from(out(place), axis);
            through = through || passes(curve, trim, far, dec)?;
        }
    }
    if !beside && !through {
        return Ok(None);
    }
    let mut places = Vec::new();
    for &edge in &edges {
        let own = trims.get(body.edges[edge].name.as_str()).into_iter();
        for trim in own.flatten().filter(|trim| trim.face == face.name) {
            for sample in &trim.samples {
                let location = surface.location(sample.surface.parameters)?;
                places.push(out(surface.sample(location, dec)?.point_mm));
            }
        }
    }
    let least = (0..3).min_by(|&i, &j| axis[i].abs().total_cmp(&axis[j].abs()));
    let mut aside = [0.0; 3];
    aside[least.expect("three")] = 1.0;
    let Some(x) = unit(cross(axis, aside)) else {
        return Ok(None);
    };
    let y = cross(axis, x);
    let steps = [-1.0, 0.0, 1.0];
    let ways = steps.iter().flat_map(|&a| {
        let along = move |b: f64, c: f64| add(add(scaled(x, a), scaled(y, b)), scaled(axis, c));
        steps
            .iter()
            .flat_map(move |&b| [along(b, 0.0), along(b, 1.0)])
    });
    let clear = |way: V| {
        places
            .iter()
            .map(|place| from(*place, way))
            .fold(2.0, f64::min)
    };
    let best = ways
        .filter_map(unit)
        .filter(|way| from(*way, axis) > 0.5)
        .max_by(|a, b| clear(*a).total_cmp(&clear(*b)));
    let Some(way) = best else {
        return Ok(None);
    };
    let exact = |v: V| -> Option<Vec3> {
        let [x, y, z] = v.map(Rational::from_f64_exact);
        Some([x?, y?, z?])
    };
    // Right-angled to the last digit there is.
    let across = unit(sub(axis, scaled(way, dot(axis, way))));
    let (Some(origin), Some(axis), Some(ref_dir), Some(radius)) = (
        exact(centre),
        exact(way),
        across.and_then(exact),
        Rational::from_f64_exact(radius),
    ) else {
        return Ok(None);
    };
    let scale = &import.source.mm_per_unit;
    let frame = Placement {
        origin,
        axis,
        ref_dir,
    };
    let frame = builder.placement(&frame, scale)?;
    let radius = decimal(&(&radius / scale))?;
    let ball = vec![text(""), reference_to(frame), radius];
    Ok(Some(builder.add("SPHERICAL_SURFACE", ball)?))
}
