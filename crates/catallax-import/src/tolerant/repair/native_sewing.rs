//! Native sewing uses measured finite samples, never an exact-image claim.
use super::super::native::{NativeSample, sample_station};
use super::super::plain::{Meter, PlainReader};
use super::{sewing, *};
use crate::geometry_source::{AngleUnit, ParsedStep, Topology};

const STATIONS: usize = 16;
type Samples = [NativeSample; STATIONS + 1];

/// A file, and how to read its lengths and angles.
#[derive(Clone, Copy)]
pub(crate) struct Source<'a> {
    pub parsed: &'a ParsedStep,
    pub scale: &'a Rational,
    pub angles: &'a AngleUnit,
}
fn norm(point: &[f64; 3]) -> f64 {
    point.iter().copied().fold(0.0, libm::hypot)
}
fn distance(a: &[f64; 3], b: &[f64; 3]) -> f64 {
    (0..3).fold(0.0, |result, axis| libm::hypot(result, a[axis] - b[axis]))
}
fn point(value: &Vec3) -> Result<[f64; 3], Error> {
    let point = value.each_ref().map(Rational::to_f64_nearest);
    if point.iter().all(|coordinate| coordinate.is_finite()) {
        Ok(point)
    } else {
        Err(failure(
            "import.native-sampling-range",
            "source coordinate exceeds binary64 sampling range",
        ))
    }
}

fn sample_edge(
    reader: &mut PlainReader<'_>,
    body: &Draft,
    edge_index: usize,
    dec: &mut Decider,
) -> Result<Samples, Error> {
    let edge = &body.edges[edge_index];
    let endpoints = [
        point(&body.vertices[edge.vertices[0]].source.point)?,
        point(&body.vertices[edge.vertices[1]].source.point)?,
    ];
    if let Some(entity) = edge.source_curve(reader.source(), dec)? {
        let curve = reader.curve(entity, dec)?.ok_or_else(|| {
            failure(
                "import.tolerant-broken-geometry",
                "the curve has no form that can be evaluated",
            )
        })?;
        let closed = edge.vertices[0] == edge.vertices[1];
        if closed && curve.period().is_none() && curve.limits().is_none() {
            return Err(failure(
                "import.tolerant-broken-geometry",
                "closed edge has no finite or periodic source curve domain",
            ));
        }
        let mut meter = Meter::default();
        let ends = endpoints.map(|point| curve.project(point, &mut meter));
        let range = curve.finite_range(ends, edge.curve_same_sense, closed, &mut meter);
        let samples: Samples = std::array::from_fn(|station| {
            let t = sample_station(range, station, STATIONS);
            let (point_mm, uncertainty_mm) = curve.point(t, &mut meter);
            NativeSample {
                point_mm,
                uncertainty_mm,
            }
        });
        meter.charge(dec)?;
        if (samples.iter()).any(|at| !(norm(&at.point_mm) + at.uncertainty_mm).is_finite()) {
            return Err(failure(
                "import.tolerant-broken-geometry",
                "source carrier sample has non-finite coordinates",
            ));
        }
        let [first, .., last] = samples;
        if closed {
            let gap = distance(&first.point_mm, &last.point_mm)
                + first.uncertainty_mm
                + last.uncertainty_mm;
            if gap > body.options.initial_mm.to_f64_nearest() {
                return Err(failure(
                    "import.tolerant-broken-topology",
                    "finite self-loop source curve has distinct endpoints",
                ));
            }
        }
        return Ok(samples);
    }
    let Curve::Line(origin, direction) = &edge.curve else {
        return Err(failure(
            "import.tolerant-broken-reference",
            "free boundary has no source curve",
        ));
    };
    let origin = point(origin)?;
    let direction = point(direction)?;
    let length: f64 = direction.iter().map(|value| value * value).sum();
    if length <= 0.0 || !length.is_finite() {
        return Err(failure(
            "import.native-sampling-range",
            "source line has no finite sampled direction",
        ));
    }
    let parameters = endpoints.map(|point| {
        (0..3)
            .map(|axis| (point[axis] - origin[axis]) * direction[axis])
            .sum::<f64>()
            / length
    });
    let sample = |station: usize| {
        let parameter =
            parameters[0] + station as f64 / STATIONS as f64 * (parameters[1] - parameters[0]);
        let position = std::array::from_fn(|axis| origin[axis] + parameter * direction[axis]);
        NativeSample {
            point_mm: position,
            uncertainty_mm: 16.0 * f64::EPSILON * norm(&position),
        }
    };
    let first = sample(0);
    let mut samples = [first; STATIONS + 1];
    for (station, value) in samples.iter_mut().enumerate().skip(1) {
        dec.charge_work(1)?;
        *value = sample(station);
    }
    Ok(samples)
}

/// Whether two points are farther apart than `cap` in one coordinate, by more than
/// binary64 can be off.
fn plainly_apart(a: &crate::Vec3, b: &crate::Vec3, cap: f64) -> bool {
    (0..3).any(|i| {
        let (a, b) = (a[i].to_f64_nearest(), b[i].to_f64_nearest());
        (a - b).abs() > cap + 1e-12 * (cap + a.abs() + b.abs())
    })
}

pub(super) fn sew(
    body: &mut Draft,
    reader: &mut PlainReader<'_>,
    plan: &mut Plan,
    dec: &mut Decider,
) -> Result<(), Error> {
    let mut samples = BTreeMap::<usize, Samples>::new();
    let join_shells = !body.declared_solid;
    sewing::sew_with(body, plan, dec, true, join_shells, |body, a, b, dec| {
        let cap = body.options.maximum_mm.to_f64_nearest();
        let cap_squared = arithmetic(&body.options.maximum_mm, &body.options.maximum_mm, '*', dec)?;
        let left = &body.edges[a];
        let right = &body.edges[b];
        let mut result = None;
        for reversed in [false, true] {
            let mut gaps = [Rational::zero(), Rational::zero()];
            let mut endpoints_fit = true;
            for endpoint in 0..2 {
                let other = if reversed { 1 - endpoint } else { endpoint };
                let from = &body.vertices[left.vertices[endpoint]].source.point;
                let to = &body.vertices[right.vertices[other]].source.point;
                dec.charge_work(1)?;
                if plainly_apart(from, to, cap) {
                    endpoints_fit = false;
                    break;
                }
                gaps[endpoint] = distance_squared(from, to, dec)?;
                if compare(&gaps[endpoint], &cap_squared, dec)?.is_gt() {
                    endpoints_fit = false;
                    break;
                }
            }
            if !endpoints_fit {
                continue;
            }
            // An edge that cannot be sampled is sewn to nothing: what is broken about
            // it is refused where its faces are fitted.
            for edge in [a, b] {
                if let std::collections::btree_map::Entry::Vacant(entry) = samples.entry(edge) {
                    match sample_edge(reader, body, edge, dec) {
                        Ok(sampled) => entry.insert(sampled),
                        Err(error) if super::super::native::control(&error) => return Err(error),
                        Err(_) => return Ok(None),
                    };
                }
            }
            let first = &samples[&a];
            let second = &samples[&b];
            let mut maximum: f64 = 0.0;
            for station in 0..=STATIONS {
                dec.charge_work(1)?;
                let other = if reversed {
                    STATIONS - station
                } else {
                    station
                };
                let residual = distance(&first[station].point_mm, &second[other].point_mm);
                maximum = maximum.max(
                    residual
                        + first[station].uncertainty_mm
                        + second[other].uncertainty_mm
                        + 16.0 * f64::EPSILON * residual.max(1.0),
                );
            }
            let maximum = Rational::from_f64_exact(maximum).ok_or_else(|| {
                failure(
                    "import.native-sampling-range",
                    "nonfinite native sew residual",
                )
            })?;
            if compare(&maximum, &body.options.maximum_mm, dec)?.is_gt() {
                continue;
            }
            if result.is_some() {
                return Ok(None);
            }
            result = Some(sewing::Match {
                leaves_nothing: all_there_is(body, reader, &mut samples, [a, b], cap, dec)?,
                other: b,
                reversed,
                gaps,
                check: "17-finite-native-curve-sample-correspondence",
                maximum_sample_mm: Some(maximum),
            });
        }
        Ok(result)
    })?;
    if join_shells {
        merge_shells(body, plan, dec)?;
    }
    Ok(())
}

/// Whether two sides of a face, and others that are no more than points, are all that
/// bound it on a surface that does not close. Sewn together the two would leave the
/// face nothing: it is a sliver thinner than the gap that may be closed, as small files
/// have them. A face of two sides only is welded to no area, and is left out of a
/// drawing but for its edge.
fn all_there_is(
    body: &Draft,
    reader: &mut PlainReader<'_>,
    samples: &mut BTreeMap<usize, Samples>,
    pair: [usize; 2],
    cap: f64,
    dec: &mut Decider,
) -> Result<bool, Error> {
    let faces = body.shells.iter().flat_map(|shell| &shell.faces);
    let mut around = faces.filter_map(|face| {
        face.loops.iter().find_map(|ring| {
            let holds = |edge| ring.edges.iter().any(|coedge| coedge.edge == edge);
            pair.into_iter().all(holds).then_some((face, ring))
        })
    });
    let Some((face, ring)) = around.next() else {
        return Ok(false);
    };
    if ring.edges.len() <= pair.len() {
        return Ok(false);
    }
    for coedge in &ring.edges {
        dec.charge_work(1)?;
        if pair.contains(&coedge.edge) {
            continue;
        }
        if let std::collections::btree_map::Entry::Vacant(entry) = samples.entry(coedge.edge) {
            match sample_edge(reader, body, coedge.edge, dec) {
                Ok(sampled) => entry.insert(sampled),
                Err(error) if super::super::native::control(&error) => return Err(error),
                Err(_) => return Ok(false),
            };
        }
        let [first, ..] = samples[&coedge.edge];
        let long = samples[&coedge.edge]
            .iter()
            .any(|at| distance(&first.point_mm, &at.point_mm) > cap);
        if long {
            return Ok(false);
        }
    }
    let entity = face.name.strip_prefix('#').and_then(|id| id.parse().ok());
    let surface = match entity {
        Some(entity) => match reader.source().topology(entity, dec)? {
            Topology::Face {
                surface: Some(surface),
                ..
            } => reader.surface(surface, dec)?,
            _ => None,
        },
        None => None,
    };
    let Some(surface) = surface else {
        return Ok(false);
    };
    let mut meter = Meter::default();
    let round = surface.periods().iter().any(Option::is_some)
        || surface.closes(&mut meter)[..].contains(&true);
    meter.charge(dec)?;
    Ok(!round)
}

fn merge_shells(body: &mut Draft, plan: &mut Plan, dec: &mut Decider) -> Result<(), Error> {
    fn root(parents: &[usize], mut value: usize) -> usize {
        while parents[value] != value {
            catallax_numbers::tick();
            value = parents[value];
        }
        value
    }
    let uses = usage(body, dec)?;
    let mut parents: Vec<_> = (0..body.shells.len()).collect();
    for edge in &uses {
        if let [a, b] = edge.as_slice() {
            let a = root(&parents, a.shell);
            let b = root(&parents, b.shell);
            if a != b {
                parents[a.max(b)] = a.min(b);
            }
        }
    }
    if parents
        .iter()
        .enumerate()
        .all(|(index, &parent)| index == parent)
    {
        return Ok(());
    }
    let mut combined = BTreeMap::<usize, (DraftShell, Vec<String>)>::new();
    for (index, shell) in std::mem::take(&mut body.shells).into_iter().enumerate() {
        dec.charge_work(shell.faces.len() as u64 + 1)?;
        let parent = root(&parents, index);
        match combined.entry(parent) {
            std::collections::btree_map::Entry::Vacant(entry) => {
                let name = shell.name.clone();
                entry.insert((shell, vec![name]));
            }
            std::collections::btree_map::Entry::Occupied(mut entry) => {
                entry.get_mut().1.push(shell.name);
                entry.get_mut().0.faces.extend(shell.faces);
            }
        }
    }
    for (_, (shell, names)) in combined {
        if names.len() > 1 {
            plan.changes.push(Change::ShellsSewn {
                body: body.name.clone(),
                source_shells: names,
                retained_shell: shell.name.clone(),
            });
        }
        body.shells.push(shell);
    }
    Ok(())
}
