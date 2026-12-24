//! The faces of both bodies cut along the curves they share: each face as
//! its regions, and each region as inside or outside the other body.

use std::collections::{BTreeMap, BTreeSet};

use catallax_numbers::{Decider, Refusal};
use catallax_shapes::Curve;
use catallax_topology::Sense;

use super::geometry::{FLATTEST, Implicit, V, cross, distance, dot, mul, norm, number, point64};
use super::operand::Operand;
use super::section::Chord;
use super::{Settings, Side, Vertices, refuse};

/// One edge of the result before it is built: a piece of an edge of one of
/// the bodies, or a segment of a shared curve.
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Debug)]
pub(super) enum Rail {
    Piece {
        side: Side,
        edge: usize,
        piece: usize,
    },
    Chord {
        chord: usize,
        segment: usize,
    },
}

/// A rail travelled one way.
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Debug)]
pub(super) struct Dart {
    pub rail: Rail,
    pub forward: bool,
}

/// Where each edge of both bodies is cut: the parameter and the vertex of
/// every crossing, in order from the edge's first vertex to its second.
pub(super) struct Cuts(pub [Vec<Vec<(f64, usize)>>; 2]);

impl Cuts {
    pub(super) fn pieces(&self, side: Side, edge: usize) -> usize {
        self.0[side as usize][edge].len() + 1
    }

    /// The two vertices of a piece, in the edge's own direction.
    pub(super) fn ends(
        &self,
        operands: [&Operand; 2],
        vertices: &Vertices,
        side: Side,
        edge: usize,
        piece: usize,
    ) -> [usize; 2] {
        let cuts = &self.0[side as usize][edge];
        let ends = operands[side as usize].edges[edge].ends;
        [
            if piece == 0 {
                vertices.of(side, ends[0])
            } else {
                cuts[piece - 1].1
            },
            if piece == cuts.len() {
                vertices.of(side, ends[1])
            } else {
                cuts[piece].1
            },
        ]
    }

    /// The parameters of a piece's two ends, in the edge's own direction.
    pub(super) fn range(
        &self,
        operands: [&Operand; 2],
        side: Side,
        edge: usize,
        piece: usize,
    ) -> [f64; 2] {
        let cuts = &self.0[side as usize][edge];
        let range = operands[side as usize].edges[edge].range;
        [
            if piece == 0 {
                range[0]
            } else {
                cuts[piece - 1].0
            },
            if piece == cuts.len() {
                range[1]
            } else {
                cuts[piece].0
            },
        ]
    }
}

/// A connected part of a face of one body that the other body's boundary
/// does not cross.
pub(super) struct Region {
    pub side: Side,
    pub face: usize,
    /// The outer boundary first, then the holes.
    pub loops: Vec<Vec<Dart>>,
    /// Whether the region is inside the other body, once that is known.
    pub inside: Option<bool>,
    /// Whether the region lies in a face of the other body: a face of the
    /// tool that stands on a face of the target, or the part of that face
    /// under it. Such a region is on neither side, and is never kept.
    pub coincident: bool,
}

/// Points along a dart from its start, its end left out.
pub(super) fn dart_points(
    operands: [&Operand; 2],
    cuts: &Cuts,
    chords: &[Chord],
    dart: Dart,
) -> Vec<V> {
    match dart.rail {
        Rail::Piece { side, edge, piece } => {
            let [mut from, mut to] = cuts.range(operands, side, edge, piece);
            if !dart.forward {
                std::mem::swap(&mut from, &mut to);
            }
            let path = &operands[side as usize].edges[edge].path;
            let count = match path {
                super::geometry::Path::Line { .. } => 1,
                _ => 12,
            };
            (0..count)
                .map(|i| path.point(from + (to - from) * i as f64 / count as f64))
                .collect()
        }
        Rail::Chord { chord, segment } => {
            let samples = &chords[chord].segments[segment].samples;
            if dart.forward {
                samples[..samples.len() - 1].to_vec()
            } else {
                samples[1..].iter().rev().copied().collect()
            }
        }
    }
}

/// A cycle of darts as a closed polygon in the chart of its face.
#[allow(clippy::too_many_arguments)]
fn outline(
    operands: [&Operand; 2],
    cuts: &Cuts,
    chords: &[Chord],
    side: Side,
    face: usize,
    cycle: &[Dart],
    settings: &Settings,
    dec: &mut Decider,
) -> Result<Vec<[f64; 2]>, Refusal> {
    let operand = operands[side as usize];
    let (periodic, middle) = operand.turn(face);
    let mut polygon: Vec<[f64; 2]> = Vec::new();
    // At the apex of a cone the first parameter is whatever it is on the
    // line that arrives there, and then on the line that leaves.
    let mut leaving = false;
    let mut starts_at_apex = false;
    for dart in cycle {
        for p in dart_points(operands, cuts, chords, *dart) {
            if operand.faces[face].at_apex(p) {
                match polygon.last() {
                    Some(last) => polygon.push([last[0], 0.0]),
                    None => starts_at_apex = true,
                }
                leaving = true;
                continue;
            }
            let mut q = operand.chart_point(face, p, &settings.tolerance, dec)?;
            // A periodic parameter follows on from the point before it. Past
            // an apex there is nothing to follow, and the point is already in
            // the turn of the face's boundary.
            if let Some(last) = polygon.last().filter(|_| !leaving) {
                for axis in 0..2 {
                    if periodic[axis] {
                        let turns = ((last[axis] - q[axis]) / std::f64::consts::TAU).round();
                        q[axis] += turns * std::f64::consts::TAU;
                    }
                }
            }
            if std::mem::take(&mut leaving) {
                polygon.push([q[0], 0.0]);
            }
            polygon.push(q);
        }
    }
    if starts_at_apex && let Some(last) = polygon.last() {
        polygon.push([last[0], 0.0]);
    }
    if leaving && let Some(first) = polygon.first() {
        polygon.push([first[0], 0.0]);
    }
    // The cycle as a whole is in the turn of the face's boundary.
    for axis in 0..2 {
        if periodic[axis] && !polygon.is_empty() {
            let mean = polygon.iter().map(|q| q[axis]).sum::<f64>() / polygon.len() as f64;
            let turns = ((middle[axis] - mean) / std::f64::consts::TAU).round();
            for q in &mut polygon {
                q[axis] += turns * std::f64::consts::TAU;
            }
        }
    }
    Ok(polygon)
}

fn polygon_sides(polygon: &[[f64; 2]]) -> impl Iterator<Item = ([f64; 2], [f64; 2])> + '_ {
    polygon
        .iter()
        .copied()
        .zip(polygon.iter().copied().cycle().skip(1))
}

/// Twice the signed area of a polygon.
fn area(polygon: &[[f64; 2]]) -> f64 {
    polygon_sides(polygon)
        .map(|(a, b)| a[0] * b[1] - b[0] * a[1])
        .sum()
}

/// The signed turns of a polygon round a point.
fn turns(polygon: &[[f64; 2]], q: [f64; 2]) -> i64 {
    let mut winding = super::geometry::Winding::round(q);
    for (a, b) in polygon_sides(polygon) {
        winding.chord(a, b);
    }
    winding.turns()
}

fn cycle_circle(
    operands: [&Operand; 2],
    chords: &[Chord],
    cycle: &[Dart],
    floor: f64,
    dec: &Decider,
) -> Result<Option<(V, [f64; 2])>, Refusal> {
    let curve = |dart: &Dart| match dart.rail {
        Rail::Piece { side, edge, .. } => &operands[side as usize].edges[edge].curve,
        Rail::Chord { chord, segment } => &chords[chord].segments[segment].curve,
    };
    let first = curve(&cycle[0]);
    let Curve::Circle(circle) = first else {
        return Ok(None);
    };
    let centre = point64(&circle.center, dec)?;
    let radius = number(&circle.radius_sq.sqrt(), dec)?;
    let mut slack: f64 = 0.0;
    for dart in &cycle[1..] {
        let next = curve(dart);
        if first.same_definition(next) {
            continue;
        }
        let Curve::Circle(other) = next else {
            return Ok(None);
        };
        slack = slack.max(
            distance(centre, point64(&other.center, dec)?)
                + (radius - number(&other.radius_sq.sqrt(), dec)?).abs(),
        );
        if slack > floor {
            return Ok(None);
        }
    }
    Ok(Some((centre, [radius - slack, radius + slack])))
}

/// Cuts every face of both bodies into its regions and says, for each
/// region a shared curve bounds, whether it is inside the other body.
///
/// `imprints` gives, for a face of the target, the faces of the tool that
/// lie in it and take their part of it away: the boundary of each becomes a
/// hole of the target's face, and the part inside it a region of its own
/// that is marked as lying in the tool's face. `lying` names every face of
/// the tool that lies in a face of the target.
#[allow(clippy::too_many_arguments)]
pub(super) fn regions(
    operands: [&Operand; 2],
    cuts: &Cuts,
    chords: &[Chord],
    imprints: &BTreeMap<usize, Vec<usize>>,
    lying: &BTreeSet<usize>,
    resting: &mut BTreeSet<Rail>,
    vertices: &Vertices,
    settings: &Settings,
    dec: &mut Decider,
) -> Result<Vec<Region>, Refusal> {
    let broken = |operand: &Operand, face: usize, why: &str| {
        refuse(
            "boolean.tolerant-section",
            format!("face {}: {why}", operand.faces[face].key),
        )
    };
    let mut found = Vec::new();
    let mut by_ruling = BTreeMap::new();
    let mut aliases = BTreeMap::new();
    for (index, chord) in chords.iter().enumerate() {
        let from = chord.chain[0];
        let to = *chord.chain.last().expect("a section has ends");
        for side in [Side::Target, Side::Tool] {
            let Some(edge) = chord.rulings[side as usize] else {
                continue;
            };
            let (piece, forward) = (0..cuts.pieces(side, edge))
                .find_map(|piece| {
                    let ends = cuts.ends(operands, vertices, side, edge, piece);
                    if ends == [from, to] {
                        Some((piece, true))
                    } else if ends == [to, from] {
                        Some((piece, false))
                    } else {
                        None
                    }
                })
                .ok_or_else(|| {
                    broken(
                        operands[side as usize],
                        chord.faces[side as usize],
                        "a section does not match its chart ruling",
                    )
                })?;
            let rail = Rail::Piece { side, edge, piece };
            resting.insert(rail);
            aliases.entry(index).or_insert(Dart { rail, forward });
            by_ruling.insert(rail, (index, forward));
        }
    }
    for side in [Side::Target, Side::Tool] {
        let operand = operands[side as usize];
        let mut by_face: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
        for (index, chord) in chords.iter().enumerate() {
            if let Some(edge) = chord.rulings[side as usize] {
                for &(face, ..) in &operand.edges[edge].uses {
                    by_face.entry(face).or_default();
                }
                continue;
            }
            by_face
                .entry(chord.faces[side as usize])
                .or_default()
                .push(index);
        }
        for (face, operand_face) in operand.faces.iter().enumerate() {
            dec.charge_work(1)?;
            // The boundary as darts, loop by loop, with the use each is of.
            let mut boundary: Vec<Vec<(Dart, usize, bool)>> = Vec::new();
            for uses in &operand_face.loops {
                let mut darts = Vec::new();
                for (place, (edge, sense)) in uses.iter().enumerate() {
                    let count = cuts.pieces(side, *edge);
                    for k in 0..count {
                        let (piece, forward) = if *sense == Sense::Same {
                            (k, true)
                        } else {
                            (count - 1 - k, false)
                        };
                        darts.push((
                            Dart {
                                rail: Rail::Piece {
                                    side,
                                    edge: *edge,
                                    piece,
                                },
                                forward,
                            },
                            place,
                            k + 1 == count,
                        ));
                    }
                }
                boundary.push(darts);
            }
            let imprinted: &[usize] = match (side, imprints.get(&face)) {
                (Side::Target, Some(faces)) => faces,
                _ => &[],
            };
            let none = Vec::new();
            let own = match by_face.get(&face) {
                Some(own) => own,
                None if !imprinted.is_empty() => &none,
                None => {
                    found.push(Region {
                        side,
                        face,
                        loops: boundary
                            .into_iter()
                            .map(|darts| darts.into_iter().map(|(dart, _, _)| dart).collect())
                            .collect(),
                        inside: None,
                        coincident: side == Side::Tool && lying.contains(&face),
                    });
                    continue;
                }
            };
            // The chord ends on this face's boundary by loop, use and
            // vertex, and the chord ends inside the face by vertex.
            let mut attached: BTreeMap<(usize, usize, usize), (Dart, Dart)> = BTreeMap::new();
            let mut interior: BTreeMap<usize, Vec<(Dart, Dart)>> = BTreeMap::new();
            let mut next: BTreeMap<Dart, Dart> = BTreeMap::new();
            for chord in own {
                let segments = chords[*chord].segments.len();
                let dart = |segment: usize, forward: bool| {
                    if let Some(alias) = aliases.get(chord) {
                        Dart {
                            rail: alias.rail,
                            forward: alias.forward == forward,
                        }
                    } else {
                        Dart {
                            rail: Rail::Chord {
                                chord: *chord,
                                segment,
                            },
                            forward,
                        }
                    }
                };
                for segment in 0..segments {
                    if segment + 1 < segments {
                        next.insert(dart(segment, true), dart(segment + 1, true));
                        next.insert(dart(segment + 1, false), dart(segment, false));
                    }
                }
                let chain = &chords[*chord].chain;
                let Some(chord_ends) = chords[*chord].ends else {
                    // A closed curve runs on from its last segment to its
                    // first.
                    next.insert(dart(segments - 1, true), dart(0, true));
                    next.insert(dart(0, false), dart(segments - 1, false));
                    continue;
                };
                // At each end: the dart that arrives there and the one that
                // leaves from it.
                let at_ends = [
                    (chain[0], dart(0, false), dart(0, true)),
                    (
                        chain[chain.len() - 1],
                        dart(segments - 1, true),
                        dart(segments - 1, false),
                    ),
                ];
                for (end, (vertex, arriving, leaving)) in at_ends.into_iter().enumerate() {
                    if let Some((boundary, place)) = chord_ends[end][side as usize] {
                        if attached
                            .insert((boundary, place, vertex), (arriving, leaving))
                            .is_some()
                        {
                            return Err(broken(
                                operand,
                                face,
                                "two shared curves end at one crossing",
                            ));
                        }
                    } else {
                        interior
                            .entry(vertex)
                            .or_default()
                            .push((arriving, leaving));
                    }
                }
            }
            for (vertex, ends) in &interior {
                let [(first_in, first_out), (second_in, second_out)] = ends.as_slice() else {
                    return Err(broken(
                        operand,
                        face,
                        &format!(
                            "{} shared curves end at vertex {vertex} inside it",
                            ends.len()
                        ),
                    ));
                };
                next.insert(*first_in, *second_out);
                next.insert(*second_in, *first_out);
            }
            for (index, darts) in boundary.iter().enumerate() {
                for (i, (dart, place, last)) in darts.iter().enumerate() {
                    let following = darts[(i + 1) % darts.len()].0;
                    let Rail::Piece { edge, piece, .. } = dart.rail else {
                        unreachable!("a boundary dart is a piece of an edge");
                    };
                    let ends = cuts.ends(operands, vertices, side, edge, piece);
                    let head = if dart.forward { ends[1] } else { ends[0] };
                    let Some((arriving, leaving)) = attached.remove(&(index, *place, head)) else {
                        if *last || operand.edges[edge].chart_only {
                            next.insert(*dart, following);
                            continue;
                        }
                        return Err(broken(
                            operand,
                            face,
                            "a crossing on its boundary starts no shared curve",
                        ));
                    };
                    next.insert(*dart, leaving);
                    next.insert(arriving, following);
                }
            }
            if !attached.is_empty() {
                return Err(broken(
                    operand,
                    face,
                    "a shared curve ends at no crossing on its boundary",
                ));
            }
            // The cycles of the darts.
            let mut seen = BTreeSet::new();
            let mut cycles: Vec<Vec<Dart>> = Vec::new();
            for start in next.keys() {
                if seen.contains(start) {
                    continue;
                }
                let mut cycle = Vec::new();
                let mut dart = *start;
                loop {
                    if !seen.insert(dart) {
                        return Err(broken(operand, face, "its cut boundary does not close"));
                    }
                    cycle.push(dart);
                    dec.charge_work(1)?;
                    dart = *next
                        .get(&dart)
                        .ok_or_else(|| broken(operand, face, "its cut boundary does not close"))?;
                    if dart == *start {
                        break;
                    }
                }
                cycles.push(cycle);
            }
            // The boundary of a tool face that lies in this face, both ways
            // round: one way it bounds the part of this face under the tool,
            // the other way it is a hole of the rest.
            for tool_face in imprinted {
                let [uses] = operands[1].faces[*tool_face].loops.as_slice() else {
                    return Err(broken(
                        operand,
                        face,
                        "a tool face that lies in it has several loops",
                    ));
                };
                let mut cycle = Vec::with_capacity(uses.len());
                for (edge, sense) in uses {
                    if cuts.pieces(Side::Tool, *edge) != 1 {
                        return Err(broken(
                            operand,
                            face,
                            "a tool edge that lies in it is crossed",
                        ));
                    }
                    cycle.push(Dart {
                        rail: Rail::Piece {
                            side: Side::Tool,
                            edge: *edge,
                            piece: 0,
                        },
                        forward: *sense == Sense::Same,
                    });
                }
                let mut back: Vec<Dart> = cycle
                    .iter()
                    .rev()
                    .map(|dart| Dart {
                        rail: dart.rail,
                        forward: !dart.forward,
                    })
                    .collect();
                cycles.push(std::mem::take(&mut cycle));
                cycles.push(std::mem::take(&mut back));
            }
            // A cycle that turns the way the face's outer boundary does is
            // the outer boundary of a region; any other is a hole.
            let first: Vec<Dart> = boundary[0].iter().map(|(dart, _, _)| *dart).collect();
            let reference = area(&outline(
                operands, cuts, chords, side, face, &first, settings, dec,
            )?);
            let mut outers = Vec::new();
            let mut holes = Vec::new();
            for cycle in cycles {
                let polygon = outline(operands, cuts, chords, side, face, &cycle, settings, dec)?;
                let size = area(&polygon);
                if size == 0.0 || reference == 0.0 {
                    return Err(broken(
                        operand,
                        face,
                        "a part of it has no area in its chart",
                    ));
                }
                let circle = if matches!(operand_face.implicit, Some(Implicit::Plane { .. })) {
                    // The circle a cycle is, with its centre in the chart. A
                    // plane's chart keeps lengths, so the circle is one
                    // there too.
                    match cycle_circle(operands, chords, &cycle, settings.floor, dec)? {
                        Some((centre, radii)) => {
                            let flat =
                                operand.chart_point(face, centre, &settings.tolerance, dec)?;
                            (turns(&polygon, flat) != 0).then_some((centre, radii, flat))
                        }
                        None => None,
                    }
                } else {
                    None
                };
                if (size > 0.0) == (reference > 0.0) {
                    let size = circle.map_or(size.abs(), |(_, [radius, _], _)| {
                        std::f64::consts::TAU * radius * radius
                    });
                    outers.push((cycle, polygon, size, Vec::new(), circle));
                } else {
                    holes.push((cycle, polygon, circle));
                }
            }
            if std::env::var_os("BORE_DEBUG").is_some() {
                for (cycle, polygon, size, _, circle) in &outers {
                    eprintln!(
                        "DEBUG rails {}",
                        cycle
                            .iter()
                            .map(|d| match d.rail {
                                Rail::Piece { side, edge, piece } => format!(
                                    "{}#{piece}{}",
                                    operands[side as usize].edges[edge].key,
                                    if d.forward { "+" } else { "-" }
                                ),
                                Rail::Chord { chord, segment } => format!(
                                    "c{chord}/{segment}{}",
                                    if d.forward { "+" } else { "-" }
                                ),
                            })
                            .collect::<Vec<_>>()
                            .join(" ")
                    );
                    eprintln!(
                        "DEBUG outer {} {:?} size {size} n {} circle {circle:?} box {:?}",
                        operand_face.key,
                        cycle.len(),
                        polygon.len(),
                        polygon.iter().fold(
                            [[f64::INFINITY; 2], [f64::NEG_INFINITY; 2]],
                            |b, p| [
                                [b[0][0].min(p[0]), b[0][1].min(p[1])],
                                [b[1][0].max(p[0]), b[1][1].max(p[1])]
                            ]
                        )
                    );
                }
                for (cycle, polygon, circle) in &holes {
                    eprintln!(
                        "DEBUG rails {}",
                        cycle
                            .iter()
                            .map(|d| match d.rail {
                                Rail::Piece { side, edge, piece } => format!(
                                    "{}#{piece}{}",
                                    operands[side as usize].edges[edge].key,
                                    if d.forward { "+" } else { "-" }
                                ),
                                Rail::Chord { chord, segment } => format!(
                                    "c{chord}/{segment}{}",
                                    if d.forward { "+" } else { "-" }
                                ),
                            })
                            .collect::<Vec<_>>()
                            .join(" ")
                    );
                    eprintln!(
                        "DEBUG hole {} {:?} n {} circle {circle:?}",
                        operand_face.key,
                        cycle.len(),
                        polygon.len()
                    );
                }
            }
            let all_sides: Vec<_> = outers
                .iter()
                .map(|(_, polygon, _, _, _)| polygon)
                .chain(holes.iter().map(|(_, polygon, _)| polygon))
                .flat_map(|polygon| polygon_sides(polygon))
                .collect();
            for (cycle, polygon, circle) in holes {
                let mut probe = None;
                let mut widest = 0.0;
                for (a, b) in polygon_sides(&polygon) {
                    let delta = [b[0] - a[0], b[1] - a[1]];
                    let length = libm::hypot(delta[0], delta[1]);
                    if 0.001 * length <= widest {
                        continue;
                    }
                    let middle = [a[0] + 0.5 * delta[0], a[1] + 0.5 * delta[1]];
                    let mut clearance = 0.002 * length;
                    for &(p, q) in &all_sides {
                        dec.charge_work(1)?;
                        if (p, q) == (a, b) || (q, p) == (a, b) {
                            continue;
                        }
                        let d = [q[0] - p[0], q[1] - p[1]];
                        let offset = [middle[0] - p[0], middle[1] - p[1]];
                        let square = d[0] * d[0] + d[1] * d[1];
                        let at = if square == 0.0 {
                            0.0
                        } else {
                            ((offset[0] * d[0] + offset[1] * d[1]) / square).clamp(0.0, 1.0)
                        };
                        clearance = clearance
                            .min(libm::hypot(offset[0] - at * d[0], offset[1] - at * d[1]));
                    }
                    let step = 0.5 * clearance;
                    if step > widest {
                        let turn = step.copysign(reference) / length;
                        let q = [middle[0] - turn * delta[1], middle[1] + turn * delta[0]];
                        #[expect(
                            clippy::float_cmp,
                            reason = "detect an offset rounded back to the midpoint"
                        )]
                        if q != middle {
                            probe = Some(q);
                            widest = step;
                        }
                    }
                }
                let probe = probe
                    .ok_or_else(|| broken(operand, face, "a hole has no clear ownership probe"))?;
                let holder = outers
                    .iter_mut()
                    .filter(
                        |(_, outer, _, _, outer_circle)| match (circle, *outer_circle) {
                            (
                                Some((centre, [_, radius], _)),
                                Some((other_centre, [other_radius, _], _)),
                            ) => {
                                distance(centre, other_centre) + radius + settings.floor
                                    < other_radius
                            }
                            // A hole of straight sides in a round part: the
                            // probe is read against the circle itself. The
                            // part's polygon is inside the circle, and a
                            // small hole next to the rim is outside it.
                            (None, Some((_, [least, most], flat))) => {
                                let away = libm::hypot(probe[0] - flat[0], probe[1] - flat[1]);
                                if away + settings.floor < least {
                                    true
                                } else if away > most + settings.floor {
                                    false
                                } else {
                                    turns(outer, probe) != 0
                                }
                            }
                            _ => turns(outer, probe) != 0,
                        },
                    )
                    .min_by(|a, b| a.2.total_cmp(&b.2))
                    .ok_or_else(|| {
                        if std::env::var_os("BORE_DEBUG").is_some() {
                            eprintln!("DEBUG hole in no part: probe {probe:?} reference {reference} hole {polygon:?} cycle {cycle:?}");
                        }
                        broken(operand, face, "a hole of it lies in no part of it")
                    })?;
                holder.3.push(cycle);
            }
            for (outer, _, _, inner, _) in outers {
                let mut loops = vec![outer];
                loops.extend(inner);
                // Every shared curve on the region's boundary says which
                // side of the other body's face the region is on.
                let mut inside = None;
                for dart in loops.iter().flatten() {
                    let (chord, segment, forward) = match dart.rail {
                        Rail::Chord { chord, segment } => (chord, segment, dart.forward),
                        rail => match by_ruling.get(&rail) {
                            Some(&(chord, forward)) => (chord, 0, dart.forward == forward),
                            None => continue,
                        },
                    };
                    let (middle, mut travel) = chords[chord].segments[segment].middle();
                    if !forward {
                        travel = mul(travel, -1.0);
                    }
                    let other = operands[1 - side as usize];
                    let other_face = chords[chord].faces[1 - side as usize];
                    let (Some(normal), Some(across)) = (
                        operand.normal(face, middle),
                        other.normal(other_face, middle),
                    ) else {
                        return Err(broken(operand, face, "it has no normal on a shared curve"));
                    };
                    let left = cross(normal, travel);
                    let side_of = dot(left, across);
                    if side_of.abs() < FLATTEST * norm(left) {
                        return Err(refuse(
                            "boolean.tolerant-contact",
                            format!(
                                "faces {} and {} touch along the curve they share",
                                operand_face.key, other.faces[other_face].key
                            ),
                        ));
                    }
                    let here = side_of < 0.0;
                    if std::env::var_os("BORE_DEBUG").is_some() {
                        eprintln!(
                            "DEBUG side {} chord {chord}/{segment} other {} middle {middle:?} travel {travel:?} side_of {side_of:e} here {here}",
                            operand_face.key, other.faces[other_face].key
                        );
                    }
                    if inside.is_some_and(|known| known != here) {
                        return Err(broken(
                            operand,
                            face,
                            "its shared curves disagree on which side of the other body a part of it is",
                        ));
                    }
                    inside = Some(here);
                }
                // A part of a target face bounded by tool edges alone is the
                // part under a tool face that lies in it.
                let under = side == Side::Target
                    && loops[0].iter().all(|dart| {
                        matches!(
                            dart.rail,
                            Rail::Piece {
                                side: Side::Tool,
                                ..
                            }
                        )
                    });
                found.push(Region {
                    side,
                    face,
                    loops,
                    inside,
                    coincident: under || (side == Side::Tool && lying.contains(&face)),
                });
            }
        }
    }
    for dart in found
        .iter_mut()
        .flat_map(|region| region.loops.iter_mut().flatten())
    {
        if let Some(&(chord, forward)) = by_ruling.get(&dart.rail) {
            let alias = aliases[&chord];
            dart.rail = alias.rail;
            dart.forward = dart.forward == (forward == alias.forward);
        }
    }
    Ok(found)
}
