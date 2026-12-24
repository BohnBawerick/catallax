//! The kept regions of a cut written as a definition.
//!
//! A piece of an old edge keeps its curve and its copy on each old face. A
//! new edge gets its copy on each of its two faces from the binary64 reading
//! of that face's chart. Nothing here is checked: admission measures every
//! use once.

use std::collections::BTreeMap;

use catallax_numbers::{Ball, Decider, Rational, Refusal};
use catallax_recipe::Origin;
use catallax_shapes::{Curve, Surface};
use catallax_topology::{
    Sense,
    numerical::{
        CopyTag, NumericalDefinition, NumericalEdge, NumericalFace, NumericalNativeTrim,
        NumericalTrim, NumericalVertex,
    },
};

use super::geometry::{Path, V};
use super::operand::Operand;
use super::regions::{Cuts, Dart, Rail, Region, dart_points};
use super::section::Chord;
use super::{Settings, Side, Stock, Vertices, refuse};
use crate::numerical_embedding::CarriedUse;

/// Precision of a plane's parameters, in bits: what admission encloses at.
const BITS: u32 = 128;

type Uv = [Rational; 2];
type Origins = BTreeMap<String, Vec<Origin>>;

/// One use of an edge on a face of the result, in the order of its loop.
struct Use {
    dart: Dart,
    edge: usize,
    /// The copy taken over from the old face, in the edge's own direction.
    carried: Option<CarriedUse>,
    tag: CopyTag,
    native_tag: CopyTag,
    /// The u/v points it starts and ends at along the loop.
    ends: [Option<Uv>; 2],
}

fn approx(uv: &Uv) -> [f64; 2] {
    uv.each_ref().map(Rational::to_f64_nearest)
}

fn exact(uv: [f64; 2]) -> Result<Uv, Refusal> {
    let [Some(u), Some(v)] = uv.map(Rational::from_f64_exact) else {
        return Err(refuse(
            "boolean.tolerant-range",
            "a parameter is not finite",
        ));
    };
    Ok([u, v])
}

/// The tables of the result while it is written.
struct Tables<'a> {
    operands: [&'a Operand; 2],
    cuts: &'a Cuts,
    chords: &'a [Chord],
    vertices: &'a Vertices,
    key: &'a str,
    vertex_slots: BTreeMap<usize, usize>,
    edge_slots: BTreeMap<Rail, usize>,
    paths: BTreeMap<usize, Path>,
    made: NumericalDefinition,
}

impl Tables<'_> {
    fn vertex(&mut self, index: usize) -> usize {
        let (made, vertices, key) = (&mut self.made, self.vertices, self.key);
        *self.vertex_slots.entry(index).or_insert_with(|| {
            made.vertices.push(NumericalVertex {
                key: vertices.keys[index]
                    .clone()
                    .unwrap_or_else(|| format!("{key}/v{}", index - vertices.made_start)),
                position: vertices.position(index).clone(),
            });
            made.vertices.len() - 1
        })
    }

    fn edge(&mut self, rail: Rail, dec: &mut Decider) -> Result<usize, Refusal> {
        if let Some(slot) = self.edge_slots.get(&rail) {
            return Ok(*slot);
        }
        dec.charge_work(1)?;
        let key = self.key;
        let number = |value: f64| {
            Rational::from_f64_exact(value)
                .ok_or_else(|| refuse("boolean.tolerant-range", "a parameter is not finite"))
        };
        let (name, curve, ends, parameters) = match rail {
            Rail::Piece { side, edge, piece } => {
                let old = &self.operands[side as usize].edges[edge];
                let range = self.cuts.range(self.operands, side, edge, piece);
                let pieces = self.cuts.pieces(side, edge);
                (
                    match (side, pieces) {
                        (Side::Target, 1) => old.key.clone(),
                        (Side::Target, _) => format!("{}/{key}/{piece}", old.key),
                        (Side::Tool, 1) => format!("{key}/{}", old.key),
                        (Side::Tool, _) => format!("{key}/{}/{piece}", old.key),
                    },
                    old.curve.clone(),
                    self.cuts
                        .ends(self.operands, self.vertices, side, edge, piece),
                    [
                        if piece == 0 {
                            old.parameters[0].clone()
                        } else {
                            number(range[0])?
                        },
                        if piece + 1 == pieces {
                            old.parameters[1].clone()
                        } else {
                            number(range[1])?
                        },
                    ],
                )
            }
            Rail::Chord { chord, segment } => {
                let part = &self.chords[chord].segments[segment];
                let chain = &self.chords[chord].chain;
                let ends = [chain[segment], chain[segment + 1]];
                let parameters = match (&part.parameters, &part.curve) {
                    (Some(parameters), _) => parameters.clone(),
                    (None, Curve::Circle(circle)) => {
                        // The arc runs the way its circle does.
                        let circle = crate::numerical_embedding::Circle64::new(circle, dec)?;
                        let [from, mut to] =
                            ends.map(|end| circle.phase(self.vertices.points[end]));
                        while to <= from {
                            to += std::f64::consts::TAU;
                        }
                        [number(from)?, number(to)?]
                    }
                    _ => {
                        return Err(refuse(
                            "boolean.tolerant-section",
                            "a new edge has no parameters",
                        ));
                    }
                };
                (
                    format!("{key}/c{chord}/{segment}"),
                    part.curve.clone(),
                    ends,
                    parameters,
                )
            }
        };
        let path = Path::read(&curve, dec)?.ok_or_else(|| {
            refuse(
                "boolean.tolerant-curve",
                format!("edge {name} has a curve the cut cannot read"),
            )
        })?;
        let ends = ends.map(|end| self.vertex(end));
        let slot = self.made.edges.len();
        self.made.edges.push(NumericalEdge {
            key: name,
            curve,
            vertices: ends,
            parameters,
        });
        self.paths.insert(slot, path);
        self.edge_slots.insert(rail, slot);
        Ok(slot)
    }
}

/// Gives every use of a loop its two u/v points. A corner an old copy ends
/// at has that copy's value. The others follow along the loop from there, so
/// a loop stays in one turn of a periodic chart.
#[allow(clippy::too_many_arguments)]
fn corners(
    tables: &Tables<'_>,
    side: Side,
    face: usize,
    surface: &Surface,
    uses: &mut [Use],
    settings: &Settings,
    dec: &mut Decider,
) -> Result<(), Refusal> {
    let operand = tables.operands[side as usize];
    let operand_face = &operand.faces[face];
    let count = uses.len();
    let vertex = |use_: &Use, end: usize| {
        let edge = &tables.made.edges[use_.edge];
        edge.vertices[if use_.dart.forward { end } else { 1 - end }]
    };
    let position = |index: usize| -> V {
        tables.made.vertices[index]
            .position
            .each_ref()
            .map(Rational::to_f64_nearest)
    };
    for i in 0..count {
        let next = (i + 1) % count;
        match (uses[i].ends[1].clone(), uses[next].ends[0].clone()) {
            (Some(uv), None) => uses[next].ends[0] = Some(uv),
            (None, Some(uv)) => uses[i].ends[1] = Some(uv),
            (None, None) if matches!(surface, Surface::Plane(_)) => {
                let at = vertex(&uses[i], 1);
                let point = tables.made.vertices[at]
                    .position
                    .each_ref()
                    .map(|value| Ball::from_rational(value, BITS));
                let uv = surface
                    .parameters_of(&point, dec)?
                    .ok_or_else(|| {
                        refuse(
                            "boolean.tolerant-section",
                            "a vertex has no plane parameter",
                        )
                    })?
                    .each_ref()
                    .map(Ball::mid);
                uses[i].ends[1] = Some(uv.clone());
                uses[next].ends[0] = Some(uv);
            }
            _ => {}
        }
    }
    if uses
        .iter()
        .all(|use_| use_.ends.iter().all(Option::is_some))
    {
        return Ok(());
    }
    let sheet = operand_face.sheet().ok_or_else(|| {
        refuse(
            "boolean.tolerant-fitted-face",
            format!("face {} has no chart to cut in", operand_face.key),
        )
    })?;
    let start = match (0..count).find(|i| uses[*i].ends[0].is_some()) {
        Some(start) => start,
        None => {
            let p = position(vertex(&uses[0], 0));
            let uv = exact(operand.chart_point(face, p, &settings.tolerance, dec)?)?;
            uses[0].ends[0] = Some(uv.clone());
            uses[count - 1].ends[1] = Some(uv);
            0
        }
    };
    for step in 0..count {
        let i = (start + step) % count;
        let from = uses[i].ends[0].clone().ok_or_else(|| {
            refuse(
                "boolean.tolerant-section",
                format!("a loop of face {} has no start", operand_face.key),
            )
        })?;
        if uses[i].carried.is_some() {
            continue;
        }
        let mut last = approx(&from);
        let mut points = dart_points(tables.operands, tables.cuts, tables.chords, uses[i].dart);
        points.push(position(vertex(&uses[i], 1)));
        dec.charge_work(points.len() as u64)?;
        for p in points {
            let mut uv = sheet.parameters(p).ok_or_else(|| {
                refuse("boolean.tolerant-section", "a point has no chart parameter")
            })?;
            for axis in 0..2 {
                if let Some(turn) = operand_face.turn(axis) {
                    uv[axis] += ((last[axis] - uv[axis]) / turn).round() * turn;
                }
            }
            last = uv;
        }
        let next = (i + 1) % count;
        match &uses[i].ends[1] {
            None => {
                let uv = exact(last)?;
                uses[i].ends[1] = Some(uv.clone());
                uses[next].ends[0].get_or_insert(uv);
            }
            Some(known) => {
                let known = approx(known);
                if (0..2).any(|axis| {
                    operand_face
                        .turn(axis)
                        .is_some_and(|turn| (known[axis] - last[axis]).abs() > 0.5 * turn)
                }) {
                    return Err(refuse(
                        "boolean.tolerant-seam",
                        format!("a loop of face {} goes round its surface", operand_face.key),
                    ));
                }
            }
        }
    }
    Ok(())
}

/// The definition of the kept regions, its u/v curves, and the origins of
/// its faces by their keys. Each region comes with whether it is turned over.
#[allow(clippy::too_many_arguments)]
pub(super) fn assemble(
    stock: &Stock<'_>,
    (tool, tool_natives, tool_origins): (
        &NumericalDefinition,
        &[NumericalNativeTrim],
        &BTreeMap<&str, &Vec<Origin>>,
    ),
    operands: [&Operand; 2],
    cuts: &Cuts,
    chords: &[Chord],
    vertices: &Vertices,
    kept: &[(&Region, bool)],
    key: &str,
    origins: &dyn Fn(&str) -> Vec<Origin>,
    settings: &Settings,
    dec: &mut Decider,
) -> Result<(NumericalDefinition, Vec<NumericalNativeTrim>, Origins), Refusal> {
    // An old use by its face, its edge and its direction: a seam is used
    // both ways, with two different copies.
    let mut originals = BTreeMap::new();
    for (side, definition, natives) in [
        (Side::Target, stock.definition, stock.native_trims),
        (Side::Tool, tool, tool_natives),
    ] {
        let native: BTreeMap<_, _> = natives
            .iter()
            .map(|trim| ((trim.face.as_str(), trim.boundary, trim.use_index), trim))
            .collect();
        for face in &definition.faces {
            for (boundary, row) in face.loops.iter().enumerate() {
                for (slot, trim) in row.iter().enumerate() {
                    let edge = &definition.edges[trim.edge];
                    originals.insert(
                        (
                            side,
                            face.key.as_str(),
                            edge.key.as_str(),
                            trim.sense == Sense::Same,
                        ),
                        (
                            trim,
                            &edge.parameters,
                            native.get(&(face.key.as_str(), boundary, slot)).copied(),
                        ),
                    );
                }
            }
        }
    }
    let mut tables = Tables {
        operands,
        cuts,
        chords,
        vertices,
        key,
        vertex_slots: BTreeMap::new(),
        edge_slots: BTreeMap::new(),
        paths: BTreeMap::new(),
        made: NumericalDefinition {
            name: stock.definition.name.clone(),
            vertices: Vec::new(),
            edges: Vec::new(),
            faces: Vec::with_capacity(kept.len()),
        },
    };
    let mut natives = Vec::new();
    let mut found_origins = Origins::new();
    let mut counts: BTreeMap<(Side, usize), usize> = BTreeMap::new();
    for &(region, turned) in kept {
        dec.charge_work(1)?;
        let (side, face) = (region.side, region.face);
        let operand_face = &operands[side as usize].faces[face];
        let surface = &operand_face.surface;
        let (old, origin) = match side {
            Side::Target => (operand_face.key.clone(), origins(&operand_face.origin)),
            Side::Tool => (
                format!("{key}/{}", operand_face.key),
                tool_origins
                    .get(operand_face.origin.as_str())
                    .map(|found| (*found).clone())
                    .unwrap_or_default(),
            ),
        };
        // The first part of a face keeps the face's key.
        let part = counts.entry((side, face)).or_insert(0);
        let name = if *part == 0 {
            old
        } else {
            format!("{old}/{key}/{part}")
        };
        *part += 1;
        // A face the cut leaves as it is keeps what its copies were made
        // from.
        let whole = side == Side::Target
            && operand_face.key == operand_face.origin
            && region.loops.len() == operand_face.loops.len()
            && region.loops.iter().flatten().all(|dart| match dart.rail {
                Rail::Piece { side, edge, .. } => {
                    let old = &operands[side as usize].edges[edge];
                    side == region.side && cuts.pieces(side, edge) == 1 && old.key == old.origin
                }
                Rail::Chord { .. } => false,
            });
        let mut loops = Vec::with_capacity(region.loops.len());
        for (boundary, cycle) in region.loops.iter().enumerate() {
            let mut uses = Vec::with_capacity(cycle.len());
            for dart in cycle {
                let edge = tables.edge(dart.rail, dec)?;
                let mut carried = None;
                let mut tags = (CopyTag::Independent, CopyTag::Independent);
                if let Rail::Piece {
                    side: owner,
                    edge: old,
                    ..
                } = dart.rail
                    && owner == side
                {
                    let old = &operands[side as usize].edges[old];
                    if let Some(&(trim, parameters, native)) = originals.get(&(
                        side,
                        operand_face.origin.as_str(),
                        old.origin.as_str(),
                        dart.forward,
                    )) {
                        let mut copy =
                            CarriedUse::from_trim(trim, native.map(|native| &native.curve));
                        if copy.restrict(
                            parameters,
                            &tables.made.edges[edge].parameters,
                            surface,
                            &old.curve,
                            dec,
                        )? {
                            carried = Some(copy);
                            if whole {
                                tags = (
                                    trim.tag.clone(),
                                    native
                                        .map_or(CopyTag::Independent, |native| native.tag.clone()),
                                );
                            }
                        }
                    }
                }
                let ends = match &carried {
                    Some(copy) => {
                        let [a, b] = copy.ends.clone();
                        if dart.forward {
                            [Some(a), Some(b)]
                        } else {
                            [Some(b), Some(a)]
                        }
                    }
                    None => [None, None],
                };
                uses.push(Use {
                    dart: *dart,
                    edge,
                    carried,
                    tag: tags.0,
                    native_tag: tags.1,
                    ends,
                });
            }
            corners(&tables, side, face, surface, &mut uses, settings, dec)?;
            if turned {
                uses.reverse();
            }
            let mut row = Vec::with_capacity(uses.len());
            for (slot, use_) in uses.into_iter().enumerate() {
                let [Some(from), Some(to)] = use_.ends else {
                    return Err(refuse(
                        "boolean.tolerant-section",
                        format!("a loop of face {name} has an open corner"),
                    ));
                };
                let forward = use_.dart.forward;
                let along = if forward {
                    [from.clone(), to.clone()]
                } else {
                    [to.clone(), from.clone()]
                };
                let curve = match use_.carried {
                    Some(copy) => copy.curve,
                    // A plane's copy of a curve is the curve's projection.
                    None if matches!(surface, Surface::Plane(_)) => None,
                    None => operands[side as usize].uv_between(
                        face,
                        &tables.paths[&use_.edge],
                        &tables.made.edges[use_.edge].parameters,
                        &along,
                        settings.target / 4.0,
                        dec,
                    )?,
                };
                if let Some(curve) = curve {
                    natives.push(NumericalNativeTrim {
                        face: name.clone(),
                        boundary,
                        use_index: slot,
                        edge: tables.made.edges[use_.edge].key.clone(),
                        curve,
                        tag: use_.native_tag,
                    });
                }
                row.push(NumericalTrim {
                    edge: use_.edge,
                    sense: if forward != turned {
                        Sense::Same
                    } else {
                        Sense::Reversed
                    },
                    uv: if turned { [to, from] } else { [from, to] },
                    tag: use_.tag,
                });
            }
            loops.push(row);
        }
        found_origins.insert(name.clone(), origin);
        tables.made.faces.push(NumericalFace {
            key: name,
            surface: surface.clone(),
            sense: if (operand_face.sense == Sense::Same) != turned {
                Sense::Same
            } else {
                Sense::Reversed
            },
            loops,
        });
    }
    if std::env::var_os("BORE_DEBUG").is_some() {
        for face in &tables.made.faces {
            if stock.definition.faces.iter().any(|old| {
                old.key == face.key
                    && old.loops.len() == face.loops.len()
                    && old
                        .loops
                        .iter()
                        .zip(&face.loops)
                        .all(|(a, b)| a.len() == b.len())
            }) {
                continue;
            }
            eprintln!("DEBUG face {} {:?}", face.key, face.surface.kind());
            for row in &face.loops {
                eprintln!("  loop");
                for trim in row {
                    let e = &tables.made.edges[trim.edge];
                    let kind = match &e.curve {
                        Curve::Line(_) => "line",
                        Curve::Circle(_) => "circle",
                        Curve::BSpline(_) => "spline",
                        _ => "other",
                    };
                    eprintln!(
                        "    {} {kind} {:?} {:?} -> {:?} v{:?}",
                        e.key,
                        trim.sense,
                        approx(&trim.uv[0]),
                        approx(&trim.uv[1]),
                        e.vertices
                    );
                    if let Some(sheet) = operands
                        .iter()
                        .flat_map(|o| o.faces.iter())
                        .find(|f| f.surface.same_definition(&face.surface))
                        .and_then(|f| f.sheet())
                        && let Some(path) = Path::read(&e.curve, dec)?
                    {
                        let [a, b] = e.parameters.each_ref().map(Rational::to_f64_nearest);
                        eprintln!(
                            "      mids {:?}",
                            [0.1, 0.25, 0.5, 0.75, 0.9]
                                .map(|s| sheet.parameters(path.point(a + s * (b - a))))
                        );
                    }
                }
            }
        }
    }
    Ok((tables.made, natives, found_origins))
}
