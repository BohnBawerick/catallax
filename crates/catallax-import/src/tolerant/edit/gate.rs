//! Judges a written result against the bodies it was made from.
//!
//! The Boolean finds contacts, cuts faces and sorts their parts. Each of
//! those can go wrong and still give a closed body. This module trusts none
//! of it. It takes the bytes that were written, reads them with the reader
//! every opened file goes through, and asks two things of that body.
//!
//! - **Shape.** Every edge is used twice, once each way, and every boundary
//!   closes. In the parameters of its surface every boundary of a face closes,
//!   one goes round the face and the others round holes inside it
//!   ("BRepCheck_Wire::Closed2d", "BRepCheck_Face::ClassifyWires").
//!   Two boundaries of a face come nearer than corners are joined at only at
//!   a corner both end at
//!   (OpenCASCADE's "BRepCheck_Wire::SelfIntersect" and
//!   "BRepCheck_Face::IntersectWires"; Jackson, "Boundary representation
//!   modelling with local tolerances", 1995: where two edges' tubes meet,
//!   the meeting holds a vertex of both).
//! - **Membership.** A Boolean of bodies is a Boolean of intervals along any
//!   line. Lines are placed from the two inputs alone: through points of
//!   their faces where a face of the one is near a face of the other, closest
//!   together where the two faces are nearest, and through the box they
//!   share. Along each the body read back must be what the operation gives.
//!
//! Nothing here reads what the Boolean recorded: no corner, no shared curve,
//! no part of a face and no class.
//!
//! A row of bodies joined one after another is judged once, against every
//! body of the row: what is written at the end is what is shown. A round or a
//! bevel is judged against the one body it was made on: the shape of the
//! faces it made, and that no solid of the file is inside out.
//!
//! A Boolean is judged on what it made. A face of the result that is written
//! as a face of one of the inputs is written, entity for entity down to the
//! numbers, is that input's face. The rules that read one face alone, its
//! copies and its boundaries, would say of it what they say of the input, so
//! they are not asked of it again. Membership is asked of the whole body.

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use catallax_numbers::{Decider, Rational, Refusal};
use catallax_topology::BodyKind;

use super::boolean::{JOIN, Kind};
use super::bound::pieces;
use super::geom::{Bounds, Spline, V, add, along, cross, dist, dot, mid, mul, sub, summed, unit};
use super::solid::{Pass, Place, Read, Solid, depth, refuse};
use super::write::{Patches, Written};
use crate::geometry_source::{
    AngleUnit, Curve as SourceCurve, EntityId, Geometry, KnotData, ParsedStep, Topology, rules,
};
use crate::mesh::bvh::Bvh;
use crate::tolerant::gaps::EdgeGap;
use crate::tolerant::opened::OpenedStep;
use crate::tolerant::plain::{Held, Meter, PlainCurve, PlainReader, PlainSurface};
use crate::tolerant::reading::{self, FileSource};

fn failed(detail: impl Into<String>) -> Refusal {
    refuse("tolerant.gate", detail)
}

fn place(p: V) -> String {
    format!("({:.4}, {:.4}, {:.4})", p[0], p[1], p[2])
}

/// What one judgement read, for stating its cost.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(crate) struct Judged {
    /// Pairs of boundary edges of one face that were proved apart or met at
    /// a shared corner.
    pub pairs: usize,
    /// Points of the inputs' faces that a line was put through.
    pub spots: usize,
    /// Lines that every body was read along.
    pub lines: usize,
    /// Faces of the result that are written as a face of an input is, and
    /// were not read again one by one.
    pub carried: usize,
}

/// The entity a name of the reader stands for.
fn entity(name: &str) -> Option<EntityId> {
    let digits = name.strip_prefix('#')?;
    let end = digits
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(digits.len());
    digits[..end].parse().ok()
}

/// One entity of a written file with every entity it names put in place of
/// the name, down to the numbers, in short: two entities with the same text
/// are written alike in all they hold. "None" where a name leads nowhere.
fn spelled(
    id: EntityId,
    entities: &BTreeMap<EntityId, &str>,
    whole: &mut BTreeMap<EntityId, String>,
    depth: usize,
) -> Option<String> {
    if let Some(done) = whole.get(&id) {
        return Some(done.clone());
    }
    if depth > 32 {
        return None;
    }
    let mut rest = *entities.get(&id)?;
    let mut text = String::with_capacity(rest.len());
    while let Some(at) = rest.find('#') {
        text.push_str(&rest[..at]);
        let digits = &rest[at + 1..];
        let end = digits
            .find(|c: char| !c.is_ascii_digit())
            .unwrap_or(digits.len());
        let named: EntityId = digits[..end].parse().ok()?;
        text.push('<');
        text.push_str(&spelled(named, entities, whole, depth + 1)?);
        text.push('>');
        rest = &digits[end..];
    }
    text.push_str(rest);
    let short = crate::sha256_hex(text.as_bytes());
    whole.insert(id, short.clone());
    Some(short)
}

/// Every face of a file this kernel wrote, with all that is written for it
/// ([`spelled`]). "None" for a file that is not one entity to a line, as the
/// writer gives it.
fn faces_spelled(
    bytes: &[u8],
    dec: &mut Decider,
) -> Result<Option<Vec<(EntityId, String)>>, Refusal> {
    let Ok(text) = std::str::from_utf8(bytes) else {
        return Ok(None);
    };
    let mut entities: BTreeMap<EntityId, &str> = BTreeMap::new();
    for line in text.lines() {
        let Some(rest) = line.strip_prefix('#') else {
            continue;
        };
        let Some((id, body)) = rest.split_once('=') else {
            return Ok(None);
        };
        let (Ok(id), Some(body)) = (id.parse::<EntityId>(), body.strip_suffix(';')) else {
            return Ok(None);
        };
        entities.insert(id, body);
    }
    dec.charge_work(1 + entities.len() as u64 / 4)?;
    let mut whole = BTreeMap::new();
    let mut out = Vec::new();
    for (id, body) in &entities {
        if body.starts_with("ADVANCED_FACE(") {
            let Some(text) = spelled(*id, &entities, &mut whole, 0) else {
                return Ok(None);
            };
            out.push((*id, text));
        }
    }
    Ok(Some(out))
}

/// The faces of a written result that are written as a face of one of the
/// inputs is written. An input the writer cannot write gives none. One that was
/// written so before is taken from that file and not written again.
///
/// With each comes the input and the face of it that it is, where that is
/// told: the face of the input is written as one face, no other face of an
/// input is written alike, and the result holds it once.
fn carried(
    bytes: &[u8],
    inputs: &[Input<'_>],
    patches: Patches,
    dec: &mut Decider,
) -> Result<BTreeMap<EntityId, Option<(usize, usize)>>, Refusal> {
    let mut known: BTreeMap<String, Option<(usize, usize)>> = BTreeMap::new();
    for (i, input) in inputs.iter().enumerate() {
        let written;
        let (bytes, source): (&[u8], BTreeMap<EntityId, usize>) = match input.file {
            Some(file) if file.patches == patches => {
                (&file.bytes, file.faces.iter().copied().collect())
            }
            _ => {
                let Ok(file) = super::write::step(input.solid, patches, dec) else {
                    continue;
                };
                written = file;
                (&written.bytes, written.whose().collect())
            }
        };
        let Some(faces) = faces_spelled(bytes, dec)? else {
            continue;
        };
        let mut parts: BTreeMap<usize, usize> = BTreeMap::new();
        for face in source.values() {
            *parts.entry(*face).or_default() += 1;
        }
        for (id, text) in faces {
            // A face of the input that is written in parts is none of them.
            let whole = source.get(&id).copied().filter(|face| parts[face] == 1);
            known
                .entry(text)
                .and_modify(|seen| *seen = None)
                .or_insert(whole.map(|face| (i, face)));
        }
    }
    let Some(faces) = faces_spelled(bytes, dec)? else {
        return Ok(BTreeMap::new());
    };
    let mut out: BTreeMap<EntityId, Option<(usize, usize)>> = BTreeMap::new();
    let mut held: BTreeMap<(usize, usize), usize> = BTreeMap::new();
    for (id, text) in faces {
        if let Some(whose) = known.get(&text) {
            out.insert(id, *whose);
            if let Some(whose) = whose {
                *held.entry(*whose).or_default() += 1;
            }
        }
    }
    for whose in out.values_mut() {
        if whose.is_some_and(|whose| held[&whose] > 1) {
            *whose = None;
        }
    }
    Ok(out)
}

/// A body a result is made from, with the file it was judged in where it has one.
#[derive(Clone, Copy)]
pub(super) struct Input<'a> {
    pub solid: &'a Solid,
    pub file: Option<&'a Kept>,
}

impl<'a> From<&'a Solid> for Input<'a> {
    fn from(solid: &'a Solid) -> Self {
        Self { solid, file: None }
    }
}

/// A result as it was written and opened again from the written bytes, kept
/// so that giving the body out need not open it a second time.
#[derive(Debug)]
pub(crate) struct Kept {
    /// The body as any opened file gives it.
    pub opened: Arc<OpenedStep>,
    /// The bytes it was opened from.
    pub bytes: Vec<u8>,
    /// The tolerance the file states, in millimetres.
    pub tolerance_mm: Rational,
    /// How long the patches in it were asked to be.
    pub patches: Patches,
    /// Each ADVANCED_FACE of the file, with the face of the solid it is or is a part of.
    pub faces: Vec<(u64, usize)>,
}

impl Kept {
    /// What was read back, with what the writer said of the file.
    fn of(self, file: &Written, patches: Patches) -> Self {
        Self {
            patches,
            faces: file.whose().collect(),
            ..self
        }
    }

    /// Whether every body of the file reads back as `solid` is, a solid or a sheet, with a
    /// side to each face.
    fn is_as(&self, solid: &Solid) -> bool {
        let kind = if solid.sheet {
            BodyKind::Surface
        } else {
            BodyKind::Solid
        };
        (0..self.opened.bodies().len()).all(|index| {
            self.opened.kind(index) == Some(kind) && self.opened.unsure_side(index).is_none()
        })
    }
}

/// Writes a body and judges the file. A patch that is longer than the body has it holds its
/// loose edges, but it can come too near to another part of its face, and the file is then
/// refused or no solid. There the body is written and judged with the patches it has.
fn judged_file<T>(
    solid: &Solid,
    dec: &mut Decider,
    solid_again: impl Fn(&T) -> bool,
    mut judge: impl FnMut(Written, Patches, &mut Decider) -> Result<T, Refusal>,
) -> Result<T, Refusal> {
    match super::write::step(solid, Patches::Longer, dec) {
        Ok(file) => {
            let longer = file.longer;
            match judge(file, Patches::Longer, dec) {
                Ok(done) if !longer || solid_again(&done) => return Ok(done),
                Err(why) if !longer || why.code.starts_with("numbers.") => return Err(why),
                _ => {}
            }
        }
        Err(why) if why.code.starts_with("numbers.") => return Err(why),
        Err(_) => {}
    }
    let file = super::write::step(solid, Patches::Own, dec)?;
    judge(file, Patches::Own, dec)
}

/// The body a written file holds, as every result is opened from its bytes
/// before it is given out ("check once"): every solid of the file, with each
/// edge and corner measured against its faces, and the entity each of its
/// faces was read from. The copies of the faces in `carried` are not read.
pub(super) fn read_back(
    bytes: &[u8],
    known: &reading::Written,
    carried: &BTreeSet<EntityId>,
    dec: &mut Decider,
) -> Result<(Solid, Vec<EntityId>, Vec<Probe>, Kept), Refusal> {
    let sha256 = crate::sha256_hex(bytes);
    let (file, reading, held) =
        reading::import_written(bytes, &sha256, known, dec).map_err(super::from_import)?;
    if let Some(failure) = reading.failures.values().next() {
        return Err(super::from_import(failure.error.clone()));
    }
    // What the file says its edges and corners are off by at the most.
    let stated = file
        .stated()
        .map_or(0.0, |recorded| recorded.to_f64_nearest());
    // Opening turned what lies the other way round, and another program may not.
    if let Some(face) = file.parsed.first_turned() {
        return Err(failed(format!(
            "face {face} of the written file is marked the wrong way round"
        )));
    }
    let widest = reading.parts.iter().map(|part| &part.found.widest_mm).max();
    let tolerance_mm = widest.cloned().unwrap_or_else(Rational::zero);
    let mut opened = OpenedStep::of_reading(&file, &reading, dec);
    let (solid, names, probes, gaps) = catallax_numbers::Ball::with_series_reciprocals(|| {
        read_bodies(&file, &reading.parts, held, stated, carried, dec)
    })?;
    for e in solid.edges() {
        // Every edge was measured against its faces as it was read.
        if e.tol > 1.5 * stated + 2.0 * JOIN {
            return Err(failed(format!(
                "an edge of the written file leaves its faces by {:.1e} mm near {}, and the file states {stated:.1e}",
                e.tol,
                place(e.curve.point(e.middle()))
            )));
        }
        for k in 0..2 {
            let (p, v) = (e.curve.point(e.range[k]), &solid.vertices()[e.ends[k]]);
            if dist(p, v.p) > 1.5 * stated + JOIN {
                return Err(failed(format!(
                    "an edge of the written file ends {:.1e} mm from its corner near {}, and the file states {stated:.1e}",
                    dist(p, v.p),
                    place(v.p)
                )));
            }
        }
    }
    // A point a face has without an edge, as the tip of a cone, is on it.
    for f in solid.faces() {
        for &v in &f.points {
            let p = solid.vertices()[v].p;
            let off = dist(p, f.surface.point(f.surface.foot(p, None).uv));
            if off > 1.5 * stated + 2.0 * JOIN {
                return Err(failed(format!(
                    "a point of a face of the written file is {off:.1e} mm off the face near {}, and the file states {stated:.1e}",
                    place(p)
                )));
            }
        }
    }
    opened.set_gaps(gaps);
    let kept = Kept {
        opened: Arc::new(opened),
        bytes: bytes.to_vec(),
        tolerance_mm,
        patches: Patches::Longer,
        faces: Vec::new(),
    };
    Ok((solid, names, probes, kept))
}

/// The stretch of a curve between two corners, named inside the curve's own
/// turn. A curve that closes names its start by any whole turn, and one that
/// starts where the curve does may be read a turn on. A reader takes the
/// values inside the curve's own turn, and a line in the parameters of a
/// surface is read at those values: a turn of the curve on is no turn of the
/// surface where, as on a surface turned from an arc, the surface has only a
/// part of it.
fn own_turn(between: [f64; 2], period: Option<f64>) -> [f64; 2] {
    match period {
        Some(turn) if turn > 0.0 => {
            let by = ((between[0] + 1e-9 * turn) / turn).floor() * turn;
            [between[0] - by, between[1] - by]
        }
        _ => between,
    }
}

/// Where a curve in the parameters is one point all the way from one of its
/// corners to the next, or from a corner to an end, if it is so anywhere. A
/// corner is a knot the curve may turn at, written three times or more.
///
/// OpenCASCADE takes a curve apart at its corners, and a piece that is one
/// point leaves the boundary open for it: it calls the face and the shell
/// invalid ("BRepCheck_NotClosed" on the wire). Measured on a spline cone whose
/// top circle was written with a corner 3.6e-14 before its end and four equal
/// controls after it: invalid so, and with the knots farther apart; valid with
/// the piece 1e-12 of the parameter long or more, and without the corner. A
/// piece three last digits long after a corner it reads as valid too, so only
/// one that is a point to the last digits is refused. The writer leaves none
/// shorter than 1e-12 ("write::moving").
fn stands_still(s: &Spline<2>) -> Option<[f64; 2]> {
    let (first, last) = (*s.knots.first()?, *s.knots.last()?);
    let mut breaks = vec![first];
    let mut k = 0;
    while k < s.knots.len() {
        let knot = s.knots[k];
        let many = s.knots[k..]
            .iter()
            .take_while(|x| x.total_cmp(&knot).is_eq())
            .count();
        if many >= s.degree && knot > first && knot < last {
            breaks.push(knot);
        }
        k += many;
    }
    breaks.push(last);
    breaks.windows(2).find_map(|pair| {
        let at = |share: f64| s.at(pair[0] + share * (pair[1] - pair[0])).0;
        let from = at(0.0);
        let still = pair[1] > pair[0]
            && [0.25, 0.5, 0.75, 1.0].into_iter().all(|share| {
                let p = at(share);
                (0..2)
                    .all(|i| (p[i] - from[i]).abs() <= 4.0 * f64::EPSILON * from[i].abs().max(1.0))
            });
        still.then_some(from)
    })
}

/// A boundary in a surface's parameters, as the file writes it: a line, or a
/// spline with its knots written out. These are the two forms the writer
/// gives one.
enum Flat {
    Line { o: [f64; 2], d: [f64; 2] },
    Spline(Spline<2>),
}

impl Flat {
    /// Reads the curve of a PCURVE. "None" for a form the writer does not
    /// give: such a copy is not judged.
    fn read(parsed: &ParsedStep, copy: EntityId, dec: &mut Decider) -> Option<Self> {
        let number = Rational::to_f64_nearest;
        let pair = |id: EntityId, dec: &mut Decider| match parsed.geometry(id, dec).ok()? {
            Geometry::Point(at) | Geometry::Direction(at) if at.len() == 2 => {
                Some([number(&at[0]), number(&at[1])])
            }
            _ => None,
        };
        let Geometry::Curve(SourceCurve::Pcurve(_, shape)) = parsed.geometry(copy, dec).ok()?
        else {
            return None;
        };
        let Geometry::DefinitionalRepresentation(items, _) = parsed.geometry(shape, dec).ok()?
        else {
            return None;
        };
        let [item] = items[..] else {
            return None;
        };
        match parsed.geometry(item, dec).ok()? {
            Geometry::Curve(SourceCurve::Line(origin, vector)) => {
                let Geometry::Vector(way, size) = parsed.geometry(vector, dec).ok()? else {
                    return None;
                };
                let (o, way) = (pair(origin, dec)?, pair(way, dec)?);
                let long = way[0].hypot(way[1]);
                (long > 0.0).then(|| Self::Line {
                    o,
                    d: way.map(|x| x / long * number(&size)),
                })
            }
            Geometry::Curve(SourceCurve::BSpline(spline)) => {
                let KnotData::Explicit(times, values, _) = &spline.knots else {
                    return None;
                };
                let knots: Vec<f64> = times
                    .iter()
                    .zip(values)
                    .flat_map(|(n, value)| std::iter::repeat_n(number(value), *n))
                    .collect();
                let mut controls = Vec::with_capacity(spline.controls.len());
                for id in &spline.controls {
                    controls.push(pair(*id, dec)?);
                }
                let weights: Option<Vec<f64>> = spline
                    .weights
                    .as_ref()
                    .map(|all| all.iter().map(number).collect());
                (knots.len() == controls.len() + spline.degree + 1
                    && !controls.is_empty()
                    && weights
                        .as_ref()
                        .is_none_or(|all| all.len() == controls.len()))
                .then_some(Self::Spline(Spline {
                    degree: spline.degree,
                    knots,
                    controls,
                    weights,
                    kept: Default::default(),
                }))
            }
            _ => None,
        }
    }

    /// The parameters it has, where it ends.
    fn range(&self) -> Option<[f64; 2]> {
        match self {
            Self::Line { .. } => None,
            Self::Spline(spline) => Some(spline.domain()),
        }
    }

    /// Its place in the surface's parameters at one of its own. A spline is
    /// read at its nearest end past either.
    fn at(&self, t: f64) -> [f64; 2] {
        match self {
            Self::Line { o, d } => [o[0] + d[0] * t, o[1] + d[1] * t],
            Self::Spline(spline) => spline.at(t).0,
        }
    }

    /// The least and the greatest value that one of the surface's parameters
    /// can have on a stretch of it: of a line at its two ends, and of a spline
    /// among its controls, which it lies between.
    fn span(&self, axis: usize, [low, high]: [f64; 2]) -> [f64; 2] {
        match self {
            Self::Line { .. } => {
                let (a, b) = (self.at(low)[axis], self.at(high)[axis]);
                [a.min(b), a.max(b)]
            }
            Self::Spline(spline) => spline
                .controls
                .iter()
                .fold([f64::INFINITY, f64::NEG_INFINITY], |[least, most], c| {
                    [least.min(c[axis]), most.max(c[axis])]
                }),
        }
    }

    /// Half the integral of `u dv - v du` along a stretch of it: the area
    /// that the line from the parameters' origin to its point sweeps. Summed
    /// round a closed outline this is the area inside, however the outline
    /// is cut into curves. A line has it in closed form, and a spline is
    /// summed between its knots ([`summed`]).
    fn swept(&self, [low, high]: [f64; 2]) -> f64 {
        match self {
            Self::Line { o, d } => 0.5 * (o[0] * d[1] - o[1] * d[0]) * (high - low),
            Self::Spline(spline) => {
                let [sum] = summed(&spline.breaks([low, high]), spline.parts(), |t| {
                    let (p, d) = spline.at(t);
                    [0.5 * (p[0] * d[1] - p[1] * d[0])]
                });
                sum
            }
        }
    }
}

/// An edge's copy in the parameters of a face is the edge.
///
/// A file gives a face its boundary twice: as edges in space, and as curves
/// in the parameters of the face's surface. This kernel reads the first, and
/// a reader such as OpenCASCADE the second. Where the two are apart, the two
/// readers see different faces. Each copy is read here from the file's own
/// entities and compared with its edge along the edge ("BRepCheck_Edge",
/// "SameParameter"). A copy within a thousandth of a millimetre of its edge,
/// beyond what the file states, moves no point of the face that a person or a
/// machine would tell, and is taken.
fn copies(
    body: &crate::tolerant::draft::Draft,
    parsed: &ParsedStep,
    carriers: &mut PlainReader<'_>,
    stated: f64,
    carried: &BTreeSet<EntityId>,
    dec: &mut Decider,
) -> Result<(), Refusal> {
    let source =
        |error: crate::ImportRefusal| super::from_import(crate::tolerant::Error::from(error));
    let allow = 1.5 * stated + 1e-3;
    let mut meter = Meter::default();
    // What each edge's curve is a copy of, read once for the faces that use
    // the edge. From the edge's own curve inwards: the curve in space,
    // whether the reader of opened files counts its parameter its own way,
    // and the copies with the surface each is on.
    type Level = (EntityId, bool, Vec<(EntityId, EntityId)>);
    let mut levels: BTreeMap<EntityId, Vec<Level>> = BTreeMap::new();
    for face in body.shells.iter().flat_map(|shell| &shell.faces) {
        let Some(id) = entity(&face.name) else {
            continue;
        };
        if carried.contains(&id) {
            continue;
        }
        let Topology::Face {
            surface: Some(carrier),
            ..
        } = parsed.topology(id, dec).map_err(source)?
        else {
            continue;
        };
        for usage in face.loops.iter().flat_map(|boundary| &boundary.edges) {
            let e = &body.edges[usage.edge];
            let Some(id) = entity(&e.name) else {
                continue;
            };
            if let std::collections::btree_map::Entry::Vacant(slot) = levels.entry(id) {
                let mut read: Vec<Level> = Vec::new();
                if let Topology::Edge {
                    curve: Some(mut curve),
                    ..
                } = parsed.topology(id, dec).map_err(source)?
                {
                    for _ in 0..rules::NESTED {
                        let Geometry::Curve(SourceCurve::SurfaceCurve(parent, associated, ..)) =
                            parsed.geometry(curve, dec).map_err(source)?
                        else {
                            break;
                        };
                        let mut on = Vec::new();
                        for copy in associated {
                            if let Geometry::Curve(SourceCurve::Pcurve(basis, _)) =
                                parsed.geometry(copy, dec).map_err(source)?
                            {
                                on.push((copy, basis));
                            }
                        }
                        let own = matches!(
                            parsed.geometry(parent, dec).map_err(source)?,
                            Geometry::Curve(SourceCurve::Parabola(..) | SourceCurve::Hyperbola(..))
                        );
                        read.push((parent, own, on));
                        curve = parent;
                    }
                }
                slot.insert(read);
            }
            // The copies on this face's surface, and the curve in space they
            // are copies of.
            let Some((curve, own, found)) = levels[&id].iter().find_map(|(parent, own, on)| {
                let found: Vec<EntityId> = on
                    .iter()
                    .filter(|(_, basis)| *basis == carrier)
                    .map(|(copy, _)| *copy)
                    .collect();
                (!found.is_empty()).then_some((*parent, *own, found))
            }) else {
                continue;
            };
            // The reader of opened files counts the parameter of a parabola
            // and of a hyperbola its own way, so nothing here says where on
            // such a curve a copy should be. Its edge is judged by the lines.
            if own {
                continue;
            }
            let (Some(surface), Some(space)) = (
                carriers.surface(carrier, dec).map_err(super::from_import)?,
                carriers.curve(curve, dec).map_err(super::from_import)?,
            ) else {
                continue;
            };
            // The stretch of the curve between the edge's two corners.
            let ends = e.vertices.map(|v| {
                let p = body.vertices[v]
                    .source
                    .point
                    .each_ref()
                    .map(Rational::to_f64_nearest);
                space.project(p, &mut meter)
            });
            let closed = e.vertices[0] == e.vertices[1];
            let between = own_turn(
                space.finite_range(ends, e.curve_same_sense, closed, &mut meter),
                space.period(),
            );
            meter.charge(dec).map_err(super::from_import)?;
            for copy in found {
                let Some(flat) = Flat::read(parsed, copy, dec) else {
                    continue;
                };
                dec.charge_work(2)?;
                // Between two of its corners a curve has length.
                if let Flat::Spline(s) = &flat
                    && let Some(at) = stands_still(s)
                {
                    return Err(failed(format!(
                        "a curve of a boundary of a face stands still between two of its corners in the parameters near {}, where a reader finds the boundary open",
                        place(surface.point(at, &mut meter))
                    )));
                }
                // A spline is written over its edge. A line goes on, and is
                // read between the edge's corners.
                let [low, high] = flat.range().unwrap_or(between);
                // A straight copy whose line in space is a straight line or
                // a circle run at an even pace, of an edge that is one too:
                // two such that agree at five places agree between them.
                // Every other copy is read at thirteen.
                let even = match &flat {
                    Flat::Line { d, .. } => space.is_even() && surface.line_is_even(*d),
                    Flat::Spline(_) => false,
                };
                // A copy can jump to another turn only in a parameter its
                // surface closes in, and a straight one never does.
                let closes = match &flat {
                    Flat::Line { .. } => [false; 2],
                    Flat::Spline(_) => surface.closes(&mut meter),
                };
                let from = |p: V, s: f64, meter: &mut Meter| dist(p, space.point(s, meter).0);
                let mut worst: (f64, V) = (0.0, [0.0; 3]);
                let mut before: Option<([f64; 2], V)> = None;
                for k in (0..=12).step_by(if even { 3 } else { 1 }) {
                    let t = low + (high - low) * f64::from(k) / 12.0;
                    let uv = flat.at(t);
                    let p = surface.point(uv, &mut meter);
                    if p.iter().any(|x| !x.is_finite()) {
                        continue;
                    }
                    // A copy goes on as its edge does. One that jumps to
                    // another turn of its surface, as to the far side of a
                    // seam, still names the same points of space, and a
                    // reader that follows it in the parameters is led across
                    // the whole face. So the way it goes in the parameters,
                    // in millimetres, is no more than a few times the way
                    // between its two points.
                    if let Some((last, q)) = before {
                        let mut way = 0.0;
                        for i in (0..2).filter(|i| closes[*i]) {
                            let step = 1e-6 * (1.0 + last[i].abs());
                            let mut beside = last;
                            beside[i] += step;
                            let r = surface.point(beside, &mut meter);
                            if r.iter().all(|x| x.is_finite()) {
                                way += ((uv[i] - last[i]) * dist(q, r) / step).powi(2);
                            }
                        }
                        let most = 4.0 * dist(q, p) + allow;
                        // The speed at one end tells the way on a surface whose
                        // parameter runs evenly. On another it only says where to
                        // measure the way itself.
                        let mut along = |last: [f64; 2]| {
                            let mut from = last;
                            let mut at = q;
                            let mut way = 0.0;
                            for n in 1..=WAY {
                                let s = f64::from(n) / f64::from(WAY);
                                for i in (0..2).filter(|i| closes[*i]) {
                                    from[i] = last[i] + s * (uv[i] - last[i]);
                                }
                                let to = surface.point(from, &mut meter);
                                way += dist(at, to);
                                at = to;
                            }
                            way
                        };
                        if way.sqrt() > most && along(last) > most {
                            return Err(failed(format!(
                                "a boundary of a face is written with a jump in the parameters of its surface near {}",
                                place(p)
                            )));
                        }
                    }
                    before = Some((uv, p));
                    let mut off = from(p, t, &mut meter);
                    if off > allow {
                        // A copy may run at another speed than its edge, or
                        // on another turn. What counts is that it lies on the
                        // edge's curve: the nearest point of the curve, from
                        // readings along the stretch and a little past it,
                        // closed in on.
                        let [a, b] = between;
                        let wide = 0.25 * (b - a);
                        let step = (b - a + 2.0 * wide) / 48.0;
                        let mut best = (off, t);
                        for n in 0..=48 {
                            let s = a - wide + step * f64::from(n);
                            let far = from(p, s, &mut meter);
                            if far < best.0 {
                                best = (far, s);
                            }
                        }
                        let (mut x, mut y) = (best.1 - step, best.1 + step);
                        for _ in 0..50 {
                            let (m, n) = (x + (y - x) / 3.0, y - (y - x) / 3.0);
                            if from(p, m, &mut meter) < from(p, n, &mut meter) {
                                y = n;
                            } else {
                                x = m;
                            }
                        }
                        off = best.0.min(from(p, 0.5 * (x + y), &mut meter));
                    }
                    meter.charge(dec).map_err(super::from_import)?;
                    if off > worst.0 {
                        worst = (off, p);
                    }
                }
                if worst.0 > allow {
                    return Err(failed(format!(
                        "a boundary of a face is written {:.1e} mm from its edge in the parameters of its surface near {}, and the file states {stated:.1e}",
                        worst.0,
                        place(worst.1)
                    )));
                }
            }
        }
    }
    Ok(())
}

/// A whole turn of each parameter of a surface that comes back to where it
/// started: the period of one that counts an angle, and the width of one that
/// a spline surface closes in. A reader that works in the parameters takes a
/// face on such a surface for the part its curves there go round, and may
/// take another part than the edges bound.
fn whole_turns(surface: &PlainSurface, meter: &mut Meter) -> [Option<f64>; 2] {
    let (periods, closes, limits) = (surface.periods(), surface.closes(meter), surface.limits());
    std::array::from_fn(|axis| {
        periods[axis].or_else(|| {
            limits[axis]
                .filter(|_| closes[axis])
                .map(|[low, high]| high - low)
        })
    })
}

/// A point of a face's surface beside one of the face's boundaries as the
/// file writes them in the surface's parameters, and whether it is inside the
/// face by them.
pub(super) struct Probe {
    face: EntityId,
    at: V,
    inside: bool,
    /// How far from the boundary it was put.
    off: f64,
}

/// Whether two stretches of a path in a surface's parameters cross: each has
/// its ends clearly on either hand of the other.
fn crossing(a: [[f64; 2]; 2], b: [[f64; 2]; 2]) -> bool {
    let hand = |from: [f64; 2], to: [f64; 2], p: [f64; 2]| {
        let way = [to[0] - from[0], to[1] - from[1]];
        let off = [p[0] - from[0], p[1] - from[1]];
        let area = way[0] * off[1] - way[1] * off[0];
        let size = way[0].hypot(way[1]) * off[0].hypot(off[1]);
        if area.abs() <= 1e-9 * size { 0.0 } else { area }
    };
    let (p, q) = (hand(b[0], b[1], a[0]), hand(b[0], b[1], a[1]));
    let (r, s) = (hand(a[0], a[1], b[0]), hand(a[0], a[1], b[1]));
    p * q < 0.0 && r * s < 0.0
}

/// How far from a limit of its surface's parameters a seam's curve there may
/// be written. OpenCASCADE 8.0 read a face on a closed spline surface as the
/// rest of that surface where a seam's curve was 1.2e-9 from the limit at one
/// end, and right at 8e-10 (its "Precision::PConfusion" is 1e-9; "ShapeFix_Wire
/// ::FixShifted" moves a curve a turn by where it ends). A seam written as the
/// limit itself is off by the last digits of a number.
const SEAM_ON: f64 = 1e-10;

/// How wide a corner is taken to be at the least: the accuracy the file
/// states, which "write::step" gives as no less.
pub(super) const STATED_CORNER: f64 = 1e-7;

/// What share of a corner's width two curves of a boundary may end apart at
/// it, by the least of the surface's greatest stretches along its two
/// parameters.
///
/// OpenCASCADE 8.0 takes two ends for one place while they are no farther
/// apart in the parameters than twice the corner's tolerance over its bound of
/// the surface's stretch, the lesser of the two parameters' bounds
/// ("ShapeAnalysis_Wire::CheckLacking"). Past that it mends the outline, here
/// with an edge of no length, and then meshed an ellipsoid's face with 500
/// triangles for 146,000, at half its volume: right with the ends 1e-8 of the
/// parameter apart, wrong at 1e-7, where that limit is 6e-8. Its bound was 11
/// times the greatest stretch of a ball and of an ellipsoid written as
/// splines, 5 times that of a spline cone and twice that of a turned dome, so
/// its limit is the corner's width over 5.4 times the stretch at the least.
///
/// It mends so only where the two ends are within twice the corner's
/// tolerance of each other in space ("ShapeAnalysis_Surface::IsDegenerated",
/// as "ShapeFix_Wire::FixLacking" asks it). Farther apart it widens the
/// corner to hold both, which loses nothing: fourteen wall pairs with such
/// corners mesh right. So the share holds two ends that near each other, and
/// of those a curve the writer can move, which it ends where the next
/// begins, to the digit.
const CORNER_SHARE: f64 = 6.0;

/// The same on a cylinder, a cone, a ball or a ring. That reader's bound is
/// the stretch itself there, so its limit is twice the corner's width over the
/// stretch, and the file is held to that. A cylinder whose seam starts at a
/// corner 0.0017 mm off its rim has the seam's curve end 0.0017 of the
/// parameter from the rim's, at a corner 0.0024 wide, and is read right.
const ROUND_SHARE: f64 = 0.5;

/// The share of [`CORNER_SHARE`] or [`ROUND_SHARE`] that a kind of surface has.
pub(super) fn corner_share(round: bool) -> f64 {
    if round { ROUND_SHARE } else { CORNER_SHARE }
}

/// A surface's greatest stretch along each parameter over a window of them, in
/// millimetres for one of the parameter.
pub(super) fn greatest_stretch(
    low: [f64; 2],
    high: [f64; 2],
    mut at: impl FnMut([f64; 2]) -> V,
) -> [f64; 2] {
    let mut most = [0.0f64; 2];
    for i in 0..=4 {
        for j in 0..=4 {
            let uv = [
                low[0] + (high[0] - low[0]) * f64::from(i) / 4.0,
                low[1] + (high[1] - low[1]) * f64::from(j) / 4.0,
            ];
            let p = at(uv);
            for axis in 0..2 {
                // Towards the middle, so that no step leaves a surface that ends
                // where the face does.
                let inwards = if [i, j][axis] == 4 { -1.0 } else { 1.0 };
                let step = inwards * 1e-6 * (1.0 + (high[axis] - low[axis]).abs());
                let mut on = uv;
                on[axis] += step;
                let q = at(on);
                if p.iter().chain(&q).all(|x| x.is_finite()) {
                    most[axis] = most[axis].max(dist(p, q) / step.abs());
                }
            }
        }
    }
    most
}

/// How far apart in space the places along a way across a surface's
/// parameters may be, where one curve of a boundary ends at a pole and the
/// next starts there: the way is the side of the parameters that is the pole,
/// one point but for the last digits of a number. OpenCASCADE 8.0 took a face
/// for the rest of its surface where a seam stopped 2.5e-7 of its parameter
/// short of the pole, 2.5e-6 mm across, and read it right with that one end
/// set on the pole.
const ONE_POINT: f64 = 1e-9;

/// How far the farthest of the edges that end at a corner passes from its
/// point, by the edges' own curves in space: a reader has the corner as wide.
fn corner_width(
    vertex: usize,
    body: &crate::tolerant::draft::Draft,
    parsed: &ParsedStep,
    carriers: &mut PlainReader<'_>,
    meter: &mut Meter,
    dec: &mut Decider,
) -> Result<f64, Refusal> {
    let source =
        |error: crate::ImportRefusal| super::from_import(crate::tolerant::Error::from(error));
    let p = body.vertices[vertex]
        .source
        .point
        .each_ref()
        .map(Rational::to_f64_nearest);
    let mut wide = 0.0f64;
    for e in &body.edges {
        if !e.vertices.contains(&vertex) {
            continue;
        }
        let Some(edge) = entity(&e.name) else {
            continue;
        };
        let Topology::Edge {
            curve: Some(mut curve),
            ..
        } = parsed.topology(edge, dec).map_err(source)?
        else {
            continue;
        };
        for _ in 0..rules::NESTED {
            let Geometry::Curve(SourceCurve::SurfaceCurve(parent, ..)) =
                parsed.geometry(curve, dec).map_err(source)?
            else {
                break;
            };
            curve = parent;
        }
        let Some(space) = carriers.curve(curve, dec).map_err(super::from_import)? else {
            continue;
        };
        dec.charge_work(1)?;
        let foot = space.point(space.project(p, meter), meter).0;
        wide = wide.max(dist(foot, p));
    }
    Ok(wide)
}

/// How many readings are taken of each curve of an outline, both ends
/// counted.
const READINGS: usize = 13;
/// The points between two readings of a copy that measure the way it goes there.
const WAY: u32 = 8;

/// The second view of a written face: its outline in the parameters of its
/// surface, from the file's own curves there.
///
/// A file gives every boundary twice, as edges in space and as curves in the
/// parameters of the face's surface. This kernel reads the edges, and a
/// reader such as OpenCASCADE the curves. The first view is judged by the
/// shape rules and the lines. Here the second is read as such a reader takes
/// it, with nothing of the writer's own outline: each curve is where the file
/// puts it, on the turn the file puts it on, and a seam's two curves go to
/// its two uses as OpenCASCADE's reader gives them
/// ("StepToTopoDS_TranslateEdgeLoop" and "ShapeAnalysis_Curve::
/// SelectForwardSeam"). That reader tells from the two curves which is on
/// the left of a boundary going the seam's way, and sets the two again at
/// each use of the seam, so what the use listed last sets is what stands.
/// Its reading is right with no repair only where that use goes the seam's
/// way, counting a boundary or a face that is turned round, on every surface
/// ("write::listed" has what was measured). A file listed otherwise is refused.
///
/// The outline must be one that such a reader can only read one way, after
/// its own repair by whole turns
/// ("BRepCheck_Wire::Closed2d", "SelfIntersect" and "BRepCheck_Face::
/// ClassifyWires" make the same demands): every boundary goes on unbroken,
/// or along a side of the parameters that is one point; all of them lie
/// within one turn of each parameter that closes; none crosses itself or
/// another; and the face is on their left. What is then inside by these
/// curves must be what is inside by the edges: the points returned are asked
/// of the body read from the edges.
fn outlines(
    body: &crate::tolerant::draft::Draft,
    parsed: &ParsedStep,
    carriers: &mut PlainReader<'_>,
    stated: f64,
    carried: &BTreeSet<EntityId>,
    dec: &mut Decider,
) -> Result<Vec<Probe>, Refusal> {
    let mut probes = Vec::new();
    // How wide each corner asked about is ("corner_width").
    let mut widths: BTreeMap<usize, f64> = BTreeMap::new();
    let source =
        |error: crate::ImportRefusal| super::from_import(crate::tolerant::Error::from(error));
    let allow = 1.5 * stated + 1e-3;
    let mut meter = Meter::default();
    for face in body.shells.iter().flat_map(|shell| &shell.faces) {
        let Some(id) = entity(&face.name) else {
            continue;
        };
        if carried.contains(&id) {
            continue;
        }
        let Topology::Face {
            surface: Some(carrier),
            ..
        } = parsed.topology(id, dec).map_err(source)?
        else {
            continue;
        };
        let Some(surface) = carriers.surface(carrier, dec).map_err(super::from_import)? else {
            continue;
        };
        // A surface that goes round: a cylinder, a cone, a ball, a ring, a
        // turned or a drawn one, and a spline surface that ends where it
        // starts. These are the faces a reader may take for another part of
        // their surface.
        let rounds = whole_turns(&surface, &mut meter);
        if rounds.iter().all(Option::is_none) {
            continue;
        }
        // The parameters that count an angle go on past a turn. One that a
        // spline surface closes in has limits, and nothing past them.
        let (counted, limits) = (surface.periods(), surface.limits());
        // The curves of each boundary in the order it is travelled, each
        // with the stretch of it that is the edge and whether the boundary
        // goes along it. A face with an edge that has no curve in the
        // parameters, as on a plane, or one in a form the writer does not
        // give, has no second view. An edge that is one point has no curve
        // to read: the boundary goes along a side of the parameters there.
        let mut rows: Vec<Vec<(Flat, [f64; 2], bool)>> = Vec::new();
        // For each curve, its edge's own curve in space and the stretch of it.
        let mut space_rows: Vec<Vec<(Arc<PlainCurve>, [f64; 2])>> = Vec::new();
        // For each curve that is a seam's, the parameter its two copies are
        // apart in, in the rows' order.
        let mut seams: Vec<Vec<Option<usize>>> = Vec::new();
        // For each curve the two corners of its edge, the one the boundary
        // comes from first, and how far the edge's own curve in space passes
        // from each.
        let mut corner_rows: Vec<Vec<[(usize, V, f64); 2]>> = Vec::new();
        // For each curve, whether the face uses its edge twice.
        let mut twice_rows: Vec<Vec<bool>> = Vec::new();
        let mut whole = true;
        // Whether a use as the file lists it goes its edge's curve's way,
        // counting a boundary and a face that are turned round.
        let ahead = |boundary: &crate::tolerant::draft::DraftLoop,
                     listed: &crate::tolerant::draft::DraftUse| {
            let along = listed.forward == body.edges[listed.edge].curve_same_sense;
            (along == boundary.orientation) == face.same_sense
        };
        // Whether the last listed use of each edge goes the edge's way, and how
        // often the face uses the edge.
        let mut closing: BTreeMap<usize, bool> = BTreeMap::new();
        let mut used: BTreeMap<usize, usize> = BTreeMap::new();
        for boundary in &face.loops {
            for listed in &boundary.edges {
                let along = listed.forward == body.edges[listed.edge].curve_same_sense;
                closing.insert(listed.edge, along == boundary.orientation);
                *used.entry(listed.edge).or_default() += 1;
            }
        }
        'rows: for boundary in &face.loops {
            let mut row = Vec::new();
            let mut seam_row = Vec::new();
            let mut corner_row = Vec::new();
            let mut twice_row = Vec::new();
            let mut space_row = Vec::new();
            let count = boundary.edges.len();
            for n in 0..count {
                // A boundary the file turns round is travelled from its last
                // use to its first, each the other way.
                let listed = &boundary.edges[if boundary.orientation {
                    n
                } else {
                    count - 1 - n
                }];
                let usage = crate::tolerant::draft::DraftUse {
                    edge: listed.edge,
                    forward: listed.forward == boundary.orientation,
                };
                let e = &body.edges[usage.edge];
                let mut found: Vec<EntityId> = Vec::new();
                let mut space = None;
                if let Some(edge) = entity(&e.name)
                    && let Topology::Edge {
                        curve: Some(mut curve),
                        ..
                    } = parsed.topology(edge, dec).map_err(source)?
                {
                    for _ in 0..rules::NESTED {
                        let Geometry::Curve(SourceCurve::SurfaceCurve(parent, associated, ..)) =
                            parsed.geometry(curve, dec).map_err(source)?
                        else {
                            break;
                        };
                        for copy in associated {
                            if let Geometry::Curve(SourceCurve::Pcurve(basis, _)) =
                                parsed.geometry(copy, dec).map_err(source)?
                                && basis == carrier
                            {
                                found.push(copy);
                            }
                        }
                        if !found.is_empty() {
                            space = Some(parent);
                            break;
                        }
                        curve = parent;
                    }
                }
                // The parameter a seam's two curves are a whole turn apart
                // in. An edge that a face has on both hands may be written
                // with two curves at one place. It is no seam of the surface:
                // its curves go where the boundary goes, as any other's.
                let mut seam = None;
                let copy = match found[..] {
                    [one] => Some(one),
                    [first, second] => {
                        // Where each starts, and the way from there to its
                        // end.
                        let chord = |flat: &Flat| match flat {
                            Flat::Line { o, d } => [*o, *d],
                            Flat::Spline(_) => {
                                let [low, high] = flat.range().unwrap_or([0.0, 1.0]);
                                let (a, b) = (flat.at(low), flat.at(high));
                                [a, [b[0] - a[0], b[1] - a[1]]]
                            }
                        };
                        let (Some(one), Some(other)) = (
                            Flat::read(parsed, first, dec),
                            Flat::read(parsed, second, dec),
                        ) else {
                            whole = false;
                            break 'rows;
                        };
                        let ([p, way], [q, back]) = (chord(&one), chord(&other));
                        let one_place =
                            |a: [f64; 2], b: [f64; 2]| (0..2).all(|i| (a[i] - b[i]).abs() <= 0.0);
                        if one_place(p, q) && one_place(way, back) {
                            // One curve travelled both ways.
                            Some(first)
                        } else {
                            seam = (0..2).find(|axis| {
                                rounds[*axis].is_some_and(|turn| {
                                    ((p[*axis] - q[*axis]).abs() - turn).abs() <= turn / 64.0
                                })
                            });
                            let near = |meter: &mut Meter| place(surface.point(p, meter));
                            let Some(is_first) = catallax_step::takes_first(p, way, q) else {
                                return Err(failed(format!(
                                    "a seam of a face has no length in the parameters of its surface near {}",
                                    near(&mut meter)
                                )));
                            };
                            // Whether the use listed last goes the seam's way
                            // ("write::listed").
                            if closing.get(&usage.edge) != Some(&face.same_sense) {
                                return Err(failed(format!(
                                    "a seam of a face is listed so that a reader may take its two sides for each other near {}",
                                    near(&mut meter)
                                )));
                            }
                            Some(if ahead(boundary, listed) == is_first {
                                first
                            } else {
                                second
                            })
                        }
                    }
                    _ => None,
                };
                let (Some(copy), Some(space)) = (copy, space) else {
                    whole = false;
                    break 'rows;
                };
                let (Some(flat), Some(space)) = (
                    Flat::read(parsed, copy, dec),
                    carriers.curve(space, dec).map_err(super::from_import)?,
                ) else {
                    whole = false;
                    break 'rows;
                };
                dec.charge_work(2)?;
                let corners = e.vertices.map(|v| {
                    body.vertices[v]
                        .source
                        .point
                        .each_ref()
                        .map(Rational::to_f64_nearest)
                });
                let ends = corners.map(|p| space.project(p, &mut meter));
                // Each corner of the edge and how far the edge's own curve
                // passes from it, the corner the boundary comes from first.
                let mut loose = [0, 1].map(|k| {
                    (
                        e.vertices[k],
                        corners[k],
                        dist(space.point(ends[k], &mut meter).0, corners[k]),
                    )
                });
                if !usage.forward {
                    loose.reverse();
                }
                let closed = e.vertices[0] == e.vertices[1];
                let between = own_turn(
                    space.finite_range(ends, e.curve_same_sense, closed, &mut meter),
                    space.period(),
                );
                meter.charge(dec).map_err(super::from_import)?;
                let [low, high] = flat.range().unwrap_or(between);
                let along = usage.forward == e.curve_same_sense;
                // A seam of a surface that closes between limits is one of
                // those limits, all along it. A reader that works in the
                // parameters knows a seam by that and by nothing else.
                if let Some(across) = seam
                    && counted[across].is_none()
                    && let Some(ends) = limits[across]
                {
                    let [least, most] = flat.span(across, [low.min(high), low.max(high)]);
                    let off = ends
                        .into_iter()
                        .map(|end| (least - end).abs().max((most - end).abs()))
                        .fold(f64::INFINITY, f64::min);
                    if off > SEAM_ON {
                        return Err(failed(format!(
                            "a seam of a face is written {off:.1e} off the limit of its surface's parameters near {}, where a reader may take the face for another part of the surface",
                            place(surface.point(flat.at(low), &mut meter))
                        )));
                    }
                }
                row.push((flat, [low.min(high), low.max(high)], along));
                let [from, to] = between;
                space_row.push((space, [from.min(to), from.max(to)]));
                seam_row.push(seam);
                corner_row.push(loose);
                twice_row.push(used.get(&usage.edge).is_some_and(|n| *n > 1));
            }
            if !row.is_empty() {
                rows.push(row);
                seams.push(seam_row);
                corner_rows.push(corner_row);
                twice_rows.push(twice_row);
                space_rows.push(space_row);
            }
        }
        if !whole || rows.is_empty() {
            continue;
        }
        // The place "s" of the way along an edge's own curve in space, from the corner the
        // boundary leaves it at, or with "back" from the one it arrives at.
        let along = |r: usize, c: usize, back: bool, meter: &mut Meter, s: f64| {
            let (curve, [low, high]) = &space_rows[r][c];
            let s = if rows[r][c].2 != back { s } else { 1.0 - s };
            curve.point(low + (high - low) * s, meter).0
        };
        // Whether that reader repairs a crossing of the curves "c" and "n" of a boundary,
        // one after the other, "at" so far along each.
        let beside = |r: usize, c: usize, n: usize, at: [f64; 2], meter: &mut Meter| {
            let count = rows[r].len();
            [(c, n, at), (n, c, [at[1], at[0]])]
                .into_iter()
                .filter(|(before, after, _)| (before + 1) % count == *after)
                .any(|(before, after, [on_before, on_after])| {
                    let (mut own, mut other) = (Meter::default(), Meter::default());
                    let mut first = |s: f64| along(r, after, false, &mut own, s);
                    let mut second = |s: f64| along(r, before, true, &mut other, s);
                    let corner = first(0.0);
                    let repaired = reader_repairs(
                        corner,
                        [(&mut first, on_after), (&mut second, 1.0 - on_before)],
                    );
                    meter.merge(own);
                    meter.merge(other);
                    repaired
                })
        };
        // A curve's place at a part of the way along the boundary's stretch
        // of it.
        let reading = |(flat, [low, high], along): &(Flat, [f64; 2], bool), s: f64| {
            flat.at(low + (high - low) * if *along { s } else { 1.0 - s })
        };
        let last = (READINGS - 1) as f64;
        // A spline surface that closes has no parameters past its limits, and
        // a place a whole turn on is the place inside them.
        let at = |uv: [f64; 2], meter: &mut Meter| {
            let held =
                std::array::from_fn(|axis| match (rounds[axis], counted[axis], limits[axis]) {
                    (Some(turn), None, Some([low, high])) if uv[axis] < low || uv[axis] > high => {
                        low + (uv[axis] - low).rem_euclid(turn)
                    }
                    _ => uv[axis],
                });
            surface.point(held, meter)
        };
        // That reader's repair by whole turns. It puts each curve of a
        // boundary after the one before it, a whole turn on or back where
        // the file has it elsewhere ("ShapeFix_Wire::FixShifted"), and a
        // boundary inside the turn of the one that goes round the face. A
        // curve that is not a seam names the same points on any turn, so
        // this changes nothing of the face, and the outline is read as it
        // is after it. A seam's two curves stay where the file has them, and
        // at a pole nothing is moved: the place a boundary leaves a pole at
        // is the file's.
        let turns = rounds;
        let pole = |uv: [f64; 2], meter: &mut Meter| {
            (0..2).any(|axis| {
                turns[axis].is_some_and(|turn| {
                    let mut on = uv;
                    on[axis] += 0.5 * turn;
                    let (p, q) = (at(uv, meter), at(on, meter));
                    p.iter().chain(&q).all(|x| x.is_finite()) && dist(p, q) <= allow
                })
            })
        };
        let mut moves: Vec<Vec<[f64; 2]>> =
            rows.iter().map(|row| vec![[0.0; 2]; row.len()]).collect();
        for (r, row) in rows.iter().enumerate() {
            let count = row.len();
            let anchor = seams[r].iter().position(Option::is_some).unwrap_or(0);
            for step in 1..count {
                let (c, before) = ((anchor + step) % count, (anchor + step - 1) % count);
                if seams[r][c].is_some() {
                    continue;
                }
                let end = reading(&row[before], 1.0);
                let end = [end[0] + moves[r][before][0], end[1] + moves[r][before][1]];
                if pole(end, &mut meter) {
                    continue;
                }
                let start = reading(&row[c], 0.0);
                for axis in 0..2 {
                    if let Some(turn) = turns[axis] {
                        moves[r][c][axis] = ((end[axis] - start[axis]) / turn).round() * turn;
                    }
                }
            }
        }
        let mut paths: Vec<Vec<[f64; 2]>> = rows
            .iter()
            .zip(&moves)
            .map(|(row, moves)| {
                row.iter()
                    .zip(moves)
                    .flat_map(|(curve, by)| {
                        (0..READINGS).map(move |k| {
                            let uv = reading(curve, k as f64 / last);
                            [uv[0] + by[0], uv[1] + by[1]]
                        })
                    })
                    .collect()
            })
            .collect();
        // The other boundaries, each as a whole, into the turn of the one
        // with a seam, or of the first.
        let home = seams
            .iter()
            .position(|row| row.iter().any(Option::is_some))
            .unwrap_or(0);
        for axis in 0..2 {
            let Some(turn) = turns[axis] else { continue };
            let middle = |path: &[[f64; 2]]| {
                let low = path.iter().map(|uv| uv[axis]).fold(f64::INFINITY, f64::min);
                let high = path
                    .iter()
                    .map(|uv| uv[axis])
                    .fold(f64::NEG_INFINITY, f64::max);
                0.5 * (low + high)
            };
            let centre = middle(&paths[home]);
            for r in (0..paths.len()).filter(|r| *r != home) {
                let by = ((centre - middle(&paths[r])) / turn).round() * turn;
                if by.abs() > 0.0 {
                    for uv in &mut paths[r] {
                        uv[axis] += by;
                    }
                    for own in &mut moves[r] {
                        own[axis] += by;
                    }
                }
            }
        }
        let paths = paths;
        let near = |meter: &mut Meter| place(at(paths[0][0], meter));
        // Where one curve ends the next begins: at one place of the
        // parameters, or along a side of them that is one point of space.
        // A reader that works in the parameters closes the outline there
        // itself where the file does not. Between two ends a millionth of a
        // millimetre apart it puts an edge of no length, and a curve that
        // stops a little short of a pole leaves a small circle round the pole
        // open: it has two places there and no boundary between them.
        //
        // The surface's greatest stretch along each parameter over the face,
        // in millimetres for one of the parameter: that reader turns its
        // tolerance into a distance in the parameters by it.
        let stretch: [f64; 2] = {
            // Over the whole of a parameter that has limits, as that
            // reader's bound is, and over the face where it has none.
            let all = || paths.iter().flatten();
            let (low, high): ([f64; 2], [f64; 2]) = (
                std::array::from_fn(|i| {
                    limits[i].map_or_else(
                        || all().map(|uv| uv[i]).fold(f64::INFINITY, f64::min),
                        |[low, _]| low,
                    )
                }),
                std::array::from_fn(|i| {
                    limits[i].map_or_else(
                        || all().map(|uv| uv[i]).fold(f64::NEG_INFINITY, f64::max),
                        |[_, high]| high,
                    )
                }),
            );
            greatest_stretch(low, high, |uv| at(uv, &mut meter))
        };
        for (r, path) in paths.iter().enumerate() {
            for k in (READINGS - 1..path.len()).step_by(READINGS) {
                let (a, b) = (path[k], path[(k + 1) % path.len()]);
                let middle = [0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1])];
                let [p, q, m] = [a, b, middle].map(|uv| at(uv, &mut meter));
                if [p, q, m].iter().flatten().any(|x| !x.is_finite()) {
                    continue;
                }
                // The corner the two curves meet at, and how wide a reader
                // has it: what the file states, or how far the two edges'
                // own curves pass from it where that is more.
                let c = k / READINGS;
                let next = (c + 1) % corner_rows[r].len();
                let ((vertex, corner, one), (_, _, other)) =
                    (corner_rows[r][c][1], corner_rows[r][next][0]);
                let own = STATED_CORNER.max(one).max(other);
                // One place. A curve written by its controls can end where
                // the next begins, and does: no farther from it in the
                // parameters than a share of the corner's width makes by the
                // surface's stretch. That holds a curve the writer can move:
                // one of an edge the face uses once, whose end is one place
                // of the face with the other's or has room to be moved there
                // ("write::step" joins those). A straight line along a
                // parameter, a seam and the path of a short edge at a loose
                // corner are where their edges are.
                let apart = (a[0] - b[0]).hypot(a[1] - b[1]);
                // Half of what the writer joins by, on both counts, so that a
                // last digit does not set the check and the writer apart:
                // the writer measures from its edges' own ends, and this from
                // where the corners' feet are.
                let close_by = dist(p, q) <= super::write::CLOSE;
                let room = |k: usize, start: bool, to: [f64; 2]| {
                    let (Flat::Spline(s), _, along) = &rows[r][k] else {
                        return false;
                    };
                    let n = s.controls.len();
                    let straight = s.degree == 1 && n == 2;
                    if twice_rows[r][k] || straight || n < 2 {
                        return false;
                    }
                    let by = moves[r][k];
                    let (own, inner) = if start == *along {
                        (s.controls[0], s.controls[1])
                    } else {
                        (s.controls[n - 1], s.controls[n - 2])
                    };
                    close_by
                        || (to[0] - own[0] - by[0]).hypot(to[1] - own[1] - by[1])
                            <= 0.125 * (inner[0] - own[0]).hypot(inner[1] - own[1])
                };
                let fitted = room(next, true, a) || room(c, false, b);
                let share = corner_share(surface.is_round());
                // A way across the parameters is a side of them that is one
                // point: to the last digits, or all of it within the corner,
                // as where a boundary passes beside a pole more closely than
                // its edges end at the corner.
                let jump = (0..2).any(|axis| {
                    turns[axis].is_some_and(|turn| (a[axis] - b[axis]).abs() > turn / 64.0)
                });
                if jump {
                    let off = dist(p, q).max(dist(p, m));
                    let digits =
                        64.0 * f64::EPSILON * p.iter().fold(0.0f64, |most, x| most.max(x.abs()));
                    let within = [p, q, m].iter().all(|x| dist(*x, corner) <= one + other);
                    if off > ONE_POINT + digits && !within {
                        return Err(failed(format!(
                            "a boundary of a face passes a pole of its surface {off:.1e} mm off it in the parameters near {}, where a reader may take the face for another part of the surface",
                            place(p)
                        )));
                    }
                } else {
                    // Two ends farther apart in space than twice the corner
                    // is wide are two places, and that reader widens the
                    // corner to hold them. Nearer, it asks whether they are
                    // one place in the parameters.
                    // The width over every edge of the corner is asked only
                    // where these two edges' own does not settle it: it is
                    // no less, and reading it costs work on every corner.
                    let long = apart * stretch[0].min(stretch[1]) * share;
                    let wide = if fitted && long > own + STATED_CORNER {
                        let width = match widths.get(&vertex) {
                            Some(width) => *width,
                            None => {
                                let width =
                                    corner_width(vertex, body, parsed, carriers, &mut meter, dec)?;
                                widths.insert(vertex, width);
                                width
                            }
                        };
                        own.max(width)
                    } else {
                        own
                    };
                    let spread = dist(p, q).max(dist(p, m)).max(dist(q, m));
                    if spread <= 2.0 * wide && fitted && long > wide + STATED_CORNER {
                        return Err(failed(format!(
                            "two curves of a boundary of a face end {apart:.1e} apart in the parameters at their corner near {}, where a reader may put an edge of no length between them and lose the face",
                            place(p)
                        )));
                    }
                }
                if dist(p, q) > allow || dist(p, m) > allow {
                    return Err(failed(format!(
                        "a boundary of a face does not go on in the parameters of its surface near {}",
                        place(p)
                    )));
                }
            }
        }
        meter.charge(dec).map_err(super::from_import)?;
        // All of a face with a seam within one turn: between the seam's two
        // copies, which are a turn apart. The seam of an opened part may
        // lean, and then no one value bounds the turn.
        for (axis, period) in rounds.into_iter().enumerate() {
            let Some(period) = period else { continue };
            // The readings of the seams that close this parameter.
            let mut seam = [f64::INFINITY, f64::NEG_INFINITY];
            for (row, flags) in seams.iter().enumerate() {
                for (n, flag) in flags.iter().enumerate() {
                    if *flag != Some(axis) {
                        continue;
                    }
                    for uv in &paths[row][n * READINGS..(n + 1) * READINGS] {
                        seam = [seam[0].min(uv[axis]), seam[1].max(uv[axis])];
                    }
                }
            }
            let slack = 1e-6 * period;
            let apart = seam[1] - seam[0] > 0.5 * period;
            // A face with no seam here may reach over more than a turn in
            // all and still nowhere lie over itself, as a strip that winds
            // up a cylinder does: OpenCASCADE reads one right. What it must
            // not do is lie over itself a turn on, and the points beside
            // its curves ask that.
            if !apart {
                continue;
            }
            let [low, high] = seam;
            // A boundary may pass the window's side by as little as its
            // corners are off: by a length on the surface, not by a part of
            // the turn.
            let mut within = !apart || seam[1] - seam[0] < 1.5 * period;
            for uv in paths.iter().flatten() {
                let kept = uv[axis].clamp(low - slack, high + slack);
                if (kept - uv[axis]).abs() > 0.0 {
                    let mut on = *uv;
                    on[axis] = kept;
                    within &= dist(at(*uv, &mut meter), at(on, &mut meter)) <= allow;
                }
            }
            if !within {
                return Err(failed(format!(
                    "the boundaries of a face are written over more than one turn of its surface near {}",
                    near(&mut meter)
                )));
            }
        }
        // No boundary crosses itself or another. Two stretches between
        // readings that cross are read again more finely, since the curves
        // they stand for may lie clear of each other.
        let stretches: Vec<(usize, usize, [[f64; 2]; 2])> = paths
            .iter()
            .enumerate()
            .flat_map(|(row, path)| {
                (0..path.len()).map(move |k| (row, k, [path[k], path[(k + 1) % path.len()]]))
            })
            .collect();
        dec.charge_work(4 + stretches.len() as u64 / 4)?;
        let finer = |row: usize, k: usize, ends: [[f64; 2]; 2]| -> Vec<[f64; 2]> {
            if k % READINGS == READINGS - 1 {
                return ends.to_vec();
            }
            let (curve, by) = (&rows[row][k / READINGS], moves[row][k / READINGS]);
            let from = (k % READINGS) as f64 / last;
            // The two ends are the readings themselves, to the last digit:
            // read again they may be a digit off, and an outline whose
            // stretches do not end on each other lets a line through at a
            // corner.
            (0..=8)
                .map(|n| match n {
                    0 => ends[0],
                    8 => ends[1],
                    _ => {
                        let uv = reading(curve, from + f64::from(n) / (8.0 * last));
                        [uv[0] + by[0], uv[1] + by[1]]
                    }
                })
                .collect()
        };
        // The ends of a stretch that are ends of a curve: corners of the
        // outline. Two boundaries may meet at a corner, and their curves in
        // the parameters meet there no closer than they are written, so a
        // crossing that near a corner is the corner.
        let corners = |k: usize, ends: [[f64; 2]; 2]| -> Vec<[f64; 2]> {
            let at = k % READINGS;
            let mut out = Vec::new();
            if at == 0 || at == READINGS - 1 {
                out.push(ends[0]);
            }
            if at >= READINGS - 2 {
                out.push(ends[1]);
            }
            out
        };
        // Two stretches can cross only where their spans of the first
        // parameter meet. So they are taken in the order they start there,
        // and each is held against those that start before it ends: a face
        // with a thousand holes has a million stretches' pairs, and few of
        // them side by side.
        let span = |i: usize| {
            let [from, to] = stretches[i].2;
            [from[0].min(to[0]), from[0].max(to[0])]
        };
        let mut order: Vec<usize> = (0..stretches.len()).collect();
        order.sort_by(|a, b| span(*a)[0].total_cmp(&span(*b)[0]));
        let mut held = 0u64;
        for (first, one) in order.iter().enumerate() {
            let ends = span(*one)[1];
            if held >= 64 {
                dec.charge_work(held / 64)?;
                held %= 64;
            }
            for two in &order[first + 1..] {
                if span(*two)[0] > ends {
                    break;
                }
                held += 1;
                let ((row, k, a), (other, n, b)) =
                    (&stretches[*one.min(two)], &stretches[*one.max(two)]);
                if !crossing(*a, *b) {
                    continue;
                }
                let (fine, others) = (finer(*row, *k, *a), finer(*other, *n, *b));
                let mut crosses = false;
                for (i, x) in fine.windows(2).enumerate() {
                    for (j, y) in others.windows(2).enumerate() {
                        if !crossing([x[0], x[1]], [y[0], y[1]]) {
                            continue;
                        }
                        // Where the two cross, from the first's ends.
                        let (d, e) = (
                            [x[1][0] - x[0][0], x[1][1] - x[0][1]],
                            [y[1][0] - y[0][0], y[1][1] - y[0][1]],
                        );
                        let from = [y[0][0] - x[0][0], y[0][1] - x[0][1]];
                        let s = (from[0] * e[1] - from[1] * e[0]) / (d[0] * e[1] - d[1] * e[0]);
                        let p = at([x[0][0] + s * d[0], x[0][1] + s * d[1]], &mut meter);
                        let mut forgiven = corners(*k, *a)
                            .into_iter()
                            .chain(corners(*n, *b))
                            .any(|uv| dist(at(uv, &mut meter), p) <= allow);
                        // Two curves one after the other that cross beside their corner.
                        let stretch = [*k % READINGS, *n % READINGS];
                        if !forgiven && row == other && stretch.iter().all(|k| *k < READINGS - 1) {
                            let u = (from[0] * d[1] - from[1] * d[0]) / (d[0] * e[1] - d[1] * e[0]);
                            let on = [(stretch[0], i, s), (stretch[1], j, u)]
                                .map(|(k, part, s)| (k as f64 + (part as f64 + s) / 8.0) / last);
                            let [c, n] = [*k / READINGS, *n / READINGS];
                            forgiven = c != n && beside(*row, c, n, on, &mut meter);
                        }
                        crosses |= !forgiven;
                    }
                }
                if crosses {
                    let p = at(a[0], &mut meter);
                    return Err(failed(format!(
                        "the boundaries of a face cross in the parameters of its surface near {}",
                        place(p)
                    )));
                }
            }
        }
        // Two curves that leave one corner do not come together again beside
        // it: within the corner the crossings above are forgiven, and that
        // reader's corner is far smaller ("meet_again").
        for (r, row) in rows.iter().enumerate() {
            let count = row.len();
            for c in 0..count {
                let next = (c + 1) % count;
                if next == c {
                    continue;
                }
                dec.charge_work(1)?;
                let (before, after) = ((&row[c], moves[r][c]), (&row[next], moves[r][next]));
                let leaving = |s: f64| {
                    let uv = reading(after.0, s);
                    [uv[0] + after.1[0], uv[1] + after.1[1]]
                };
                let arriving = |s: f64| {
                    let uv = reading(before.0, 1.0 - s);
                    [uv[0] + before.1[0], uv[1] + before.1[1]]
                };
                let closed_form = matches!(
                    (&before.0.0, &after.0.0),
                    (Flat::Line { .. }, Flat::Line { .. })
                );
                // The two edges in space, each from the corner.
                let (mut own, mut other) = (Meter::default(), Meter::default());
                let (followed, found) = meet_again(
                    &leaving,
                    &arriving,
                    closed_form,
                    &mut |uv: [f64; 2]| at(uv, &mut meter),
                    &mut |s, t| {
                        let mut first = |s: f64| along(r, next, false, &mut own, s);
                        let mut second = |s: f64| along(r, c, true, &mut other, s);
                        let corner = first(0.0);
                        reader_repairs(corner, [(&mut first, s), (&mut second, t)])
                    },
                );
                own.charge(dec).map_err(super::from_import)?;
                other.charge(dec).map_err(super::from_import)?;
                if followed {
                    dec.charge_work(32)?;
                }
                if let Some(p) = found {
                    return Err(failed(format!(
                        "two boundaries of a face that leave one corner come together again near {}",
                        place(p)
                    )));
                }
            }
        }
        // The face is on the left of its boundaries: what they hold in all
        // is more than nothing. Each curve gives what it sweeps itself, as
        // it is written. A sum over the chords between its readings is
        // larger for a rim written as two curves than for the same rim
        // written as one, and on a thin ring by more than the ring holds.
        let mut area = 0.0;
        for (r, row) in rows.iter().enumerate() {
            let path = &paths[r];
            for (c, (flat, range, along)) in row.iter().enumerate() {
                let [from, to] = range.map(|t| flat.at(t));
                // A whole turn on, the same curve sweeps what its move and
                // its chord span more.
                let by = moves[r][c];
                let own = flat.swept(*range)
                    + 0.5 * (by[0] * (to[1] - from[1]) - by[1] * (to[0] - from[0]));
                area += if *along { own } else { -own };
                // The straight way from its end to where the next starts: no
                // way at all where they meet, and a side of the parameters
                // at a pole.
                let (a, b) = (
                    path[(c + 1) * READINGS - 1],
                    path[(c + 1) * READINGS % path.len()],
                );
                area += 0.5 * (a[0] * b[1] - a[1] * b[0]);
            }
        }
        if (area > 0.0) != face.same_sense {
            return Err(failed(format!(
                "a face is written on the right of its boundaries in the parameters of its surface near {}",
                near(&mut meter)
            )));
        }
        // A point on either hand of the middle of each curve, and whether
        // these curves have it inside the face: an odd count of crossings on
        // the way out along one parameter.
        // A point beside a seam is on the far side of the window, a turn
        // away, so every turn of the point is asked.
        let periods = rounds;
        // The outline by its finer readings: a curve that bends between two
        // readings, as the end of a slot does, is farther from the straight
        // way between them than a point beside it is put.
        let mut outline: Vec<[[f64; 2]; 2]> = stretches
            .iter()
            .flat_map(|(row, k, ends)| {
                let fine = finer(*row, *k, *ends);
                fine.windows(2).map(|w| [w[0], w[1]]).collect::<Vec<_>>()
            })
            .collect();
        // In the order they start along the second parameter, with how far
        // the longest of them goes on along it: a line out from a point can
        // cross only the stretches that start no farther than that below
        // it, and the others are not asked.
        let low = |[x, y]: &[[f64; 2]; 2]| x[1].min(y[1]);
        outline.sort_by(|a, b| low(a).total_cmp(&low(b)));
        let tallest = outline
            .iter()
            .map(|[x, y]| (x[1] - y[1]).abs())
            .fold(0.0, f64::max);
        let asked = std::cell::Cell::new(0u64);
        let span = super::outline::spans(&outline.concat());
        let inside = |p: [f64; 2]| {
            let turns = |axis: usize| super::outline::onto(p[axis], span[axis], periods[axis]);
            turns(0).any(|a| {
                turns(1).any(|b| {
                    let p = [p[0] + a, p[1] + b];
                    let mut odd = false;
                    let from = outline.partition_point(|s| low(s) < p[1] - tallest);
                    for [x, y] in outline[from..].iter().take_while(|s| low(s) <= p[1]) {
                        asked.set(asked.get() + 1);
                        if (x[1] > p[1]) != (y[1] > p[1])
                            && p[0] < x[0] + (p[1] - x[1]) / (y[1] - x[1]) * (y[0] - x[0])
                        {
                            odd = !odd;
                        }
                    }
                    odd
                })
            })
        };
        // In a parameter that does not close, the surface may end where the
        // boundaries do, as at a pole. Past it the parameters name other
        // points, and such a place is not asked.
        let reach: [Option<[f64; 2]>; 2] = std::array::from_fn(|axis| {
            periods[axis].is_none().then(|| {
                let all = || paths.iter().flatten().map(|uv| uv[axis]);
                [
                    all().fold(f64::INFINITY, f64::min),
                    all().fold(f64::NEG_INFINITY, f64::max),
                ]
            })
        });
        let reached = |uv: [f64; 2]| {
            (0..2).all(|axis| {
                reach[axis].is_none_or(|[low, high]| low <= uv[axis] && uv[axis] <= high)
            })
        };
        for (row, k, ends) in &stretches {
            if k % READINGS != READINGS / 2 {
                continue;
            }
            // Three of the finer readings in the middle of the stretch: the
            // point is put beside the middle one, on the curve itself.
            let fine = finer(*row, *k, *ends);
            let [a, middle, b] = [fine[3], fine[4], fine[5]];
            let (p, q) = (at(a, &mut meter), at(b, &mut meter));
            let flat_long = (b[0] - a[0]).hypot(b[1] - a[1]);
            let long = dist(p, q);
            if !(long.is_finite() && long > 0.0 && flat_long > 0.0) {
                continue;
            }
            // How far the curve is there from the straight way between the
            // readings on either side.
            let bend = ((middle[0] - a[0]) * (b[1] - a[1]) - (middle[1] - a[1]) * (b[0] - a[0]))
                .abs()
                / flat_long;
            // A quarter of that span to the side, and no point where the
            // curve bends by a quarter as much: it would not be known which
            // side of the curve it is on.
            let side = [-(b[1] - a[1]) / flat_long, (b[0] - a[0]) / flat_long];
            let foot = at(middle, &mut meter);
            // In a parameter that goes round, no farther than a
            // thirty-second of a turn: beside a long edge of a thin round a
            // quarter of the span is turns away, where the outline is not
            // asked and the point is anywhere on the round.
            let held = |step: f64| {
                (0..2).fold(step, |step, axis| match periods[axis] {
                    Some(turn) if side[axis].abs() > 0.0 => {
                        step.min(turn / (32.0 * side[axis].abs()))
                    }
                    _ => step,
                })
            };
            for hand in [1.0, -1.0] {
                let mut step = held(0.25 * flat_long);
                for _ in 0..2 {
                    let uv = [
                        middle[0] + hand * step * side[0],
                        middle[1] + hand * step * side[1],
                    ];
                    let reach = dist(at(uv, &mut meter), foot);
                    if reach.is_finite() && reach > 0.0 {
                        step = held(step * 0.25 * long / reach);
                    }
                }
                if step < 4.0 * bend {
                    continue;
                }
                let uv = [
                    middle[0] + hand * step * side[0],
                    middle[1] + hand * step * side[1],
                ];
                let point = at(uv, &mut meter);
                let off = dist(point, foot);
                if point.iter().all(|x| x.is_finite()) && off > 4.0 * allow && reached(uv) {
                    probes.push(Probe {
                        face: id,
                        at: point,
                        inside: inside(uv),
                        off,
                    });
                }
            }
        }
        if asked.get() >= 64 {
            dec.charge_work(asked.get() / 64)?;
        }
        meter.charge(dec).map_err(super::from_import)?;
    }
    Ok(probes)
}

/// The points beside a written face's boundaries are in the face by its
/// edges where they are by its curves in the parameters, and out where they
/// are out. A point that the edges leave on the boundary, or nearer to it
/// than the two may be apart, tells nothing.
fn agree(
    read: &Read<'_>,
    names: &[EntityId],
    probes: &[Probe],
    stated: f64,
    dec: &mut Decider,
) -> Result<(), Refusal> {
    // The probes name their faces by the file's entities. Where the faces
    // read are not those entities in their order, no probe can be placed, and
    // the second reading would be left out without a word.
    let lost = || failed("the faces read back are not the written file's faces in their order");
    if names.len() != read.solid.faces().len() {
        return Err(lost());
    }
    let allow = 1.5 * stated + 1e-3;
    let index: BTreeMap<EntityId, usize> =
        names.iter().enumerate().map(|(k, id)| (*id, k)).collect();
    for probe in probes {
        let face = index.get(&probe.face).ok_or_else(lost)?;
        dec.charge_work(2)?;
        let by_edges = match read.beside(*face, probe.at, allow.min(0.25 * probe.off)) {
            Place::In => true,
            Place::Out => false,
            Place::On(_) => continue,
        };
        if by_edges != probe.inside {
            return Err(failed(format!(
                "a face is not the part of its surface in the parameters that its edges bound near {}",
                place(probe.at)
            )));
        }
    }
    read.charge(dec)
}

/// A result read back: its bodies as one solid, the entity of each face, the points
/// to ask it at, and each body's gaps.
type Reread = (Solid, Vec<EntityId>, Vec<Probe>, Vec<Vec<EdgeGap>>);

/// Every body of an opened result as one solid, each read from the file's own
/// entities and measured, with the entity of each face in the order read.
fn read_bodies(
    file: &FileSource,
    parts: &[reading::Part],
    mut held: Held,
    stated: f64,
    carried: &BTreeSet<EntityId>,
    dec: &mut Decider,
) -> Result<Reread, Refusal> {
    let mut all = Solid::default();
    let mut measured = Vec::new();
    let mut names = Vec::new();
    let mut probes = Vec::new();
    let (parsed, scale, angles) = (&*file.parsed, file.declared.mm_per_unit(), &file.angles);
    for part in parts {
        let sheet = !part.found.closed;
        let body = &part.draft;
        let mut carriers = PlainReader::new(parsed, scale, angles);
        carriers.swap(std::mem::take(&mut held));
        // The writer gives angles in radians, and so do the copies it writes.
        if matches!(angles, AngleUnit::Radians) {
            copies(body, parsed, &mut carriers, stated, carried, dec)?;
            probes.extend(outlines(body, parsed, &mut carriers, stated, carried, dec)?);
        }
        let asked = crate::tolerant::filled::Asked::READ;
        let filled =
            crate::tolerant::filled::fill_from(&mut carriers, scale, angles, body, asked, dec)
                .map_err(super::from_import)?;
        held = carriers.swap(Held::default());
        let (mut solid, sources) =
            super::taken::taken_named(&filled.model, filled.body, sheet, &|_| Vec::new(), dec)?;
        let named: BTreeMap<_, _> = filled
            .faces
            .iter()
            .map(|(name, face)| (*face, name.as_str()))
            .collect();
        let faces: Vec<&str> = filled
            .model
            .faces_of_body(filled.body)
            .iter()
            .map(|face| named[face])
            .collect();
        names.extend(faces.iter().map(|name| entity(name).unwrap_or(0)));
        let places: BTreeMap<_, _> = (filled.edges.iter().enumerate())
            .filter_map(|(place, (_, edge))| Some(((*edge)?, place)))
            .collect();
        // What the opening stores for an edge or a corner is the file's own
        // word. Each is measured here against its faces, from nothing.
        for e in solid.edges_mut() {
            e.tol = 0.0;
        }
        for v in solid.vertices_mut() {
            v.tol = 0.0;
        }
        let mut gaps: Vec<EdgeGap> = (body.edges.iter())
            .map(|edge| EdgeGap::unmeasured(&edge.name))
            .collect();
        let mut tell = |edge: usize, face: Option<usize>, gap| {
            let edge = &mut gaps[places[&sources[edge]]];
            match face {
                Some(face) => edge.meets(faces[face], gap),
                None => edge.ends(gap),
            }
        };
        solid.measure_told(&|_| true, &mut tell, dec)?;
        // A body whose faces are all copied from the one before is as it was.
        let names = body.shells.iter().flat_map(|shell| &shell.faces);
        let mut ids = names.map(|face| entity(&face.name));
        let known = ids.all(|id| id.is_some_and(|id| carried.contains(&id)));
        if !solid.sheet && !known {
            solid.check_volume(dec)?;
        }
        measured.push(gaps);
        all.append(&solid);
    }
    Ok((all, names, probes, measured))
}

/// Writes a result, reads the bytes back and judges that body against the
/// bodies the result was made from: the first, and those united with it, cut
/// from it or met with it. Where nothing is left there is nothing to write,
/// and the inputs are judged against no body.
pub(super) fn judge<'a>(
    inputs: &[impl Into<Input<'a>> + Copy],
    kind: Kind,
    result: Option<&Solid>,
    dec: &mut Decider,
) -> Result<(Judged, Option<Kept>), Refusal> {
    let (judged, kept, _) = judge_read(inputs, kind, result, dec)?;
    Ok((judged, kept))
}

/// [`judge`], and the body as it was read back from the written bytes, for
/// what else is to be asked of the file.
pub(super) fn judge_read<'a>(
    inputs: &[impl Into<Input<'a>> + Copy],
    kind: Kind,
    result: Option<&Solid>,
    dec: &mut Decider,
) -> Result<(Judged, Option<Kept>, Option<Solid>), Refusal> {
    let inputs: Vec<Input<'a>> = inputs.iter().map(|input| (*input).into()).collect();
    judge_along(&inputs, kind, None, result, dec)
}

/// Judges one half of a body that a sheet parts: the body without its other
/// half. The two halves have most of their faces from the body, and there is
/// nothing to look for between a face and itself. So the lines that look for a
/// cut that was missed are placed where the body and the sheet come near each
/// other. Every face of the body and of the halves is read as for a Boolean.
pub(super) fn judge_half(
    [body, other]: [Input<'_>; 2],
    sheet: &Solid,
    half: &Solid,
    dec: &mut Decider,
) -> Result<Option<Kept>, Refusal> {
    let inputs = [body, other];
    let (_, kept, _) = judge_along(&inputs, Kind::Subtract, Some(sheet), Some(half), dec)?;
    Ok(kept)
}

/// [`judge_read`]. With a sheet, the lines between two inputs are placed between
/// the first and the sheet.
fn judge_along(
    inputs: &[Input<'_>],
    kind: Kind,
    sheet: Option<&Solid>,
    result: Option<&Solid>,
    dec: &mut Decider,
) -> Result<(Judged, Option<Kept>, Option<Solid>), Refusal> {
    let Some(result) = result else {
        return judge_file(inputs, kind, sheet, None, dec);
    };
    let solid = |found: &(_, Option<Kept>, _)| {
        let kept = found.1.as_ref();
        kept.is_some_and(|kept| kept.is_as(result))
    };
    judged_file(result, dec, solid, |file, patches, dec| {
        judge_file(inputs, kind, sheet, Some((&file, patches)), dec)
    })
}

/// [`judge_along`], for a result that is written.
fn judge_file(
    inputs: &[Input<'_>],
    kind: Kind,
    sheet: Option<&Solid>,
    file: Option<(&Written, Patches)>,
    dec: &mut Decider,
) -> Result<(Judged, Option<Kept>, Option<Solid>), Refusal> {
    let mut judged = Judged::default();
    let mut kept = None;
    let back = match file {
        Some((written, patches)) => {
            let whose = carried(&written.bytes, inputs, patches, dec)?;
            let carried: BTreeSet<EntityId> = whose.keys().copied().collect();
            let (back, names, probes, opened) =
                read_back(&written.bytes, &written.known, &carried, dec)?;
            kept = Some(opened.of(written, patches));
            if back.faces().len() != written.faces.len() {
                return Err(failed(format!(
                    "the written file reads back with {} faces for {}",
                    back.faces().len(),
                    written.faces.len()
                )));
            }
            // Which of the faces read are an input's own. Where the faces
            // read are not the entities in their order, none is taken so.
            let own: Vec<bool> = if names.len() == back.faces().len() {
                names.iter().map(|name| carried.contains(name)).collect()
            } else {
                vec![false; back.faces().len()]
            };
            judged.carried = own.iter().filter(|own| **own).count();
            // The face of an input that each face read is, where that is told.
            let whose: Vec<Option<(usize, usize)>> = if names.len() == back.faces().len() {
                names
                    .iter()
                    .map(|name| whose.get(name).copied().flatten())
                    .collect()
            } else {
                vec![None; back.faces().len()]
            };
            Some((back, own, whose, names, probes))
        }
        None => None,
    };
    let (back, own, whose, names, probes) = match back {
        Some((back, own, whose, names, probes)) => (Some(back), own, whose, names, probes),
        None => (None, Vec::new(), Vec::new(), Vec::new(), Vec::new()),
    };
    // One reading of the body read back serves every rule: its edges'
    // chords and its faces' boxes and boundaries are made once.
    let read = match &back {
        Some(back) => Some(Read::new(back, dec)?),
        None => None,
    };
    if let (Some(read), Some(kept)) = (&read, &kept) {
        // What the file says its edges and corners are off by at the most.
        let stated = crate::recorded::recorded_tolerance(&kept.bytes)
            .map_or(0.0, |recorded| recorded.to_f64_nearest());
        shape(read, &own, stated, &mut judged, dec)?;
        agree(read, &names, &probes, stated, dec)?;
    }
    let mut reads = Vec::with_capacity(inputs.len());
    for input in inputs {
        reads.push(Read::new(input.solid, dec)?);
    }
    let reads: Vec<&Read<'_>> = reads.iter().collect();
    let mut of: Vec<BTreeMap<usize, usize>> = vec![BTreeMap::new(); inputs.len()];
    for (face, whose) in whose.iter().enumerate() {
        if let Some((input, own)) = whose {
            of[*input].insert(*own, face);
        }
    }
    let fresh: Vec<usize> = (0..whose.len())
        .filter(|face| whose[*face].is_none())
        .collect();
    let given = read.as_ref().map(|read| Back {
        read,
        of: &of,
        fresh: &fresh,
    });
    match (sheet, given) {
        (Some(sheet), Some(back)) => {
            let sheet = Read::new(sheet, dec)?;
            let two = [reads[0], &sheet];
            membership_of_two(&reads, two, 24, kind, given, &mut judged, dec)?;
            cover(&reads, kind, back, &mut judged, dec)?;
            sheet.charge(dec)?;
        }
        _ => membership(&reads, kind, given, &mut judged, dec)?,
    }
    for read in reads.iter().copied().chain(&read) {
        read.charge(dec)?;
    }
    drop(read);
    Ok((judged, kept, back))
}

/// Writes a body and judges the written file against the body itself: for a
/// body that no judged operation made as it stands, such as a copy that was
/// moved or turned over, bodies set side by side, or an opened part given a
/// pose. Nothing of it is taken as read before: every face of the file is
/// held to the shape rules and read a second time from its curves in the
/// parameters, and lines through every shell and through faces all over it
/// must find the file where the body is.
pub(super) fn written(solid: &Solid, dec: &mut Decider) -> Result<Kept, Refusal> {
    let as_given = |kept: &Kept| kept.is_as(solid);
    judged_file(solid, dec, as_given, |file, patches, dec| {
        let kept = written_file(solid, &file, dec)?;
        Ok(kept.of(&file, patches))
    })
}

/// [`written`], for one file of the body.
fn written_file(solid: &Solid, file: &Written, dec: &mut Decider) -> Result<Kept, Refusal> {
    let mut judged = Judged::default();
    let (back, names, probes, kept) = read_back(&file.bytes, &file.known, &BTreeSet::new(), dec)?;
    if back.faces().len() != file.faces.len() {
        return Err(failed(format!(
            "the written file reads back with {} faces for {}",
            back.faces().len(),
            file.faces.len()
        )));
    }
    let stated = crate::recorded::recorded_tolerance(&kept.bytes)
        .map_or(0.0, |recorded| recorded.to_f64_nearest());
    let read = Read::new(&back, dec)?;
    shape(
        &read,
        &vec![false; back.faces().len()],
        stated,
        &mut judged,
        dec,
    )?;
    agree(&read, &names, &probes, stated, dec)?;
    let own = Read::new(solid, dec)?;
    let all: Vec<usize> = (0..back.faces().len()).collect();
    let none = [BTreeMap::new()];
    let result = Back {
        read: &read,
        of: &none,
        fresh: &all,
    };
    let mut line = |p: V, way: V, dec: &mut Decider| {
        along_line(&[&own], Kind::Unite, Some(result), p, way, dec).map(|told| told.is_some())
    };
    // As many faces as a part of middling size has, spread over the body,
    // and then a face of every shell that none of those is in.
    let step = back.faces().len().div_ceil(FACES_READ).max(1);
    let mut told: BTreeSet<usize> = BTreeSet::new();
    for face in (0..back.faces().len()).step_by(step) {
        if read_face(&read, face, &mut line, dec)? == Some(true) {
            told.insert(face);
        }
    }
    for shell in back.shells() {
        if shell.iter().all(|face| !told.contains(face)) {
            read_shell(&read, &shell, &mut line, dec)?;
        }
    }
    read.charge(dec)?;
    Ok(kept)
}

/// Writes a body that is judged or opened bodies, each moved and set beside
/// the others, and judges the file by the motion and the numbers.
///
/// Such a body has nothing that was not judged before but where it stands
/// and how its file is written. So the file read back is held to this: every
/// corner of each body, moved, is a corner of the file; every edge, at three
/// places along it, lies on an edge of the file; and at each such place the
/// file has a face that looks the way the body's face there does. Every
/// seam is held to its rule and every face with a seam at a pole is read a
/// second time, as for any file, and a line goes through every shell. The
/// faces are not read one by one again, which for a large part costs more
/// than a step has.
pub(super) fn moved(
    solid: &Solid,
    parts: &[(Arc<Solid>, super::geom::Map)],
    dec: &mut Decider,
) -> Result<Kept, Refusal> {
    let as_given = |kept: &Kept| kept.is_as(solid);
    judged_file(solid, dec, as_given, |file, patches, dec| {
        let kept = moved_file(solid, parts, &file, dec)?;
        Ok(kept.of(&file, patches))
    })
}

/// [`moved`], for one file of the body.
fn moved_file(
    solid: &Solid,
    parts: &[(Arc<Solid>, super::geom::Map)],
    file: &Written,
    dec: &mut Decider,
) -> Result<Kept, Refusal> {
    let (back, names, probes, kept) = read_back(&file.bytes, &file.known, &BTreeSet::new(), dec)?;
    if back.faces().len() != file.faces.len() {
        return Err(failed(format!(
            "the written file reads back with {} faces for {}",
            back.faces().len(),
            file.faces.len()
        )));
    }
    if !solid.sheet {
        back.check_closed()
            .map_err(|why| failed(format!("the written body is not closed: {why}")))?;
    }
    let stated = crate::recorded::recorded_tolerance(&kept.bytes)
        .map_or(0.0, |recorded| recorded.to_f64_nearest());
    let read = Read::new(&back, dec)?;
    agree(&read, &names, &probes, stated, dec)?;
    let reach = |tol: f64| tol + stated + 4.0 * JOIN;
    let lost = |what: &str, p: V| {
        failed(format!(
            "{what} of a body that was only moved is not in the written file near {}",
            place(p)
        ))
    };
    // The file's corners and edges by their boxes, each as wide as the
    // loosest corner or edge of any part may be off. A part has as many of
    // each as the file, so asking every one for every place would grow with
    // the square of the part, and so would asking every edge of a face with
    // many holes for every place on it.
    //
    // What is read is counted in boxes and charged at the rate of a face's
    // chords, 256 to a unit of work. A search for the nearest point of an
    // edge reads its chords and then steps along its curve, and counts as 64.
    const BOXES: u64 = 256;
    const SEARCH: u64 = 64;
    let loose = |tol: &dyn Fn(&Solid) -> f64| {
        let parts = parts.iter().map(|(source, _)| tol(source));
        reach(parts.fold(0.0, f64::max))
    };
    let by = loose(&|source| source.vertices().iter().map(|v| v.tol).fold(0.0, f64::max));
    let corner_boxes: Vec<Bounds> = back
        .vertices()
        .iter()
        .map(|w| {
            Bounds {
                low: w.p,
                high: w.p,
            }
            .grown(by + w.tol)
        })
        .collect();
    let by = loose(&|source| source.edges().iter().map(|e| e.tol).fold(0.0, f64::max));
    let edge_boxes: Vec<Bounds> = (0..back.edges().len())
        .map(|edge| read.chords[edge].bounds.grown(by + back.edges()[edge].tol))
        .collect();
    let tree = |boxes: &[Bounds]| Bvh::new(boxes.iter().map(|b| (b.low, b.high)).collect());
    let (corners, edges_near) = (tree(&corner_boxes), tree(&edge_boxes));
    // The boxes of a tree that hold a point, and how many were asked.
    let holding = |tree: &Bvh, p: V| {
        let mut found: Vec<usize> = Vec::new();
        let asked = tree.query(&(p, p), |index| {
            found.push(index as usize);
            true
        });
        (found, asked)
    };
    let mut asked = 0;
    for (source, map) in parts {
        let from = Read::new(source, dec)?;
        dec.charge_work(4 + (source.vertices().len() + 4 * source.edges().len()) as u64)?;
        // The seams of a face that is all of its surface are no edges of the body: the
        // file may have none ("outline::unseam_whole").
        let seam = |edge: usize| {
            let faces = &from.users[edge];
            (faces.iter()).any(|(face, _)| super::outline::only_seams(source, *face))
        };
        // Only the corners that edges of its faces end at: a solid may hold
        // others that nothing uses.
        let mut used = vec![false; source.vertices().len()];
        for (edge, e) in source.edges().iter().enumerate() {
            if from.users[edge].is_empty() || seam(edge) {
                continue;
            }
            for end in e.ends {
                used[end] = true;
            }
        }
        for (v, _) in source
            .vertices()
            .iter()
            .zip(&used)
            .filter(|(_, used)| **used)
        {
            let p = map.point(v.p);
            let (near, more) = holding(&corners, p);
            asked += more;
            if !near.iter().any(|w| {
                let w = &back.vertices()[*w];
                dist(w.p, p) <= reach(v.tol + w.tol)
            }) {
                return Err(lost("a corner", p));
            }
        }
        if asked >= BOXES {
            dec.charge_work(asked / BOXES)?;
            asked %= BOXES;
        }
        for (edge, e) in source.edges().iter().enumerate() {
            // An edge no face uses is none of the body's.
            if from.users[edge].is_empty() {
                continue;
            }
            for part in [0.25, 0.5, 0.75] {
                let at = e.curve.point(e.range[0] + part * (e.range[1] - e.range[0]));
                let p = map.point(at);
                let near = reach(e.tol);
                // The faces of the file with an edge through the place:
                // the edges whose boxes hold it are searched, and the
                // faces are theirs. The place is on the faces' boundary, so
                // they are not asked whether it is in them: on a spline
                // face that question alone took a mirror of 34 faces from
                // 0.2 s to 25.
                let (boxed, more) = holding(&edges_near, p);
                asked += more;
                let mut faces: Vec<usize> = Vec::new();
                for found in boxed {
                    asked += SEARCH;
                    // A border of a sheet is one in the file.
                    if read.users[found].len() == from.users[edge].len()
                        && read.nearest_on(found, p).gap <= near + back.edges()[found].tol
                    {
                        faces.extend(read.users[found].iter().map(|(face, _)| *face));
                    }
                }
                if seam(edge) {
                    let whole = back.faces().iter().enumerate();
                    faces.extend(whole.filter_map(|(i, face)| {
                        let on = |face: &super::solid::Face| {
                            dist(face.surface.point(face.surface.foot(p, None).uv), p) <= near
                        };
                        (face.loops.is_empty() && on(face)).then_some(i)
                    }));
                }
                if faces.is_empty() {
                    return Err(lost("an edge", p));
                }
                for (face, _) in &from.users[edge] {
                    let looks = map.vector(from.normal(*face, at));
                    let there = faces.iter().any(|g| dot(read.normal(*g, p), looks) > 0.9);
                    if !there {
                        return Err(lost("a face", p));
                    }
                }
            }
            if asked >= BOXES {
                dec.charge_work(asked / BOXES)?;
                asked %= BOXES;
            }
        }
    }
    // A line through every shell: the file is where the body is, and no
    // solid of it is inside out.
    let own = Read::new(solid, dec)?;
    let all: Vec<usize> = (0..back.faces().len()).collect();
    let none = [BTreeMap::new()];
    let result = Back {
        read: &read,
        of: &none,
        fresh: &all,
    };
    let mut line = |p: V, way: V, dec: &mut Decider| {
        let told = if solid.sheet {
            along_sheet([&own, &read], p, way, dec)?
        } else {
            along_line(&[&own], Kind::Unite, Some(result), p, way, dec)?
        };
        Ok(told.is_some())
    };
    for shell in back.shells() {
        read_shell(&read, &shell, &mut line, dec)?;
    }
    read.charge(dec)?;
    Ok(kept)
}

/// Follows a line through a sheet and through what its file holds: it goes through both at
/// the same places and to the same side. `None` where the line says nothing.
fn along_sheet(
    [own, back]: [&Read<'_>; 2],
    o: V,
    way: V,
    dec: &mut Decider,
) -> Result<Option<()>, Refusal> {
    let mut passes = Vec::with_capacity(2);
    for read in [own, back] {
        let Some(found) = read.passes(o, way, f64::NEG_INFINITY, dec)? else {
            return Ok(None);
        };
        passes.push((read, found));
    }
    let [wanted, found] = [&passes[0].1, &passes[1].1];
    // Passes too near each other to tell apart have no order.
    if super::check::between(&passes).len() + 1 != wanted.len() {
        return Ok(None);
    }
    let side = |pass: &Pass| pass.lean > 0.0;
    if !wanted.iter().map(side).eq(found.iter().map(side)) {
        return Err(failed(format!(
            "the written sheet is not where the body's is near {}",
            place(o)
        )));
    }
    Ok(Some(()))
}

/// How many faces of a body that is judged against itself a line is put
/// through, besides one of every shell.
const FACES_READ: usize = 64;

/// The shape rules of a body as it was read. The faces marked in `own` are
/// an input's, and are not read one by one.
pub(super) fn shape(
    read: &Read<'_>,
    own: &[bool],
    stated: f64,
    judged: &mut Judged,
    dec: &mut Decider,
) -> Result<(), Refusal> {
    let solid = read.solid;
    solid
        .check_closed()
        .map_err(|why| failed(format!("the written body is not closed: {why}")))?;
    for face in (0..solid.faces().len()).filter(|face| !own[*face]) {
        simple(solid, read, face)?;
        super::outline::outlined(solid, face).map_err(|why| {
            let f = &solid.faces()[face];
            let p = match f.loops.iter().flatten().next() {
                Some(u) => {
                    let e = &solid.edges()[u.edge];
                    e.curve.point(e.middle())
                }
                None => f.surface.point([0.0, 0.0]),
            };
            failed(format!("{why} near {}", place(p)))
        })?;
        apart(solid, read, face, stated, judged, dec)?;
        leave_apart(solid, face, dec)?;
    }
    Ok(())
}

/// Every boundary of a face passes each corner once. Where a boundary comes
/// back to a corner, OpenCASCADE takes most such faces for broken: of the
/// review's cases that it calls invalid, thirty have such a boundary, and of
/// those it reads, four. So one is refused, and what touches is written as
/// boundaries of its own that share the corner. A seam is travelled both
/// ways, so its two ends are met twice by rule.
fn simple(solid: &Solid, read: &Read<'_>, face: usize) -> Result<(), Refusal> {
    // A face that another touches along a line has the line as two edges, one
    // for the material on either side, and they are its seam.
    let same = |v: usize, w: usize| {
        let (v, w) = (&solid.vertices()[v], &solid.vertices()[w]);
        dist(v.p, w.p) <= v.tol + w.tol + JOIN
    };
    let uses: Vec<usize> = solid.faces()[face]
        .loops
        .iter()
        .flatten()
        .map(|u| u.edge)
        .collect();
    let seam = |edge: usize| {
        let e = &solid.edges()[edge];
        read.is_seam(face, edge)
            || uses.iter().any(|other| {
                let o = &solid.edges()[*other];
                *other != edge
                    && e.one_stretch(o)
                    && (same(e.ends[0], o.ends[0]) && same(e.ends[1], o.ends[1])
                        || same(e.ends[0], o.ends[1]) && same(e.ends[1], o.ends[0]))
            })
    };
    for row in &solid.faces()[face].loops {
        let mut seen: Vec<usize> = Vec::new();
        for (k, u) in row.iter().enumerate() {
            let before = row[(k + row.len() - 1) % row.len()];
            if seam(u.edge) || seam(before.edge) {
                continue;
            }
            let v = solid.run(*u)[0];
            if seen.contains(&v) {
                return Err(failed(format!(
                    "a boundary of a face passes twice through the corner near {}",
                    place(solid.vertices()[v].p)
                )));
            }
            seen.push(v);
        }
    }
    Ok(())
}

/// A part of an edge as a rational Bezier curve, and where on the edge it is,
/// counted in the edge's pieces.
#[derive(Clone, Debug)]
struct Part {
    controls: Vec<[f64; 4]>,
    span: [f64; 2],
}

impl Part {
    /// A box round the part: a rational Bezier curve with weights above zero
    /// lies in the hull of its control points.
    fn hull(&self) -> Bounds {
        let mut bounds = Bounds::EMPTY;
        for c in &self.controls {
            bounds.take([c[0] / c[3], c[1] / c[3], c[2] / c[3]]);
        }
        bounds
    }

    fn halves(&self) -> [Self; 2] {
        let mut now = self.controls.clone();
        let (mut low, mut high) = (Vec::new(), Vec::new());
        while !now.is_empty() {
            low.push(now[0]);
            high.push(now[now.len() - 1]);
            now = now
                .windows(2)
                .map(|w| std::array::from_fn(|k| 0.5 * (w[0][k] + w[1][k])))
                .collect();
        }
        high.reverse();
        let middle = 0.5 * (self.span[0] + self.span[1]);
        [
            Self {
                controls: low,
                span: [self.span[0], middle],
            },
            Self {
                controls: high,
                span: [middle, self.span[1]],
            },
        ]
    }
}

/// The parts of an edge, or nothing for a curve with no such form.
fn parts(solid: &Solid, edge: usize) -> Option<Vec<Part>> {
    let e = &solid.edges()[edge];
    let all = pieces(&e.curve, e.range)?;
    if all.iter().flatten().any(|c| c[3] <= 0.0) {
        return None;
    }
    Some(
        all.into_iter()
            .enumerate()
            .map(|(k, controls)| Part {
                controls,
                span: [k as f64, k as f64 + 1.0],
            })
            .collect(),
    )
}

/// How many stretches of one edge may be near another edge before the two
/// count as running along each other.
const PLACES: usize = 200_000;

/// The stretches of one edge that may be within a distance of another edge:
/// each shorter than half the distance, with its middle. Every other
/// stretch is proved farther off by the boxes round the two edges' parts.
/// "None" where there are too many to be touches.
fn near(a: &[Part], b: &[Part], reach: f64) -> Option<Vec<([f64; 2], V)>> {
    let mut out: Vec<([f64; 2], V)> = Vec::new();
    let mut seen: BTreeSet<[u64; 2]> = BTreeSet::new();
    let mut stack: Vec<(Part, Part)> = Vec::new();
    for x in a {
        for y in b {
            stack.push((x.clone(), y.clone()));
        }
    }
    while let Some((x, y)) = stack.pop() {
        let (hx, hy) = (x.hull(), y.hull());
        if !hx.grown(reach).meets(&hy) {
            continue;
        }
        let (sx, sy) = (hx.size(), hy.size());
        if sx <= 0.5 * reach {
            if seen.insert(x.span.map(f64::to_bits)) {
                out.push((x.span, mid(hx.low, hx.high)));
                if out.len() > PLACES {
                    return None;
                }
            }
            continue;
        }
        if sx >= sy {
            let [low, high] = x.halves();
            stack.push((low, y.clone()));
            stack.push((high, y));
        } else {
            let [low, high] = y.halves();
            stack.push((x.clone(), low));
            stack.push((x, high));
        }
    }
    Some(out)
}

/// Whether two curves of a boundary that leave one corner come together again
/// beside it, as OpenCASCADE's check of a boundary finds it
/// ("BRepCheck_Wire::SelfIntersect", read in its source). That check takes two
/// curves to lie on each other where they are within 1e-10 in the parameters.
/// A stretch where they do is accepted where it starts at the corner, within
/// 1.1 times the corner's tolerance, which is 1e-7 mm or more, and nowhere
/// else. A place where they cross or touch is accepted where both run
/// straight from the corner to it, within twice an edge's tolerance.
///
/// Whether that check sees a stretch or a place depends on the curves. Two
/// lines or conics it works out in closed form, and where they cross at a
/// small angle it reports the stretch they are within 1e-10 over: two circles
/// that crossed 0.00004 mm from their corner were refused though both run
/// straight to there. Of other curves it reports a place: two fitted curves
/// that crossed 0.0001 mm from their corner were accepted. `closed_form` says
/// which is asked.
///
/// Two files it called invalid with every point of the body right showed the
/// two ways this happens. Two bores that touch, their circles 1e-9 mm into
/// each other, meet 0.00004 mm either side of the one corner written for
/// them. Two fitted curves that touch to the fourth order lie on each other
/// for 0.05 mm, part by what the fit leaves, and lie on each other again.
/// Nothing this kernel states of an edge tells the two apart there, so its
/// other rules cannot see it.
///
/// Each curve is given from the corner (0) to its other end (1) in the
/// parameters, and `space` gives the point of a place in them. Only two that
/// leave the corner within about 17 degrees of each other are followed, each
/// over its nearer half: others are 0.001 mm apart before they could meet
/// again, and from there the rules for crossings see them. Returns whether
/// the two were followed, and a point where they come together again.
fn meet_again(
    a: &dyn Fn(f64) -> [f64; 2],
    b: &dyn Fn(f64) -> [f64; 2],
    closed_form: bool,
    space: &mut dyn FnMut([f64; 2]) -> V,
    repaired: &mut dyn FnMut(f64, f64) -> bool,
) -> (bool, Option<V>) {
    /// How near two curves are on each other for that check.
    const ON: f64 = 1e-10;
    /// How far its corner reaches: 1.1 times the least tolerance it gives one.
    const CORNER: f64 = 1.1e-7;
    /// How far off the straight way a curve may be up to a crossing it
    /// forgives: twice the least tolerance it gives an edge.
    const STRAIGHT: f64 = 2e-7;
    /// How far apart the rules for crossings tell two boundaries.
    const TOLD: f64 = 1e-3;
    /// Each place read is this much farther from the corner than the last.
    const STEP: f64 = 1.03;
    let flat = |p: [f64; 2], q: [f64; 2]| (p[0] - q[0]).hypot(p[1] - q[1]);
    let start = a(0.0);
    // One place in the parameters: at a pole, or a turn apart, the two do
    // not leave one corner there.
    let open = flat(start, b(0.0));
    if open.is_nan() || open >= 1e-7 {
        return (false, None);
    }
    let corner = space(start);
    // How far a part of each goes in space, beside the corner.
    let reach_a = dist(space(a(1e-3)), corner) / 1e-3;
    let reach_b = dist(space(b(1e-3)), corner) / 1e-3;
    if !(reach_a.is_finite() && reach_b.is_finite() && reach_a > 0.0 && reach_b > 0.0) {
        return (false, None);
    }
    // The place of the second curve nearest a place, from a first guess, and
    // how far the place is to its left.
    let nearest = |p: [f64; 2], guess: f64| -> (f64, f64) {
        let way = |t: f64| {
            let h = (1e-3 * t).clamp(1e-6, 0.25);
            let (low, high) = ((t - h).max(0.0), (t + h).min(1.0));
            let (q, r) = (b(low), b(high));
            [(r[0] - q[0]) / (high - low), (r[1] - q[1]) / (high - low)]
        };
        let mut t = guess.clamp(0.0, 1.0);
        for _ in 0..4 {
            let (q, d) = (b(t), way(t));
            let size = d[0] * d[0] + d[1] * d[1];
            if size.is_nan() || size <= 0.0 {
                break;
            }
            let on = (p[0] - q[0]) * d[0] + (p[1] - q[1]) * d[1];
            t = (t + on / size).clamp(0.0, 1.0);
        }
        let (q, d) = (b(t), way(t));
        let off = [p[0] - q[0], p[1] - q[1]];
        let side = d[0] * off[1] - d[1] * off[0];
        let long = d[0].hypot(d[1]);
        let gap = if t > 0.0 && t < 1.0 && long > 0.0 {
            side / long
        } else {
            off[0].hypot(off[1]).copysign(side)
        };
        (t, gap)
    };
    // Whether they leave the corner nearly along one line: where the first
    // is 0.001 mm from the corner, the second is much nearer to it.
    let first = (TOLD / reach_a).min(0.5);
    let p = a(first);
    let (t, _) = nearest(p, (first * reach_a / reach_b).min(0.5));
    let (p, q) = (space(p), space(b(t)));
    let (gap, far) = (dist(p, q), dist(p, corner));
    if gap.is_nan() || far.is_nan() || gap >= 0.3 * far {
        return (false, None);
    }
    // How far a place is from the straight way from the corner to another.
    let bow = |place: V, end: V| match unit(sub(end, corner)) {
        Some(way) => {
            let off = cross(sub(place, corner), way);
            dot(off, off).sqrt()
        }
        None => 0.0,
    };
    let mut s = CORNER / reach_a;
    let mut guess = s * reach_a / reach_b;
    // Whether they have been off each other past the corner, and on which
    // hand of the second the first was then.
    let mut parted: Option<bool> = None;
    // Whether they have been apart anywhere on the way by more than that reader can tell.
    // Two that never are lie on each other to it, for however far.
    let mut told_apart = false;
    while s <= 0.5 {
        let uv = a(s);
        let (t, gap) = nearest(uv, guess);
        if t >= 0.5 {
            break;
        }
        guess = STEP * t;
        let p = space(uv);
        if dist(p, corner) > CORNER {
            let q = space(b(t));
            // Two that cross at an angle are this near at one place, which any step may
            // hit. A stretch holds the next place, or the one before, as well.
            let near = |by: f64| nearest(a(by * s), by * t).1.abs() <= ON;
            let on = gap.abs() <= ON && (near(STEP) || near(1.0 / STEP));
            let left = gap > 0.0;
            // Together again: on each other after they have parted, or on
            // the other hand of each other.
            let again = match parted {
                Some(was) => on || was != left,
                None => false,
            };
            if again {
                let straight =
                    bow(space(a(0.5 * s)), p) <= STRAIGHT && bow(space(b(0.5 * t)), q) <= STRAIGHT;
                // A crossing of two curves that it has told apart is what that reader
                // repairs before it checks. Two that lay on each other all the way are
                // kept refused: measured, its check does not take them.
                if (on && closed_form) || (!straight && (on || !told_apart || !repaired(s, t))) {
                    return (true, Some(p));
                }
            }
            told_apart |= dist(p, space(b(t))) > CORNER;
            // A place that is forgiven is as the corner: they part anew.
            parted = (!on).then_some(left);
            if dist(p, q) > TOLD {
                break;
            }
        }
        s *= STEP;
    }
    (true, None)
}

/// Whether OpenCASCADE's reader repairs a place where two edges that leave one corner
/// cross, before it checks the boundary ("ShapeFix_Wire::FixIntersectingEdges", read in
/// its source). It widens the two edges and their corners to as far as each edge's curve in
/// space gets from the straight way between the corner and the crossing, and half the gap
/// there, where that is less than the way itself and than the widest tolerance it gives,
/// 1 mm. What is widened so, its check then takes for the corner's.
///
/// Each edge is given from the corner (0) to its other end (1), and the crossing is "to"
/// of the way along it.
fn reader_repairs(corner: V, edges: [(&mut dyn FnMut(f64) -> V, f64); 2]) -> bool {
    /// The widest tolerance that reader gives in repairing.
    const WIDEST: f64 = 1.0;
    let [(a, s), (b, t)] = edges;
    let (p, q) = (a(s), b(t));
    let (crossing, half) = (mid(p, q), 0.5 * dist(p, q));
    let Some(way) = unit(sub(crossing, corner)) else {
        return true;
    };
    let away = dist(crossing, corner);
    let narrow = |edge: &mut dyn FnMut(f64) -> V, to: f64| {
        (1..=16).all(|k| {
            let aside = cross(sub(edge(to * f64::from(k) / 16.0), corner), way);
            let bow = dot(aside, aside).sqrt();
            bow < away && half + bow < WIDEST
        })
    };
    narrow(a, s) && narrow(b, t)
}

/// On a plane a reader makes the curves in the parameters from the edges
/// themselves, so there the edges are asked whether two that leave one corner
/// come together again ("meet_again"). On a surface that goes round the
/// file's own curves are asked, with the rest of the second view.
fn leave_apart(solid: &Solid, face: usize, dec: &mut Decider) -> Result<(), Refusal> {
    let f = &solid.faces()[face];
    let Some(frame) = f.surface.plane_frame() else {
        return Ok(());
    };
    for uses in &f.loops {
        let count = uses.len();
        for n in 0..count {
            let (before, after) = (uses[n], uses[(n + 1) % count]);
            if before.edge == after.edge {
                continue;
            }
            dec.charge_work(1)?;
            // Each edge from the corner the boundary passes between the two.
            let from = |edge: usize, starts: bool| {
                let e = &solid.edges()[edge];
                let [low, high] = e.range;
                let (near, far) = if starts { (low, high) } else { (high, low) };
                move |s: f64| {
                    let p = frame.local(e.curve.point(near + (far - near) * s));
                    [p[0], p[1]]
                }
            };
            let leaving = from(after.edge, after.forward);
            let arriving = from(before.edge, !before.forward);
            let closed_form = [before, after]
                .iter()
                .all(|u| !matches!(*solid.edges()[u.edge].curve, super::geom::Curve::Spline(_)));
            let along = |edge: usize, starts: bool| {
                let e = &solid.edges()[edge];
                let [low, high] = e.range;
                let (near, far) = if starts { (low, high) } else { (high, low) };
                move |s: f64| e.curve.point(near + (far - near) * s)
            };
            let mut first = along(after.edge, after.forward);
            let mut second = along(before.edge, !before.forward);
            let (followed, found) = meet_again(
                &leaving,
                &arriving,
                closed_form,
                &mut |uv: [f64; 2]| frame.point([uv[0], uv[1], 0.0]),
                &mut |s, t| {
                    let corner = first(0.0);
                    reader_repairs(corner, [(&mut first, s), (&mut second, t)])
                },
            );
            if followed {
                dec.charge_work(32)?;
            }
            if let Some(p) = found {
                return Err(failed(format!(
                    "two boundaries of a face that leave one corner come together again near {}",
                    place(p)
                )));
            }
        }
    }
    Ok(())
}

/// Two boundary edges of a face come nearer than corners are joined at only
/// where the stretch over which they do holds a corner both end at.
///
/// A stretch of the one edge is near the other where its middle is within
/// twice the joining distance of it, by the nearest point itself. Stretches
/// that follow on each other are one meeting. A meeting counts where the two
/// come within half the joining distance, so two edges that keep a joining
/// distance apart do not meet, and two that touch do.
///
/// The file states how far its edges and corners may be off. Nothing in it
/// tells two boundaries apart that are nearer than that, so an edge or a
/// corner counts as no closer placed than the file states: a side is told
/// beyond it, and a corner is shared within it.
///
/// A corner of a file may be off to the side of both edges. Two that go through
/// each other beside it at an angle do so at most the corner's width from it
/// over the sine of half that angle: 1.4 widths for a rim and its seam. OpenCASCADE
/// calls such a boundary not valid, as it does in the file the part came from, and
/// reads the volume, the mesh and the faces right.
fn apart(
    solid: &Solid,
    read: &Read<'_>,
    face: usize,
    stated: f64,
    judged: &mut Judged,
    dec: &mut Decider,
) -> Result<(), Refusal> {
    let mut edges: Vec<usize> = solid.faces()[face]
        .loops
        .iter()
        .flatten()
        .map(|u| u.edge)
        .collect();
    edges.sort_unstable();
    edges.dedup();
    let mut held: Vec<Option<Option<Vec<Part>>>> = vec![None; edges.len()];
    let reach = 2.0 * JOIN;
    for i in 0..edges.len() {
        for j in i + 1..edges.len() {
            let (a, b) = (edges[i], edges[j]);
            if !read.chords[a]
                .bounds
                .grown(reach)
                .meets(&read.chords[b].bounds)
            {
                continue;
            }
            let (ea, eb) = (&solid.edges()[a], &solid.edges()[b]);
            let one = |v: usize, w: usize| {
                let (v, w) = (&solid.vertices()[v], &solid.vertices()[w]);
                dist(v.p, w.p) <= v.tol.max(stated) + w.tol.max(stated) + JOIN
            };
            // Two edges that keep together from one corner of both to another
            // are the two sides of a line the body touches itself along, as
            // the two uses of a seam are, however each is written.
            let ends = |s: usize, t: usize| one(ea.ends[s], eb.ends[t]);
            let same_ends = ends(0, 0) && ends(1, 1) || ends(0, 1) && ends(1, 0);
            if same_ends && ea.one_stretch(eb) {
                continue;
            }
            dec.charge_work(8)?;
            for k in [i, j] {
                if held[k].is_none() {
                    held[k] = Some(parts(solid, edges[k]));
                }
            }
            let (Some(Some(pa)), Some(Some(pb))) = (&held[i], &held[j]) else {
                return Err(failed(format!(
                    "an edge near {} has no form its distance from another can be bounded in",
                    place(ea.curve.point(ea.middle()))
                )));
            };
            let Some(mut places) = near(pa, pb, reach) else {
                if same_ends {
                    continue;
                }
                return Err(failed(format!(
                    "two boundaries of a face run along each other near {}",
                    place(ea.curve.point(ea.middle()))
                )));
            };
            dec.charge_work(1 + places.len() as u64 / 16)?;
            judged.pairs += 1;
            // How far each stretch is from the other edge, and on which side
            // of it: zero where the nearest point is an end of either edge,
            // which has no side.
            let surface = &solid.faces()[face].surface;
            let mut gaps: Vec<([f64; 2], V, f64, f64, f64)> = places
                .drain(..)
                .map(|(span, p)| {
                    let on = read.nearest_on(a, p);
                    let p = ea.curve.point(on.t);
                    let near = read.nearest_on(b, p);
                    let q = eb.curve.point(near.t);
                    let side = match (on.end, near.end, eb.curve.tangent(near.t)) {
                        (None, None, Some(way)) => {
                            dot(cross(way, sub(p, q)), surface.foot(q, None).normal)
                        }
                        _ => 0.0,
                    };
                    let way = [ea.curve.tangent(on.t), eb.curve.tangent(near.t)];
                    (span, p, near.gap, side, crossing_reach(way))
                })
                .filter(|place| place.2 <= reach)
                .collect();
            gaps.sort_by(|x, y| x.0[0].total_cmp(&y.0[0]));
            // A side is told where the two are farther apart than they are
            // placed.
            let told = ea.tol.max(stated) + eb.tol.max(stated) + 0.1 * JOIN;
            // A meeting holds a corner of both where it comes within the
            // tolerance of a corner that both edges end at: a loose corner
            // stands off the ends of its edges.
            let shared = |p: V, widths: f64| {
                (0..2).any(|s| {
                    (0..2).any(|t| {
                        let v = &solid.vertices()[ea.ends[s]];
                        one(ea.ends[s], eb.ends[t])
                            && dist(v.p, p) <= widths * v.tol.max(stated) + reach
                    })
                })
            };
            let mut m = 0;
            while m < gaps.len() {
                let mut end = gaps[m].0[1];
                let mut good = shared(gaps[m].1, gaps[m].4);
                let mut close = (gaps[m].2 <= 0.5 * JOIN).then_some(m);
                let mut sides: [Option<usize>; 2] = [None; 2];
                let mut n = m;
                while n < gaps.len() && (n == m || gaps[n].0[0] <= end) {
                    end = end.max(gaps[n].0[1]);
                    good |= shared(gaps[n].1, gaps[n].4);
                    close = close.or((gaps[n].2 <= 0.5 * JOIN).then_some(n));
                    if gaps[n].3 > told {
                        sides[0] = sides[0].or(Some(n));
                    } else if gaps[n].3 < -told {
                        sides[1] = sides[1].or(Some(n));
                    }
                    n += 1;
                }
                // Along one meeting an edge keeps to one side of the other.
                // Where it is on both it goes through the other between the
                // corners, and a reader that takes the curves as they are
                // sees a boundary that crosses itself.
                if let [Some(one), Some(other)] = sides {
                    return Err(failed(format!(
                        "two boundaries of a face cross near {} between their corners",
                        place(gaps[one.max(other)].1)
                    )));
                }
                if let (false, Some(at)) = (good, close) {
                    return Err(failed(format!(
                        "two boundaries of a face touch near {} where they share no corner",
                        place(gaps[at].1)
                    )));
                }
                m = n;
            }
        }
    }
    Ok(())
}

/// How many widths of a corner two edges that end at it may go through each
/// other from it, by their directions there. A point no farther than one width
/// from two lines is no farther than this from where they cross. Edges that
/// nearly run along each other cross nowhere in particular, and have one width.
fn crossing_reach(ways: [Option<V>; 2]) -> f64 {
    /// The sine of half the least angle that places a crossing: 29 degrees.
    const LEAST: f64 = 0.25;
    let [Some(a), Some(b)] = ways else {
        return 1.0;
    };
    let half = (0.5 * (1.0 - dot(a, b).abs())).max(0.0).sqrt();
    if half < LEAST { 1.0 } else { 1.0 / half }
}

/// Directions that are square to nothing in particular.
const WAYS: [V; 12] = [
    [0.4161, 0.6893, 0.5931],
    [-0.7191, 0.2113, 0.6621],
    [0.2308, -0.8617, 0.4518],
    [0.8433, 0.3167, -0.4345],
    [-0.3419, -0.5411, -0.7684],
    [0.5774, -0.4082, -0.7069],
    [-0.8911, -0.3742, 0.2569],
    [0.1039, 0.3615, -0.9266],
    [0.6644, 0.7209, -0.1973],
    [-0.5177, 0.8237, -0.2311],
    [0.9372, -0.1544, 0.3128],
    [-0.1647, -0.2933, 0.9417],
];

/// The body read back, and for each input the faces of the body that are the
/// input's own, by the input's face. Such a face is written as the input's
/// face is, entity for entity, so where a line goes through the one it goes
/// through the other: it is read through the input and not again through the
/// result.
#[derive(Clone, Copy)]
pub(super) struct Back<'a, 'b> {
    read: &'a Read<'b>,
    of: &'a [BTreeMap<usize, usize>],
    /// The faces of the body that are no input's.
    fresh: &'a [usize],
}

/// Whether the body read back is what the operation gives along one line.
/// "None" where the line tells nothing: it grazes a face of one of the bodies
/// or comes within an edge's tolerance of the edge.
fn along_line(
    inputs: &[&Read<'_>],
    kind: Kind,
    result: Option<Back<'_, '_>>,
    o: V,
    way: V,
    dec: &mut Decider,
) -> Result<Option<()>, Refusal> {
    let mut passes: Vec<(&Read<'_>, Vec<Pass>)> = Vec::new();
    for read in inputs.iter().copied() {
        match read.passes(o, way, f64::NEG_INFINITY, dec)? {
            Some(found) if depth(&found, f64::NEG_INFINITY) == 0 => passes.push((read, found)),
            _ => return Ok(None),
        }
    }
    if let Some(back) = result {
        // The faces that are no input's are read. The others are passed
        // where their input's face is.
        let fresh = back.fresh.iter().copied();
        let Some(mut found) = back.read.passes_of(fresh, o, way, f64::NEG_INFINITY, dec)? else {
            return Ok(None);
        };
        for (of, (_, through)) in back.of.iter().zip(&passes) {
            found.extend(through.iter().filter_map(|pass| {
                of.get(&pass.face).map(|face| Pass {
                    face: *face,
                    ..*pass
                })
            }));
        }
        found.sort_by(|a, b| a.t.total_cmp(&b.t));
        if depth(&found, f64::NEG_INFINITY) != 0 {
            return Ok(None);
        }
        passes.push((back.read, found));
    }
    // The stretches between passes that are longer than the passes may be
    // off, by the builder's own rule: the two judges choose their lines
    // apart, and must agree on how far a pass may be off.
    for t in super::check::between(&passes) {
        let deep = |i: usize| depth(&passes[i].1, t);
        let ins: Vec<_> = (0..inputs.len()).map(deep).collect();
        let wanted = match kind {
            Kind::Unite => ins.iter().any(|d| *d > 0),
            Kind::Subtract => ins[0] > 0 && ins[1..].iter().all(|d| *d <= 0),
            Kind::Intersect => ins.iter().all(|d| *d > 0),
        };
        let found = if passes.len() > inputs.len() {
            deep(inputs.len())
        } else {
            0
        };
        // A reader takes every solid of a file as material, whichever way
        // its faces look. So each is one body deep along the line or none: a
        // hollow written as a solid of its own would be taken as filled.
        if let Some((read, found)) = passes.get(inputs.len()) {
            let mut bodies: Vec<usize> = found
                .iter()
                .map(|pass| read.solid.faces()[pass.face].body)
                .collect();
            bodies.sort_unstable();
            bodies.dedup();
            for body in bodies {
                let own: Vec<Pass> = found
                    .iter()
                    .filter(|pass| read.solid.faces()[pass.face].body == body)
                    .copied()
                    .collect();
                if !(0..=1).contains(&depth(&own, t)) {
                    return Err(failed(format!(
                        "a solid of the written file is inside out or runs through itself near {}",
                        place(along(o, way, t))
                    )));
                }
            }
        }
        // Bodies of one part may run into each other, and then so may those
        // of the result. Where neither does, the result is one body deep.
        let single = ins.iter().all(|d| (0..=1).contains(d));
        let right = if wanted {
            found >= 1 && (!single || found == 1)
        } else {
            found == 0
        };
        if !right {
            return Err(failed(format!(
                "the written result is not what the {} bodies give near {}",
                if inputs.len() == 2 { "two" } else { "joined" },
                place(along(o, way, t))
            )));
        }
    }
    Ok(Some(()))
}

/// How far from the place where two faces are nearest lines are put through
/// them: beside a contact, and a little way off.
const RINGS: [f64; 2] = [1e-3, 0.1];

/// A point of a face that a line through it reads: clear of the face's edges
/// by their tolerance.
fn clear(read: &Read<'_>, face: usize, p: V) -> bool {
    read.beside(face, p, JOIN) == Place::In
}

/// Points of the faces of two bodies where a face of the one is near a face
/// of the other: over the box the two faces share, and at a few distances
/// round the places where the two surfaces are nearest.
fn spots(bodies: [&Read<'_>; 2], dec: &mut Decider) -> Result<Vec<(bool, Vec<V>)>, Refusal> {
    // Each pair of faces: whether the two come close, and its points.
    let mut all: Vec<(bool, Vec<V>)> = Vec::new();
    let mut seen: BTreeSet<[i64; 3]> = BTreeSet::new();
    let mut take = |p: V, out: &mut Vec<V>| {
        if seen.insert(p.map(|x| (x * 1e6).round() as i64)) {
            out.push(p);
        }
    };
    for (own, other) in [(bodies[0], bodies[1]), (bodies[1], bodies[0])] {
        for face in 0..own.solid.faces().len() {
            if !own.boxes[face].grown(JOIN).meets(&other.bounds) {
                continue;
            }
            let f = &own.solid.faces()[face];
            for there in 0..other.solid.faces().len() {
                if !own.boxes[face].grown(JOIN).meets(&other.boxes[there]) {
                    continue;
                }
                dec.charge_work(16)?;
                let mut out: Vec<V> = Vec::new();
                let g = &other.solid.faces()[there];
                let common = own.boxes[face].overlap(&other.boxes[there]).grown(JOIN);
                let size = common.size();
                let centre = mid(common.low, common.high);
                let corners = common.corners();
                let starts = [centre, mid(centre, corners[0]), mid(centre, corners[7])];
                let mut nearest: Vec<V> = Vec::new();
                let mut close = false;
                for q in starts {
                    let foot = f.surface.foot(q, None);
                    if foot.border {
                        continue;
                    }
                    let p = f.surface.point(foot.uv);
                    if common.grown(0.5 * size).holds(p) && clear(own, face, p) {
                        take(p, &mut out);
                    }
                    // From this face to the other and back, until the point
                    // is where the two are nearest.
                    let mut c = p;
                    for _ in 0..8 {
                        let over = g.surface.point(g.surface.foot(c, None).uv);
                        c = f.surface.point(f.surface.foot(over, None).uv);
                    }
                    // Only where the two faces come close there: farther apart
                    // than the widest ring, nothing of the one is beside the
                    // other, and the one point speaks for the pair.
                    let apart = dist(c, g.surface.point(g.surface.foot(c, None).uv));
                    if apart <= RINGS[RINGS.len() - 1] && common.grown(0.5 * size).holds(c) {
                        close = true;
                        if nearest.iter().all(|found| dist(*found, c) > 1e-3) {
                            nearest.push(c);
                        }
                    }
                    if apart > RINGS[RINGS.len() - 1] && !out.is_empty() {
                        break;
                    }
                }
                for c in nearest {
                    let Some(n) = unit(f.surface.foot(c, None).normal) else {
                        continue;
                    };
                    let x = super::geom::square_to(n);
                    let y = cross(n, x);
                    for (k, r) in RINGS.into_iter().enumerate() {
                        for third in 0..3 {
                            let angle = 0.3
                                + 0.9 * k as f64
                                + 2.0 * std::f64::consts::FRAC_PI_3 * f64::from(third);
                            let (sine, cosine) = libm::sincos(angle);
                            let q = add(c, add(mul(x, r * cosine), mul(y, r * sine)));
                            let foot = f.surface.foot(q, None);
                            let p = f.surface.point(foot.uv);
                            if !foot.border && clear(own, face, p) {
                                take(p, &mut out);
                            }
                        }
                    }
                }
                if !out.is_empty() {
                    all.push((close, out));
                }
            }
        }
    }
    Ok(all)
}

/// Lines through the box the two bodies share, in any direction.
fn through(bodies: [&Read<'_>; 2], count: usize) -> Vec<[V; 2]> {
    let common = bodies[0].bounds.overlap(&bodies[1].bounds).grown(JOIN);
    let mut state = 0x9e37_79b9_7f4a_7c15u64;
    let mut next = move |low: f64, high: f64| {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        low + (high - low) * (state >> 11) as f64 / (1u64 << 53) as f64
    };
    (0..count)
        .map(|_| {
            let at: V = std::array::from_fn(|i| next(common.low[i], common.high[i]));
            let way: V = std::array::from_fn(|_| next(-1.0, 1.0));
            [at, way]
        })
        .collect()
}

/// A point of a face clear of its edges beside one of them: a little to the
/// left of the edge's middle, where the face is. A seam has the face on both
/// sides and bounds nothing, so it gives none.
fn beside_edge(read: &Read<'_>, face: usize, u: super::solid::Use) -> Option<V> {
    if read.is_seam(face, u.edge) {
        return None;
    }
    let f = &read.solid.faces()[face];
    let e = &read.solid.edges()[u.edge];
    let p = e.curve.point(e.middle());
    let way = e.curve.tangent(e.middle())?;
    let way = if u.forward { way } else { mul(way, -1.0) };
    let left = unit(cross(read.normal(face, p), way))?;
    let long = dist(p, e.curve.point(e.range[0])).max(dist(p, e.curve.point(e.range[1])));
    [0.25, 0.05, 0.01].into_iter().find_map(|part| {
        let foot = f.surface.foot(along(p, left, part * long), None);
        let q = f.surface.point(foot.uv);
        (!foot.border && dist(q, p) > 16.0 * JOIN && clear(read, face, q)).then_some(q)
    })
}

/// How many points beside its edges, and how many inside it by its
/// parameters, a face is read at before no line through it tells.
const POINTS: usize = 8;

/// Puts lines through a face until one tells: through points beside its
/// edges, and then through points inside it by its parameters, which a face
/// that only seams cut, a whole ball or a ring, has alone. `line` says whether
/// a line through a point one way tells.
///
/// `None` where the face has no point clear of its edges: it is nowhere wider
/// than its edges are loose, and no line can read it. `Some(false)` where it
/// has points and no line through any of them tells.
fn read_face(
    read: &Read<'_>,
    face: usize,
    line: &mut dyn FnMut(V, V, &mut Decider) -> Result<bool, Refusal>,
    dec: &mut Decider,
) -> Result<Option<bool>, Refusal> {
    let f = &read.solid.faces()[face];
    let beside = f
        .loops
        .iter()
        .flatten()
        .filter_map(|u| beside_edge(read, face, *u))
        .take(POINTS);
    let inside = std::iter::once_with(|| read.points_in(face))
        .flatten()
        .filter(|q| clear(read, face, *q))
        .take(POINTS);
    let mut any = false;
    for p in beside.chain(inside) {
        any = true;
        dec.charge_work(4)?;
        for way in WAYS {
            if let Some(way) = unit(way)
                && line(p, way, dec)?
            {
                return Ok(Some(true));
            }
        }
    }
    Ok(any.then_some(false))
}

/// The refusal for a face or a shell that no line could read.
fn unread(read: &Read<'_>, face: usize, what: &str) -> Refusal {
    let f = &read.solid.faces()[face];
    let p = match f.loops.iter().flatten().next() {
        Some(u) => {
            let e = &read.solid.edges()[u.edge];
            e.curve.point(e.middle())
        }
        None => f.surface.point([0.0, 0.0]),
    };
    failed(format!(
        "no line through {what} tells whether the written result is right near {}",
        place(p)
    ))
}

/// Puts a line that tells through one face of a shell, whichever face gives
/// one. A shell that no line reads is refused: a hollow or a body could be
/// lost or made there unseen.
fn read_shell(
    read: &Read<'_>,
    shell: &[usize],
    line: &mut dyn FnMut(V, V, &mut Decider) -> Result<bool, Refusal>,
    dec: &mut Decider,
) -> Result<(), Refusal> {
    for face in shell {
        if read_face(read, *face, line, dec)? == Some(true) {
            return Ok(());
        }
    }
    Err(match shell.first() {
        Some(face) => unread(read, *face, "a shell"),
        None => failed("a shell of the written result has no face"),
    })
}

/// Lines through what the pairs of faces that come near each other do not
/// place a line through: every face of the result that is no input's, every
/// face of an input that the result does not hold as it was, and one face of
/// every shell of the result and of the inputs, so that every body and every
/// hollow is read, however far from where the bodies meet. A hollow lost or
/// made, or a body left out or put in, away from the tool, has such a face.
///
/// None of these is passed over. A face that has a point and no line that
/// tells refuses, and so does a shell with no face that a line reads: what
/// was not read is not known to be right.
fn cover(
    inputs: &[&Read<'_>],
    kind: Kind,
    back: Back<'_, '_>,
    judged: &mut Judged,
    dec: &mut Decider,
) -> Result<(), Refusal> {
    let mut line = |p: V, way: V, dec: &mut Decider| {
        along_line(inputs, kind, Some(back), p, way, dec).map(|told| told.is_some())
    };
    // The bodies in turn, the result first, each with the faces to read one
    // by one. A face with no point clear of its edges is nowhere wider than
    // its edges are loose, and is left to the lines through its neighbours.
    let mut bodies: Vec<(&Read<'_>, Vec<usize>)> = vec![(back.read, back.fresh.to_vec())];
    for (i, read) in inputs.iter().enumerate() {
        let kept = back.of.get(i);
        let lost = (0..read.solid.faces().len())
            .filter(|face| kept.is_none_or(|kept| !kept.contains_key(face)));
        bodies.push((read, lost.collect()));
    }
    for (read, faces) in bodies {
        let mut told: BTreeSet<usize> = BTreeSet::new();
        for face in faces {
            match read_face(read, face, &mut line, dec)? {
                Some(true) => {
                    judged.lines += 1;
                    told.insert(face);
                }
                Some(false) => return Err(unread(read, face, "a face")),
                None => {}
            }
        }
        for shell in read.solid.shells() {
            if shell.iter().all(|face| !told.contains(face)) {
                read_shell(read, &shell, &mut line, dec)?;
                judged.lines += 1;
            }
        }
    }
    Ok(())
}

/// Checks the body read back along lines placed from the inputs, two at a
/// time: every two of them whose boxes meet.
pub(super) fn membership(
    inputs: &[&Read<'_>],
    kind: Kind,
    result: Option<Back<'_, '_>>,
    judged: &mut Judged,
    dec: &mut Decider,
) -> Result<(), Refusal> {
    let mut pairs: Vec<[usize; 2]> = Vec::new();
    for i in 0..inputs.len() {
        for j in i + 1..inputs.len() {
            if inputs[i].bounds.grown(JOIN).meets(&inputs[j].bounds) {
                pairs.push([i, j]);
            }
        }
    }
    // One body, as a round or a bevel leaves it: nothing here says what it
    // should hold, so lines through its box ask only that each solid read
    // back is one body deep or none.
    if let ([_], Some(back)) = (inputs, result) {
        let result = back.read;
        let all: Vec<usize> = (0..result.solid.faces().len()).collect();
        let none = Back {
            read: result,
            of: &[],
            fresh: &all,
        };
        for [p, way] in through([result, result], 24) {
            dec.charge_work(4)?;
            let Some(way) = unit(way) else { continue };
            if along_line(&[result], Kind::Unite, Some(none), p, way, dec)?.is_some() {
                judged.lines += 1;
            }
        }
        return Ok(());
    }
    // As many lines through shared boxes, in all, as judging a row one union
    // at a time would put.
    let lines = (24 * (inputs.len() - 1))
        .div_ceil(pairs.len().max(1))
        .clamp(4, 24);
    for [i, j] in pairs {
        membership_of_two(
            inputs,
            [inputs[i], inputs[j]],
            lines,
            kind,
            result,
            judged,
            dec,
        )?;
    }
    // Bodies apart place no line between them, and what is far from where
    // two meet has none either.
    if let Some(back) = result {
        cover(inputs, kind, back, judged, dec)?;
    }
    Ok(())
}

/// The lines that two of the inputs place, each read through every input and
/// the result.
fn membership_of_two(
    inputs: &[&Read<'_>],
    two: [&Read<'_>; 2],
    lines: usize,
    kind: Kind,
    result: Option<Back<'_, '_>>,
    judged: &mut Judged,
    dec: &mut Decider,
) -> Result<(), Refusal> {
    // Where a face of the one body is near a face of the other, some line
    // must tell. A point may be on an edge of the result, where none does, so
    // the points of one pair of faces speak together.
    for (close, near) in spots(two, dec)? {
        let mut told = 0;
        for p in &near {
            // Two faces that only share a box have nothing of the one beside
            // the other, and one line that tells speaks for the pair.
            if told > 0 && !close {
                break;
            }
            dec.charge_work(4)?;
            judged.spots += 1;
            // A point that the first few lines do not tell is on an edge or
            // a seam of some body, and its neighbours speak for the place.
            for way in WAYS.into_iter().skip(judged.spots % 3).step_by(3) {
                let Some(way) = unit(way) else { continue };
                if along_line(inputs, kind, result, *p, way, dec)?.is_some() {
                    told += 1;
                    judged.lines += 1;
                    break;
                }
            }
        }
        // Where the two faces come close, some line must tell: every
        // direction is tried before the place is given up. Faces that only
        // share a box are read by the lines through the box as well.
        if told == 0 && close {
            for p in &near {
                for way in WAYS {
                    let Some(way) = unit(way) else { continue };
                    if along_line(inputs, kind, result, *p, way, dec)?.is_some() {
                        told += 1;
                        judged.lines += 1;
                        break;
                    }
                }
            }
        }
        if told == 0 && close {
            return Err(failed(format!(
                "no line tells whether the written result is right near {}",
                place(near[0])
            )));
        }
    }
    for [p, way] in through(two, lines) {
        dec.charge_work(4)?;
        let Some(way) = unit(way) else { continue };
        if along_line(inputs, kind, result, p, way, dec)?.is_some() {
            judged.lines += 1;
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use std::sync::Arc;

    use super::*;
    use crate::tolerant::edit::boolean::boolean;
    use crate::tolerant::edit::drill::{DrillBand, solid};
    use crate::tolerant::edit::geom::Curve;

    /// A rod or a drill about an axis: a cylinder, with a cone at its end
    /// where "tip" is above zero.
    fn rod(o: V, z: V, radius: f64, long: f64, tip: f64) -> Solid {
        let band = |depth: [f64; 2], radius: [f64; 2]| DrillBand {
            depth,
            radius,
            wall: Vec::new(),
            end: Vec::new(),
        };
        let mut bands = vec![band([0.0, long], [radius; 2])];
        if tip > 0.0 {
            bands.push(band([long, long + tip], [radius, 0.0]));
        }
        solid(o, z, &bands).expect("a drill")
    }

    /// Steps on a disc of radius 30 and height 10: the body before the last
    /// step, the last tool and what the step is.
    fn cases() -> Vec<(&'static str, Solid, Solid, Kind)> {
        let dec = &mut Decider::default();
        let up = [0.0, 0.0, 1.0];
        let disc = rod([0.0; 3], up, 30.0, 10.0, 0.0);
        let bore = |x: f64, y: f64, r: f64| rod([x, y, -10.0], up, r, 30.0, 0.0);
        let one = boolean(&disc, &bore(-3.0, 0.0, 3.0), Kind::Subtract, dec).expect("a bore");
        let slant = unit([0.3, 0.1, 1.0]).expect("a way");
        vec![
            ("a bore", disc.clone(), bore(5.0, 2.0, 3.0), Kind::Subtract),
            (
                "a bore that touches another",
                one,
                bore(3.0, 0.0, 3.0),
                Kind::Subtract,
            ),
            (
                "a boss",
                disc.clone(),
                rod([4.0, -6.0, 5.0], up, 5.0, 15.0, 0.0),
                Kind::Unite,
            ),
            (
                "a leaning rod",
                disc.clone(),
                rod([-8.0, 3.0, -6.0], slant, 4.0, 30.0, 0.0),
                Kind::Intersect,
            ),
            (
                "a drill with a tip",
                disc.clone(),
                rod([7.0, 9.0, 12.0], [0.0, 0.0, -1.0], 2.5, 6.0, 1.5),
                Kind::Subtract,
            ),
            (
                "a bore through the rim",
                disc,
                bore(29.0, 0.0, 3.0),
                Kind::Subtract,
            ),
        ]
    }

    /// Every way a result is broken here, by name.
    fn broken(result: &Solid, target: &Solid, tool: &Solid) -> Vec<(String, Solid)> {
        let mut out: Vec<(String, Solid)> = Vec::new();
        for k in 0..result.faces().len() {
            let mut lost = result.clone();
            lost.faces_mut().remove(k);
            out.push((format!("face {k} left out"), lost));
            let mut turned = result.clone();
            turned.faces_mut()[k].turn_over();
            out.push((format!("face {k} turned over"), turned));
        }
        let mut inside_out = result.clone();
        for face in inside_out.faces_mut() {
            face.turn_over();
        }
        out.push(("inside out".into(), inside_out));
        out.push(("the step lost".into(), target.clone()));
        out.push(("the tool given back".into(), tool.clone()));
        let mut both = result.clone();
        both.append(tool);
        out.push(("the tool left in beside the result".into(), both));
        for k in 0..result.vertices().len() {
            let mut moved = result.clone();
            moved.vertices_mut()[k].p[0] += 1e-3;
            out.push((format!("corner {k} moved"), moved));
        }
        for k in 0..result.edges().len() {
            if let Curve::Ellipse { f, a, b } = &*result.edges()[k].curve {
                let mut wide = result.clone();
                wide.edges_mut()[k].curve = Arc::new(Curve::Ellipse {
                    f: *f,
                    a: a * 1.000_1,
                    b: b * 1.000_1,
                });
                out.push((format!("edge {k} a ten thousandth too wide"), wide));
            }
        }
        out
    }

    /// The judgement passes what the Boolean builds on plain cases, and
    /// refuses each of them broken in every way above.
    /// Two circles of radius 2 that leave one corner upwards, the second's
    /// centre `apart` from the first's: what "meet_again" finds of them.
    fn circles_from_one_corner(apart: f64, closed_form: bool) -> (bool, bool) {
        let first = |s: f64| [2.0 * (0.5 * s).cos(), 2.0 * (0.5 * s).sin()];
        let second = |s: f64| {
            let angle = std::f64::consts::PI - 0.5 * s;
            [apart + 2.0 * angle.cos(), 2.0 * angle.sin()]
        };
        let (followed, found) = super::meet_again(
            &first,
            &second,
            closed_form,
            &mut |uv: [f64; 2]| [uv[0], uv[1], 0.0],
            &mut |_, _| false,
        );
        (followed, found.is_some())
    }

    #[test]
    fn a_stretch_of_a_closed_curve_is_named_in_its_own_turn() {
        let turn = std::f64::consts::TAU;
        // A start that was read a whole turn on is the curve's own start.
        let [low, high] = super::own_turn([turn, turn + 0.5], Some(turn));
        assert!(low.abs() < 1e-12 && (high - 0.5).abs() < 1e-12);
        let [low, high] = super::own_turn([turn - 1e-12, turn + 0.5], Some(turn));
        assert!(low.abs() < 1e-9 && (high - 0.5).abs() < 1e-9);
        // One inside the turn stays, and a curve that does not close has none.
        let [low, high] = super::own_turn([6.0, 6.5], Some(turn));
        assert!((low - 6.0).abs() < 1e-12 && (high - 6.5).abs() < 1e-12);
        let [low, high] = super::own_turn([7.0, 7.5], None);
        assert!((low - 7.0).abs() < 1e-12 && (high - 7.5).abs() < 1e-12);
    }

    #[test]
    fn a_crossing_is_repaired_where_both_edges_bow_less_than_it_is_far() {
        // A straight edge and one that leaves along it, bows off and comes back to cross it.
        let mut straight = |s: f64| [s, 0.0, 0.0];
        let mut bent = |s: f64| [s, 0.01 * s * (1.0 - s), 0.0];
        assert!(super::reader_repairs(
            [0.0; 3],
            [(&mut straight, 1.0), (&mut bent, 1.0)]
        ));
        // One that goes a long way round to end beside the corner bows more than it is far.
        let mut straight = |s: f64| [0.1 * s, 0.0, 0.0];
        let mut round = |s: f64| [0.1 * s, (std::f64::consts::PI * s).sin(), 0.0];
        assert!(!super::reader_repairs(
            [0.0; 3],
            [(&mut straight, 1.0), (&mut round, 1.0)]
        ));
    }

    #[test]
    fn curves_that_meet_again_beside_their_corner_are_found() {
        // Two circles that touch at the corner part once and stay apart.
        assert_eq!(circles_from_one_corner(4.0, true), (true, false));
        // A millionth of a micron into each other they cross 0.00004 mm up,
        // far outside a reader's corner and far inside this kernel's. That
        // reader works circles out in closed form and reports the stretch
        // they cross over. Of fitted curves it reports the place, and
        // forgives it, since both run straight to there.
        assert_eq!(circles_from_one_corner(4.0 - 1e-9, true), (true, true));
        assert_eq!(circles_from_one_corner(4.0 - 1e-9, false), (true, false));
        // Two lines at a right angle, and two at five degrees: neither comes
        // back, and only the second pair is followed.
        let along = |s: f64| [s, 0.0];
        let up = |s: f64| [0.0, s];
        let slant = |s: f64| [s * 5f64.to_radians().cos(), s * 5f64.to_radians().sin()];
        let mut space = |uv: [f64; 2]| [uv[0], uv[1], 0.0];
        assert_eq!(
            super::meet_again(&along, &up, true, &mut space, &mut |_, _| false),
            (false, None)
        );
        assert_eq!(
            super::meet_again(&along, &slant, true, &mut space, &mut |_, _| false),
            (true, None)
        );
        // A fitted curve that leaves a circle's corner at a small angle and
        // crosses it 0.003 mm up: both bend by more than is forgiven on the
        // way there.
        let round = |s: f64| [2.0 * (0.5 * s).cos(), 2.0 * (0.5 * s).sin()];
        let back = |s: f64| [2.0 + 0.25 * s * s - 1.5e-3 * s, s];
        let (followed, found) =
            super::meet_again(&round, &back, false, &mut space, &mut |_, _| false);
        assert!(followed && found.is_some());
        // A line whose corner is a little inside a circle's end crosses it once, at an
        // angle of 2.8 degrees, a millionth of a millimetre up, as in public part
        // 00003612. Wherever the places that are read fall, that is no stretch.
        for k in 0..100 {
            let inside = 2e-8 + 1e-10 * f64::from(k);
            let arc = |s: f64| {
                let angle: f64 = 0.048 + s / 3.0;
                [
                    3.0 * (angle.sin() - 0.048f64.sin()),
                    3.0 * (angle.cos() - 0.048f64.cos()) + inside,
                ]
            };
            let (followed, found) =
                super::meet_again(&along, &arc, true, &mut space, &mut |_, _| false);
            assert!(followed && found.is_none(), "{inside:e}: {found:?}");
        }
        // A curve that winds round a line by a thousandth of a micron crosses
        // it again and again, and is not straight between.
        let wound = |s: f64| [s, 1e-6 * (2000.0 * s).sin()];
        let (followed, found) =
            super::meet_again(&along, &wound, false, &mut space, &mut |_, _| false);
        assert!(followed && found.is_some());
    }

    #[test]
    fn a_result_broken_in_any_way_is_refused() {
        let mut wrong = Vec::new();
        let mut same: Vec<String> = Vec::new();
        let mut count = 0;
        for (name, target, tool, kind) in cases() {
            let dec = &mut Decider::default();
            let result = boolean(&target, &tool, kind, dec).expect("the step");
            if let Err(refusal) = judge(&[&target, &tool], kind, Some(&result), dec) {
                wrong.push(format!("{name}: refused as built: {}", refusal.detail));
                continue;
            }
            let bytes = |solid: &Solid| {
                super::super::write::step(solid, Patches::Longer, &mut Decider::default())
                    .ok()
                    .map(|written| written.bytes)
            };
            let good = bytes(&result);
            for (how, solid) in broken(&result, &target, &tool) {
                // A change that leaves the written file as it was broke
                // nothing a reader can see.
                if bytes(&solid) == good {
                    same.push(format!("{name}: {how}"));
                    continue;
                }
                count += 1;
                let dec = &mut Decider::default();
                if judge(&[&target, &tool], kind, Some(&solid), dec).is_ok() {
                    wrong.push(format!("{name}: {how} was passed"));
                }
            }
        }
        assert!(
            wrong.is_empty(),
            "{} of {count}:\n{}",
            wrong.len(),
            wrong.join("\n")
        );
        // Nearly every change shows in the file.
        assert!(same.len() * 20 <= count, "{same:#?}");
        assert!(count >= 100, "{count}");
    }

    /// A face the step did not touch is written as its input's face is, and
    /// is not read again: the wall of a disc with a bore through it. The two
    /// flat faces the bore opens, and the bore's own wall, are read.
    #[test]
    fn a_face_the_step_left_alone_is_not_read_again() {
        let dec = &mut Decider::default();
        let up = [0.0, 0.0, 1.0];
        let disc = rod([0.0; 3], up, 30.0, 10.0, 0.0);
        let bore = rod([5.0, 2.0, -10.0], up, 3.0, 30.0, 0.0);
        let cut = boolean(&disc, &bore, Kind::Subtract, dec).expect("a bore");
        let (judged, _) =
            judge(&[&disc, &bore], Kind::Subtract, Some(&cut), dec).expect("the bore");
        assert_eq!(cut.faces().len(), 4);
        assert_eq!(judged.carried, 1, "{judged:?}");
        // The disc given back whole is its own faces and nothing else, and
        // the lines tell that the bore is missing.
        assert!(judge(&[&disc, &bore], Kind::Subtract, Some(&disc), dec).is_err());
    }

    /// The file a result was judged in is the file that is given out and the one its faces
    /// are looked for in at the next step: the body writes to the same bytes. Under another
    /// name it does not, and is judged in a file of its own.
    #[test]
    fn a_result_is_given_out_in_the_file_it_was_judged_in() {
        let dec = &mut Decider::default();
        let up = [0.0, 0.0, 1.0];
        let body = |solid: Solid| super::super::EditSolid {
            solid,
            kept: None,
            copies: None,
        };
        let disc = body(rod([0.0; 3], up, 30.0, 10.0, 0.0));
        let bore = |x: f64| body(rod([x, 2.0, -10.0], up, 3.0, 30.0, 0.0));
        let one = disc.boolean(&bore(5.0), Kind::Subtract, dec).unwrap();
        let kept = Arc::clone(one.kept.as_ref().expect("a judged file"));
        let again = super::super::write::step(&one.solid, kept.patches, dec).unwrap();
        assert!(again.bytes == kept.bytes);
        assert_eq!(kept.faces, again.whose().collect::<Vec<_>>());
        assert!(one.publish(dec).unwrap().bytes == kept.bytes);
        // The faces of the next result are the same with the file and without it.
        let two = one.boolean(&bore(-9.0), Kind::Subtract, dec).unwrap();
        let bytes = &two.kept.as_ref().expect("a judged file").bytes;
        let told = |input: Input<'_>, dec: &mut Decider| {
            carried(bytes, &[input], kept.patches, dec).unwrap()
        };
        let with = told(one.input(), dec);
        assert!(!with.is_empty());
        assert_eq!(with, told((&one.solid).into(), dec));
        let named = one.named("other");
        assert!(named.kept.is_none());
        let named = named.publish(dec).unwrap().bytes;
        assert!(String::from_utf8(named).unwrap().contains("'other'"));
    }

    /// A file that lists a seam's uses the other way round is refused. A
    /// reader such as OpenCASCADE has the seam's two sides for each other
    /// then, and reads the face right only where its repairs happen to put
    /// it so. Each boundary with a seam, of a disc with a bore through it, is
    /// listed again from just after the use it should end with.
    #[test]
    fn a_seam_listed_the_other_way_round_is_refused() {
        let dec = &mut Decider::default();
        let up = [0.0, 0.0, 1.0];
        let disc = rod([0.0; 3], up, 30.0, 10.0, 0.0);
        let bore = rod([5.0, 2.0, -10.0], up, 3.0, 30.0, 0.0);
        let cut = boolean(&disc, &bore, Kind::Subtract, dec).expect("a bore");
        let written = super::super::write::step(&cut, Patches::Longer, dec).expect("a file");
        let text = String::from_utf8(written.bytes.clone()).expect("text");
        let read = |text: &str, dec: &mut Decider| {
            read_back(text.as_bytes(), &written.known, &BTreeSet::new(), dec).map(|_| ())
        };
        read(&text, dec).expect("the file as written");
        let name = |line: &str| line.split('=').next().expect("an entity").to_owned();
        let mut turned = 0;
        for seam in text.lines().filter(|line| line.contains("=SEAM_CURVE(")) {
            let edge = text
                .lines()
                .find(|line| {
                    line.contains("=EDGE_CURVE(") && line.contains(&format!(",{},.", name(seam)))
                })
                .map(name)
                .expect("the seam's edge");
            let uses: Vec<String> = text
                .lines()
                .filter(|line| {
                    line.contains("=ORIENTED_EDGE(") && line.contains(&format!(",{edge},."))
                })
                .map(name)
                .collect();
            for row in text.lines().filter(|line| line.contains("=EDGE_LOOP(")) {
                let inside =
                    &row[row.rfind('(').expect("a list") + 1..row.find(')').expect("a list")];
                let mut list: Vec<&str> = inside.split(',').collect();
                let at: Vec<usize> = (0..list.len())
                    .filter(|k| uses.iter().any(|used| used == list[*k]))
                    .collect();
                let [first, _] = at[..] else { continue };
                // The use that came first now comes last.
                list.rotate_left(first + 1);
                let listed = format!("{}=EDGE_LOOP('',({}));", name(row), list.join(","));
                let refusal =
                    read(&text.replace(row, &listed), dec).expect_err("a seam turned round");
                assert!(
                    refusal.detail.contains("two sides for each other"),
                    "{refusal:?}"
                );
                turned += 1;
            }
        }
        assert!(turned >= 2, "{turned} seams");
    }

    /// A spline surface that closes, as an ellipsoid written by its controls,
    /// is read a second time like any surface that goes round. A disc's flat
    /// end cuts the far end off a spline ellipsoid, and what is left of the
    /// ellipsoid's face holds both its poles and is written with a seam. The
    /// file as written passes. Each fault that made OpenCASCADE take the far
    /// end for that face is refused: either of the seam's curves in the
    /// parameters two thousand-millionths off the limit of the surface, a
    /// seam's curve that stops short of the pole, and the seam's boundary
    /// left out of the face.
    #[test]
    fn a_face_on_a_closed_spline_is_held_to_its_seam() {
        const PART: &[u8] =
            include_bytes!("../../../tests/fixtures/spline-ellipsoid-scaled-occt.step");
        let dec = &mut Decider::default();
        let id = catallax_recipe::StepId::new("part").expect("a name");
        let opened = crate::tolerant::opened::open_step(
            PART,
            &crate::sha256_hex(PART),
            &id,
            Default::default(),
            dec,
        )
        .expect("the part");
        let part = crate::tolerant::edit::EditSolid::of_opened(&opened, &id, None, dec)
            .expect("a solid")
            .solid;
        // The flat end is at x = 21.3, and the part reaches from 15 to 25.
        let disc = rod([-10.0, 20.0, 20.0], [1.0, 0.0, 0.0], 30.0, 31.3, 0.0);
        let cut = boolean(&disc, &part, Kind::Subtract, dec).expect("a hollow");
        let written = super::super::write::step(&cut, Patches::Longer, dec).expect("a file");
        let text = String::from_utf8(written.bytes.clone()).expect("text");
        // Both readings of the file, and that they agree.
        let read = |text: &str, dec: &mut Decider| -> Result<(), Refusal> {
            let (back, names, probes, kept) =
                read_back(text.as_bytes(), &written.known, &BTreeSet::new(), dec)?;
            let stated = crate::recorded::recorded_tolerance(&kept.bytes)
                .map_or(0.0, |recorded| recorded.to_f64_nearest());
            agree(&Read::new(&back, dec)?, &names, &probes, stated, dec)
        };
        read(&text, dec).expect("the file as written");
        let name = |line: &str| line.split('=').next().expect("an entity").to_owned();
        let entity = |id: &str| {
            text.lines()
                .find(|line| line.starts_with(&format!("{id}=")))
                .expect("an entity of the file")
        };
        // The entities a line names, in order.
        let named = |line: &str| -> Vec<String> {
            let body = &line[line.find('=').expect("an entity") + 1..];
            body.split(|c: char| !(c == '#' || c.is_ascii_digit()))
                .filter(|part| part.starts_with('#') && part.len() > 1)
                .map(str::to_owned)
                .collect()
        };
        // The seam on the spline surface: its entity, and the first point of
        // each of its two curves in the parameters.
        let mut seams = Vec::new();
        for seam in text.lines().filter(|line| line.contains("=SEAM_CURVE(")) {
            let copies = named(seam)[1..].to_vec();
            let on_spline = copies
                .iter()
                .all(|copy| entity(&named(entity(copy))[0]).contains("B_SPLINE_SURFACE"));
            if on_spline {
                let starts: Vec<String> = copies
                    .iter()
                    .map(|copy| {
                        let shape = entity(&named(entity(copy))[1]);
                        let curve = entity(&named(shape)[0]);
                        named(curve)[0].clone()
                    })
                    .collect();
                seams.push((name(seam), starts));
            }
        }
        let [(seam, starts)] = &seams[..] else {
            panic!("{} seams on the spline surface", seams.len());
        };
        // The two numbers of a point of the parameters, as they are written.
        let written_at = |point: &str| -> Vec<String> {
            let line = entity(point);
            let inside =
                &line[line.rfind('(').expect("a list") + 1..line.find(')').expect("a list")];
            inside.split(',').map(str::to_owned).collect()
        };
        let number = |text: &String| -> f64 { text.parse().expect("a number") };
        let [first, second] = [written_at(&starts[0]), written_at(&starts[1])];
        let apart = |i: usize| (number(&first[i]) - number(&second[i])).abs();
        let across = usize::from(apart(1) > apart(0));
        for (point, mut at) in starts.iter().zip([first, second]) {
            at[across] = format!("{:?}", number(&at[across]) + 2e-9);
            let off = format!("{point}=CARTESIAN_POINT('',({}));", at.join(","));
            let refusal =
                read(&text.replace(entity(point), &off), dec).expect_err("a seam off its limit");
            assert!(
                refusal
                    .detail
                    .contains("off the limit of its surface's parameters"),
                "{refusal:?}"
            );
        }
        // A seam's curve that stops short of the pole it ends at: a straight
        // one a millionth shorter, a fitted one with its last number along
        // the seam a little nearer its first.
        let copy = entity(&named(entity(seam))[1]);
        let curve = entity(&named(entity(&named(copy)[1]))[0]);
        let short = if curve.contains("=LINE(") {
            let vector = entity(&named(curve)[1]);
            let length = &vector
                [vector.rfind(',').expect("a length") + 1..vector.rfind(')').expect("a length")];
            let less = format!("{:?}", number(&length.to_owned()) * (1.0 - 1e-6));
            let shorter = vector.replace(&format!(",{length})"), &format!(",{less})"));
            text.replace(vector, &shorter)
        } else {
            let controls: Vec<String> = named(curve)
                .into_iter()
                .filter(|id| entity(id).contains("=CARTESIAN_POINT("))
                .collect();
            let (first, last) = (&controls[0], &controls[controls.len() - 1]);
            let (from, mut at) = (written_at(first), written_at(last));
            let along = 1 - across;
            let back = (number(&from[along]) - number(&at[along])).signum();
            at[along] = format!("{:?}", number(&at[along]) + 2.5e-7 * back);
            let off = format!("{last}=CARTESIAN_POINT('',({}));", at.join(","));
            text.replace(entity(last), &off)
        };
        let refusal = read(&short, dec).expect_err("a seam short of its pole");
        assert!(
            refusal.detail.contains("passes a pole of its surface"),
            "{refusal:?}"
        );
        // The seam's boundary left out: the face keeps the boundary round its
        // hole alone.
        let edge = text
            .lines()
            .find(|line| line.contains("=EDGE_CURVE(") && line.contains(&format!(",{seam},.")))
            .map(name)
            .expect("the seam's edge");
        let uses: Vec<String> = text
            .lines()
            .filter(|line| line.contains("=ORIENTED_EDGE(") && line.contains(&format!(",{edge},.")))
            .map(name)
            .collect();
        let row = text
            .lines()
            .find(|line| {
                line.contains("=EDGE_LOOP(") && named(line).iter().any(|used| uses.contains(used))
            })
            .map(name)
            .expect("the seam's boundary");
        let bound = text
            .lines()
            .find(|line| line.contains("_BOUND(") && named(line).first() == Some(&row))
            .map(name)
            .expect("the boundary's place in its face");
        let face = text
            .lines()
            .find(|line| line.contains("=ADVANCED_FACE(") && named(line).contains(&bound))
            .expect("the face");
        let inside = &face[face.rfind('(').expect("a list") + 1..face.find(')').expect("a list")];
        let kept: Vec<&str> = inside.split(',').filter(|own| *own != bound).collect();
        assert_eq!(kept.len(), 1, "{face}");
        let without = face.replace(&format!("({inside})"), &format!("({})", kept.join(",")));
        let refusal =
            read(&text.replace(face, &without), dec).expect_err("a face without its seam");
        assert!(
            refusal.detail.contains("on the right of its boundaries"),
            "{refusal:?}"
        );
    }

    /// A corner is as wide as the edges that meet at it pass from it. A spline
    /// cone's corner at the foot of its seam lies three thousandths of a
    /// millimetre off the seam and the rim. The rim is then written past the
    /// seam, the seam as an edge the face has on both hands, with two curves
    /// at one place, and the curves that meet at the corner end apart by less
    /// than the corner is wide. The file passes: OpenCASCADE reads its volume
    /// as 37,698.7 for 37,699.1.
    #[test]
    fn a_loose_corner_is_as_wide_as_its_edges_end_from_it() {
        const PART: &[u8] = include_bytes!("../../../tests/fixtures/spline-cone-loose-occt.step");
        let dec = &mut Decider::default();
        written(&part_of(PART, dec), dec).expect("the file as written");
    }

    /// The solid of a file.
    fn part_of(bytes: &[u8], dec: &mut Decider) -> Solid {
        let id = catallax_recipe::StepId::new("part").expect("a name");
        let sha256 = crate::sha256_hex(bytes);
        let opened =
            crate::tolerant::opened::open_step(bytes, &sha256, &id, Default::default(), dec)
                .expect("the part");
        crate::tolerant::edit::EditSolid::of_opened(&opened, &id, None, dec)
            .expect("a solid")
            .solid
    }

    /// A body is written with the patches it has where a file with longer ones is refused,
    /// or is no solid.
    #[test]
    fn a_body_is_written_as_it_is_where_a_longer_patch_does_not_do() {
        const PART: &[u8] =
            include_bytes!("../../../../catallax-features/tests/fixtures/loose-cone.step");
        let dec = &mut Decider::default();
        let cone = part_of(PART, dec);
        for refused in [false, true] {
            let mut asked = Vec::new();
            let own = |patches: &Patches| *patches == Patches::Own;
            let kept = judged_file(&cone, dec, own, |file, patches, _| {
                asked.push((patches, file.longer));
                if refused && file.longer {
                    return Err(failed("the wall comes too near to another"));
                }
                Ok(patches)
            });
            assert_eq!(kept.unwrap(), Patches::Own);
            assert_eq!(asked, [(Patches::Longer, true), (Patches::Own, false)]);
        }
    }

    /// A rod whose corner is off to the side of its rim and its seam, by
    /// 0.0024 mm from each. The two cross 0.0029 mm from it, where a corner of
    /// two thirds of that width does not reach.
    #[test]
    fn a_rim_and_its_seam_cross_beside_a_loose_corner() {
        const PART: &[u8] = include_bytes!("../../../tests/fixtures/rod-loose-corner-occt.step");
        let dec = &mut Decider::default();
        let mut part = part_of(PART, dec);
        written(&part, dec).expect("the file as written");
        let mut round = |part: &Solid| {
            let read = Read::new(part, dec)?;
            let mut faces = 0..part.faces().len();
            faces.try_for_each(|face| apart(part, &read, face, 0.0, &mut Judged::default(), dec))
        };
        // An opened edge is only as loose as it is off its faces. The check of a
        // written file counts each as loose as anything in the file.
        let loose = part.vertices().iter().map(|v| v.tol).fold(0.0, f64::max);
        for e in part.edges_mut() {
            e.tol = loose;
        }
        round(&part).expect("a crossing in the corner's reach");
        for v in part.vertices_mut() {
            v.tol /= 1.5;
        }
        let refusal = round(&part).expect_err("a crossing beside the corner");
        assert!(refusal.detail.contains("share no corner"), "{refusal:?}");
    }

    /// An entity of a file by its number.
    fn entity<'a>(text: &'a str, id: &str) -> &'a str {
        text.lines()
            .find(|line| line.starts_with(&format!("{id}=")))
            .expect("an entity of the file")
    }

    /// The entities a line of a file names, in order.
    fn named(line: &str) -> Vec<String> {
        let body = &line[line.find('=').expect("an entity") + 1..];
        body.split(|c: char| !(c == '#' || c.is_ascii_digit()))
            .filter(|part| part.starts_with('#') && part.len() > 1)
            .map(str::to_owned)
            .collect()
    }

    /// The file of a rod with a spline ellipsoid cut out of it, a reading of
    /// a changed copy of it by the check, and each fitted curve the file has
    /// in the parameters of the spline surface. The rod's flat end and its
    /// wall both cut the ellipsoid, and the two cuts meet on it at two
    /// corners. The file as written passes.
    fn rod_less_ellipsoid(
        dec: &mut Decider,
    ) -> (
        String,
        impl Fn(&str, &mut Decider) -> Result<(), Refusal> + use<>,
        Vec<String>,
    ) {
        const PART: &[u8] =
            include_bytes!("../../../tests/fixtures/spline-ellipsoid-scaled-occt.step");
        let id = catallax_recipe::StepId::new("part").expect("a name");
        let opened = crate::tolerant::opened::open_step(
            PART,
            &crate::sha256_hex(PART),
            &id,
            Default::default(),
            dec,
        )
        .expect("the part");
        let part = crate::tolerant::edit::EditSolid::of_opened(&opened, &id, None, dec)
            .expect("a solid")
            .solid;
        // The part is about (20, 20, 20), 5 by 3 by 9 to a side. The rod
        // comes down y to 21.5, beside the part's seam and its poles.
        let rod = rod([22.5, 40.0, 24.0], [0.0, -1.0, 0.0], 2.0, 18.5, 0.0);
        let cut = boolean(&rod, &part, Kind::Subtract, dec).expect("a hollow");
        let written = super::super::write::step(&cut, Patches::Longer, dec).expect("a file");
        let text = String::from_utf8(written.bytes.clone()).expect("text");
        let mut fitted = Vec::new();
        for edge in text.lines().filter(|line| line.contains("=SURFACE_CURVE(")) {
            for copy in &named(edge)[1..] {
                let parts = named(entity(&text, copy));
                if !entity(&text, &parts[0]).contains("B_SPLINE_SURFACE") {
                    continue;
                }
                let curve = entity(&text, &named(entity(&text, &parts[1]))[0]);
                if curve.contains("=B_SPLINE_CURVE") {
                    fitted.push(curve.to_owned());
                }
            }
        }
        let read = move |text: &str, dec: &mut Decider| -> Result<(), Refusal> {
            let (back, names, probes, kept) =
                read_back(text.as_bytes(), &written.known, &BTreeSet::new(), dec)?;
            let stated = crate::recorded::recorded_tolerance(&kept.bytes)
                .map_or(0.0, |recorded| recorded.to_f64_nearest());
            agree(&Read::new(&back, dec)?, &names, &probes, stated, dec)
        };
        read(&text, dec).expect("the file as written");
        (text, read, fitted)
    }

    /// Where two curves of a boundary meet, they end at one place of the
    /// parameters. With one end of a fitted curve moved by about the corner's
    /// own width, the file is refused: OpenCASCADE puts an edge of no length
    /// between two such ends and then loses half the body in its mesh.
    #[test]
    fn two_curves_end_at_one_place_at_their_corner() {
        let dec = &mut Decider::default();
        let (text, read, fitted) = rod_less_ellipsoid(dec);
        assert!(fitted.len() >= 2, "{} fitted curves", fitted.len());
        // The first control of a fitted curve.
        let start = named(&fitted[0])[0].clone();
        let point = entity(&text, &start);
        let inside =
            &point[point.rfind('(').expect("a list") + 1..point.find(')').expect("a list")];
        let (first, second) = inside.split_once(',').expect("two numbers");
        // A corner is a ten-millionth of a millimetre wide or more, and the
        // fault is an end moved by about that: nearer is one place, and
        // farther a reader widens the corner. One of these is within it.
        let mut refused = Vec::new();
        for by in [3e-9, 1e-8, 3e-8, 1e-7, 3e-7, 1e-6] {
            let moved = first.parse::<f64>().expect("a number") + by;
            // The two curves name one point there, so this one gets its own.
            let own = format!("#99999999=CARTESIAN_POINT('',({moved:?},{second}));");
            let off = fitted[0].replacen(&format!("({start},"), "(#99999999,", 1);
            assert_ne!(off, fitted[0]);
            let text = text.replace(&fitted[0], &format!("{own}\n{off}"));
            if let Err(refusal) = read(&text, dec) {
                assert!(refusal.detail.contains("at their corner"), "{refusal:?}");
                refused.push(by);
            }
        }
        assert!(
            !refused.is_empty(),
            "no end moved off its corner is refused"
        );
    }

    /// Between two corners of a curve in the parameters, or a corner and an
    /// end, the curve has length. A fitted curve of the same file is given a
    /// corner at its last knot and its last piece made one point, as a fit
    /// through two nodes at one place wrote it: OpenCASCADE finds the
    /// boundary open there and calls the face invalid.
    #[test]
    fn a_curve_has_length_between_two_corners() {
        let dec = &mut Decider::default();
        let (text, read, fitted) = rod_less_ellipsoid(dec);
        let curve = fitted
            .iter()
            .find(|curve| curve.contains(",2,4),(") && named(curve).len() >= 6)
            .expect("a fitted curve of several pieces");
        let controls = named(curve);
        let end = controls[controls.len() - 1].clone();
        let mut stood = controls[..controls.len() - 3].to_vec();
        stood.extend(std::iter::repeat_n(end, 4));
        let still = curve
            .replace(
                &format!("({})", controls.join(",")),
                &format!("({})", stood.join(",")),
            )
            .replace(",2,4),(", ",3,4),(");
        assert_ne!(&still, curve);
        let refusal = read(&text.replace(curve.as_str(), &still), dec)
            .expect_err("a piece that is one point");
        assert!(refusal.detail.contains("stands still"), "{refusal:?}");
    }

    /// A row of bodies joined one after another is judged once, against all
    /// of them. The whole row passes. The row with its last body left out, or
    /// with one body left in whole beside the rest, is refused.
    #[test]
    fn a_row_is_judged_against_every_body_of_it() {
        let dec = &mut Decider::default();
        let up = [0.0, 0.0, 1.0];
        let rods: Vec<Solid> = (0..4)
            .map(|k| {
                let k = f64::from(k);
                rod([4.0 * k, 0.0, -0.5 * k], up, 3.0, 10.0 + k, 0.0)
            })
            .collect();
        let mut all = rods[0].clone();
        let mut short = all.clone();
        for (k, next) in rods.iter().enumerate().skip(1) {
            all = boolean(&all, next, Kind::Unite, dec).expect("a union");
            if k < 3 {
                short = all.clone();
            }
        }
        let inputs: Vec<&Solid> = rods.iter().collect();
        if let Err(refusal) = judge(&inputs, Kind::Unite, Some(&all), dec) {
            panic!("the whole row: {}", refusal.detail);
        }
        assert!(
            judge(&inputs, Kind::Unite, Some(&short), dec).is_err(),
            "a body left out was passed"
        );
        let mut twice = all.clone();
        twice.append(&rods[1]);
        assert!(
            judge(&inputs, Kind::Unite, Some(&twice), dec).is_err(),
            "a body left in whole was passed"
        );
    }

    /// What a curve sweeps in the parameters of a surface is its own, and the
    /// sum does not depend on where the curve is cut: a quarter circle of
    /// radius 2 with its two radii holds a quarter of the disc.
    #[test]
    fn a_curve_in_the_parameters_sweeps_the_same_however_it_is_cut() {
        let arc = Flat::Spline(Spline {
            degree: 2,
            knots: vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            controls: vec![[7.0, 7.0], [7.0, 9.0], [5.0, 9.0]],
            weights: Some(vec![1.0, 0.5f64.sqrt(), 1.0]),
            kept: Default::default(),
        });
        let down = Flat::Line {
            o: [5.0, 9.0],
            d: [0.0, -1.0],
        };
        let out = Flat::Line {
            o: [5.0, 7.0],
            d: [1.0, 0.0],
        };
        let whole = arc.swept([0.0, 1.0]) + down.swept([0.0, 2.0]) + out.swept([0.0, 2.0]);
        assert!((whole - std::f64::consts::PI).abs() < 1e-12, "{whole}");
        let cut = arc.swept([0.0, 0.3]) + arc.swept([0.3, 1.0]);
        assert!((cut - arc.swept([0.0, 1.0])).abs() < 1e-12, "{cut}");
    }

    /// A boundary in a plane holds its area whatever its corners are off by
    /// and wherever the plane's origin is: a strip of 100 by 0.01 whose first
    /// edge ends a hundredth short of its corner, on a plane with its origin
    /// twenty metres away. Without the straight way from the edge's end to
    /// the corner the strip would hold a hundred times its area.
    #[test]
    fn a_boundary_with_a_loose_corner_holds_its_area_far_from_the_origin() {
        use crate::tolerant::edit::geom::Frame;
        use crate::tolerant::edit::solid::{Edge, Use, Vertex};
        let frame = Frame::new([1.0e4, -2.0e4, 5.0], [0.0, 0.0, 1.0], Some([1.0, 0.0, 0.0]))
            .expect("a frame");
        let corners = [
            [0.0, 0.0, 5.0],
            [100.0, 0.0, 5.0],
            [100.0, 0.01, 5.0],
            [0.0, 0.01, 5.0],
        ];
        let mut solid = Solid::default();
        for (k, a) in corners.into_iter().enumerate() {
            let b = corners[(k + 1) % 4];
            let long = dist(a, b);
            solid.vertices_mut().push(Vertex { p: a, tol: 0.02 });
            solid.edges_mut().push(Edge {
                curve: Arc::new(Curve::Line {
                    o: a,
                    d: mul(sub(b, a), 1.0 / long),
                }),
                range: [0.0, if k == 0 { long - 0.01 } else { long }],
                ends: [k, (k + 1) % 4],
                tol: 0.02,
            });
        }
        let row: Vec<Use> = (0..4)
            .map(|edge| Use {
                edge,
                forward: true,
            })
            .collect();
        let held = solid.held(&row, &frame);
        assert!((held - 1.0).abs() < 1e-7, "{held}");
        let back: Vec<Use> = (0..4)
            .rev()
            .map(|edge| Use {
                edge,
                forward: false,
            })
            .collect();
        assert!((solid.held(&back, &frame) + 1.0).abs() < 1e-7);
    }

    /// A rim on a ball holds the same in the ball's parameters whether it is
    /// one edge or several: a circle across the ball's own circles, whole and
    /// cut unevenly. Over the chords between its readings the cut rim holds
    /// more by a part in ten thousand.
    #[test]
    fn a_rim_on_a_ball_holds_the_same_in_its_parameters_however_it_is_cut() {
        use crate::tolerant::edit::geom::{Frame, Surface};
        use crate::tolerant::edit::outline::{Shape, flat};
        use crate::tolerant::edit::solid::{Edge, Use, Vertex};
        let frame = |o: V, z: V, x: V| Frame::new(o, z, Some(x)).expect("a frame");
        let ball = Surface::Sphere {
            f: frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
            r: 15.0,
        };
        let rim = Arc::new(Curve::circle(
            frame([12.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
            9.0,
        ));
        let held = |cuts: &[f64]| {
            let mut solid = Solid::default();
            let mut row = Vec::new();
            for (k, from) in cuts.iter().enumerate() {
                let to = match cuts.get(k + 1) {
                    Some(to) => *to,
                    None => cuts[0] + std::f64::consts::TAU,
                };
                solid.vertices_mut().push(Vertex {
                    p: rim.point(*from),
                    tol: 0.0,
                });
                solid.edges_mut().push(Edge {
                    curve: Arc::clone(&rim),
                    range: [*from, to],
                    ends: [k, (k + 1) % cuts.len()],
                    tol: 0.0,
                });
                row.push(Use {
                    edge: k,
                    forward: true,
                });
            }
            flat(&solid, &ball, true, &row, &Shape::of(&ball)).area
        };
        let whole = held(&[0.0]);
        assert!(whole.abs() > 0.1, "{whole}");
        for cuts in [
            &[0.0, 1.0][..],
            &[0.0, 0.3, 3.0, 3.1],
            &[0.0, 2.0, 4.0, 5.0, 6.0],
        ] {
            let cut = held(cuts);
            assert!(
                (cut - whole).abs() < 1e-7 * whole.abs(),
                "{cuts:?}: {cut} for {whole}"
            );
        }
    }
}
