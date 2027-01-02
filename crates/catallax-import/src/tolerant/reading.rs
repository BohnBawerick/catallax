//! Reads the bodies of a file with the tolerances found: what its faces, edges and
//! corners are off one another, looked at in samples. Nothing here is a certificate.

use std::collections::BTreeMap;
use std::sync::Arc;

use catallax_numbers::{Decider, Rational, Refusal};
use catallax_topology::BodyKind;
use serde::Serialize;

use crate::geometry_source::{AngleUnit, ParsedStep};
use crate::{ImportRefusal, StepFile};

use super::draft::Draft;
use super::filled::{Asked, Filled, fill, fill_on, repaired};
use super::gaps::EdgeGap;
use super::plain::{Held, PlainReader};
use super::{Change, Declaration, DeclaredFile, Error, ToleranceOptions, repair};

mod fit;

/// A file with its units told and none of its bodies read. A clone shares all of it.
#[derive(Clone, Debug)]
pub(crate) struct FileSource {
    pub parsed: Arc<ParsedStep>,
    pub declared: Arc<DeclaredFile>,
    /// What the file measures its angles in.
    pub angles: AngleUnit,
}

/// What was found of a body as it was read. It is all that is kept of the reading once the
/// body is in the model.
#[derive(Clone, Debug)]
pub(crate) struct Found {
    /// Whether every shell closes. A body whose shells do not is a sheet, which only a file
    /// that declares no solid can hold.
    pub closed: bool,
    /// How far each edge is from its faces, where that was measured.
    pub gaps: Option<Vec<EdgeGap>>,
    /// Of a body that closes only once it is sewn, what its faces say of their marks. All
    /// that was wrong is turned. `None` where that is known of the file's own body.
    pub sided: Option<repair::Sided>,
    /// The largest tolerance of an edge or a corner.
    pub widest_mm: Rational,
    /// How far a corner was moved at most.
    pub moved_mm: Rational,
    /// How far each edge that was moved is from the file's own, by its name.
    pub repaired: BTreeMap<String, f64>,
}

impl Found {
    /// A solid where every shell closes, and else a surface body.
    pub fn kind(&self) -> BodyKind {
        if self.closed {
            BodyKind::Solid
        } else {
            BodyKind::Surface
        }
    }
}

/// A body as the reader has it, until it is in the model.
#[derive(Debug)]
pub(crate) struct Part {
    pub draft: Draft,
    /// Where the file declares it.
    pub index: usize,
    /// How many edges its faces use.
    pub edges: usize,
    /// What the reader changed of the file's own body.
    pub changes: Vec<Change>,
    pub found: Arc<Found>,
}

/// The step at which the reader could make neither a solid nor a sheet of a body.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum Stage {
    /// The request had no work left before the body could be begun.
    RequestLimit,
    /// Reading its faces, edges and corners.
    BodyBuild,
    /// Putting the edges of its loops in order.
    WireConnection,
    /// Joining free edges that lie on each other.
    Sewing,
    /// Which faces hang together, and which side of them is out.
    ShellIncidence,
    /// How many faces meet at each edge.
    ManifoldIncidence,
    /// Finding the part of its curve that each edge is.
    CurveFit,
    /// Measuring its edges against its faces.
    SurfaceFit,
    /// Giving its edges and corners the tolerances found.
    ToleranceGrowth,
}

/// Why a body could not be read.
#[derive(Clone, Debug)]
pub(crate) struct Failure {
    pub stage: Stage,
    pub error: Error,
}

/// What reading the bodies of a file came to.
#[derive(Debug)]
pub(crate) struct Reading {
    /// Those that were read, in the file's order.
    pub parts: Vec<Part>,
    /// The others that were asked for, by where the file declares them.
    pub failures: BTreeMap<usize, Failure>,
}

impl FileSource {
    /// The tolerance that the file records of its own bodies.
    pub fn stated(&self) -> Option<Rational> {
        self.parsed.recorded_tolerance(&self.declared.mm_per_unit)
    }

    /// Reads one body, as an opening does. Nobody keeps what a reader holds of a body, as
    /// nearly all of them are never asked for again.
    pub fn read_one(&self, index: usize, dec: &mut Decider) -> Result<Part, Error> {
        let mut needed = vec![false; self.declared.bodies.len()];
        *needed
            .get_mut(index)
            .ok_or_else(|| super::invalid("the file has no such body"))? = true;
        let Reading {
            parts,
            mut failures,
        } = read(self, &needed, dec)?;
        match (parts.into_iter().next(), failures.remove(&index)) {
            (Some(part), _) => Ok(part),
            (None, Some(failure)) => Err(failure.error),
            (None, None) => unreachable!("a body that is asked for is read or refused"),
        }
    }

    /// A body as the one solid model.
    pub(super) fn fill(
        &self,
        draft: &Draft,
        asked: Asked<'_>,
        dec: &mut Decider,
    ) -> Result<Filled, Error> {
        let scale = &self.declared.mm_per_unit;
        fill(&self.parsed, scale, &self.angles, draft, asked, dec)
    }

    /// Whether the file calls a body a surface that is a solid: every shell closes, and it
    /// was found out on which side of each face the material is. One that was too much to
    /// look at stays what its file calls it, as its faces may all look into it. `None` where
    /// the body is in the model what its file calls it.
    pub(super) fn encloses(&self, index: usize, found: &Found) -> Option<bool> {
        let declared = &self.declared.bodies[index];
        let id = declared.name().strip_prefix('#');
        let id = id.and_then(|id| id.parse().ok());
        let sure = match &found.sided {
            Some(sided) => sided.is_ok(),
            None => id.is_none_or(|id| !self.parsed.sides_unread(id)),
        } && id.is_none_or(|id| self.parsed.unsure_side(id).is_none());
        (!declared.declared_solid() && found.closed && sure).then_some(true)
    }

    /// [`Self::fill`] with what was stored of the body when its sides were looked at.
    pub(super) fn fill_laid(
        &self,
        draft: &Draft,
        asked: Asked<'_>,
        dec: &mut Decider,
    ) -> Result<Filled, Error> {
        let (parsed, scale) = (&self.parsed, &self.declared.mm_per_unit);
        let laid = &mut parsed.laid().take(&draft.name);
        fill_on(parsed, scale, &self.angles, draft, asked, laid, dec)
    }

    /// The faces of a body as it was read, with the file's own geometry.
    pub fn definition(&self, part: &Part, dec: &mut Decider) -> Result<StepFile, Error> {
        part.draft.definition(&self.declared.mm_per_unit, dec)
    }

    /// [`Self::definition`] for the exact build: with every curve and surface as the shape
    /// it is, and as a solid where it closes.
    pub fn exact_definition(&self, part: &Part, dec: &mut Decider) -> Result<StepFile, Error> {
        if self.angles != AngleUnit::Radians {
            return Err(invalid(
                "import.checked-angular-context",
                "checked carrier conversion requires radians",
            ));
        }
        let mut file = self.definition(part, dec)?;
        recognize(&mut file, dec)?;
        if part.found.closed {
            for model in file.surface_models.drain(..) {
                file.solids.push(crate::Solid::of_shells(
                    model.name,
                    model.shells.into_iter().map(|shell| shell.faces),
                ));
            }
        }
        Ok(file)
    }
}

/// Tells which plain shapes the curves and surfaces of a file are.
fn recognize(file: &mut StepFile, dec: &mut Decider) -> Result<(), Error> {
    let solids = file.solids.iter_mut().flat_map(|body| &mut body.faces);
    let shells = (file.surface_models.iter_mut()).flat_map(|body| &mut body.shells);
    for face in solids.chain(shells.flat_map(|shell| &mut shell.faces)) {
        for edge in face.loops.iter_mut().flat_map(|ring| &mut ring.edges) {
            if let crate::Curve::Retained(source) = &edge.curve {
                edge.curve = source.recognized_curve(dec)?;
            }
        }
        if let crate::Surface::Retained(source) = &face.surface {
            face.surface = source.recognized_surface(&face.loops, dec)?;
        }
    }
    Ok(())
}

fn invalid(code: &'static str, detail: impl Into<String>) -> Error {
    Refusal::new(code, detail).into()
}

fn source_angles(contexts: &[crate::geometry_source::ContextUnits]) -> Result<AngleUnit, Error> {
    let mut selected = None;
    for units in contexts {
        let angles = match units.plane_angle.clone().unwrap_or(AngleUnit::Radians) {
            AngleUnit::ScaledRadians(scale) if scale == Rational::one() => AngleUnit::Radians,
            angles => angles,
        };
        if selected.as_ref().is_some_and(|prior| prior != &angles) {
            return Err(invalid(
                "import.tolerant-ambiguous-units",
                "3D representation contexts assign different plane-angle units",
            ));
        }
        selected = Some(angles);
    }
    Ok(selected.unwrap_or(AngleUnit::Radians))
}

/// What a writer knows of the file it has just written: the parameters and
/// the stations of each edge, so that reading the file back in the same
/// request does not find them again.
#[derive(Default)]
pub(crate) struct Written {
    /// By `EDGE_CURVE`: the parameter range, and the points at the reader's
    /// stations along it.
    pub edges: BTreeMap<u64, ([f64; 2], Vec<[f64; 3]>)>,
    /// By `PCURVE`: the u/v at the same stations of its edge.
    pub pcurves: BTreeMap<u64, Vec<[f64; 2]>>,
}

impl Written {
    /// The parameters of an edge the reader takes its points at.
    pub fn stations(range: [f64; 2]) -> impl Iterator<Item = f64> {
        (0..=fit::STATIONS).map(move |k| super::native::sample_station(range, k, fit::STATIONS))
    }
}

/// Reads a file its own writer has just written (check once). A file that
/// cannot be taken as it was written is refused, and never measured instead.
///
/// The curves and surfaces read for it are given as well, for what else is asked of
/// the file.
pub(super) fn import_written(
    bytes: &[u8],
    expected_sha256: &str,
    written: &Written,
    dec: &mut Decider,
) -> Result<(FileSource, Reading, Held), Error> {
    let file = prepare(bytes, expected_sha256, ToleranceOptions::default(), dec)?;
    if file.stated().is_none() {
        return Err(invalid(
            "import.invalid-tolerances",
            "the written file records no tolerance",
        ));
    }
    let (reading, held) = catallax_numbers::Ball::with_series_reciprocals(|| {
        let every = vec![true; file.declared.bodies.len()];
        read_bodies(&file, &every, Some(written), dec)
    })?;
    Ok((file, reading, held))
}

pub(crate) fn prepare(
    bytes: &[u8],
    expected_sha256: &str,
    options: ToleranceOptions,
    dec: &mut Decider,
) -> Result<FileSource, Error> {
    let pose = catallax_recipe::Pose::identity();
    prepare_placed(bytes, expected_sha256, options, &pose, dec)
}

/// [`prepare`] with the file moved by `pose` before any body is read.
pub(crate) fn prepare_placed(
    bytes: &[u8],
    expected_sha256: &str,
    options: ToleranceOptions,
    pose: &catallax_recipe::Pose,
    dec: &mut Decider,
) -> Result<FileSource, Error> {
    if options.initial_mm < Rational::zero()
        || options.maximum_mm <= Rational::zero()
        || options.initial_mm > options.maximum_mm
    {
        return Err(invalid(
            "import.invalid-tolerances",
            "invalid source tolerance controls",
        ));
    }
    let parsed = ParsedStep::read(bytes, dec)?;
    if parsed.source_sha256() != expected_sha256 {
        return Err(ImportRefusal::HashMismatch {
            expected: expected_sha256.into(),
            actual: parsed.source_sha256().into(),
        }
        .into());
    }
    parsed.schemas()?;
    let parsed = if *pose == catallax_recipe::Pose::identity() {
        parsed
    } else {
        // The pose moves the bodies, and would move a placing link too.
        parsed.assembled(None, true, dec)?
    };
    prepare_parsed(parsed, options, pose, dec)
}

/// [`prepare_placed`] of a file that is read, with its assembly in its bodies or none.
pub(crate) fn prepare_parsed(
    parsed: ParsedStep,
    options: ToleranceOptions,
    pose: &catallax_recipe::Pose,
    dec: &mut Decider,
) -> Result<FileSource, Error> {
    let (scale, declarations, contexts) = parsed.native_inventory(dec)?;
    let parsed = Arc::new(parsed.placed(pose, &scale, dec)?);
    let angles = source_angles(&contexts)?;
    let mut declared = DeclaredFile {
        source_sha256: parsed.source_sha256().into(),
        mm_per_unit: scale,
        options,
        bodies: Vec::with_capacity(declarations.len()),
    };
    for declaration in declarations {
        declared.bodies.push(Declaration {
            name: format!("#{}", declaration.entity),
            declared_solid: declaration.kind == crate::geometry_source::ModelDeclarationKind::Solid,
            source: parsed.retained_body(declaration.entity, &declared.mm_per_unit),
        });
    }
    Ok(FileSource {
        parsed,
        declared: Arc::new(declared),
        angles,
    })
}

/// How many times the allowance the reading starts with it may give back before it
/// tries the rest of the bodies with no share ([`over_bodies`]).
const GIVE_BACK: u64 = 4;

/// What one try of one body ended in.
enum Tried<T> {
    Admitted(T),
    /// Refused by its source, its edges' caps or the request's allowance.
    Refused(Failure),
    /// It ran out of its share of the request's allowance, or of all of it.
    /// The try gave back the `given_back` units it charged.
    Stopped {
        failure: Failure,
        given_back: u64,
    },
}

/// Tries the bodies of `order`, each under a share of the request's allowance where it
/// has one, so that one body cannot spend what a later body needs. `left` is what the
/// allowance has left.
///
/// They are tried in passes. In a pass each body may spend an even share of what the
/// pass has left: what the request has left, less what bodies stopped earlier in the
/// pass gave back, over the bodies still to try in it. It may spend half of what the
/// request has left where that is more: a file of many small bodies and a few large
/// ones would read each large one twice, and the small ones come first. A body that
/// runs out of its share gives back what it charged, and is tried again in the next
/// pass with the others that did.
///
/// A pass that ends no body is followed by a last one, in which each may spend all the
/// request has left. One that runs out of that gives it back too and is refused for
/// want of work. So a body that never finishes leaves the next one the allowance it
/// found. A pass in which no body got less than all there was needs no other.
///
/// Once more than [`GIVE_BACK`] times the first allowance has been given back, the rest
/// are tried with no share. More than, and not as much as: tries that each give back
/// all they could reach exactly that, and a unit must not decide whether the next has a
/// share. A try gives back at most what was left when it began, so all of this does at
/// most `GIVE_BACK + 2` times that allowance's work.
///
/// Returns the admitted bodies in the order they were admitted, and the last refusal of
/// each of the others.
fn over_bodies<T>(
    order: Vec<usize>,
    mut attempt: impl FnMut(usize, Option<u64>) -> Tried<T>,
    left: impl Fn() -> Option<u64>,
) -> (Vec<T>, BTreeMap<usize, Failure>) {
    let mut admitted = Vec::with_capacity(order.len());
    let mut refusals = BTreeMap::new();
    let mut to_give_back = left().map(|left| left.saturating_mul(GIVE_BACK).saturating_add(1));
    let mut waiting = order;
    // Whether this pass shares the allowance; the last does not.
    let mut shared = true;
    while !waiting.is_empty() {
        let mut stopped = Vec::new();
        let mut given_back = 0u64;
        // Whether a try in this pass got less than the request had left.
        let mut cut = false;
        for (place, &index) in waiting.iter().enumerate() {
            let share = match left() {
                Some(_) if to_give_back == Some(0) => None,
                Some(left) if shared => {
                    let even = left.saturating_sub(given_back) / (waiting.len() - place) as u64;
                    let share = even.max(left / 2);
                    cut |= share < left;
                    (share < left).then_some(share)
                }
                left => left,
            };
            match attempt(index, share) {
                Tried::Admitted(body) => {
                    refusals.remove(&index);
                    admitted.push(body);
                }
                Tried::Refused(failure) => {
                    refusals.insert(index, failure);
                }
                Tried::Stopped {
                    failure,
                    given_back: units,
                } => {
                    given_back = given_back.saturating_add(units);
                    to_give_back = to_give_back.map(|rest| rest.saturating_sub(units));
                    refusals.insert(index, failure);
                    stopped.push(index);
                }
            }
        }
        if !shared || !cut {
            break;
        }
        shared = stopped.len() < waiting.len();
        waiting = stopped;
    }
    (admitted, refusals)
}

/// Reads the bodies `needed` marks. A file that records the tolerance of its bodies is
/// taken at its word ([`crate::recorded`]).
pub(crate) fn read(
    file: &FileSource,
    needed: &[bool],
    dec: &mut Decider,
) -> Result<Reading, Error> {
    // Every enclosing sample of a circular carrier divides the terms of its
    // sine and cosine series by the same integers. Their reciprocals are the
    // same balls each time, so they are kept while the bodies are read.
    catallax_numbers::Ball::with_series_reciprocals(|| read_bodies(file, needed, None, dec))
        .map(|(reading, _)| reading)
}

/// How many faces a body's shells list, without reading them. A body that says
/// nothing of it counts as the largest.
fn face_count(body: &Declaration) -> usize {
    use crate::geometry_source::Topology;
    let root = body.declaration();
    let parsed = root.source();
    let dec = &mut Decider::default();
    let mut waiting = vec![root.entity()];
    let mut faces = 0;
    // Bounded, as a file may list a shell in itself.
    for _ in 0..10_000 {
        let Some(id) = waiting.pop() else {
            return faces;
        };
        match parsed.topology(id, dec) {
            Ok(Topology::Solid { outer, voids }) => {
                waiting.push(outer);
                waiting.extend(voids);
            }
            Ok(Topology::SurfaceModel(shells) | Topology::FaceModel(shells)) => {
                waiting.extend(shells);
            }
            Ok(Topology::OrientedShell(shell, _)) => waiting.push(shell),
            Ok(Topology::Shell { faces: listed, .. }) => faces += listed.len(),
            _ => return usize::MAX,
        }
    }
    usize::MAX
}

/// [`read`], with what was read of the last body. `written` is what the writer of the
/// file knows of it, for a file that must be as it was written.
fn read_bodies(
    file: &FileSource,
    needed: &[bool],
    written: Option<&Written>,
    dec: &mut Decider,
) -> Result<(Reading, Held), Error> {
    let FileSource {
        parsed,
        declared,
        angles,
    } = file;
    let scale = &declared.mm_per_unit;
    let recorded = parsed.recorded_tolerance(scale);
    let moved = parsed.recorded_moved(scale);
    let mut fits = fit::Context::new(PlainReader::new(parsed, scale, angles), angles);
    // The body tried last and whether it may be tried again, and what was read of each
    // other body that may be.
    let mut last = None;
    let mut waiting = BTreeMap::new();
    let attempt = |index: usize, share: Option<u64>| -> Tried<Part> {
        // What was read of a body is kept for as long as it may be tried again. A body
        // that ran out of its share would pay for all of it a second time. No other body
        // has a use for it. Of a file just written, all that was read is used again.
        if let Some((before, again)) = last.replace((index, true))
            && written.is_none()
            && before != index
        {
            let held = (fits.reader).swap(waiting.remove(&index).unwrap_or_default());
            if again {
                waiting.insert(before, held);
            }
        }
        fits.stage = Stage::BodyBuild;
        if catallax_numbers::current_operation_work().exhausted {
            return Tried::Refused(Failure {
                stage: Stage::RequestLimit,
                error: ImportRefusal::ResourceLimit.into(),
            });
        }
        let mut candidate = || {
            let repair::Repair {
                candidate: mut body,
                changes,
                sided,
            } = repair::repair_native_topology(
                &declared.bodies[index],
                &declared.options,
                repair::NativeSource {
                    parsed,
                    scale,
                    angles,
                },
                &mut fits.reader,
                &mut fits.stage,
                dec,
            )?;
            // The record is of the file's own edges, as they are.
            let recorded = recorded.as_ref().filter(|_| changes.is_empty());
            if recorded.is_none() {
                repair::slits::settle_loose_seams(&mut body, &mut fits.reader, dec)?;
                repair::poles::settle_corners(&mut body, &mut fits.reader, dec)?;
            }
            let (closed, gaps) = match (written, recorded) {
                (Some(_), None) => {
                    return Err(invalid(
                        "import.tolerant-broken-topology",
                        "the written file's topology needed a repair, so its recorded tolerance does not describe the repaired body",
                    ));
                }
                (Some(written), Some(recorded)) => {
                    let closed =
                        fit::check_written_body(&mut fits, &mut body, written, recorded, dec)?;
                    (closed, None)
                }
                (None, recorded) => {
                    let (closed, mut gaps) = fit::check_body(&mut fits, &mut body, recorded, dec)?;
                    // A corner that was moved to its flats has no gap from them any
                    // more. The file has it that far off.
                    for (gap, edge) in gaps.iter_mut().zip(&body.edges) {
                        for vertex in edge.vertices.map(|end| &body.vertices[end]) {
                            let gap_mm = vertex.moved_mm.to_f64_nearest();
                            if gap_mm > 0.0 {
                                let at = &vertex.source.point;
                                let at_mm = at.each_ref().map(Rational::to_f64_nearest);
                                gap.ends(super::gaps::Gap { gap_mm, at_mm });
                            }
                        }
                    }
                    (closed, Some(gaps))
                }
            };
            // The file does not say which corners were moved before it was written, so
            // each may have been.
            if let Some(moved) = &moved {
                for vertex in &mut body.vertices {
                    vertex.moved_mm = vertex.moved_mm.clone().max(moved.clone());
                }
            }
            let moved_mm = body.moved_mm();
            body.maximum_attained_mm = body.maximum_attained_mm.clone().max(moved_mm.clone());
            dec.check_deadline()?;
            if catallax_numbers::current_operation_work().exhausted {
                return Err(ImportRefusal::ResourceLimit.into());
            }
            let repaired = repaired(&body).into_iter();
            Ok(Part {
                index,
                edges: fit::active_edges(&body)
                    .iter()
                    .filter(|active| **active)
                    .count(),
                changes,
                found: Arc::new(Found {
                    closed,
                    gaps,
                    sided,
                    widest_mm: body.maximum_attained_mm.clone(),
                    moved_mm,
                    repaired: repaired
                        .filter(|((edge, _), _)| *edge)
                        .map(|((_, name), mm)| (name.to_owned(), mm))
                        .collect(),
                }),
                draft: body,
            })
        };
        let (candidate, given_back) = match share {
            Some(units) => catallax_numbers::shared_attempt(units, candidate),
            None => (candidate(), None),
        };
        if let Some(given_back) = given_back {
            return Tried::Stopped {
                failure: Failure {
                    stage: fits.stage,
                    error: ImportRefusal::ResourceLimit.into(),
                },
                given_back,
            };
        }
        last = Some((index, false));
        match candidate {
            Ok(body) => Tried::Admitted(body),
            Err(error) => Tried::Refused(Failure {
                stage: fits.stage,
                error,
            }),
        }
    };
    // Small bodies come first, so that where the allowance does not reach for all, it
    // reaches for as many as it can.
    let mut order: Vec<usize> = (0..needed.len()).filter(|&index| needed[index]).collect();
    order.sort_by_cached_key(|&index| face_count(&declared.bodies[index]));
    let (mut parts, failures) = over_bodies(order, attempt, catallax_numbers::operation_work_left);
    parts.sort_unstable_by_key(|part| part.index);
    let held = fits.reader.swap(Held::default());
    Ok((Reading { parts, failures }, held))
}

#[cfg(test)]
mod round_tests {
    use super::*;
    use crate::fixtures as common;

    fn refused(code: &'static str) -> Failure {
        Failure {
            stage: Stage::CurveFit,
            error: Error::Numerical(Refusal::new(code, "a test refusal")),
        }
    }

    #[test]
    fn a_body_that_is_not_needed_is_not_tried() {
        let cube = common::box_step(common::BoxFixture::new(["3", "3", "3"]));
        let bytes = one_file(&cube, &cube);
        let (reading, _) = read_under(&bytes, u64::MAX, [false, true]);
        let read: Vec<usize> = reading.parts.iter().map(|part| part.index).collect();
        assert_eq!(read, [1]);
        assert_eq!(reading.failures.len(), 0);
    }

    #[test]
    fn tries_that_give_back_all_they_could_leave_the_next_one_its_share() {
        // Four bodies that never finish, each stopped exactly at its share. The shared
        // pass gives back half of the allowance four times and the first two tries of
        // the last pass all of it. That is [`GIVE_BACK`] times it and no more, so the
        // third still has a share and gives its work back. With none it would spend the
        // request.
        let shares = |bodies: usize| {
            let mut tried = Vec::new();
            over_bodies(
                (0..bodies).collect(),
                |body, share| {
                    tried.push((body, share));
                    match share {
                        Some(units) => Tried::<usize>::Stopped {
                            failure: refused("a share stop"),
                            given_back: units,
                        },
                        None => Tried::Refused(refused("numbers.operation-budget")),
                    }
                },
                || Some(40),
            );
            tried
        };
        assert_eq!(
            shares(4),
            [
                (0, Some(20)),
                (1, Some(20)),
                (2, Some(20)),
                (3, Some(20)),
                (0, Some(40)),
                (1, Some(40)),
                (2, Some(40)),
                // It has given back more, and the last one is tried with no share.
                (3, None),
            ]
        );
    }

    #[test]
    fn bodies_that_ran_out_are_tried_again_and_after_a_pass_that_ends_none_each_may_spend_all() {
        // The request has 30 units left throughout: the stopped tries give
        // back what they charged and the admitted body charges nothing. The
        // first two bodies need 20 units, the third needs none.
        let mut tried = Vec::new();
        let (admitted, refusals) = over_bodies(
            vec![0, 1, 2],
            |body, share| {
                tried.push((body, share));
                match share {
                    Some(units) if body < 2 && units < 20 => Tried::Stopped {
                        failure: refused("a share stop"),
                        given_back: units,
                    },
                    _ => Tried::Admitted(body),
                }
            },
            || Some(30),
        );
        assert_eq!(
            tried,
            [
                // Half of what the request has left, which is more than an even share.
                (0, Some(15)),
                (1, Some(15)),
                (2, Some(15)),
                // The stopped bodies again: the pass ended a body.
                (0, Some(15)),
                (1, Some(15)),
                // That pass ended none, so in the last each may spend all.
                (0, Some(30)),
                (1, Some(30)),
            ]
        );
        assert_eq!(admitted, [2, 0, 1]);
        assert!(refusals.is_empty());
    }

    /// `second` appended to `first` as one file of two bodies: the entities
    /// of `second` follow those of `first`, numbered after them.
    fn one_file(first: &str, second: &str) -> Vec<u8> {
        let data = |text: &str| -> (usize, usize) {
            let start = text.find("DATA;").expect("a data section") + "DATA;".len();
            let end = text.rfind("ENDSEC;").expect("the end of the data section");
            (start, end)
        };
        let offset = first
            .lines()
            .filter_map(|line| {
                line.strip_prefix('#')?
                    .split('=')
                    .next()?
                    .trim()
                    .parse::<u64>()
                    .ok()
            })
            .max()
            .expect("an entity");
        let (start, end) = data(second);
        let mut renumbered = String::new();
        let mut rest = &second[start..end];
        while let Some(at) = rest.find('#') {
            renumbered.push_str(&rest[..=at]);
            rest = &rest[at + 1..];
            let digits = rest.bytes().take_while(u8::is_ascii_digit).count();
            if digits > 0 {
                let id: u64 = rest[..digits].parse().expect("an entity number");
                renumbered.push_str(&(id + offset).to_string());
                rest = &rest[digits..];
            }
        }
        renumbered.push_str(rest);
        let (_, end) = data(first);
        format!(
            "{}{}{}",
            &first[..end],
            renumbered.trim_start(),
            &first[end..]
        )
        .into_bytes()
    }

    /// What reading a file takes before any body is looked at.
    fn before_reading(bytes: &[u8]) -> u64 {
        let dec = &mut Decider::default();
        let (_, work) = catallax_numbers::with_operation_budget(u64::MAX, || {
            prepare(
                bytes,
                &crate::sha256_hex(bytes),
                ToleranceOptions::default(),
                dec,
            )
            .unwrap();
        });
        work.used
    }

    fn read_under(
        bytes: &[u8],
        allowance: u64,
        needed: [bool; 2],
    ) -> (Reading, catallax_numbers::OperationWork) {
        catallax_numbers::with_operation_budget(allowance, || {
            let dec = &mut Decider::default();
            let sha = crate::sha256_hex(bytes);
            let file = prepare(bytes, &sha, ToleranceOptions::default(), dec).unwrap();
            read(&file, &needed, dec).unwrap()
        })
    }

    /// What one body takes as the only one asked for.
    fn alone(bytes: &[u8], needed: [bool; 2]) -> u64 {
        let (reading, work) = read_under(bytes, u64::MAX, needed);
        assert_eq!(reading.parts.len(), 1, "{:?}", reading.failures);
        work.used - before_reading(bytes)
    }

    /// A body that runs out of its first share is tried again after the others, and what
    /// was read of it is not paid for a second time. So the ball, whose two faces have
    /// 893 points, fits with the box in less than reading both of them once and trying the
    /// ball twice takes.
    #[test]
    fn a_body_that_is_tried_again_is_not_read_again() {
        let ball = include_str!("../../tests/fixtures/poles/bored-ball-small.step");
        let cube = common::box_step(common::BoxFixture::new(["3", "3", "3"]));
        let bytes = one_file(ball, &cube);
        let within = |allowance| read_under(&bytes, allowance, [true, true]);
        let (reading, all) = within(u64::MAX);
        assert_eq!((reading.parts.len(), all.refunded), (2, 0));
        let (reading, work) = within(all.used - all.used / 50);
        assert!(work.refunded > 0, "the ball runs out once: {work:?}");
        assert_eq!(reading.parts.len(), 2, "{:?}", reading.failures);
    }

    /// ROADMAP 6.1, fair sharing of the allowance: a body that works on until the
    /// request's allowance runs out must not starve the bodies after it. The ball has
    /// fewer faces than the box, so it is tried first, and takes more than the whole
    /// allowance. The box is read all the same, and the ball is refused for want of work.
    #[test]
    fn a_body_that_spends_the_allowance_does_not_starve_the_next() {
        let ball = include_str!("../../tests/fixtures/poles/bored-ball-small.step");
        let cube = common::box_step(common::BoxFixture::new(["3", "3", "3"]));
        let bytes = one_file(ball, &cube);
        let (ball, cube) = (alone(&bytes, [true, false]), alone(&bytes, [false, true]));
        assert!(ball > 3 * cube, "{ball} {cube}");

        let (reading, _) = read_under(&bytes, before_reading(&bytes) + 3 * cube, [true, true]);
        let read: Vec<usize> = reading.parts.iter().map(|part| part.index).collect();
        assert_eq!(read, [1], "{:?}", reading.failures);
        let ball = &reading.failures[&0];
        assert!(super::super::native::control(&ball.error), "{ball:?}");
    }
}
