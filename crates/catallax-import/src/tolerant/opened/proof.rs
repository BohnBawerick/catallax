//! The exact bodies of an opened file, worked out when somebody first asks.
//!
//! Opening a file shows the part, and the view draws every body within its tolerance. Whether
//! a body is exact is a question of its own, and proving it takes as long as all else that
//! opening does. So the proof waits for that question.
//!
//! The first one proves all bodies of the file, in the order and within the work that
//! belong to the file alone: nothing of what the caller has left, or has asked before,
//! comes into it. So the answers are the same whatever is asked first.
//!
//! Of a body that the reader could make nothing of, a proof tells whether there is a solid at
//! all. That cannot wait, so those bodies are proved apart from the others.

use catallax_numbers::{
    Decider, OperationAllowance, Rational, Refusal, cap_attempt, capped_attempt,
    current_operation_work, uncharged_memo,
};
use catallax_recipe::{Pose, StepId};
use catallax_topology::{BodyId, BodyKind, Model, numerical as n};
use std::sync::{Arc, OnceLock};

use super::{AsRead, Tier, entity_of, guarded};
use crate::geometry_source::{AngleUnit, ON_IT, UnsureSide, face_name};
use crate::intersect::Proved;
use crate::tolerant::reading::{self, FileSource, Part};
use crate::tolerant::{Change, Error, edit, native};
use crate::{ImportRefusal, StepFile};

/// What a file may spend on making one body exact before anybody asks for that body alone
/// ([`super::OpenedStep::prove`]): this much, and this much more for each edge.
const SHARE: u64 = 100_000;
const SHARE_OF_EDGE: u64 = 1_000;
/// What it may spend on all its bodies, about a quarter of a second. Setting a body up for
/// the proof counts as much for each edge as its share grows by.
const SHARE_OF_FILE: u64 = 500_000;

/// What the proof of one body came to.
#[derive(Clone, Debug)]
pub(super) enum Proof {
    Exact(Arc<Exact>),
    Not(Unproved),
}

/// A body that was built and proved.
#[derive(Debug)]
pub(super) struct Exact {
    pub model: Model,
    pub body: BodyId,
    /// The faces it was built from, where they are not the file's.
    pub faces: Option<Arc<[crate::Face]>>,
    pub moved: Vec<crate::FaceTolerance>,
    pub approximate: bool,
}

impl Exact {
    pub fn tier(&self) -> Tier {
        match (self.model.body(self.body).kind, self.approximate) {
            (BodyKind::Surface, _) => Tier::SurfaceBody,
            (_, true) => Tier::RepairedSolid,
            (_, false) => Tier::ValidSolid,
        }
    }
}

/// Why a body did not come out exact, and whether more work may change that.
#[derive(Clone, Debug)]
pub(super) struct Unproved {
    pub error: Option<Error>,
    pub left: bool,
}

impl<E: Into<Error>> From<E> for Unproved {
    fn from(error: E) -> Self {
        let error = error.into();
        let left = super::ran_out(&error);
        Self {
            error: Some(error),
            left,
        }
    }
}

/// What nobody has tried to prove.
pub(super) const UNTRIED: Proof = Proof::Not(Unproved {
    error: None,
    left: true,
});

/// What the proof of all bodies of a file came to, by where the file declares them.
#[derive(Debug, Default)]
struct All {
    bodies: Vec<Proof>,
    /// The solids whose faces were proved not to cross.
    passed: Vec<Proved>,
}

/// The bodies of one file with what proves them, and the proofs once they are made.
#[derive(Debug)]
pub(super) struct Proofs {
    file: FileSource,
    step: StepId,
    read: Vec<Arc<AsRead>>,
    /// Those of the bodies that the reader has, and those of the others.
    made: [OnceLock<All>; 2],
}

impl Proofs {
    /// The bodies of a file as the reader has them, with nothing proved yet.
    pub fn waiting(file: FileSource, step: StepId, read: Vec<Arc<AsRead>>) -> Self {
        Self {
            file,
            step,
            read,
            made: [OnceLock::new(), OnceLock::new()],
        }
    }

    /// The same with nothing to be proved until somebody asks for one body
    /// ([`super::OpenedStep::prove`]).
    pub fn none(file: FileSource, step: StepId, read: Vec<Arc<AsRead>>) -> Self {
        let none = || {
            OnceLock::from(All {
                bodies: vec![UNTRIED; read.len()],
                passed: Vec::new(),
            })
        };
        let made = [none(), none()];
        Self {
            file,
            step,
            read,
            made,
        }
    }

    #[cfg(test)]
    pub fn are_made(&self) -> bool {
        self.made[0].get().is_some()
    }

    pub fn of(&self, index: usize) -> &Proof {
        &self.all(self.read[index].edges.is_none()).bodies[index]
    }

    /// The solids of the file whose faces were proved not to cross.
    pub fn passed(&self) -> impl Iterator<Item = &[Proved]> {
        [false, true]
            .map(|unread| &*self.all(unread).passed)
            .into_iter()
    }

    fn all(&self, unread: bool) -> &All {
        self.made[usize::from(unread)].get_or_init(|| {
            // Beside the request that asks, which pays the same whether it is the first.
            uncharged_memo(|| {
                OperationAllowance::aside(n::DEFAULT_WORK)
                    .run(|| self.make(unread))
                    .0
            })
        })
    }

    /// Builds each body exactly where that takes little, those with the fewest edges
    /// first, so that a costly body takes nothing from the others wherever its file
    /// puts it. A body that is not exact by then is left as it is.
    fn make(&self, unread: bool) -> All {
        let _verdicts = crate::intersect::scope_of_its_own();
        let dec = &mut Decider::default();
        let mut bodies = vec![UNTRIED; self.read.len()];
        let of_these = |index: &usize| self.read[*index].edges.is_none() == unread;
        let mut order: Vec<usize> = (0..bodies.len()).filter(of_these).collect();
        order.sort_by_key(|&index| self.read[index].edges);
        // What an attempt gave back it has spent all the same.
        let spent = || {
            let work = current_operation_work();
            work.used + work.refunded
        };
        let mut left = SHARE_OF_FILE;
        for index in order {
            if left == 0 || current_operation_work().exhausted {
                break;
            }
            let size = SHARE_OF_EDGE * self.read[index].edges.unwrap_or(0) as u64;
            let share = (SHARE + size).min(left);
            let mut taken = 0;
            let built = guarded(dec.deadline(), || {
                let again = self.again(index, dec).map_err(Unproved::from);
                // Reading a body again is no part of its proof.
                let before = spent();
                let built = again.and_then(|part| {
                    let build = |dec: &mut Decider| self.build(index, part.as_ref(), dec);
                    within(share, || build(dec))
                });
                taken = spent() - before;
                Ok(built)
            });
            bodies[index] = match built.unwrap_or_else(|fault| Err(fault.into())) {
                Ok(exact) => Proof::Exact(Arc::new(exact)),
                Err(unproved) => Proof::Not(unproved),
            };
            left = left.saturating_sub(taken + size);
        }
        All {
            bodies,
            passed: crate::intersect::passed(),
        }
    }

    /// Builds one body exactly, however much work that takes. `told` is why it was
    /// refused already, and that build is not made again.
    ///
    /// A file may store plain shapes as freeform ones, which an exact build does not
    /// take. With each written plain the body is built once more.
    pub fn one(
        &self,
        index: usize,
        told: Option<Error>,
        dec: &mut Decider,
    ) -> Result<Exact, Unproved> {
        let built = match told {
            Some(refusal) => Err(Unproved {
                error: Some(refusal),
                left: false,
            }),
            None => match self.again(index, dec) {
                Ok(part) => self.build(index, part.as_ref(), dec),
                Err(error) => Err(error.into()),
            },
        };
        match built {
            Ok(exact) => Ok(exact),
            Err(unproved) => match self.made_plain(index, unproved.error.as_ref(), dec)? {
                Some(exact) => Ok(exact),
                None => Err(unproved),
            },
        }
    }

    /// The body built exactly with its splines that are plain shapes written as
    /// those, or `None` where it has none such or is not built so either. `refused`
    /// is why the body as written was not built.
    fn made_plain(
        &self,
        index: usize,
        refused: Option<&Error>,
        dec: &mut Decider,
    ) -> Result<Option<Exact>, Error> {
        let declared = &self.file.declared;
        let Some(body) = declared.bodies.get(index).and_then(entity_of) else {
            return Ok(None);
        };
        let radians = matches!(self.file.angles, AngleUnit::Radians);
        // What is not read or not built so leaves the refusal the body has. A cancel
        // or an empty allowance is the request's.
        let built = (|| {
            let plain =
                self.file
                    .parsed
                    .with_plain_shapes(body, &declared.mm_per_unit, radians, dec)?;
            let Some((plain, places)) = plain else {
                return Ok(None);
            };
            // A face whose spline is not admitted, and that is no plain shape, is
            // still there and is refused the same way after as much work again.
            if let Some(Error::Source(ImportRefusal::Unsupported {
                entity, type_name, ..
            })) = refused
                && type_name.starts_with("ADVANCED_FACE (spline support admission")
                && !places.contains_key(entity.as_str())
            {
                return Ok(None);
            }
            let options = declared.options.clone();
            let again = reading::prepare_parsed(plain, options, &Pose::identity(), dec)?;
            // The plain file declares this body alone.
            let part = (self.read[index].otherwise(&again.declared.bodies[0]))
                .then(|| again.read_one(0, dec))
                .transpose()?;
            let exact = self
                .build_of(&again, index, 0, part.as_ref(), dec)
                .map_err(|unproved| unproved.error.unwrap_or_else(unbuilt))?;
            // The build may move a surface to meet its neighbours, by more than a
            // shape may be off its spline to be called that shape. So the finished
            // body is held to the file's own faces.
            let solid = edit::EditSolid::of_model(&exact.model, exact.body, dec)?;
            Ok(solid.holds_faces(&places, ON_IT).then_some(exact))
        })();
        built.or_else(|error| {
            if native::control(&error) {
                Err(error)
            } else {
                Ok(None)
            }
        })
    }

    /// The reader's body, where it does not take the body as the file wrote it.
    fn again(&self, index: usize, dec: &mut Decider) -> Result<Option<Part>, Error> {
        let declared = &self.file.declared.bodies[index];
        (self.read[index].otherwise(declared))
            .then(|| self.file.read_one(index, dec))
            .transpose()
    }

    fn build(
        &self,
        index: usize,
        changed: Option<&Part>,
        dec: &mut Decider,
    ) -> Result<Exact, Unproved> {
        self.build_of(&self.file, index, index, changed, dec)
    }

    /// Builds the body the reader has at `read`, as `file` declares it at `index`.
    fn build_of(
        &self,
        file: &FileSource,
        read: usize,
        index: usize,
        changed: Option<&Part>,
        dec: &mut Decider,
    ) -> Result<Exact, Unproved> {
        let declared = &file.declared;
        let moved = (self.read[read].changes.iter()).filter_map(|change| match change {
            Change::CornerPlaced {
                distance_upper_mm, ..
            } => Rational::parse(distance_upper_mm).ok(),
            _ => None,
        });
        let recorded = file.parsed.recorded_moved(&declared.mm_per_unit);
        if let Some(moved) = moved.chain(recorded).max() {
            // Its flats meet exactly now, which proves nothing of where the part has them.
            let far = moved.to_f64_nearest();
            let why = Refusal::new(
                "import.corner-off-its-flats",
                format!(
                    "the file writes a corner {far:.1e} mm from where its flats or its edges meet, so it does not say exactly what the body is"
                ),
            );
            return Err(Unproved {
                error: Some(why.into()),
                left: false,
            });
        }
        sure(file, index, changed, dec)?;
        let definition: StepFile = match changed {
            Some(part) => file.exact_definition(part, dec)?,
            None => declared.exact_definition(index, dec)?,
        };
        let mut model = Model::new();
        let deadline = dec.deadline();
        let built =
            crate::build::build_file_until(&mut model, &definition, Some(&self.step), deadline);
        // A deadline that passed while it built cannot publish the result.
        dec.check_deadline()?;
        let built = built.map_err(|refusal| {
            let mut unproved = Unproved::from(*refusal.error);
            unproved.left |= refusal.cut_short;
            unproved
        })?;
        let [built] = <[_; 1]>::try_from(built).map_err(|_| ImportRefusal::ResourceLimit)?;
        if current_operation_work().exhausted {
            return Err(ImportRefusal::ResourceLimit.into());
        }
        let approximate = changed.is_some() || !model.body(built.body).marks.is_empty();
        let faces = built.faces.as_deref().map(Arc::from).or_else(|| {
            let faces = || definition.named_faces().map(|(_, face)| face.clone());
            changed.map(|_| faces().collect())
        });
        Ok(Exact {
            model,
            body: built.body,
            faces,
            moved: built.moved,
            approximate,
        })
    }
}

/// What a build that failed with nothing to say is told as.
fn unbuilt() -> Error {
    Refusal::new("import.not-built", "the body does not build").into()
}

/// Runs the proof of one body for no more than a share of the file's.
fn within(share: u64, build: impl FnOnce() -> Result<Exact, Unproved>) -> Result<Exact, Unproved> {
    let capped = capped_attempt(|| {
        cap_attempt(share);
        Ok(build())
    });
    capped.unwrap_or_else(|_| {
        let why = Refusal::new(
            "import.proof-left",
            "the body opens within its tolerance, and proving it exact takes longer than opening it",
        );
        Err(Unproved {
            error: Some(why.into()),
            left: true,
        })
    })
}

/// Refuses a body of which it is not sure what is material. No proof holds for one
/// whose faces could bound another body as well. A body that opening the file did not
/// look at, for the work or because it closes only once it is sewn, is looked at here as
/// it is about to be built.
fn sure(
    file: &FileSource,
    index: usize,
    changed: Option<&Part>,
    dec: &mut Decider,
) -> Result<(), Unproved> {
    let (body, parsed) = (&file.declared.bodies[index], &file.parsed);
    let Some(id) = entity_of(body) else {
        return Ok(());
    };
    if let Some(side) = parsed.unsure_side(id) {
        return Err(side.refusal().into());
    }
    match changed.and_then(|part| part.found.sided.as_ref()) {
        Some(Err(side)) => return Err(side.refusal().into()),
        Some(Ok(())) => return Ok(()),
        None => {}
    }
    let solid = changed.map_or(body.declared_solid, |part| part.found.closed);
    if !solid || !parsed.sides_unread(id) {
        return Ok(());
    }
    let written;
    let built = match changed {
        Some(part) => &part.draft,
        None => {
            written = body.draft(&file.declared.options, dec)?;
            &written
        }
    };
    let scale = &file.declared.mm_per_unit;
    let Some(sides) = edit::sides_of(built, parsed, scale, &file.angles, dec)? else {
        return Ok(());
    };
    if let Some(own) = sides.unsure {
        return Err(UnsureSide::of(built, own).refusal().into());
    }
    match sides.turns.iter().position(|turn| !turn.is_none()) {
        Some(face) => Err(ImportRefusal::NotSolid {
            detail: format!("face {}: {TURNED}", face_name(built, face)),
            refusal: None,
        }
        .into()),
        None => Ok(()),
    }
}

/// Why nothing is said of a body with a wrong mark that opening its file did not turn.
pub(in crate::tolerant) const TURNED: &str =
    "the file marks it the wrong way round, and it was not put right while the file was opened";
