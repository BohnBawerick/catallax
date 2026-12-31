//! The decision outcome vocabulary and operation-level answers.

use std::fmt;

use crate::{MarkLog, Rational};

/// The result of one decision. See `docs/ARCHITECTURE.md`.
#[must_use]
#[derive(Clone, Debug, PartialEq)]
pub enum Outcome<T> {
    /// The strict answer is certified; the quantity is proven non-zero.
    Proven(T),
    /// The quantity is proven exactly zero.
    ProvenCoincident(Coincidence),
    /// The budget ran out; the quantity is proven to lie within the bound.
    NotExact(NotExact),
    /// The decision cannot be answered.
    Refused(Refusal),
}

impl<T> Outcome<T> {
    /// Maps the proven answer, keeping the other variants.
    pub fn map<U>(self, f: impl FnOnce(T) -> U) -> Outcome<U> {
        match self {
            Self::Proven(value) => Outcome::Proven(f(value)),
            Self::ProvenCoincident(c) => Outcome::ProvenCoincident(c),
            Self::NotExact(n) => Outcome::NotExact(n),
            Self::Refused(r) => Outcome::Refused(r),
        }
    }

    /// The proven answer, if any.
    pub fn proven(&self) -> Option<&T> {
        if let Self::Proven(value) = self {
            Some(value)
        } else {
            None
        }
    }

    /// Whether the outcome is `Proven`.
    pub fn is_proven(&self) -> bool {
        matches!(self, Self::Proven(_))
    }

    /// Whether the outcome is `ProvenCoincident`.
    pub fn is_coincident(&self) -> bool {
        matches!(self, Self::ProvenCoincident(_))
    }

    /// Whether the outcome is `NotExact`.
    pub fn is_not_exact(&self) -> bool {
        matches!(self, Self::NotExact(_))
    }

    /// Whether the outcome is `Refused`.
    pub fn is_refused(&self) -> bool {
        matches!(self, Self::Refused(_))
    }
}

/// A sign that is proven non-zero.
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Debug, catallax_numbers::Transfer)]
pub enum StrictSign {
    /// Below zero.
    Negative,
    /// Above zero.
    Positive,
}

/// An order between two values that are proven different.
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Debug)]
pub enum StrictOrder {
    /// The first is smaller.
    Less,
    /// The first is larger.
    Greater,
}

/// How a zero was proven.
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Debug, catallax_numbers::Transfer)]
pub enum ZeroProof {
    /// Exact rational evaluation gave zero.
    ExactArithmetic,
    /// An exact algebraic method showed it.
    Algebraic,
    /// An enclosure narrower than a proven root-separation bound.
    SeparationBound,
    /// A recorded construction fact (produced by piece 2, not by this piece).
    ConstructionFact,
    /// Curve coincidence proved with a selected shared-sphere cone–cylinder ellipse.
    SharedSphereEllipse,
}

/// The proof attached to a `ProvenCoincident` outcome.
#[derive(Clone, Copy, PartialEq, Eq, Hash, Debug)]
pub struct Coincidence {
    /// How the zero was proven.
    pub proof: ZeroProof,
}

/// A decision whose budget ran out. The true quantity lies in `[-bound, bound]`.
#[derive(Clone, PartialEq, Eq, Debug)]
pub struct NotExact {
    /// Proven bound on the magnitude of the quantity; never negative.
    pub bound: Rational,
    /// Stable reason code, such as `numbers.budget-exhausted`.
    pub code: &'static str,
    /// Free text for people; not part of the contract.
    pub detail: String,
}

/// A named refusal.
///
/// A refusal that stopped on an undecided decision keeps that decision, with
/// its `numbers.*` code and residual bound, whatever code the refusing piece
/// reports. A later tolerance rule reads it through [`Refusal::undecided`];
/// without it, budget exhaustion looks the same as unsupported geometry.
#[derive(Clone, PartialEq, Eq)]
pub struct Refusal {
    /// Stable code of the form `piece.reason`.
    pub code: &'static str,
    /// Free text for people; not part of the contract.
    pub detail: String,
    /// Refusals this one combined with, kept so their codes stay available as
    /// data after the human detail joins the explanations.
    causes: Option<Box<[Refusal]>>,
    undecided: Option<Box<NotExact>>,
    blocks_fitted_continuation: bool,
    representation_limit: bool,
}

impl Refusal {
    /// A refusal with this code and detail.
    pub fn new(code: &'static str, detail: impl Into<String>) -> Self {
        Self {
            code,
            detail: detail.into(),
            causes: None,
            undecided: None,
            blocks_fitted_continuation: false,
            representation_limit: false,
        }
    }

    /// This refusal with another refusal's code and explanation recorded as a
    /// cause. The human detail is the caller's; the cause stays data.
    pub fn with_cause(mut self, cause: Refusal) -> Self {
        let mut causes = self
            .causes
            .take()
            .map_or_else(Vec::new, |joined| joined.to_vec());
        causes.push(cause);
        self.causes = Some(causes.into_boxed_slice());
        self
    }

    /// Refusals joined into this one, in the order they were joined.
    pub fn causes(&self) -> &[Refusal] {
        self.causes.as_deref().unwrap_or(&[])
    }

    /// This refusal, stopped on `decision`. Code and detail stay as they are.
    pub fn keeping(mut self, decision: NotExact) -> Self {
        self.undecided = Some(Box::new(decision));
        self
    }

    /// This refusal, keeping `decision` if there is one. A search that reads
    /// an undecided candidate as a miss keeps the first such decision for the
    /// refusal it reaches when no candidate matches.
    pub fn keeping_any(self, decision: Option<NotExact>) -> Self {
        match decision {
            Some(decision) => self.keeping(decision),
            None => self,
        }
    }

    /// This refusal, keeping the decision if `outcome` stopped undecided. A
    /// wildcard arm that refuses for several outcomes uses it.
    pub fn keeping_undecided<T>(self, outcome: Outcome<T>) -> Self {
        match outcome {
            Outcome::NotExact(decision) => self.keeping(decision),
            _ => self,
        }
    }

    /// This refusal under another code, keeping its detail and any undecided
    /// decision.
    pub fn with_code(mut self, code: &'static str) -> Self {
        self.code = code;
        self
    }

    /// The undecided decision this refusal stopped on, unchanged, if any.
    pub fn undecided(&self) -> Option<&NotExact> {
        self.undecided.as_deref()
    }

    /// Marks a value the requested output representation cannot encode.
    pub fn at_representation_limit(mut self) -> Self {
        self.representation_limit = true;
        self
    }

    /// Whether the producer rejected its output representation, not the input.
    pub fn is_representation_limit(&self) -> bool {
        self.representation_limit
    }

    /// Records that the proof also rules out the fitted construction.
    pub fn without_fitted_continuation(mut self) -> Self {
        self.blocks_fitted_continuation = true;
        self
    }

    /// Whether fitting would encounter the same geometric obstruction.
    pub fn blocks_fitted_continuation(&self) -> bool {
        self.blocks_fitted_continuation
    }
}

/// Refuses with the decision's own code and detail, keeping the decision.
impl From<NotExact> for Refusal {
    fn from(decision: NotExact) -> Self {
        Self::new(decision.code, decision.detail.clone()).keeping(decision)
    }
}

/// Prints only the code and detail, exactly as before the decision was kept.
/// Some answers embed this text, such as the reason of an imported STEP
/// solid's undecided self-intersection, so it must not depend on the
/// decision. Read the decision with [`Refusal::undecided`].
impl fmt::Debug for Refusal {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("Refusal")
            .field("code", &self.code)
            .field("detail", &self.detail)
            .finish()
    }
}

impl fmt::Display for Refusal {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}", self.detail)
    }
}

impl std::error::Error for Refusal {}

/// The value of an operation together with the marks of every not-exact
/// decision met on the way.
#[derive(Clone, Debug)]
pub struct Answer<T> {
    /// The value.
    pub value: T,
    /// Marks of not-exact decisions; empty when the answer is exact.
    pub marks: MarkLog,
}

impl<T> Answer<T> {
    /// An exact answer with an empty mark log.
    pub fn exact(value: T) -> Self {
        Self {
            value,
            marks: MarkLog::new(),
        }
    }

    /// An answer with these marks.
    pub fn with_marks(value: T, marks: MarkLog) -> Self {
        Self { value, marks }
    }

    /// Whether the mark log is empty.
    pub fn is_exact(&self) -> bool {
        self.marks.is_empty()
    }

    /// Maps the value, keeping the marks.
    pub fn map<U>(self, f: impl FnOnce(T) -> U) -> Answer<U> {
        Answer {
            value: f(self.value),
            marks: self.marks,
        }
    }
}

/// The result of an operation: an answer with marks, or a refusal.
pub type Answered<T> = Result<Answer<T>, Refusal>;
