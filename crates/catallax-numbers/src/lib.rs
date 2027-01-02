//! Piece 1 of catallax: numbers and decisions.
//!
//! Exact integers, rationals and real algebraic numbers; proven enclosures
//! (`Interval`, `Ball`); polynomials; certified roots; the decision interface
//! with its four outcomes; time budgets; construction facts; and marks.
//!
//! The contract is `docs/pieces/01-numbers-and-decisions.md`.

extern crate self as catallax_numbers;

#[doc(hidden)]
pub mod transfer;
#[doc(hidden)]
pub use catallax_transfer_derive::Transfer;

#[macro_use]
mod macros;

mod ahead;
pub use ahead::{
    AheadSite, Charges, Helpers, RunAhead, ValuesAhead, private_cache, record, run_ahead_adopted,
    run_ahead_waits, scoped_in_order, scoped_offered, scoped_tasks, scoped_try_collect,
    set_run_ahead_loops, set_run_ahead_wait, set_threads, shared_caches, threads,
};
mod algebraic;
mod angle;
mod ball;
mod bounded;
mod certificate;
mod decider;
mod facts;
mod gcd;
mod generator;
mod grown;
mod guard;
mod height;
mod identity;
mod integer;
mod interval;
mod marks;
mod modular;
mod number_field;
mod numerical;
mod operation;
mod outcome;
pub use operation::{
    ATTEMPT_CAP, OperationAllowance, OperationTask, OperationWork, RecordedWork,
    beside_the_allowance, cap_attempt, cap_attempt_when_reached, capped_attempt,
    capped_attempt_open, count_uncharged_work, current_operation_steps, current_operation_work,
    enclosure_price_is_fixed, operation_budget_active, operation_work_left, optional_work,
    optional_work_leaving, prefer_reduced_angle_series, refund_on_refusal,
    reuse_operation_enclosures, shared_attempt, uncharged_memo, uncounted_memo,
    with_operation_budget,
};
mod poly;
#[cfg(feature = "work-profile")]
mod profile;
#[cfg(feature = "work-profile")]
pub use profile::{WorkProfileRow, with_work_profile};
mod display;
mod quadratic;
mod rational;
mod real;
mod real_poly;
mod real_poly_roots;
mod stop;
mod structure;
mod system;
mod tower;
mod trace;
mod turn;
mod unit_roots;
mod watch;
pub use trace::{
    OperationEntry, OperationSpan, record_operation_path, wall_clock_start, with_operation_log,
};
pub use turn::Angle;
#[cfg(feature = "work-span")]
pub mod work_span;

#[cfg(test)]
mod tests;

pub use algebraic::{Algebraic, RealRoot};
pub use angle::sin_cos_degrees;
pub use ball::{Ball, SmallBall, SmallBalls};
pub use bounded::{BoundedAnswer, BoundedEvidence, BoundedRule, OperationResult};
pub use certificate::{
    CertificateIdentity, CertificateScope, DecisionBook, DecisionEvidence, EvidenceBook,
    EvidenceBound, EvidenceUnit, ExceptionSource, FeatureSizeLowerBound, GEOMETRIC_GAP_EXCEEDED,
    GEOMETRIC_GAP_UNPROVEN, GapCertificate, GeometricCertificate, GeometricEvidence,
    GeometricProof, ImportToleranceAcceptance, LocalException, LocalToleranceSettings,
    ModellingTolerance, ProofContext, RecordedChoice, RegionCertificate,
};
#[cfg(feature = "test-deadline")]
#[doc(hidden)]
pub use decider::test_deadline::{Deadline as TestDeadline, Point as TestDeadlinePoint};
pub use decider::{BudgetPolicy, Decider, DecisionStats, ExactWork, ProofOwner};
pub use facts::{Fact, FactBook, FactKind, FactOrigin, FactRead};
pub use grown::Grown;
pub use guard::{INTERNAL_FAULT, guard, guard_until};
pub use integer::{Integer, ParseErrorKind, ParseNumberError, Sign};
pub use interval::Interval;
pub use marks::{BoundKind, Mark, MarkLog};
pub use numerical::{NumericalCheck, NumericalEvidence, NumericalRepair, NumericalSample};
pub use outcome::{
    Answer, Answered, Coincidence, NotExact, Outcome, Refusal, StrictOrder, StrictSign, ZeroProof,
};
pub use poly::{MPoly, Monomial, UPoly};
pub use rational::Rational;
pub use real::{Real, ShortRational};
pub use real_poly::RealPoly;
pub use stop::{CANCELLED, Limits, first_way, stoppable, tick};
pub use system::{BoxRoots, IsolatedRoot, PolySystem, RootBox};
pub use unit_roots::{UnitRoot, UnitRoots};
pub use watch::Watch;
