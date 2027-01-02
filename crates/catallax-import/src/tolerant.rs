//! Bodies of a file whose edges lie on their faces within a tolerance.
//!
//! A file is declared, read, repaired, measured and taken for the one solid of the kernel,
//! each edge and corner with the tolerance that was found for it. [`opened`] is the way in.

use catallax_numbers::{Decider, Rational, Refusal};
use serde::{Deserialize, Serialize};

pub use crate::numerical::ImportError as Error;

mod changes;
mod declared;
pub(crate) mod draft;
/// Features on an opened body, within its stored tolerances.
pub mod edit;
mod filled;
/// What was measured between the edges of a body and its faces.
pub mod gaps;
/// Native source carriers and sampled UV fits, without certified-model authority.
pub mod native;
/// Opens a file: every body is a solid, or keeps its surfaces with the reason.
pub mod opened;
pub(crate) mod plain;
pub(crate) mod reading;
pub(crate) mod repair;
mod stored;
mod tear;

pub use changes::{Change, LeftOutFace};
pub use declared::{Declaration, DeclaredFile};
pub use filled::Filled;
pub(crate) use filled::LaidBodies;
pub use reading::Stage;

/// Initial numerical uncertainty and the largest tolerance that repair may give, in mm.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ToleranceOptions {
    /// Starting tolerance on every read vertex and edge.
    pub initial_mm: Rational,
    /// Repair gives no edge and no corner more than this.
    pub maximum_mm: Rational,
}

impl Default for ToleranceOptions {
    fn default() -> Self {
        Self {
            initial_mm: Rational::parse("0.0000001").expect("constant"),
            maximum_mm: Rational::parse("0.01").expect("constant"),
        }
    }
}

/// Whether a request ran out of its work or its time.
pub(crate) fn is_limit(error: &Error) -> bool {
    native::control(error)
}

/// The format of a [`ToleranceRecord`].
pub(crate) const RECORD_FORMAT: &str = "catallax-import-tolerances/1";

/// Versioned persistence record. The bodies are read again from the file itself.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ToleranceRecord {
    /// Always [`RECORD_FORMAT`].
    pub format: String,
    /// Exact source hash to which entity identities belong.
    pub source_sha256: String,
    /// Starting tolerance, in rational millimetres.
    pub initial_mm: String,
    /// Largest tolerance of a repair, in rational millimetres.
    pub maximum_mm: String,
    /// The pose the file was opened in, when it was moved.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub pose: Option<catallax_recipe::Pose>,
    /// The bodies that were made exact after the file was opened, by name.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub proved: Vec<String>,
    /// The bodies of the file.
    pub bodies: Vec<BodyToleranceRecord>,
}

/// A body of the file.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct BodyToleranceRecord {
    /// Its name.
    pub name: String,
}

fn invalid(detail: &str) -> Error {
    Refusal::new("import.invalid-tolerances", detail).into()
}

/// The name of a shell a file gives none of its own: the first has its
/// owner's.
fn shell_name(owner: &str, index: usize) -> String {
    match index {
        0 => owner.into(),
        _ => format!("{owner}/shell/{index}"),
    }
}

fn charge_text(value: &str, dec: &mut Decider) -> Result<(), Error> {
    dec.charge_work(1_u64.saturating_add(value.len() as u64))?;
    Ok(())
}

fn charge_number(value: &str, dec: &mut Decider) -> Result<(), Error> {
    let size = value.len() as u64;
    // Conservative quadratic prepayment covers big-integer parsing, fraction
    // reduction, comparisons, decimal formatting and the replay's copies.
    dec.charge_work(
        1_u64.saturating_add(
            size.saturating_mul(size)
                .saturating_add(size)
                .saturating_mul(8),
        ),
    )?;
    if value.is_empty()
        || !value
            .bytes()
            .all(|c| c.is_ascii_digit() || matches!(c, b'-' | b'/'))
    {
        return Err(invalid(
            "saved millimetre values must be canonical integers or fractions",
        ));
    }
    Ok(())
}

fn charge_record(record: &ToleranceRecord, dec: &mut Decider) -> Result<(), Error> {
    charge_text(&record.format, dec)?;
    charge_text(&record.source_sha256, dec)?;
    charge_number(&record.initial_mm, dec)?;
    charge_number(&record.maximum_mm, dec)?;
    for body in &record.bodies {
        charge_text(&body.name, dec)?;
    }
    Ok(())
}
