//! The entry a recipe evaluator calls for an `import_step` step.

use catallax_recipe::StepId;
use catallax_topology::{BodyId, Model};
use sha2::{Digest, Sha256};

use crate::{ImportRefusal, build_file, read_iges, read_step};

/// Lowercase hex SHA-256 of `bytes`.
pub fn sha256_hex(bytes: &[u8]) -> String {
    let digit = |half: u8| char::from(b"0123456789abcdef"[usize::from(half)]);
    let mut hex = String::with_capacity(64);
    let mut digest = Sha256::new();
    // A file can have hundreds of megabytes.
    for part in bytes.chunks(1 << 16) {
        catallax_numbers::tick();
        digest.update(part);
    }
    for byte in digest.finalize() {
        hex.push(digit(byte >> 4));
        hex.push(digit(byte & 15));
    }
    hex
}

/// Builds the bodies of a STEP file for the recipe step `step`.
///
/// `expected_sha256` is the hash saved in the step's `file`. Bytes that do not
/// match it are a recipe error. Supported planar and capped-cylinder spline incidence repairs build
/// exact derivatives within the 10 um and neighbouring-feature limits, with
/// attained source-deviation bounds retained in the result bodies' marks.
/// Failure leaves the caller's complete model unchanged.
pub fn import_step_bodies(
    model: &mut Model,
    bytes: &[u8],
    expected_sha256: &str,
    step: &StepId,
) -> Result<Vec<BodyId>, ImportRefusal> {
    let actual = sha256_hex(bytes);
    if actual != expected_sha256 {
        return Err(ImportRefusal::HashMismatch {
            expected: expected_sha256.to_string(),
            actual,
        });
    }
    build_step_file(model, &read_step(bytes)?, step)
        .map(|bodies| bodies.into_iter().map(|built| built.body).collect())
}

pub(crate) fn build_step_file(
    model: &mut Model,
    file: &crate::StepFile,
    step: &StepId,
) -> Result<Vec<crate::build::BuiltBody>, ImportRefusal> {
    let mut candidate = model.clone();
    let bodies = crate::build::build_file_until(&mut candidate, file, Some(step), None)
        .map_err(|failure| *failure.error)?;
    if catallax_numbers::current_operation_work().exhausted {
        return Err(ImportRefusal::ResourceLimit);
    }
    *model = candidate;
    Ok(bodies)
}

/// Builds the bodies of an IGES file's manifold solid B-rep objects for the
/// recipe step `step`, exactly as [`import_step_bodies`] builds a STEP file's.
///
/// Face keys are directory-entry sequence numbers such as `"D17"`. The file is
/// read through the same exact incidence checks, and pairs of faces that pass
/// through each other are refused as for STEP. Nothing is repaired.
pub fn import_iges_bodies(
    model: &mut Model,
    bytes: &[u8],
    expected_sha256: &str,
    step: &StepId,
) -> Result<Vec<BodyId>, ImportRefusal> {
    let actual = sha256_hex(bytes);
    if actual != expected_sha256 {
        return Err(ImportRefusal::HashMismatch {
            expected: expected_sha256.to_string(),
            actual,
        });
    }
    let file = read_iges(bytes)?;
    crate::check_self_intersection(&file)?;
    build_file(model, &file, Some(step))
}
