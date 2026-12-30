//! A body of an opened STEP file, drawn with the names its file has for faces and edges.
use catallax_import::{sha256_hex, tolerant};
use catallax_mesh::{PreviewMesh, PreviewOptions, preview_body};
use catallax_numbers::{Decider, Refusal};
use tolerant::admission::{TolerantImport, import_step};

pub type Named = PreviewMesh<String, String>;

pub fn of_opened(
    import: &TolerantImport,
    body: usize,
    options: &PreviewOptions,
    dec: &mut Decider,
) -> Result<Named, Refusal> {
    let filled = import.filled_to_draw(body, dec)?;
    Ok(preview_body(&filled.model, filled.body, options, dec)?.named(&filled))
}

/// The first body of a file that opens.
#[allow(dead_code)]
pub fn of_file(
    source: &[u8],
    options: &PreviewOptions,
    dec: &mut Decider,
) -> Result<Named, Refusal> {
    let import = import_step(source, &sha256_hex(source), Default::default(), dec).unwrap();
    of_opened(&import, 0, options, dec)
}
