//! The exact import of a file: every body of it built and proved, with a record
//! that rebuilds the same bodies from the same bytes.
//!
//! A file with a body that is not exact is refused. Opening it
//! ([`crate::tolerant::opened`]) takes each body as it is.

use catallax_numbers::{Decider, Rational};
use catallax_recipe::StepId;
use catallax_topology::{BodyId, Model};

use crate::{
    Curve, ImportRefusal, Placement, REPAIR_FORMAT, RepairRecord, SourceFormat, SourceRef,
    StepFile, Surface, Vec3, sha256_hex,
};

/// What an import produced.
#[derive(Clone, Debug)]
pub struct Imported {
    /// Source entity name and body, for every solid and surface model.
    pub bodies: Vec<(String, BodyId)>,
    /// The change record to persist beside the recipe.
    pub record: RepairRecord,
    /// Canonical bytes of the derivative, when an IGES repair changed the source.
    pub derivative: Option<Vec<u8>>,
    // Producer-owned accepted definitions. Public repair records and entity
    // numbers alone cannot authorize a replacement correspondence.
    pub(crate) comparison: crate::correspondence::SourceSnapshot,
}

/// Reads the source and builds every solid and surface model of it into `model`.
/// The source bytes are never changed.
pub fn apply(
    model: &mut Model,
    source: &[u8],
    name: &str,
    step: Option<&StepId>,
) -> Result<Imported, ImportRefusal> {
    apply_source(model, SourceFormat::Step, source, name, step)
}

/// [`apply`] for a source in either exchange format.
///
/// Every solid is built one way, whatever its file: as written, or with its
/// surfaces fitted to each other where they miss their own edges and corners by
/// the last digits. The record bounds the movement of every face that moved.
/// A failure changes nothing in `model`.
pub fn apply_source(
    model: &mut Model,
    format: SourceFormat,
    source: &[u8],
    name: &str,
    step: Option<&StepId>,
) -> Result<Imported, ImportRefusal> {
    let sha = sha256_hex(source);
    apply_file(model, format.read(source)?, sha, name, step)
}

/// [`apply_source`] for one solid of the file, by its name, as if the file held
/// nothing else. A solid that has no exact form refuses the whole file, and does
/// not refuse another solid here.
///
/// The record names the solid, and [`rebuild_source`] replays it.
pub fn apply_solid(
    model: &mut Model,
    format: SourceFormat,
    source: &[u8],
    solid: &str,
    name: &str,
    step: Option<&StepId>,
) -> Result<Imported, ImportRefusal> {
    let sha = sha256_hex(source);
    let file = format.read_solid(source, solid)?;
    let mut imported = apply_file(model, file, sha, name, step)?;
    imported.record.solid = Some(solid.to_owned());
    Ok(imported)
}

fn apply_file(
    model: &mut Model,
    mut file: StepFile,
    sha: String,
    name: &str,
    step: Option<&StepId>,
) -> Result<Imported, ImportRefusal> {
    let mut bodies = Vec::new();
    let mut face_tolerances = std::mem::take(&mut file.face_tolerances);
    let mut built_model = model.clone();
    for solid in &file.solids {
        let built = crate::build::build_solid_measured(&mut built_model, solid, step)?;
        if built.moved.is_empty() {
            // Rim-defined cones carry their certified deviation as a local
            // tolerance. The fit's own bounds cover a cone it settled.
            face_tolerances.extend(crate::cone::tolerances(solid)?);
        }
        face_tolerances.extend(built.moved);
        bodies.push((solid.name.clone(), built.body));
    }
    for surface in &file.surface_models {
        bodies.push((
            surface.name.clone(),
            crate::build_surface_model(&mut built_model, surface, step)?,
        ));
    }
    let record = RepairRecord {
        format: REPAIR_FORMAT.to_string(),
        source: SourceRef {
            name: name.to_string(),
            sha256: sha,
        },
        derivative: None,
        face_tolerances,
        solid: None,
        iges_repair: None,
    };
    crate::request::decider()
        .check_deadline()
        .map_err(|_| ImportRefusal::ResourceLimit)?;
    let comparison = crate::correspondence::SourceSnapshot::new(
        record.source.sha256.clone(),
        file,
        &bodies,
        &built_model,
    );
    *model = built_model;
    Ok(Imported {
        bodies,
        record,
        derivative: None,
        comparison,
    })
}

fn v3(v: &Vec3) -> String {
    format!("{} {} {}", v[0], v[1], v[2])
}

fn placement(p: &Placement) -> String {
    format!("{}|{}|{}", v3(&p.origin), v3(&p.axis), v3(&p.ref_dir))
}

fn spline_numbers(values: &[Rational]) -> String {
    values
        .iter()
        .map(ToString::to_string)
        .collect::<Vec<_>>()
        .join(",")
}
fn spline_points(values: &[Vec3]) -> String {
    values.iter().map(v3).collect::<Vec<_>>().join(";")
}
fn spline_flags(values: &[Option<bool>]) -> String {
    values
        .iter()
        .map(|v| match v {
            Some(true) => "T",
            Some(false) => "F",
            None => "U",
        })
        .collect::<Vec<_>>()
        .join(",")
}

/// Canonical text of recognised data: the bytes the derivative hash covers.
pub fn canonical_bytes(file: &StepFile) -> Vec<u8> {
    let mut out = String::from("catallax-import-derivative/1\n");
    out.push_str(&format!("unit {}\n", file.mm_per_unit));
    for solid in &file.solids {
        out.push_str(&format!("solid {}\n", solid.name));
        canonical_faces(&mut out, &solid.faces);
        for start in &solid.voids {
            out.push_str(&format!("void {start}\n"));
        }
    }
    for surface in &file.surface_models {
        out.push_str(&format!("surface {}\n", surface.name));
        for shell in &surface.shells {
            out.push_str(&format!("shell {} {}\n", shell.name, shell.closed));
            canonical_faces(&mut out, &shell.faces);
        }
    }
    out.into_bytes()
}

fn canonical_faces(out: &mut String, faces: &[crate::Face]) {
    for face in faces {
        let surface = match &face.surface {
            Surface::Retained(source) => format!("retained {}", source.identity()),
            Surface::Plane(p) => format!("plane {}", placement(p)),
            Surface::Cylinder(p, r) => format!("cylinder {} {r}", placement(p)),
            Surface::Cone45(p, r) => format!("cone45 {} {r}", placement(p)),
            Surface::Cone(p, r, a) => format!(
                "cone {} {r} {} {}",
                placement(p),
                a.value,
                if a.degrees { "deg" } else { "rad" }
            ),
            Surface::Sphere(p, r) => format!("sphere {} {r}", placement(p)),
            Surface::Torus(p, a, b) => format!("torus {} {a} {b}", placement(p)),
            Surface::TorusSheet(p, a, b) => format!("torus-sheet {} {a} {b}", placement(p)),
            Surface::BSpline(s) => format!(
                "spline {} {} {} {} {} {}|{}",
                s.geometry.degrees()[0],
                s.geometry.degrees()[1],
                spline_numbers(s.geometry.knots()[0]),
                spline_numbers(s.geometry.knots()[1]),
                spline_points(s.geometry.controls()),
                spline_numbers(s.geometry.weights()),
                spline_flags(&[s.closed[0], s.closed[1], s.self_intersect])
            ),
        };
        out.push_str(&format!(
            "face {} {} {surface}\n",
            face.name, face.same_sense
        ));
        for bound in &face.loops {
            out.push_str(&format!("bound {} {}\n", bound.outer, bound.orientation));
            if let Some(v) = &bound.vertex {
                out.push_str(&format!("vertex {}|{}\n", v.name, v3(&v.point)));
            }
            for e in &bound.edges {
                let curve = match &e.curve {
                    Curve::Retained(source) => format!("retained {}", source.identity()),
                    Curve::Line(o, d) => format!("line {}|{}", v3(o), v3(d)),
                    Curve::Circle(p, r) => format!("circle {} {r}", placement(p)),
                    Curve::Ellipse(p, a, b) => format!("ellipse {} {a} {b}", placement(p)),
                    Curve::Hyperbola(p, a, b) => {
                        format!("hyperbola {} {a} {b}", placement(p))
                    }
                    Curve::BSpline(c) => format!(
                        "spline {} {} {} {}|{}",
                        c.geometry.degree(),
                        spline_numbers(c.geometry.knots()),
                        spline_points(c.geometry.controls()),
                        spline_numbers(c.geometry.weights()),
                        spline_flags(&[c.closed, c.self_intersect])
                    ),
                };
                out.push_str(&format!(
                    "edge {} {} {} {}|{} {}|{} {curve}\n",
                    e.edge,
                    e.forward,
                    e.curve_same_sense,
                    e.start.name,
                    v3(&e.start.point),
                    e.end.name,
                    v3(&e.end.point)
                ));
            }
        }
    }
}

/// Rebuilds a STEP import from the source bytes and a persisted record.
///
/// [`rebuild_source`] for [`SourceFormat::Step`]. The format is given by the
/// caller, never guessed from the bytes or the file name.
pub fn rebuild(
    model: &mut Model,
    source: &[u8],
    record: &RepairRecord,
    step: Option<&StepId>,
) -> Result<Imported, ImportRefusal> {
    rebuild_source(model, SourceFormat::Step, source, record, step)
}

/// Rebuilds an import in `format` from the source bytes and a persisted record.
///
/// The import runs again, and must give the record exactly. Bytes that are not the
/// recorded source are a hash mismatch, and a record that its source does not give
/// is `validation_failed`. The record carries no exchange format, so the caller
/// names it.
pub fn rebuild_source(
    model: &mut Model,
    format: SourceFormat,
    source: &[u8],
    record: &RepairRecord,
    step: Option<&StepId>,
) -> Result<Imported, ImportRefusal> {
    let differs = || ImportRefusal::ValidationFailed {
        id: String::new(),
        detail: "importing the file does not give what was recorded".into(),
    };
    // An IGES repair replays by reopening the source under its own policy.
    match (&record.iges_repair, format) {
        (Some(iges), SourceFormat::Iges) if record.format == crate::IGES_REPAIR_FORMAT => {
            let opened = crate::iges_repair::reopen_iges(source, iges, &Decider::default())?;
            let imported = crate::iges_repair::imported(model, opened, step)?;
            if imported.record != *record {
                return Err(differs());
            }
            return Ok(imported);
        }
        (None, _) if record.format != crate::IGES_REPAIR_FORMAT => {}
        _ => {
            return Err(ImportRefusal::Malformed {
                detail: "an IGES repair record replays only its IGES source".into(),
            });
        }
    }
    if record.format != REPAIR_FORMAT {
        return Err(ImportRefusal::Malformed {
            detail: format!("unknown repair record format `{}`", record.format),
        });
    }
    let actual = sha256_hex(source);
    if actual != record.source.sha256 {
        return Err(ImportRefusal::HashMismatch {
            expected: record.source.sha256.clone(),
            actual,
        });
    }
    let mut built_model = model.clone();
    let name = &record.source.name;
    let imported = match &record.solid {
        Some(solid) => apply_solid(&mut built_model, format, source, solid, name, step),
        None => apply_source(&mut built_model, format, source, name, step),
    }?;
    if imported.record != *record {
        return Err(differs());
    }
    Decider::default()
        .check_deadline()
        .map_err(|_| ImportRefusal::ResourceLimit)?;
    *model = built_model;
    Ok(imported)
}
