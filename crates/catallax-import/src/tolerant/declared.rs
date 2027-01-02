//! What a file declares of its bodies, before any of it is read.

use catallax_numbers::{Decider, Rational};

use super::{
    BodyToleranceRecord, Error, LeftOutFace, ToleranceOptions, ToleranceRecord, draft::Draft,
    invalid,
};
use crate::{
    ImportRefusal, StepFile,
    geometry_source::{RetainedGeometry, adapter::BodyDefinition},
};

/// The bodies that a file declares.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct DeclaredFile {
    pub(super) source_sha256: String,
    pub(super) mm_per_unit: Rational,
    pub(super) options: ToleranceOptions,
    pub(super) bodies: Vec<Declaration>,
}

/// One body that a file declares.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Declaration {
    pub(super) name: String,
    pub(super) declared_solid: bool,
    pub(super) source: RetainedGeometry,
}

impl DeclaredFile {
    /// Hash of the file's bytes; the entity numbers belong to it.
    pub fn source_sha256(&self) -> &str {
        &self.source_sha256
    }

    /// Millimetres per written length unit.
    pub fn mm_per_unit(&self) -> &Rational {
        &self.mm_per_unit
    }

    /// The declared bodies: first the solids, then the surface models.
    pub fn bodies(&self) -> &[Declaration] {
        &self.bodies
    }

    /// Every body as the file has it.
    pub fn definition(&self, dec: &mut Decider) -> Result<StepFile, Error> {
        let mut file = StepFile {
            mm_per_unit: self.mm_per_unit.clone(),
            solids: Vec::new(),
            surface_models: Vec::new(),
            face_tolerances: Vec::new(),
        };
        for body in &self.bodies {
            let one = file_of(body.read(true, dec)?, &self.mm_per_unit);
            file.solids.extend(one.solids);
            file.surface_models.extend(one.surface_models);
        }
        Ok(file)
    }

    /// One body as the file has it.
    pub fn body_definition(&self, index: usize, dec: &mut Decider) -> Result<StepFile, Error> {
        self.read(index, true, dec)
    }

    /// One body as the file has it, for the exact reading: its splines are the file's
    /// numbers and nothing else.
    pub(super) fn exact_definition(
        &self,
        index: usize,
        dec: &mut Decider,
    ) -> Result<StepFile, Error> {
        self.read(index, false, dec)
    }

    fn read(&self, index: usize, native: bool, dec: &mut Decider) -> Result<StepFile, Error> {
        let body = self
            .bodies
            .get(index)
            .ok_or_else(|| invalid("source body index is out of range"))?;
        Ok(file_of(body.read(native, dec)?, &self.mm_per_unit))
    }

    /// What is saved of the opening: which file, and how it was read.
    pub fn record(&self) -> ToleranceRecord {
        let bodies = self.bodies.iter().map(|body| BodyToleranceRecord {
            name: body.name.clone(),
        });
        ToleranceRecord {
            format: super::RECORD_FORMAT.into(),
            source_sha256: self.source_sha256.clone(),
            initial_mm: self.options.initial_mm.to_string(),
            maximum_mm: self.options.maximum_mm.to_string(),
            pose: None,
            proved: Vec::new(),
            bodies: bodies.collect(),
        }
    }
}

impl Declaration {
    /// The entity of the file that is the body.
    pub fn name(&self) -> &str {
        &self.name
    }

    /// Whether the file calls it a solid. That does not make it one.
    pub fn declared_solid(&self) -> bool {
        self.declared_solid
    }

    /// The declaration itself.
    pub fn declaration(&self) -> &RetainedGeometry {
        &self.source
    }

    fn read(&self, native: bool, dec: &mut Decider) -> Result<BodyDefinition, Error> {
        Ok(self.source.source().body_definition(
            self.source.entity(),
            self.declared_solid,
            self.source.length_mm(),
            native,
            dec,
        )?)
    }

    /// The body as the file has it, to be measured.
    pub(crate) fn draft(
        &self,
        options: &ToleranceOptions,
        dec: &mut Decider,
    ) -> Result<Draft, Error> {
        Draft::decoded(self.read(true, dec)?, options, dec)
    }

    /// The body without the faces that nothing here can read, which come back by name.
    pub(crate) fn draft_readable(
        &self,
        options: &ToleranceOptions,
        dec: &mut Decider,
    ) -> Result<(Draft, Vec<LeftOutFace>), Error> {
        let (definition, unread) = self.source.source().body_definition_leaving_out(
            self.source.entity(),
            self.declared_solid,
            self.source.length_mm(),
            dec,
        )?;
        let unread = unread.into_iter().map(|(face, refusal)| {
            let why = match refusal {
                ImportRefusal::Unsupported {
                    entity, type_name, ..
                } => format!("its surface could not be read ({entity} is {type_name})"),
                ImportRefusal::Malformed { detail } => {
                    format!("what the file writes of it could not be read ({detail})")
                }
                refusal => format!("its surface could not be read ({refusal:?})"),
            };
            LeftOutFace { face, why }
        });
        Ok((Draft::decoded(definition, options, dec)?, unread.collect()))
    }
}

/// A file of one body.
pub(super) fn file_of(body: BodyDefinition, mm_per_unit: &Rational) -> StepFile {
    let mut file = StepFile {
        mm_per_unit: mm_per_unit.clone(),
        solids: Vec::new(),
        surface_models: Vec::new(),
        face_tolerances: Vec::new(),
    };
    if body.solid {
        let shells = body.shells.into_iter().map(|shell| shell.faces);
        file.solids.push(crate::Solid::of_shells(body.name, shells));
    } else {
        file.surface_models.push(crate::SurfaceModel {
            name: body.name,
            shells: body.shells,
        });
    }
    file
}
