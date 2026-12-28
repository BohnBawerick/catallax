//! The record of a numerical body. The gap rows of an import describe one
//! admission and are not stored, and the options' vertex cap is kept by the
//! tolerance report.
use super::{
    BodyId, Model, NumericalBody, NumericalDefinition, NumericalHistory, NumericalNativeTrim,
    NumericalOptions, ToleranceReport,
};
use catallax_numbers::{
    NumericalEvidence, Refusal,
    transfer::{Codec, Reader, Registry, Writer},
};
use std::collections::BTreeSet;

impl Codec for NumericalBody {
    fn write(&self, w: &mut Writer<'_>) -> Result<(), Refusal> {
        self.source.write(w)?;
        self.source_native_trims.write(w)?;
        self.source_sampled_carriers.write(w)?;
        self.sampled_carriers.write(w)?;
        self.native_trims.write(w)?;
        self.history.write(w)?;
        self.definition.write(w)?;
        self.options.write(w)?;
        self.model.write(w)?;
        self.body.write(w)?;
        self.evidence.write(w)?;
        self.tolerances.write(w)
    }
    fn read(r: &mut Reader<'_>) -> Result<Self, Refusal> {
        let mut body = Self {
            source: Codec::read(r)?,
            source_native_trims: Codec::read(r)?,
            source_sampled_carriers: Codec::read(r)?,
            sampled_carriers: Codec::read(r)?,
            native_trims: Codec::read(r)?,
            history: Codec::read(r)?,
            definition: Codec::read(r)?,
            options: Codec::read(r)?,
            model: Codec::read(r)?,
            body: Codec::read(r)?,
            evidence: Codec::read(r)?,
            tolerances: Codec::read(r)?,
            import_gaps: Vec::new(),
        };
        body.options.vertex_tolerance_mm = body.tolerances.vertex_cap_mm.clone();
        Ok(body)
    }
    fn register(r: &mut Registry) {
        r.add::<NumericalDefinition>();
        r.add::<Vec<NumericalNativeTrim>>();
        r.add::<BTreeSet<String>>();
        r.add::<Vec<NumericalHistory>>();
        r.add::<NumericalOptions>();
        r.add::<Model>();
        r.add::<BodyId>();
        r.add::<NumericalEvidence>();
        r.add::<ToleranceReport>();
    }
}
