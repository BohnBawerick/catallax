//! Records of numerical checks. These records carry no complete geometric bound.

use crate::{Rational, Refusal, Sign};

/// One evaluated parameter location, not an enclosure of the surrounding domain.
#[derive(Clone, Debug, PartialEq, Eq, catallax_numbers::Transfer)]
pub struct NumericalSample {
    /// Curve parameter, optionally followed by surface u and v.
    pub parameters: Vec<Rational>,
    /// Upper distance at this location only, in millimetres.
    pub distance_upper_mm: Rational,
}

/// The name of a bound proved over the whole range of an edge's use on a face.
pub const WHOLE_RANGE_USE: &str = "trim.edge-surface-use-whole-range-bound";
/// The name of the same bound for a use whose face copy is derived.
pub const WHOLE_RANGE_DERIVED_USE: &str = "trim.edge-surface-use-whole-range-derived-bound";

/// A check performed by a numerical producer. Unperformed checks have no entry.
///
/// Handover stores a proved range in the existing sample record layout. Its
/// reserved name identifies a single record whose two parameters are the range
/// endpoints and whose distance is the bound. The reader decodes that record as
/// [`Self::ProvedRange`] and rejects other record shapes under either reserved
/// name with `numbers.invalid-numerical-evidence`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum NumericalCheck {
    /// A discrete check, such as closed edge uses or a simple parameter polygon.
    Passed {
        /// Stable check name.
        name: String,
        /// Entity or body to which the check applies.
        scope: String,
    },
    /// Distances at all the listed locations. No assertion between samples.
    Samples {
        /// Stable check name.
        name: String,
        /// Entity or incidence to which these locations belong.
        scope: String,
        /// Actual evaluated locations and their distance enclosures.
        samples: Vec<NumericalSample>,
    },
    /// A distance bound proved at every parameter of a range, not read at
    /// listed locations. Its name is [`WHOLE_RANGE_USE`] or
    /// [`WHOLE_RANGE_DERIVED_USE`].
    ProvedRange {
        /// Stable check name.
        name: String,
        /// Entity or incidence the range belongs to.
        scope: String,
        /// The two ends of the parameter range the bound holds over.
        range: [Rational; 2],
        /// Upper bound on the distance over the whole range, in millimetres.
        upper_mm: Rational,
    },
}

fn whole_range_name(name: &str) -> bool {
    matches!(name, WHOLE_RANGE_USE | WHOLE_RANGE_DERIVED_USE)
}

impl NumericalCheck {
    fn validate_name(&self) -> Result<(), Refusal> {
        let (name, is_proof) = match self {
            Self::Passed { name, .. } | Self::Samples { name, .. } => (name, false),
            Self::ProvedRange { name, .. } => (name, true),
        };
        if whole_range_name(name) != is_proof {
            return Err(Refusal::new(
                "numbers.invalid-numerical-evidence",
                "whole-range proof names are reserved for proved ranges",
            ));
        }
        Ok(())
    }
}

impl crate::transfer::Codec for NumericalCheck {
    fn write(&self, writer: &mut crate::transfer::Writer) -> Result<(), Refusal> {
        use crate::transfer::Codec;
        self.validate_name()?;
        match self {
            Self::Passed { name, scope } => {
                Codec::write(&0u32, writer)?;
                Codec::write(name, writer)?;
                Codec::write(scope, writer)?;
            }
            Self::Samples {
                name,
                scope,
                samples,
            } => {
                Codec::write(&1u32, writer)?;
                Codec::write(name, writer)?;
                Codec::write(scope, writer)?;
                Codec::write(samples, writer)?;
            }
            Self::ProvedRange {
                name,
                scope,
                range,
                upper_mm,
            } => {
                Codec::write(&1u32, writer)?;
                Codec::write(name, writer)?;
                Codec::write(scope, writer)?;
                let samples = vec![NumericalSample {
                    parameters: range.to_vec(),
                    distance_upper_mm: upper_mm.clone(),
                }];
                Codec::write(&samples, writer)?;
            }
        }
        Ok(())
    }

    fn read(reader: &mut crate::transfer::Reader<'_>) -> Result<Self, Refusal> {
        use crate::transfer::Codec;
        let check = match <u32 as Codec>::read(reader)? {
            0 => Self::Passed {
                name: <String as Codec>::read(reader)?,
                scope: <String as Codec>::read(reader)?,
            },
            1 => {
                let name = <String as Codec>::read(reader)?;
                let scope = <String as Codec>::read(reader)?;
                let mut samples = <Vec<NumericalSample> as Codec>::read(reader)?;
                if whole_range_name(&name) && samples.len() == 1 && samples[0].parameters.len() == 2
                {
                    let sample = samples.pop().expect("one sample");
                    let mut ends = sample.parameters.into_iter();
                    let range = [
                        ends.next().expect("two parameters"),
                        ends.next().expect("two parameters"),
                    ];
                    Self::ProvedRange {
                        name,
                        scope,
                        range,
                        upper_mm: sample.distance_upper_mm,
                    }
                } else {
                    Self::Samples {
                        name,
                        scope,
                        samples,
                    }
                }
            }
            _ => return Err(crate::transfer::invalid("unknown record variant")),
        };
        check.validate_name()?;
        Ok(check)
    }

    fn register(registry: &mut crate::transfer::Registry) {
        registry.add::<String>();
        registry.add::<Vec<NumericalSample>>();
    }
}

/// An actual repair, retained as history rather than a bound on a later body.
#[derive(Clone, Debug, PartialEq, Eq, catallax_numbers::Transfer)]
pub enum NumericalRepair {
    /// A vertex relocation. The distance applies only to this point movement.
    VertexMoved {
        /// Stable vertex key.
        vertex: String,
        /// Position before the repair, in millimetres.
        before: [Rational; 3],
        /// Position after the repair, in millimetres.
        after: [Rational; 3],
        /// Enclosed distance between these two positions.
        distance_upper_mm: Rational,
    },
}

/// Tolerance, actual checks and repair history for one immutable numerical result.
///
/// Unlike [`crate::BoundedEvidence`], this makes no whole-face or whole-body
/// deviation claim. Even zero at every sample does not grant proof status.
/// This constructor validates a record; the geometry producer must run the checks.
///
/// ```compile_fail
/// use catallax_numbers::{BoundedEvidence, NumericalEvidence};
/// fn promote(evidence: NumericalEvidence) -> BoundedEvidence { evidence.into() }
/// ```
#[derive(Clone, Debug, PartialEq, Eq, catallax_numbers::Transfer)]
pub struct NumericalEvidence {
    tolerance_mm: Rational,
    checks: Vec<NumericalCheck>,
    repairs: Vec<NumericalRepair>,
}

impl NumericalEvidence {
    /// Validates nonempty named checks and their sampled distances under a stated
    /// positive tolerance. A failed or missing required check belongs in a refusal.
    pub fn new(
        tolerance_mm: Rational,
        checks: Vec<NumericalCheck>,
        repairs: Vec<NumericalRepair>,
    ) -> Result<Self, Refusal> {
        let invalid = || {
            Refusal::new(
                "numbers.invalid-numerical-evidence",
                "numerical evidence needs a positive tolerance and nonempty named checks",
            )
        };
        if tolerance_mm.sign() != Sign::Positive || checks.is_empty() {
            return Err(invalid());
        }
        for check in &checks {
            check.validate_name()?;
            let (name, scope) = match check {
                NumericalCheck::Passed { name, scope } => (name, scope),
                NumericalCheck::Samples {
                    name,
                    scope,
                    samples,
                } => {
                    if samples.is_empty() {
                        return Err(invalid());
                    }
                    for sample in samples {
                        if sample.parameters.is_empty()
                            || sample.distance_upper_mm.sign() == Sign::Negative
                        {
                            return Err(invalid());
                        }
                        if sample.distance_upper_mm > tolerance_mm {
                            return Err(Refusal::new(
                                "numbers.numerical-tolerance-exceeded",
                                format!(
                                    "{name} on {scope}: sampled distance {} mm exceeds {} mm",
                                    sample.distance_upper_mm, tolerance_mm
                                ),
                            ));
                        }
                    }
                    (name, scope)
                }
                NumericalCheck::ProvedRange {
                    name,
                    scope,
                    upper_mm,
                    ..
                } => {
                    if upper_mm.sign() == Sign::Negative {
                        return Err(invalid());
                    }
                    if *upper_mm > tolerance_mm {
                        return Err(Refusal::new(
                            "numbers.numerical-tolerance-exceeded",
                            format!(
                                "{name} on {scope}: proved bound {upper_mm} mm exceeds {tolerance_mm} mm"
                            ),
                        ));
                    }
                    (name, scope)
                }
            };
            if name.trim().is_empty() || scope.trim().is_empty() {
                return Err(invalid());
            }
        }
        for repair in &repairs {
            let NumericalRepair::VertexMoved {
                vertex,
                before,
                after,
                distance_upper_mm,
            } = repair;
            let squared = (0..3).fold(Rational::zero(), |sum, i| {
                let d = &after[i] - &before[i];
                sum + &d * &d
            });
            if vertex.trim().is_empty()
                || distance_upper_mm.sign() == Sign::Negative
                || distance_upper_mm * distance_upper_mm < squared
            {
                return Err(invalid());
            }
        }
        Ok(Self {
            tolerance_mm,
            checks,
            repairs,
        })
    }

    /// The tolerance used for this result's checks, in millimetres.
    pub fn tolerance_mm(&self) -> &Rational {
        &self.tolerance_mm
    }
    /// The checks actually completed for this result.
    pub fn checks(&self) -> &[NumericalCheck] {
        &self.checks
    }
    /// Actions on this result's history. Empty means no repair occurred.
    /// Historical distances are not composed into a bound on the current body.
    pub fn repairs(&self) -> &[NumericalRepair] {
        &self.repairs
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Decider;
    use crate::transfer::{Codec, Reader, Writer, decode, encode};

    #[test]
    fn checks_keep_the_legacy_handover_layout() {
        let scope = "wall/rim:0".to_owned();
        let range = [Rational::one(), Rational::zero()];
        let upper_mm = Rational::parse("0.0045").unwrap();
        let mut checks = vec![
            NumericalCheck::Passed {
                name: "trim.closed-edge-use".into(),
                scope: scope.clone(),
            },
            NumericalCheck::Samples {
                name: "trim.edge-surface-distance".into(),
                scope: scope.clone(),
                samples: vec![NumericalSample {
                    parameters: range.to_vec(),
                    distance_upper_mm: upper_mm.clone(),
                }],
            },
        ];
        for name in [WHOLE_RANGE_USE, WHOLE_RANGE_DERIVED_USE] {
            checks.push(NumericalCheck::ProvedRange {
                name: name.into(),
                scope: scope.clone(),
                range: range.clone(),
                upper_mm: upper_mm.clone(),
            });
        }
        // The fixture is a version 3 record. A later format version changes
        // only the version word after the magic and the closing SHA-256
        // digest, so the layout check compares the record between them, and
        // the old bytes must still decode whole.
        let legacy = include_bytes!("../tests/fixtures/legacy-numerical-checks.cxb");
        let encoded = encode(&checks, &mut Decider::default()).unwrap();
        let record = |bytes: &[u8]| bytes[12..bytes.len() - 32].to_vec();
        assert_eq!(&encoded[..8], &legacy[..8]);
        assert_eq!(record(&encoded), record(legacy));
        assert_eq!(
            decode::<Vec<NumericalCheck>>(legacy, &mut Decider::default()).unwrap(),
            checks
        );
    }

    #[test]
    fn check_variants_require_their_own_names() {
        let scope = "wall/rim:0".to_owned();
        let range = [Rational::one(), Rational::zero()];
        let upper_mm = Rational::parse("0.0045").unwrap();
        let reject = |check: NumericalCheck| {
            assert!(
                encode(&check, &mut Decider::default()).is_err(),
                "{check:?}"
            );
            assert!(NumericalEvidence::new(Rational::one(), vec![check], vec![]).is_err());
        };
        reject(NumericalCheck::ProvedRange {
            name: "edge.custom-bound".into(),
            scope: scope.clone(),
            range: range.clone(),
            upper_mm: upper_mm.clone(),
        });
        for name in [WHOLE_RANGE_USE, WHOLE_RANGE_DERIVED_USE] {
            reject(NumericalCheck::Passed {
                name: name.into(),
                scope: scope.clone(),
            });
            reject(NumericalCheck::Samples {
                name: name.into(),
                scope: scope.clone(),
                samples: vec![NumericalSample {
                    parameters: range.to_vec(),
                    distance_upper_mm: upper_mm.clone(),
                }],
            });
        }
    }

    #[test]
    fn reserved_names_refuse_other_legacy_shapes() {
        #[derive(Debug)]
        struct LegacyCheck(NumericalCheck);

        impl Codec for LegacyCheck {
            fn write(&self, writer: &mut Writer<'_>) -> Result<(), Refusal> {
                let (tag, name, scope, samples) = match &self.0 {
                    NumericalCheck::Passed { name, scope } => (0u32, name, scope, None),
                    NumericalCheck::Samples {
                        name,
                        scope,
                        samples,
                    } => (1u32, name, scope, Some(samples)),
                    NumericalCheck::ProvedRange { .. } => unreachable!(),
                };
                tag.write(writer)?;
                name.write(writer)?;
                scope.write(writer)?;
                if let Some(samples) = samples {
                    samples.write(writer)?;
                }
                Ok(())
            }

            fn read(reader: &mut Reader<'_>) -> Result<Self, Refusal> {
                NumericalCheck::read(reader).map(Self)
            }
        }

        let scope = "wall/rim:0".to_owned();
        let point = NumericalSample {
            parameters: vec![Rational::zero()],
            distance_upper_mm: Rational::zero(),
        };
        let range = NumericalSample {
            parameters: vec![Rational::one(), Rational::zero()],
            distance_upper_mm: Rational::zero(),
        };
        let reject = |check| {
            let bytes = encode(&LegacyCheck(check), &mut Decider::default()).unwrap();
            let refusal = decode::<LegacyCheck>(&bytes, &mut Decider::default()).unwrap_err();
            assert_eq!(refusal.code, "numbers.invalid-numerical-evidence");
        };
        for name in [WHOLE_RANGE_USE, WHOLE_RANGE_DERIVED_USE] {
            reject(NumericalCheck::Passed {
                name: name.into(),
                scope: scope.clone(),
            });
            for samples in [vec![], vec![point.clone()], vec![range.clone(); 2]] {
                reject(NumericalCheck::Samples {
                    name: name.into(),
                    scope: scope.clone(),
                    samples,
                });
            }
        }
    }
}
