//! What the writer of one body looks up in the whole file. A file can hold
//! thousands of bodies, and each is written by itself, so the file is gone over
//! once for all of them and not once for each.

use std::collections::{BTreeMap, BTreeSet};

use catallax_numbers::{Decider, Rational};

use super::{AngleUnit, Error, NativeTrim, ParsedStep, TolerantEvidence, source_angles};
use crate::part21::Param;

/// Where the evidence speaks of each body: the places of its rows in every list
/// of [`TolerantEvidence`], in the order of its fields.
#[derive(Debug)]
pub(super) struct Rows {
    of: BTreeMap<String, [Vec<usize>; 9]>,
    none: [Vec<usize>; 9],
}

impl Rows {
    pub(super) fn read(evidence: &TolerantEvidence) -> Self {
        let mut of = BTreeMap::<String, [Vec<usize>; 9]>::new();
        let mut list = |field: usize, bodies: &mut dyn Iterator<Item = &str>| {
            for (row, body) in bodies.enumerate() {
                if !of.contains_key(body) {
                    of.insert(body.to_owned(), Default::default());
                }
                of.get_mut(body).expect("just put in")[field].push(row);
            }
        };
        list(0, &mut evidence.tolerances.iter().map(|r| r.body.as_str()));
        list(
            1,
            &mut evidence.sampled_checks.iter().map(|r| r.body.as_str()),
        );
        list(2, &mut evidence.repairs.iter().map(|r| r.body()));
        list(
            3,
            &mut evidence.topology_checks.iter().map(|r| r.body.as_str()),
        );
        list(
            4,
            &mut (evidence.topology_measurements.iter()).map(|r| r.body.as_str()),
        );
        list(
            6,
            &mut evidence.native_trims.iter().map(|r| r.body.as_str()),
        );
        list(
            7,
            &mut evidence.native_domains.iter().map(|r| r.body.as_str()),
        );
        list(8, &mut evidence.import_gaps.iter().map(|r| r.body.as_str()));
        // A warning on no body is of the document, and so of every body in it.
        let mut none: [Vec<usize>; 9] = Default::default();
        for (row, warning) in evidence.warnings.iter().enumerate() {
            match &warning.body {
                Some(body) => of.entry(body.clone()).or_default()[5].push(row),
                None => none[5].push(row),
            }
        }
        for rows in of.values_mut() {
            rows[5].extend(&none[5]);
            rows[5].sort_unstable();
        }
        Self { of, none }
    }

    /// The rows that speak of a body.
    pub(super) fn of(&self, body: &str) -> &[Vec<usize>; 9] {
        self.of.get(body).unwrap_or(&self.none)
    }

    /// The traces of a body's edges.
    pub(super) fn trims<'a>(
        &self,
        evidence: &'a TolerantEvidence,
        body: &str,
    ) -> impl Iterator<Item = &'a NativeTrim> {
        (self.of(body)[6].iter()).map(|&row| &evidence.native_trims[row])
    }
}

/// What the file says once for all its bodies.
#[derive(Debug)]
pub(super) struct Shared {
    /// The first context of three dimensions in the units the bodies were read in.
    pub(super) context: Option<u64>,
    /// Every unit, where there is no such context.
    pub(super) units: Vec<u64>,
    /// The representations that list each body.
    listed: BTreeMap<u64, Vec<u64>>,
}

impl Shared {
    /// Goes over every entity once. Reading the file has paid for each of them.
    pub(super) fn read(
        parsed: &ParsedStep,
        scale: &Rational,
        angles: &AngleUnit,
        bodies: &BTreeSet<u64>,
        dec: &mut Decider,
    ) -> Result<Self, Error> {
        let mut context = None;
        let mut units = Vec::new();
        let mut listed = BTreeMap::<u64, Vec<u64>>::new();
        for (&entity, source) in parsed.source_graph() {
            for (kind, parameters) in &source.parts {
                if kind.ends_with("REPRESENTATION")
                    && kind != "DEFINITIONAL_REPRESENTATION"
                    && let Some(Param::List(items)) = parameters.get(1)
                {
                    for item in items {
                        if let Param::Ref(item) = item
                            && bodies.contains(item)
                        {
                            listed.entry(*item).or_default().push(entity);
                        }
                    }
                }
            }
            if context.is_some() {
                continue;
            }
            let has = |kinds: &[&str]| {
                (source.parts.iter()).any(|(kind, _)| kinds.contains(&kind.as_str()))
            };
            if has(&["GEOMETRIC_REPRESENTATION_CONTEXT"]) {
                let candidate = parsed.representation_context(entity)?;
                if candidate.dimension == Some(3) && !candidate.units.is_empty() {
                    let units = parsed.context_units(entity, dec)?;
                    if units.length_mm.as_ref() == Some(scale)
                        && source_angles(std::slice::from_ref(&units))? == *angles
                    {
                        context = Some(entity);
                    }
                }
            }
            if has(&["LENGTH_UNIT", "PLANE_ANGLE_UNIT", "SOLID_ANGLE_UNIT"]) {
                units.push(entity);
            }
        }
        Ok(Self {
            context,
            units,
            listed,
        })
    }

    /// The representations that list one of these bodies.
    pub(super) fn listing(&self, bodies: impl Iterator<Item = u64>) -> BTreeSet<u64> {
        bodies
            .filter_map(|body| self.listed.get(&body))
            .flatten()
            .copied()
            .collect()
    }
}
