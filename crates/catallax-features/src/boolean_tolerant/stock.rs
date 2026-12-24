//! The one way a tolerant body goes into a cut.

use std::collections::BTreeMap;

use catallax_numbers::{Decider, Rational, Refusal};
use catallax_topology::numerical::{
    NumericalBody, NumericalDefinition, NumericalNativeTrim, tolerance::EntityKind,
};

/// How the result of a cut becomes a body again.
pub type Admit<'a> = Box<
    dyn Fn(
            NumericalDefinition,
            Vec<NumericalNativeTrim>,
            &mut Decider,
        ) -> Result<NumericalBody, Refusal>
        + 'a,
>;

/// A closed tolerant body as the hole and Boolean constructions read it.
///
/// A cut needs four things of a body: its faces and edges, the u/v curves
/// its faces keep, how far each edge may be from its faces, and a way to
/// check the result. It asks nothing of how the body was made, so a body
/// read from samples goes in the same way once it has these.
pub struct Stock<'a> {
    /// Vertices, edges and faces.
    pub definition: &'a NumericalDefinition,
    /// The u/v curves of the edge uses that are not straight in their chart.
    pub native_trims: &'a [NumericalNativeTrim],
    /// The smallest length a decision on this body is taken at, in
    /// millimetres (rule T1).
    pub floor_mm: Rational,
    /// The stored tolerance of each edge in millimetres, by its key. An edge
    /// that is not here is exact.
    pub edge_tolerances: BTreeMap<&'a str, f64>,
    /// Checks a result and stores its measured gaps.
    pub admit: Admit<'a>,
}

impl Stock<'_> {
    pub(crate) fn edge_tolerance(&self, key: &str) -> f64 {
        self.edge_tolerances.get(key).copied().unwrap_or(0.0)
    }

    /// The largest stored tolerance, or the floor of a body with none.
    pub(crate) fn largest_mm(&self) -> f64 {
        self.edge_tolerances
            .values()
            .copied()
            .fold(self.floor_mm.to_f64_nearest(), f64::max)
    }
}

impl<'a> From<&'a NumericalBody> for Stock<'a> {
    fn from(body: &'a NumericalBody) -> Self {
        Self {
            definition: body.definition(),
            native_trims: body.native_trims(),
            floor_mm: body.tolerances().floor_mm.clone(),
            edge_tolerances: body
                .tolerances()
                .entities
                .iter()
                .filter(|entity| entity.kind == EntityKind::Edge)
                .map(|entity| {
                    (
                        entity.key.as_str(),
                        entity.tolerance_mm.to_f64_nearest().next_up(),
                    )
                })
                .collect(),
            admit: Box::new(move |definition, native_trims, dec| {
                body.rebuild_with_native_trims(
                    definition,
                    native_trims,
                    body.options().clone(),
                    dec,
                )
            }),
        }
    }
}
