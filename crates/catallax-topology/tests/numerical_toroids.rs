//! A ring torus closes on itself only through one paired seam over its whole period.
#[path = "common/toroids.rs"]
mod fixture;
use catallax_numbers::{Decider, Rational, Refusal};
use catallax_topology::numerical::{self as n, NumericalBody, NumericalDefinition};

fn sheet(definition: NumericalDefinition) -> Result<NumericalBody, Refusal> {
    n::build_surface(
        definition,
        n::NumericalOptions::default(),
        &mut Decider::default(),
    )
}

#[test]
fn an_open_sheet_and_a_band_round_the_whole_torus_are_admitted() {
    for (definition, counts) in [
        (fixture::quarter(), (1, 4, 4)),
        (fixture::band(), (1, 3, 2)),
    ] {
        let found = sheet(definition).unwrap().counts();
        assert_eq!((found.faces, found.edges, found.vertices), counts);
    }
}

#[test]
fn every_wrapped_contact_requires_a_certificate_not_just_the_first_seam() {
    let error = sheet(fixture::unpaired_wrapped_contact()).unwrap_err();
    assert_eq!(error.code, "numerical.torus-periodic-domain-unverified");
}

#[test]
fn an_edge_used_twice_over_part_of_the_period_is_no_seam() {
    let mut partial = fixture::band();
    let period = fixture::period();
    for uv in partial.faces[0].loops[0].iter_mut().flat_map(|t| &mut t.uv) {
        if uv[0] == period {
            uv[0] = &period / &Rational::from_i64(4);
        }
    }
    let error = sheet(partial).unwrap_err();
    assert_eq!(error.code, "numerical.torus-periodic-domain-unverified");
}
