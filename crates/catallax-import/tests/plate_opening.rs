//! A plate drawn from one spline face, as OpenCASCADE writes it: the face
//! twice, a thickness apart, each of five spans by five, and four walls that
//! each share a whole border with both. Opening it must leave the operation
//! its allowance: the check of the solid's faces is work an opening can do
//! without, and a pair of patches it cannot decide may not cost what follows.
//! The two faces are told apart, and a wall and a face, or two walls, are
//! refused for the border they share.

use catallax_import::tolerant::edit::EditSolid;
use catallax_import::tolerant::opened::open_step;
use catallax_numbers::{Decider, current_operation_work, with_operation_budget};
use catallax_recipe::StepId;

/// What one operation may spend.
const ALLOWANCE: u64 = 20_000_000;

#[test]
fn opening_a_dented_plate_leaves_the_allowance_for_what_follows() {
    let bytes = include_bytes!("fixtures/dented-plate-occt.step");
    let part = StepId::new("part").unwrap();
    let sha = catallax_import::sha256_hex(bytes);
    let ((opening, solid), work) = with_operation_budget(ALLOWANCE, || {
        let dec = &mut Decider::default();
        let opened = open_step(bytes, &sha, &part, Default::default(), dec).unwrap();
        let opening = current_operation_work().used;
        let solid = EditSolid::of_opened(&opened, &part, None, dec).map(|_| ());
        (opening, solid)
    });
    assert!(solid.is_ok(), "{solid:?}");
    assert!(!work.exhausted, "{work:?}");
    assert!(opening < ALLOWANCE / 2, "the opening spent {opening}");
    // Every pair of its faces is told apart or refused before any search for
    // shared curves starts, so none came to the cap a pair has there, a
    // twentieth of the allowance: a refused pair gives back the little it
    // spent, and that is all that went back.
    assert!(work.refunded < ALLOWANCE / 20, "{work:?}");
}
