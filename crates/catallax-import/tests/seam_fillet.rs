//! A block whose top face lies 20 micrometres above the edges of its walls, as an
//! imported part with a loose seam does. Opening sews the seam, and every long edge
//! of the block takes a round.

use catallax_import::tolerant::ToleranceOptions;
use catallax_import::tolerant::edit::{Blend, EditSolid};
use catallax_import::tolerant::opened::open_step;
use catallax_numbers::{Decider, Rational};
use catallax_recipe::{EdgeSelection, StepId};

#[test]
fn every_long_edge_of_a_sewn_block_takes_a_round() {
    let bytes = include_bytes!("fixtures/block-with-a-20um-seam.step");
    let part = StepId::new("part").unwrap();
    let sha = catallax_import::sha256_hex(bytes);
    let options = ToleranceOptions {
        maximum_mm: Rational::parse("0.1").unwrap(),
        ..Default::default()
    };
    let dec = &mut Decider::default();
    let opened = open_step(bytes, &sha, &part, options, dec).unwrap();
    let solid = EditSolid::of_opened(&opened, &part, None, dec).unwrap();
    // The middle of each edge along the top and the bottom.
    let middles = [["0", "10"], ["30", "10"], ["15", "0"], ["15", "20"]];
    for height in ["8", "0"] {
        for [x, y] in middles {
            let chosen = format!(
                r#"[{{"between":[{{"step":"part"}},{{"step":"part"}}],"near":["{x}","{y}","{height}"]}}]"#
            );
            let edge: EdgeSelection = serde_json::from_str(&chosen).unwrap();
            let step = StepId::new("round").unwrap();
            solid
                .blend(
                    &edge,
                    Blend::Round(2.0),
                    false,
                    &step,
                    &mut Decider::default(),
                )
                .unwrap_or_else(|refusal| panic!("({x}, {y}, {height}): {refusal:?}"));
        }
    }
}
