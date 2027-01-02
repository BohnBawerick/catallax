//! A countersink that crosses the edge of a plate prints. Its cone meets the side
//! face in a curve, and no point of the cone's own may lie between that curve and
//! the chords that both faces keep to: a facet of the cone there folded over the
//! side face, and the file could not be written.

use catallax_field::printing::{Options, brep};
use catallax_numbers::{Decider, Rational};
use catallax_recipe::Recipe;

#[test]
fn a_countersink_across_the_edge_of_a_plate_prints() {
    let recipe = Recipe::parse(
        r#"{"format":"catallax-recipe/4","name":"countersink across an edge","steps":[
        {"id":"section","op":"sketch","plane":{"rotation":["1","0","0","0"],"translation":["0","0","0"]},"loops":[[
            {"kind":"line","id":"bottom","to":["120","0"]},{"kind":"line","id":"right","to":["120","90"]},
            {"kind":"line","id":"top","to":["0","90"]},{"kind":"line","id":"left","to":["0","0"]}]]},
        {"id":"plate","op":"extrude","profile":"section","distance":"10"},
        {"id":"hole","op":"hole","target":"plate","at":[{"id":"h","point":["115","23","10"],"direction":["0","0","-1"]}],
            "diameter":"9","depth":"through","tip":"flat","head":{"countersink":{"diameter":"16","angle":"90"}}}],
        "result":"hole"}"#,
    )
    .unwrap();
    let built = catallax_features::evaluate(&recipe, &mut Decider::default()).unwrap();
    for tolerance in ["0.02", "0.2"] {
        let options = Options {
            tolerance: Rational::parse(tolerance).unwrap(),
            ..Options::default()
        };
        let output = brep::mesh(&built, &options, &mut Decider::default());
        output
            .and_then(|output| output.stl())
            .unwrap_or_else(|refusal| panic!("{tolerance}: {refusal:?}"));
    }
}
