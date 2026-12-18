//! SolidDraft's torus up-to case (RECIPE.md section 4.1.2): a 2 by 2 column
//! from 20 above a revolved ring down to its tube, joined to the ring. The
//! ring's face is periodic in both directions and now has a trim, so the
//! display triangulates it among copies of its neighbouring periods. Those
//! copies are seeded only next to the central period, and widened only where a
//! kept facet's empty circle reaches past them.
use catallax_features::evaluate;
use catallax_mesh::{MeshOptions, mesh_body};
use catallax_numbers::{Decider, with_operation_budget};
use catallax_recipe::Recipe;
use serde_json::{Value, json};

fn pose(rotation: [&str; 4], translation: [&str; 3]) -> Value {
    json!({"rotation": rotation, "translation": translation})
}

fn recipe(result: &str) -> Recipe {
    let steps = vec![
        json!({"id":"meridian","op":"sketch","plane":pose(["1","1","0","0"],["0","0","0"]),
               "loops":[[{"kind":"circle","id":"tube","centre":["30","0"],"radius":"10"}]]}),
        json!({"id":"ring","op":"revolve","profile":"meridian",
               "axis":{"point":["0","0","0"],"direction":["0","0","1"]},"angle":"360"}),
        json!({"id":"profile","op":"sketch","plane":pose(["1","0","0","0"],["0","0","20"]),
               "loops":[[
                {"kind":"line","id":"bottom","to":["1","34"]},
                {"kind":"line","id":"right","to":["1","36"]},
                {"kind":"line","id":"top","to":["-1","36"]},
                {"kind":"line","id":"left","to":["-1","34"]}]]}),
        json!({"id":"column","op":"extrude_to","target":"ring","profile":"profile",
               "direction":["0","0","-1"],
               "limit":{"face":{"step":"ring","role":{"side":{"segment":"tube"}}}}}),
        json!({"id":"joined","op":"boolean","kind":"union","target":"ring","tool":"column"}),
    ];
    let value = json!({"format":"catallax-recipe/6","name":result,"steps":steps,"result":result});
    Recipe::parse(&value.to_string()).unwrap()
}

#[test]
fn a_column_joined_to_a_ring_displays() {
    let recipe = recipe("joined");
    let built = evaluate(&recipe, &mut Decider::default()).unwrap();
    let (mesh, work) = with_operation_budget(100_000_000, || {
        mesh_body(
            &built.model,
            built.result,
            &MeshOptions::default(),
            &mut Decider::default(),
        )
    });
    let mesh = mesh.unwrap_or_else(|error| panic!("{error:?} ({work:?})"));
    let vertices = mesh.value.positions.len();
    eprintln!(
        "joined ring display: {vertices} vertices, work {}",
        work.used
    );
    // One period of the face's lattice is 512 by 256 seeds. Nine whole
    // copies of it passed the default limit of a million vertices.
    assert!(vertices < 200_000, "{vertices}");
}
