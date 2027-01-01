use catallax_features::{BuildError, evaluate};
use catallax_numbers::Decider;
use catallax_recipe::Recipe;
use serde_json::{Value, json};

#[test]
fn probe_exact_shell_refusal() {
    let cage: Value = serde_json::from_str(include_str!("fixtures/forms/grip.json")).unwrap();
    let recipe = json!({"format":"catallax-recipe/6","name":"part","steps":[
        {"id":"form","op":"form","cage":cage},
        {"id":"wall","op":"shell","body":"form","thickness":"2","open":[]}
    ],"result":"wall"});
    let recipe = Recipe::parse(&recipe.to_string()).unwrap();
    match evaluate(&recipe, &mut Decider::default()) {
        Ok(_) => println!("EXACT OK"),
        Err(BuildError::Geometry { refusal, .. }) => {
            println!("EXACT code={} detail={} causes={:?}", refusal.code, refusal.detail, refusal.causes());
        }
        Err(e) => println!("EXACT other {e:?}"),
    }
}
