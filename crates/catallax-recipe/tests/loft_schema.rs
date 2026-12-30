//! What a loft must say about its sections, loops and starts.

use catallax_recipe::{FORMAT_V4, FORMAT_V5, LoftParameterization, Recipe, RecipeError};
use serde_json::{Value, json};

fn pose(z: &str) -> Value {
    json!({"rotation":["1","0","0","0"],"translation":["0","0",z]})
}

fn loft() -> Value {
    json!({"format":FORMAT_V4,"name":"loft schema","steps":[
        {"id":"lower","op":"sketch","plane":pose("0"),"loops":[[
            {"kind":"line","id":"a","to":["2","0"]},
            {"kind":"line","id":"b","to":["2","2"]},
            {"kind":"line","id":"c","to":["0","2"]},
            {"kind":"line","id":"d","to":["0","0"]}
        ],[{"kind":"circle","id":"hole","centre":["1","1"],"radius":"1/4"}]]},
        {"id":"upper","op":"sketch","plane":pose("3"),"loops":[[
            {"kind":"line","id":"x","to":["3","0"]},
            {"kind":"line","id":"y","to":["0","3"]},
            {"kind":"line","id":"z","to":["0","0"]}
        ],[{"kind":"circle","id":"bore","centre":["1","1"],"radius":"1/4"}]]},
        {"id":"solid","op":"loft","shape":"ruled","sections":[
            {"profile":"lower","start":["hole","b"]},
            {"profile":"upper","start":["bore","z"]}
        ]}
    ],"result":"solid"})
}

fn parse(value: &Value) -> Result<Recipe, RecipeError> {
    Recipe::parse(&value.to_string())
}

#[test]
fn rational_lofts_accept_unequal_segment_counts_and_keep_authored_loop_order() {
    for format in [FORMAT_V4, FORMAT_V5] {
        for shape in ["ruled", "smooth"] {
            let mut value = loft();
            value["format"] = json!(format);
            value["steps"][2]["shape"] = json!(shape);
            let recipe = parse(&value).unwrap();
            assert_eq!(
                recipe.loft_parameterization().unwrap(),
                LoftParameterization::RationalCharts
            );
            let restored = Recipe::parse(&recipe.to_text()).unwrap();
            assert_eq!(restored.steps[2], recipe.steps[2]);
            assert_eq!(
                serde_json::to_value(&restored.steps[2]).unwrap()["sections"][0]["start"],
                json!(["hole", "b"])
            );
        }
    }
}

#[test]
fn loop_counts_must_agree_between_sections() {
    let mut value = loft();
    value["steps"][1]["loops"].as_array_mut().unwrap().pop();
    value["steps"][2]["sections"][1]["start"] = json!(["x"]);
    let error = parse(&value).unwrap_err();
    assert!(matches!(
        error,
        RecipeError::LoftLoops {
            expected: 2,
            found: 1,
            ..
        }
    ));
    assert_eq!(error.code(), "recipe.loft-loops");
}

#[test]
fn a_missing_loop_start_is_not_a_loop_count_error() {
    let mut value = loft();
    value["steps"][2]["sections"][1]["start"] = json!(["x"]);
    assert_eq!(parse(&value).unwrap_err().code(), "recipe.loft-starts");
}

#[test]
fn repeated_start_in_one_loop_does_not_cover_another_loop() {
    let mut value = loft();
    value["steps"][2]["sections"][1]["start"] = json!(["x", "z"]);
    assert_eq!(parse(&value).unwrap_err().code(), "recipe.loft-starts");
}

#[test]
fn a_start_from_another_section_is_not_a_correspondence_guess() {
    let mut value = loft();
    value["steps"][2]["sections"][1]["start"] = json!(["hole", "z"]);
    assert_eq!(parse(&value).unwrap_err().code(), "recipe.unknown-element");
}

#[test]
fn a_loft_requires_at_least_two_sections() {
    let mut value = loft();
    value["steps"][2]["sections"].as_array_mut().unwrap().pop();
    assert_eq!(parse(&value).unwrap_err().code(), "recipe.loft-sections");
}
