//! Temporary probe for below-wall baseline weights.
use catallax_features::{BuildError, EvaluationOutcome, ImportFiles, OpenedFiles, evaluate, evaluate_outcome_with_opened};
use catallax_numbers::Decider;
use catallax_recipe::Recipe;
use catallax_import::tolerant::edit::weigh_opened;
use serde_json::{Value, json};

fn recipe(steps: Value) -> Recipe {
    let id = steps.as_array().unwrap().last().unwrap()["id"].clone();
    let v = json!({"format": catallax_recipe::FORMAT, "name": "part", "steps": steps, "result": id});
    Recipe::parse(&v.to_string()).unwrap()
}
fn pose() -> Value { json!({"rotation":["1","0","0","0"],"translation":["0","0","0"]}) }
fn block(id:&str, low:[&str;3], size:[&str;3]) -> Value { json!({"id":id,"op":"block","size":size,"pose":{"rotation":["1","0","0","0"],"translation":low}}) }
fn shell(body:&str, t:&str) -> Value { json!({"id":"op","op":"shell","body":body,"thickness":t}) }
fn offset(body:&str, d:&str) -> Value { json!({"id":"op","op":"offset","body":body,"distance":d}) }
fn report(name:&str, steps:Value) {
    let r=recipe(steps);
    let mut dec=Decider::default();
    match evaluate(&r,&mut dec) {
        Ok(b)=>{
            let vol=catallax_measure::mass_properties(&b.model,b.result,&Default::default(),&mut Decider::default()).ok().map(|a| (a.value.volume.lo.to_f64_nearest(), a.value.volume.hi.to_f64_nearest()));
            println!("EXACT {name}: ok kind={:?} vol={:?}", b.model.body(b.result).kind, vol);
        }
        Err(BuildError::Geometry{refusal,..})=>println!("EXACT {name}: refused {} | {}",refusal.code,refusal.detail),
        Err(e)=>println!("EXACT {name}: {e}"),
    }
    match evaluate_outcome_with_opened(&r,None,&ImportFiles::new(),&OpenedFiles::new(),&mut Decider::default()){
        Ok(EvaluationOutcome::Exact(cp))=>{
            let d=cp.built();
            let vol=catallax_measure::mass_properties(&d.model,d.result,&Default::default(),&mut Decider::default()).ok().map(|a| (a.value.volume.lo.to_f64_nearest(),a.value.volume.hi.to_f64_nearest()));
            println!("OUTCOME {name}: Exact vol={:?}",vol);
        }
        Ok(EvaluationOutcome::Tolerant(t))=>{
            let w=weigh_opened(t.opened(),0,1e-9,&mut Decider::default()).map(|(w,_)| w.volume.value);
            println!("OUTCOME {name}: Tolerant vol={:?}",w);
        }
        Ok(EvaluationOutcome::Model(m))=>println!("OUTCOME {name}: Model faces={}",m.model().faces_of_body(m.body()).len()),
        Err(BuildError::Geometry{refusal,..})=>println!("OUTCOME {name}: refused {} | {}",refusal.code,refusal.detail),
        Err(e)=>println!("OUTCOME {name}: {e}"),
    }
}
#[test]
fn probe_below() {
    report("block-shell-9.99", json!([block("base",["0","0","0"],["40","30","20"]),shell("base","9.99")]));
    report("block-shrink-9.99", json!([block("base",["0","0","0"],["40","30","20"]),offset("base","-9.99")]));
    let cyl=json!({"id":"base","op":"cylinder","radius":"12","height":"40","pose":pose()});
    report("cylinder-shrink-11.99", json!([cyl.clone(),offset("base","-11.99")]));
    report("cylinder-shell-11.99", json!([cyl,shell("base","11.99")]));
    let sphere=json!({"id":"base","op":"sphere","radius":"18","pose":pose()});
    report("sphere-shell-17.99", json!([sphere.clone(),shell("base","17.99")]));
    report("sphere-shrink-17.99", json!([sphere,offset("base","-17.99")]));
    let cone=json!({"id":"base","op":"cone","base_radius":"2","top_radius":"14","height":"40","pose":pose()});
    report("cone-shell-10.3", json!([cone.clone(),shell("base","10.3")]));
    report("cone-shrink-10.3", json!([cone,offset("base","-10.3")]));
    let drafted=json!({"id":"base","op":"block","size":["40","28","20"],"pose":pose()});
    let draft=json!({"id":"drafted","op":"draft","body":"base","faces":[{"face":{"step":"base","role":{"side":{"segment":"x_max"}}}},{"face":{"step":"base","role":{"side":{"segment":"x_min"}}}},{"face":{"step":"base","role":{"side":{"segment":"y_max"}}}},{"face":{"step":"base","role":{"side":{"segment":"y_min"}}}}],"pull":["0","0","1"],"neutral":{"point":["0","0","0"],"normal":["0","0","1"]},"angle":"2"});
    report("drafted-shell-9.99", json!([drafted.clone(),draft.clone(),shell("drafted","9.99")]));
    report("drafted-shrink-9.99", json!([drafted,draft,offset("drafted","-9.99")]));
    let pocket: Value = serde_json::from_str(r#"[{"id":"base","op":"block","size":["40","30","20"],"pose":{"rotation":["1","0","0","0"],"translation":["0","0","0"]}},{"id":"tool","op":"block","size":["20","14","10"],"pose":{"rotation":["1","0","0","0"],"translation":["10","8","12"]}},{"id":"pocket","op":"boolean","kind":"subtract","target":"base","tool":"tool"},{"id":"round","op":"fillet","body":"pocket","radius":"2","edges":[{"between":[{"step":"tool","role":"start"},{"step":"tool","role":{"side":{"segment":"x_min"}}}]},{"between":[{"step":"tool","role":"start"},{"step":"tool","role":{"side":{"segment":"x_max"}}}]},{"between":[{"step":"tool","role":"start"},{"step":"tool","role":{"side":{"segment":"y_min"}}}]},{"between":[{"step":"tool","role":"start"},{"step":"tool","role":{"side":{"segment":"y_max"}}}]},{"between":[{"step":"tool","role":{"side":{"segment":"x_min"}}},{"step":"tool","role":{"side":{"segment":"y_min"}}}]},{"between":[{"step":"tool","role":{"side":{"segment":"x_max"}}},{"step":"tool","role":{"side":{"segment":"y_min"}}}]},{"between":[{"step":"tool","role":{"side":{"segment":"x_max"}}},{"step":"tool","role":{"side":{"segment":"y_max"}}}]},{"between":[{"step":"tool","role":{"side":{"segment":"x_min"}}},{"step":"tool","role":{"side":{"segment":"y_max"}}}]}]},{"id":"op","op":"shell","body":"round","thickness":"7.0"}]"#).unwrap();
    report("pocket-shell-7.0", pocket);
}
