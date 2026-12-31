//! Round trips of the import wire types.

use catallax_import::*;

#[test]
fn refusals_use_tagged_json() {
    let refusal = serde_json::to_string(&ImportRefusal::Unsupported {
        entity: "#40".into(),
        type_name: "B_SPLINE_SURFACE_WITH_KNOTS".into(),
        refusal: None,
    })
    .unwrap();
    assert!(refusal.starts_with(r#"{"code":"unsupported""#));
}
