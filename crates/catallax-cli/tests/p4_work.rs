//! The complete P4 export stays exact and well within the work limit.
use catallax_cli::verification::{Request, answer};

#[test]
fn the_shelled_tray_is_exact_within_a_small_share_of_the_allowance() {
    let out = std::env::temp_dir().join(format!("catallax-p4-work-{}", std::process::id()));
    let response = answer(&Request {
        format: "catallax-request/1".into(),
        source: "recipe".into(),
        problem: serde_json::from_str(include_str!("../../../parts/P4-shelled-tray.json")).unwrap(),
        out: out.clone(),
        max_work: 100_000_000,
    })
    .unwrap();
    let bytes = std::fs::read(out.join("answer.step")).unwrap();
    std::fs::remove_dir_all(out).unwrap();
    assert_eq!(response["manifest"]["status"], "answered");
    assert_eq!(response["manifest"]["exact"], true);
    assert!(!response["work"]["exhausted"].as_bool().unwrap());
    assert!(response["work"]["used"].as_u64().unwrap() <= 5_000_000);
    assert!(bytes.starts_with(b"ISO-10303-21"));
}
