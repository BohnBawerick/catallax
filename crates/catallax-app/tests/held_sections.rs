//! Sections of bodies that are exact only within a tolerance.

use catallax_app::queries::{SectionPlane, SectionSource, section_solid};
use catallax_import::sha256_hex;
use catallax_import::tolerant::opened::open_step;
use catallax_numbers::{Decider, Rational};
use catallax_recipe::StepId;
use catallax_shapes::{RPoint3, RVector3, Surface};

/// A block of side 4 with the three edges at one corner rounded at 1, as it opens from a
/// file: exact only within a tolerance.
const ROUNDED: &str =
    include_str!("../../catallax-import/tests/fixtures/rounded-corner-face-turned.step");

#[test]
fn a_section_of_an_opened_part_is_closed_and_its_cap_has_the_area_of_the_cut() {
    let dec = &mut Decider::default();
    let step = StepId::new("part").unwrap();
    // The same shell, declared a solid.
    let shell = ROUNDED
        .split("SHELL_BASED_SURFACE_MODEL('rounded corner',(")
        .nth(1)
        .and_then(|rest| rest.split(')').next())
        .unwrap();
    let source = ROUNDED
        .replace(
            &format!("SHELL_BASED_SURFACE_MODEL('rounded corner',({shell}))"),
            &format!("MANIFOLD_SOLID_BREP('rounded corner',{shell})"),
        )
        .replace(
            "MANIFOLD_SURFACE_SHAPE_REPRESENTATION",
            "ADVANCED_BREP_SHAPE_REPRESENTATION",
        );
    let sha = sha256_hex(source.as_bytes());
    let opened = open_step(source.as_bytes(), &sha, &step, Default::default(), dec).unwrap();
    let part = opened.solid(0, dec).unwrap();
    assert!(part.model.largest_tolerance(part.body).is_some());
    let half = Rational::from_i64(2);
    let plane = SectionPlane {
        origin: RPoint3::new(0.into(), 0.into(), half),
        normal: RVector3::new(0.into(), 0.into(), 1.into()),
    };
    let cut = section_solid(&part.model, part.body, &plane, dec)
        .unwrap()
        .value;
    assert!(cut.model.check(cut.body).is_empty());
    let caps: Vec<_> = (cut.face_sources.iter())
        .filter(|(_, sources)| sources.iter().any(|s| matches!(s, SectionSource::Cap(_))))
        .map(|(face, _)| *face)
        .collect();
    assert_eq!(caps.len(), 1);
    assert!(matches!(
        cut.model.geom().surface(cut.model.face(caps[0]).surface),
        Surface::Plane(_)
    ));
    // At half height only the upright round cuts the square.
    let truth = 16.0 - (1.0 - std::f64::consts::PI / 4.0);
    let weight = catallax_measure::weigh::weigh_body(
        &cut.model,
        cut.body,
        catallax_measure::weigh::WITHIN,
        dec,
    )
    .unwrap();
    let faces = cut.model.faces_of_body(cut.body);
    let place = faces.iter().position(|&face| face == caps[0]).unwrap();
    let area = weight.faces[place].area.value;
    assert!((area - truth).abs() < 1e-4, "{area} {truth}");
    // Every face but the cap is part of a face of the body.
    for (face, sources) in &cut.face_sources {
        assert!(!sources.is_empty(), "{face:?}");
    }
    assert!(cut.face_sources.len() >= 7);
}
