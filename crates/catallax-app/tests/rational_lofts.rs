//! Recipe loft cases: exact laws, physical topology and application consumers.

use catallax_app::ApplicationBody;
use catallax_features::BuildError;
use catallax_measure::{Accuracy, Enclosure};
use catallax_mesh::MeshOptions;
use catallax_numbers::{Ball, Decider, Rational};
use catallax_recipe::{Recipe, Role};
use serde_json::{Value, json};
use std::collections::BTreeSet;

fn q(value: &str) -> Rational {
    Rational::parse(value).unwrap()
}
fn accuracy() -> Accuracy {
    Accuracy {
        relative: Rational::zero(),
        absolute: q("1e-6"),
    }
}
fn options() -> MeshOptions {
    MeshOptions {
        chord_tolerance: q("1e-2"),
        max_vertices: 200_000,
        ..Default::default()
    }
}

fn polygon(prefix: &str, points: &[(&str, &str)]) -> Value {
    json!(
        points
            .iter()
            .enumerate()
            .map(|(i, (x, y))| json!({"kind":"line","id":format!("{prefix}_{i}"),"to":[x,y]}))
            .collect::<Vec<_>>()
    )
}
fn square(prefix: &str, half: &str) -> Value {
    let minus = format!("-{half}");
    polygon(
        prefix,
        &[
            (half, &minus),
            (half, half),
            (&minus, half),
            (&minus, &minus),
        ],
    )
}
fn circle(id: &str, radius: &str) -> Value {
    json!([{"kind":"circle","id":id,"centre":["0","0"],"radius":radius}])
}
fn spline(prefix: &str, cubic: bool) -> Value {
    json!([
        {"kind":"bezier","id":format!("{prefix}_roof"),"controls":if cubic {json!([["0","4"],["4","4"]])} else {json!([["2","4"]])},"to":["4","0"]},
        {"kind":"line","id":format!("{prefix}_floor"),"to":["0","0"]}
    ])
}
fn definition(loops: Vec<Value>, heights: &[&str], shape: &str) -> Value {
    let mut steps = Vec::new();
    let mut sections = Vec::new();
    for (i, (loops, height)) in loops.into_iter().zip(heights).enumerate() {
        let start: Vec<_> = loops
            .as_array()
            .unwrap()
            .iter()
            .map(|lp| lp[0]["id"].clone())
            .collect();
        steps.push(json!({"id":format!("section{i}"),"op":"sketch","plane":{"rotation":["1","0","0","0"],"translation":["0","0",height]},"loops":loops}));
        sections.push(json!({"profile":format!("section{i}"),"start":start}));
    }
    steps.push(json!({"id":"loft","op":"loft","sections":sections,"shape":shape}));
    json!({"format":"catallax-recipe/5","name":"rational loft cases","steps":steps,"result":"loft"})
}
fn recipe(value: &Value) -> Recipe {
    Recipe::parse(&value.to_string()).unwrap()
}
fn build(value: &Value) -> ApplicationBody {
    catallax_app::build(&recipe(value), &options(), &mut Decider::default()).unwrap()
}
fn encloses(actual: &Enclosure, expected: &str) {
    assert!(
        actual.contains(&q(expected)),
        "{actual:?} excludes {expected}"
    );
    assert!(
        actual.width() <= accuracy().absolute,
        "unmet volume/centroid width: {actual:?}"
    );
}
fn encloses_pi(actual: &Enclosure, factor: &str) {
    let expected = Ball::pi(256) * Ball::from_rational(&q(factor), 256);
    assert!(
        actual.contains(&expected.lo()) && actual.contains(&expected.hi()),
        "{actual:?} excludes {factor} pi"
    );
    assert!(
        actual.width() <= accuracy().absolute,
        "unmet volume width: {actual:?}"
    );
}
fn picking_is_physical(app: &ApplicationBody) {
    let model = &app.built.model;
    assert!(model.check(app.built.result).is_empty());
    assert_eq!(
        app.display
            .value
            .faces
            .iter()
            .map(|f| f.face)
            .collect::<BTreeSet<_>>(),
        app.names.faces.keys().copied().collect()
    );
    assert_eq!(
        app.display
            .value
            .edges
            .iter()
            .map(|e| e.edge)
            .collect::<BTreeSet<_>>(),
        app.names.edges.keys().copied().collect()
    );
    for triangle in &app.display.value.triangles {
        assert!(app.names.faces.contains_key(&triangle.face));
    }
    for face in &app.display.value.faces {
        assert!(face.max_chord_error <= options().chord_tolerance);
    }
}

fn step_regions_are_physical(app: &ApplicationBody) {
    let mut bytes = Vec::new();
    let options = catallax_step::StepOptions::default();
    let report = catallax_step::write_step(
        &app.built.model,
        &[app.built.result],
        &options,
        &mut Decider::default(),
        &mut bytes,
    )
    .unwrap()
    .value;
    assert!(report.max_deviation <= options.curve_tolerance);
    let parsed = catallax_import::read_step(&bytes).unwrap();
    assert_eq!(
        parsed
            .solids
            .iter()
            .map(|solid| solid.faces.len())
            .sum::<usize>(),
        report.faces
    );
    // The importer keys faces by #entity id, not their ADVANCED_FACE label.
    let text = String::from_utf8(bytes).unwrap();
    let file_faces: BTreeSet<_> = text
        .split("ADVANCED_FACE")
        .skip(1)
        .map(|tail| {
            tail.trim_start()
                .strip_prefix('(')
                .unwrap()
                .trim_start()
                .strip_prefix('\'')
                .unwrap()
                .split('\'')
                .next()
                .unwrap()
                .to_owned()
        })
        .collect();
    assert_eq!(file_faces.len(), report.faces);
    assert_eq!(report.face_map.len(), report.faces);
    assert_eq!(
        report
            .face_map
            .iter()
            .map(|region| region.file_region.clone())
            .collect::<BTreeSet<_>>(),
        file_faces
    );
    assert_eq!(
        report
            .face_map
            .iter()
            .map(|region| region.face)
            .collect::<BTreeSet<_>>(),
        app.names.faces.keys().copied().collect()
    );
    for region in &report.face_map {
        if let Some(domain) = &region.file_domain {
            assert!(domain.iter().all(|[lo, hi]| lo < hi));
        }
    }
}

#[test]
fn two_section_ruled_and_smooth_frustums_have_exact_mass_and_physical_topology() {
    for shape in ["ruled", "smooth"] {
        let app = build(&definition(
            vec![json!([square("a", "1")]), json!([square("b", "2")])],
            &["0", "3"],
            shape,
        ));
        picking_is_physical(&app);
        assert_eq!(
            (
                app.names.faces.len(),
                app.names.edges.len(),
                app.names.vertices.len()
            ),
            (6, 12, 8)
        );
        let mass = app
            .mass_properties(&accuracy(), &mut Decider::default())
            .unwrap();
        encloses(&mass.value.volume, "28");
        let center = mass.value.centroid.unwrap();
        encloses(&center[0], "0");
        encloses(&center[1], "0");
        encloses(&center[2], "51/28");
    }
}

fn circles(radii: &[&str], heights: &[&str]) -> Value {
    let loops = radii
        .iter()
        .enumerate()
        .map(|(i, radius)| json!([circle(&format!("c{i}"), radius)]))
        .collect();
    definition(loops, heights, "smooth")
}
/// Concentric circle sections give a solid of revolution. The natural spline
/// is linear in its station data, so section `v` is the circle of radius
/// `r(v)` at height `z(v)`, both natural cubics through the authored values.
/// The volume is `pi` times the integral of `r^2 z'`, which is positive here.
fn circular_loft_has_exact_mass(value: &Value, volume: &str, height: &str) {
    // The application entry applies its 100M allowance and reports
    // `ResourceLimit` when it is exhausted.
    let app = build(value);
    picking_is_physical(&app);
    assert_eq!(
        (
            app.names.faces.len(),
            app.names.edges.len(),
            app.names.vertices.len()
        ),
        (3, 2, 0)
    );
    let mass = app
        .mass_properties(&accuracy(), &mut Decider::default())
        .unwrap();
    encloses_pi(&mass.value.volume, volume);
    let center = mass.value.centroid.unwrap();
    encloses(&center[0], "0");
    encloses(&center[1], "0");
    encloses(&center[2], height);
    step_regions_are_physical(&app);
}

#[test]
fn two_circles_with_different_radii_build_inside_the_default_allowance() {
    circular_loft_has_exact_mass(&circles(&["1", "2"], &["0", "3"]), "7", "51/28");
}

#[test]
fn natural_three_square_loft_builds_inside_the_default_allowance() {
    let value = definition(
        vec![
            json!([square("a", "1")]),
            json!([square("b", "2")]),
            json!([square("c", "1")]),
        ],
        &["0", "3", "6"],
        "smooth",
    );
    let app = build(&value);
    picking_is_physical(&app);
    let retained = catallax_app::build_incremental_without_display(
        &recipe(&value),
        None,
        &mut Decider::default(),
    )
    .unwrap();
    let (display, work) = catallax_numbers::with_operation_budget(20_000_000, || {
        retained.display(&options(), &mut Decider::default())
    });
    assert!(!work.exhausted, "retained display work: {work:?}");
    assert_eq!(display.unwrap().value, app.display.value);
    assert_eq!(
        (
            app.names.faces.len(),
            app.names.edges.len(),
            app.names.vertices.len()
        ),
        (6, 12, 8)
    );
    let (mass, work) = catallax_numbers::with_operation_budget(20_000_000, || {
        app.mass_properties(&accuracy(), &mut Decider::default())
    });
    assert!(!work.exhausted, "mass work: {work:?}");
    let mass = mass.unwrap();
    encloses(&mass.value.volume, "2298/35");
    let center = mass.value.centroid.unwrap();
    encloses(&center[0], "0");
    encloses(&center[1], "0");
    encloses(&center[2], "3");
}

#[test]
fn natural_three_circle_loft_builds_inside_the_default_allowance() {
    // The saved public recipe: radii 1, 2, 1 at heights 0, 1, 2.
    let saved: Value = serde_json::from_str(include_str!(
        "../../catallax-features/tests/fixtures/loft-natural-circles.json"
    ))
    .unwrap();
    circular_loft_has_exact_mass(&saved, "383/70", "1");
}

#[test]
fn unequally_spaced_natural_circles_build_inside_the_default_allowance() {
    // Uniform integer station spacing is retained: the stations are unevenly
    // placed in space, and no chord-length interpolation is substituted.
    circular_loft_has_exact_mass(
        &circles(&["1", "2", "1"], &["0", "2", "5"]),
        "383/28",
        "43411/18384",
    );
}

#[test]
fn quadratic_and_cubic_profiles_keep_exact_volume_and_area_centroid() {
    for (cubic, volume, y) in [(false, "16", "4/5"), (true, "144/5", "9/7")] {
        let app = build(&definition(
            vec![json!([spline("a", cubic)]), json!([spline("b", cubic)])],
            &["0", "3"],
            "ruled",
        ));
        picking_is_physical(&app);
        step_regions_are_physical(&app);
        assert_eq!(
            (
                app.names.faces.len(),
                app.names.edges.len(),
                app.names.vertices.len()
            ),
            (4, 6, 4)
        );
        let mass = app
            .mass_properties(&accuracy(), &mut Decider::default())
            .unwrap();
        encloses(&mass.value.volume, volume);
        let center = mass.value.centroid.unwrap();
        encloses(&center[0], "2");
        encloses(&center[1], y);
        encloses(&center[2], "3/2");
    }
}

#[test]
fn warm_spline_face_keeps_the_operation_budget_refusal() {
    let app = build(&definition(
        vec![json!([spline("a", false)]), json!([spline("b", false)])],
        &["0", "3"],
        "ruled",
    ));
    let model = &app.built.model;
    let face = model
        .faces_of_body(app.built.result)
        .into_iter()
        .find(|&face| {
            matches!(
                model.geom().surface(model.face(face).surface),
                catallax_shapes::Surface::BSpline(_)
            )
        })
        .unwrap();
    let measure = |cap, deadline| {
        let mut dec = Decider::default();
        dec.set_deadline(deadline);
        catallax_numbers::with_operation_budget(cap, || {
            catallax_measure::face_area(model, face, &accuracy(), &mut dec)
        })
    };
    let warm = measure(u64::MAX, None).0.unwrap();
    // A deadline disables contribution reuse but leaves the work cap in
    // force. Set it well beyond any runtime for this test.
    let deadline = Some(std::time::Instant::now() + std::time::Duration::from_secs(3600));
    let (cold, work) = measure(u64::MAX, deadline);
    assert_eq!(warm.value, cold.unwrap().value);
    let cap = work.used - 1;
    let (cold, cold_work) = measure(cap, deadline);
    let (warm, warm_work) = measure(cap, None);
    assert!(cold_work.exhausted && warm_work.exhausted);
    assert_eq!(warm.unwrap_err().code, cold.unwrap_err().code);
    assert_eq!(warm_work.used, cold_work.used);
}

#[test]
fn later_segment_splits_add_no_names_edges_or_vertices() {
    let top = polygon(
        "b",
        &[
            ("0", "-1"),
            ("1", "-1"),
            ("1", "0"),
            ("1", "1"),
            ("0", "1"),
            ("-1", "1"),
            ("-1", "0"),
            ("-1", "-1"),
        ],
    );
    let app = build(&definition(
        vec![json!([square("a", "1")]), json!([top])],
        &["0", "2"],
        "ruled",
    ));
    picking_is_physical(&app);
    assert_eq!(
        (
            app.names.faces.len(),
            app.names.edges.len(),
            app.names.vertices.len()
        ),
        (6, 12, 8)
    );
    let side_ids: BTreeSet<_> = app
        .names
        .faces
        .values()
        .flatten()
        .filter_map(|o| match &o.role {
            Role::Side { segment, .. } => Some(segment.as_str()),
            _ => None,
        })
        .collect();
    assert_eq!(side_ids, BTreeSet::from(["a_0", "a_1", "a_2", "a_3"]));
    encloses(
        &catallax_measure::volume(
            &app.built.model,
            app.built.result,
            &accuracy(),
            &mut Decider::default(),
        )
        .unwrap()
        .value,
        "8",
    );
}

#[test]
fn first_section_collinear_ids_survive_on_maximal_logical_faces() {
    let bottom = polygon(
        "a",
        &[
            ("0", "-1"),
            ("1", "-1"),
            ("1", "0"),
            ("1", "1"),
            ("0", "1"),
            ("-1", "1"),
            ("-1", "0"),
            ("-1", "-1"),
        ],
    );
    let app = build(&definition(
        vec![json!([bottom]), json!([square("b", "1")])],
        &["0", "2"],
        "smooth",
    ));
    assert_eq!(
        (
            app.names.faces.len(),
            app.names.edges.len(),
            app.names.vertices.len()
        ),
        (6, 12, 8)
    );
    let side_sets: Vec<_> = app
        .names
        .faces
        .values()
        .filter(|origins| origins.iter().any(|o| matches!(o.role, Role::Side { .. })))
        .collect();
    assert_eq!(
        side_sets
            .iter()
            .map(|origins| origins.len())
            .collect::<Vec<_>>(),
        vec![2, 2, 2, 2]
    );
    let ids: BTreeSet<_> = side_sets
        .into_iter()
        .flatten()
        .filter_map(|o| match &o.role {
            Role::Side { segment, .. } => Some(segment.as_str()),
            _ => None,
        })
        .collect();
    assert_eq!(
        ids,
        BTreeSet::from(["a_0", "a_1", "a_2", "a_3", "a_4", "a_5", "a_6", "a_7"])
    );
}

#[test]
fn nonaffine_parallel_sections_use_a_whole_polar_embedding_proof() {
    let top = polygon("b", &[("1", "0"), ("0", "2"), ("-2", "0"), ("0", "-1")]);
    let app = build(&definition(
        vec![json!([square("a", "1")]), json!([top])],
        &["0", "2"],
        "ruled",
    ));
    picking_is_physical(&app);
    encloses(
        &catallax_measure::volume(
            &app.built.model,
            app.built.result,
            &accuracy(),
            &mut Decider::default(),
        )
        .unwrap()
        .value,
        "23/3",
    );
}

#[test]
fn nonparallel_affine_sections_keep_the_spatial_volume_map() {
    let mut value = definition(
        vec![json!([square("a", "1")]), json!([square("b", "1")])],
        &["0", "4"],
        "ruled",
    );
    value["steps"][1]["plane"]["rotation"] = json!(["1", "0", "1/10", "0"]);
    let app = build(&value);
    picking_is_physical(&app);
    encloses(
        &catallax_measure::volume(
            &app.built.model,
            app.built.result,
            &accuracy(),
            &mut Decider::default(),
        )
        .unwrap()
        .value,
        "1600/101",
    );
}

#[test]
fn nested_holes_and_islands_remain_separate_material_lumps() {
    let app = build(&definition(
        vec![
            json!([
                circle("a_outer", "4"),
                circle("a_hole", "2"),
                circle("a_island", "1")
            ]),
            json!([
                circle("b_outer", "4"),
                circle("b_hole", "2"),
                circle("b_island", "1")
            ]),
        ],
        &["0", "3"],
        "ruled",
    ));
    picking_is_physical(&app);
    assert_eq!(app.built.model.body(app.built.result).lumps.len(), 2);
    assert_eq!(
        (
            app.names.faces.len(),
            app.names.edges.len(),
            app.names.vertices.len()
        ),
        (7, 6, 0)
    );
    encloses_pi(
        &catallax_measure::volume(
            &app.built.model,
            app.built.result,
            &accuracy(),
            &mut Decider::default(),
        )
        .unwrap()
        .value,
        "39",
    );
}

#[test]
fn coplanar_sections_regularize_to_empty_without_sheet_handles() {
    let app = build(&definition(
        vec![json!([square("a", "1")]), json!([square("b", "2")])],
        &["0", "0"],
        "ruled",
    ));
    assert_eq!(
        app.built.model.body(app.built.result).kind,
        catallax_topology::BodyKind::Empty
    );
    assert_eq!(
        (
            app.names.faces.len(),
            app.names.edges.len(),
            app.names.vertices.len()
        ),
        (0, 0, 0)
    );
    encloses(
        &catallax_measure::volume(
            &app.built.model,
            app.built.result,
            &accuracy(),
            &mut Decider::default(),
        )
        .unwrap()
        .value,
        "0",
    );
}

#[test]
fn reversed_correspondence_is_a_typed_refusal_not_a_twisted_approximation() {
    let top = polygon("b", &[("-1", "1"), ("1", "1"), ("1", "-1"), ("-1", "-1")]);
    let value = definition(
        vec![json!([square("a", "1")]), json!([top])],
        &["0", "2"],
        "ruled",
    );
    let error =
        catallax_app::build(&recipe(&value), &options(), &mut Decider::default()).unwrap_err();
    assert!(
        matches!(error, catallax_app::Error::Build(BuildError::Geometry { refusal, .. }) if refusal.code == "loft.admissibility-unproven")
    );
}

#[test]
fn legacy_arc_length_lofts_are_not_reinterpreted_as_rational_charts() {
    let mut value = definition(
        vec![json!([square("a", "1")]), json!([square("b", "1")])],
        &["0", "2"],
        "ruled",
    );
    value["format"] = json!("catallax-recipe/3");
    let error =
        catallax_app::build(&recipe(&value), &options(), &mut Decider::default()).unwrap_err();
    assert!(
        matches!(error, catallax_app::Error::Build(BuildError::Geometry { refusal, .. }) if refusal.code == "loft.legacy-parameterization")
    );
}

#[test]
fn three_section_smooth_rendering_keeps_the_definition_and_shared_allowance() {
    let definition = recipe(&definition(
        vec![
            json!([square("a", "1")]),
            json!([square("b", "2")]),
            json!([square("c", "1")]),
        ],
        &["0", "3", "6"],
        "smooth",
    ));
    let mut first = None;
    for workers in [1, 2, 4] {
        catallax_numbers::set_threads(std::num::NonZeroUsize::new(workers));
        let (app, work) = catallax_numbers::with_operation_budget(20_000_000, || {
            catallax_app::build_incremental_with_display_result(
                &definition,
                None,
                &options(),
                &mut Decider::default(),
            )
        });
        assert!(!work.exhausted, "{work:?}");
        let app = app.unwrap();
        let (kind, mesh) = match app.display {
            catallax_numbers::OperationResult::Proven(answer) => ("proved", answer.value),
            catallax_numbers::OperationResult::Bounded(answer) => {
                assert_eq!(answer.evidence().rule().case_kind, "spline display mesh");
                assert_eq!(answer.evidence().level(), &q("1/100"));
                assert_eq!(
                    answer.evidence().measured(),
                    &answer.value().measurement.maximum_deviation
                );
                assert!(answer.evidence().measured() <= &q("1/100"));
                assert_eq!(
                    answer.evidence().definition().revision,
                    serde_json::to_string(&definition).unwrap()
                );
                ("bounded", answer.value().clone())
            }
            catallax_numbers::OperationResult::Refused(error) => panic!("{error:?}"),
        };
        assert_eq!(mesh.measurement.covered_faces, 6);
        assert_eq!(app.checkpoint.built().recipe(), &definition);
        assert_eq!(
            mesh.geometry
                .faces
                .iter()
                .map(|f| f.face)
                .collect::<BTreeSet<_>>(),
            app.names.faces.keys().copied().collect()
        );
        let mut uses = std::collections::BTreeMap::<_, Vec<_>>::new();
        for triangle in &mesh.geometry.triangles {
            for i in 0..3 {
                let a = triangle.vertices[i];
                let b = triangle.vertices[(i + 1) % 3];
                uses.entry((a.min(b), a.max(b))).or_default().push(a < b);
            }
        }
        assert!(uses.values().all(|v| v.len() == 2 && v[0] != v[1]));
        eprintln!(
            "smooth {kind} rendering work {}, vertices {}",
            work.used,
            mesh.geometry.positions.len()
        );
        let record = (kind, mesh, work.used);
        if let Some(previous) = &first {
            assert_eq!(previous, &record, "{workers} workers");
        } else {
            first = Some(record);
        }
    }
    catallax_numbers::set_threads(None);
}

#[test]
fn rendering_preserves_a_proved_circle_loft_and_its_full_allowance() {
    let definition = recipe(&circles(&["1", "2", "1"], &["0", "1", "4"]));
    let app =
        catallax_app::build_incremental_without_display(&definition, None, &mut Decider::default())
            .unwrap();
    let (old, old_work) = catallax_numbers::with_operation_budget(20_000_000, || {
        app.display(&options(), &mut Decider::default())
    });
    assert!(!old_work.exhausted, "{old_work:?}");
    let old = old.unwrap();
    let (new, new_work) = catallax_numbers::with_operation_budget(20_000_000, || {
        app.display_result(&options(), &mut Decider::default())
    });
    assert!(!new_work.exhausted, "{new_work:?}");
    let catallax_numbers::OperationResult::Proven(new) = new.unwrap() else {
        panic!("an existing proved loft keeps its full proof allowance");
    };
    assert_eq!(new.value.geometry.positions, old.value.positions);
    assert_eq!(new.value.geometry.triangles, old.value.triangles);
    assert_eq!(new.marks, old.marks);
    assert_eq!(
        new.value
            .geometry
            .edges
            .iter()
            .map(|e| (e.edge, e.vertices.clone()))
            .collect::<Vec<_>>(),
        old.value
            .edges
            .iter()
            .map(|e| (e.edge, e.vertices.clone()))
            .collect::<Vec<_>>()
    );
    eprintln!(
        "proved circle loft work old {}, rendering {}",
        old_work.used, new_work.used
    );
}

/// One loop: the ellipse of semi-axes `a` and `ratio a` about the origin.
fn ellipse(id: &str, a: &str, ratio: &str) -> Value {
    json!([[{"kind":"ellipse","id":id,"centre":["0","0"],"axis":[a,"0"],"ratio":ratio}]])
}

/// The natural cubic through `values` at stations 0, 1, 2, ..., at `s`.
fn natural(values: &[f64], s: f64) -> f64 {
    if let [first, second] = values {
        return first + (second - first) * s;
    }
    let [a, b, c] = values else {
        panic!("two or three stations")
    };
    // The second derivative is zero at both ends and this at the middle.
    let middle = 1.5 * (a - 2.0 * b + c);
    let (left, right, t, m) = if s <= 1.0 {
        (a, b, s, [0.0, middle])
    } else {
        (b, c, s - 1.0, [middle, 0.0])
    };
    (1.0 - t) * left
        + t * right
        + ((1.0 - t).powi(3) - (1.0 - t)) * m[0] / 6.0
        + (t.powi(3) - t) * m[1] / 6.0
}

/// Volume, centroid height and centroidal inertia diagonal of a loft whose
/// section at station `s` is the ellipse of semi-axes `a(s)` and `b(s)`
/// at height `step s`, by Simpson's rule on the section integrals: area
/// `pi a b`, `x^2` moment `pi a^3 b / 4` and `y^2` moment `pi a b^3 / 4`.
fn elliptic_loft_mass(a: &[f64], b: &[f64], step: f64) -> (f64, f64, [f64; 3]) {
    let stations = (a.len() - 1) as f64;
    let n = 2000;
    let h = stations / f64::from(n);
    let mut sums = [0.0; 5];
    for i in 0..=n {
        let s = h * f64::from(i);
        let weight = if i == 0 || i == n {
            1.0
        } else if i % 2 == 1 {
            4.0
        } else {
            2.0
        };
        let (a, b, z) = (natural(a, s), natural(b, s), step * s);
        let pi = std::f64::consts::PI;
        let values = [
            pi * a * b,
            pi * a * b * z,
            pi * a.powi(3) * b / 4.0,
            pi * a * b.powi(3) / 4.0,
            pi * a * b * z * z,
        ];
        for (sum, value) in sums.iter_mut().zip(values) {
            *sum += weight * value * step;
        }
    }
    let [volume, first, xx, yy, zz] = sums.map(|sum| sum * h / 3.0);
    let height = first / volume;
    let zz = zz - volume * height * height;
    (volume, height, [yy + zz, xx + zz, xx + yy])
}

fn holds(actual: &Enclosure, expected: f64, what: &str) {
    let slack = 1e-9 * expected.abs().max(1.0);
    assert!(
        actual.lo.to_f64_nearest() - slack <= expected
            && expected <= actual.hi.to_f64_nearest() + slack,
        "{what}: {actual:?} excludes {expected}"
    );
}

/// SolidDraft measures a part at the default accuracy. Ruled and smooth lofts
/// of ellipses ran past the 100M allowance on main, and the similar ellipses
/// took about four and a half minutes without one. Their side faces' weights
/// do not vary along the travel, so each moment integrates exactly along it.
#[test]
fn elliptic_lofts_measure_inside_the_default_allowance() {
    let cases = [
        (
            "similar ellipses",
            definition(
                vec![ellipse("a", "4", "1/2"), ellipse("b", "2", "1/2")],
                &["0", "10"],
                "ruled",
            ),
            vec![4.0, 2.0],
            vec![2.0, 1.0],
            10.0,
        ),
        (
            "ellipses of different ratios",
            definition(
                vec![ellipse("a", "4", "1/2"), ellipse("b", "3", "2/3")],
                &["0", "10"],
                "ruled",
            ),
            vec![4.0, 3.0],
            vec![2.0, 2.0],
            10.0,
        ),
        (
            "three ellipses, smooth",
            definition(
                vec![
                    ellipse("a", "4", "1/2"),
                    ellipse("b", "6", "1/2"),
                    ellipse("c", "3", "2/3"),
                ],
                &["0", "10", "20"],
                "smooth",
            ),
            vec![4.0, 6.0, 3.0],
            vec![2.0, 3.0, 2.0],
            10.0,
        ),
    ];
    for (name, mut value, a, b, step) in cases {
        value["format"] = json!("catallax-recipe/6");
        let app = build(&value);
        let (mass, work) = catallax_numbers::with_operation_budget(100_000_000, || {
            app.mass_properties(&Accuracy::default(), &mut Decider::default())
        });
        assert!(!work.exhausted, "{name}: {work:?}");
        println!("{name}: mass work {}", work.used);
        let mass = mass.unwrap().value;
        let (volume, height, inertia) = elliptic_loft_mass(&a, &b, step);
        holds(&mass.volume, volume, name);
        let center = mass.centroid.unwrap();
        holds(&center[0], 0.0, name);
        holds(&center[1], 0.0, name);
        holds(&center[2], height, name);
        let tensor = mass.inertia.unwrap();
        for (i, expected) in inertia.into_iter().enumerate() {
            holds(&tensor[i][i], expected, name);
            for j in 0..3 {
                if j != i {
                    holds(&tensor[i][j], 0.0, name);
                }
            }
        }
    }
}
