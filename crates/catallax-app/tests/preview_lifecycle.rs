//! Preview delivery, revision identity and conserved deferred work.
use catallax_app::{
    Error,
    lifecycle::{Controller, ResolvedSelection, Status, WorkAllocation},
};
use catallax_mesh::{MeshOptions, PreviewOptions};
use catallax_numbers::{Decider, current_operation_work, with_operation_budget};
use catallax_recipe::Recipe;
use serde_json::json;

fn recipe(width: u32) -> Recipe {
    catallax_app::soliddraft::convert(&json!({
        "format":"soliddraft-recipe/1", "name":"edit", "steps":[
            {"id":"profile","op":"profile","plane":"XY","rectangle":{"center":[0,0],"width":width,"height":2}},
            {"id":"body","op":"extrude","profile":"profile","distance":3}
        ], "result":"body"
    }).to_string()).unwrap().recipe
}

/// A rod, whose drawing costs less the coarser it is. That of a block does not.
fn rod() -> Recipe {
    catallax_app::soliddraft::convert(
        &json!({
            "format":"soliddraft-recipe/1", "name":"rod", "steps":[
                {"id":"profile","op":"profile","plane":"XY","circle":{"center":[0,0],"radius":20}},
                {"id":"body","op":"extrude","profile":"profile","distance":3}
            ], "result":"body"
        })
        .to_string(),
    )
    .unwrap()
    .recipe
}

fn start(
    controller: &Controller,
    width: u32,
    allocation: WorkAllocation,
    proof: &MeshOptions,
) -> catallax_app::lifecycle::ProofJob {
    controller
        .begin()
        .preview(
            &recipe(width),
            &PreviewOptions::default(),
            proof,
            allocation,
            &mut Decider::default(),
        )
        .unwrap()
        .unwrap()
}

fn allocation() -> WorkAllocation {
    WorkAllocation::application(1_000_000).unwrap()
}

#[test]
fn preview_then_confirm_resolves_names_only_on_the_proven_result() {
    let controller = Controller::default();
    let job = start(&controller, 4, allocation(), &MeshOptions::default());
    let preview = controller.latest().unwrap();
    assert!(matches!(preview.status(), Status::Unproved));
    assert!(preview.work().proof.is_none());
    let display = preview.preview().brep().unwrap();
    let face = display.mesh.faces[0].face;
    let edge = display.mesh.edges[0].edge;
    let vertex = *display.names.vertices.keys().next().unwrap();
    let selections = [
        preview.select_face(face).unwrap(),
        preview.select_edge(edge).unwrap(),
        preview.select_vertex(vertex).unwrap(),
    ];
    assert!(
        selections
            .iter()
            .all(|pick| preview.resolve(pick).is_none())
    );
    let completed = job.prove(&mut Decider::default());
    // Computing proof does not publish an unexamined or queued completion.
    assert!(matches!(
        controller.latest().unwrap().status(),
        Status::Unproved
    ));
    assert!(completed.publish());
    let confirmed = controller.latest().unwrap();
    assert_eq!(confirmed.revision(), preview.revision());
    let Status::Confirmed(body) = confirmed.status() else {
        panic!("expected confirmed result")
    };
    assert_eq!(body.checkpoint.built().recipe(), &recipe(4));
    assert_eq!(body.names, display.names);
    assert_eq!(
        confirmed.resolve(&selections[0]),
        Some(ResolvedSelection::Faces(vec![face]))
    );
    assert_eq!(
        confirmed.resolve(&selections[1]),
        Some(ResolvedSelection::Edges(vec![edge]))
    );
    assert_eq!(
        confirmed.resolve(&selections[2]),
        Some(ResolvedSelection::Vertices(vec![vertex]))
    );
    assert!(!confirmed.work().proof.unwrap().exhausted);
    assert!(matches!(preview.status(), Status::Unproved));
}

#[test]
fn typed_proof_failure_marks_the_visible_edit_failed() {
    let controller = Controller::default();
    let job = start(
        &controller,
        4,
        WorkAllocation {
            preview: 1_000_000,
            proof: 0,
        },
        &MeshOptions::default(),
    );
    let before = controller.latest().unwrap();
    assert!(matches!(before.status(), Status::Unproved));
    assert!(job.prove(&mut Decider::default()).publish());
    let failed = controller.latest().unwrap();
    let Status::Failed(Error::Display(refusal)) = failed.status() else {
        panic!("typed numeric refusal required")
    };
    assert_eq!(refusal.code, "numbers.operation-budget");
    assert_eq!(failed.revision(), before.revision());
    assert_eq!(
        failed.preview().brep().unwrap().mesh,
        before.preview().brep().unwrap().mesh,
    );
    assert!(failed.work().proof.unwrap().exhausted);
    assert_eq!(failed.work().proof.unwrap().used, 0);
}

#[test]
fn late_success_and_failure_cannot_overwrite_a_newer_edit() {
    for fail in [false, true] {
        let controller = Controller::default();
        let mut caps = allocation();
        if fail {
            caps.proof = 0;
        }
        let old_job = start(&controller, 4, caps, &MeshOptions::default());
        let old = controller.latest().unwrap();
        let pick = old
            .select_face(old.preview().brep().unwrap().mesh.faces[0].face)
            .unwrap();
        let completion = old_job.prove(&mut Decider::default());
        let new_job = start(&controller, 8, allocation(), &MeshOptions::default());
        let new = controller.latest().unwrap();
        assert!(new.revision() > old.revision());
        assert!(!completion.publish());
        assert_eq!(controller.latest().unwrap().revision(), new.revision());
        assert!(matches!(
            controller.latest().unwrap().status(),
            Status::Unproved
        ));
        assert!(new_job.prove(&mut Decider::default()).publish());
        assert!(controller.latest().unwrap().resolve(&pick).is_none());
    }
}

#[test]
fn invalidation_precedes_construction_and_cancels_unstarted_proof() {
    let controller = Controller::default();
    let old_job = start(&controller, 4, allocation(), &MeshOptions::default());
    let next = controller.begin();
    assert!(controller.latest().is_none());
    assert!(!old_job.prove(&mut Decider::default()).publish());
    let invalid = PreviewOptions {
        max_vertices: 0,
        ..PreviewOptions::default()
    };
    assert!(
        next.preview(
            &recipe(8),
            &invalid,
            &MeshOptions::default(),
            allocation(),
            &mut Decider::default()
        )
        .is_err()
    );
    assert!(controller.latest().is_none());
}

#[test]
fn equal_revision_numbers_from_different_controllers_do_not_share_picks() {
    let first = Controller::default();
    let second = Controller::default();
    let first_job = start(&first, 4, allocation(), &MeshOptions::default());
    let first_preview = first.latest().unwrap();
    let pick = first_preview
        .select_face(first_preview.preview().brep().unwrap().mesh.faces[0].face)
        .unwrap();
    let second_job = start(&second, 4, allocation(), &MeshOptions::default());
    assert!(first_job.prove(&mut Decider::default()).publish());
    assert!(second_job.prove(&mut Decider::default()).publish());
    assert_eq!(
        first.latest().unwrap().revision(),
        second.latest().unwrap().revision()
    );
    assert!(first.latest().unwrap().resolve(&pick).is_some());
    assert!(second.latest().unwrap().resolve(&pick).is_none());
}

#[test]
fn caller_reserves_once_and_deferred_proof_cannot_take_a_fresh_allowance() {
    let controller = Controller::default();
    let caps = WorkAllocation {
        preview: 1_000_000,
        proof: 1_000_000,
    };
    let (job, work) = with_operation_budget(2_000_000, || {
        let job = start(&controller, 4, caps, &MeshOptions::default());
        assert_eq!(current_operation_work().used, 2_000_000);
        job
    });
    assert_eq!(work.used, 2_000_000);
    assert!(!work.exhausted);
    // This job already owns its reservation; the originating scope can end.
    assert!(job.prove(&mut Decider::default()).publish());
    let report = controller.latest().unwrap().work();
    assert!(report.preview.used <= caps.preview);
    assert!(report.proof.unwrap().used <= caps.proof);
    assert!(!report.proof.unwrap().exhausted);
    let (_, duplicate) = with_operation_budget(2_000_000, || {
        let controller = Controller::default();
        let _job = start(&controller, 4, caps, &MeshOptions::default());
        let second = Controller::default().begin().preview(
            &recipe(4),
            &PreviewOptions::default(),
            &MeshOptions::default(),
            caps,
            &mut Decider::default(),
        );
        assert!(
            matches!(second, Err(Error::Allocation(refusal)) if refusal.code == "numbers.operation-budget")
        );
    });
    assert_eq!(duplicate.used, 2_000_000);
    assert!(duplicate.exhausted);
}

#[test]
fn short_preview_coarsens_but_short_proof_fails_without_borrowing() {
    let controller = Controller::default();
    let job = start(&controller, 4, allocation(), &MeshOptions::default());
    assert!(job.prove(&mut Decider::default()).publish());
    let report = controller.latest().unwrap().work();
    let caps = WorkAllocation {
        preview: report.preview.used,
        proof: report.proof.unwrap().used,
    };
    let exact = Controller::default();
    let job = start(&exact, 4, caps, &MeshOptions::default());
    assert!(job.prove(&mut Decider::default()).publish());
    assert!(matches!(
        exact.latest().unwrap().status(),
        Status::Confirmed(_)
    ));
    let short = Controller::default();
    let job = start(
        &short,
        4,
        WorkAllocation {
            proof: caps.proof - 1,
            ..allocation()
        },
        &MeshOptions::default(),
    );
    assert!(job.prove(&mut Decider::default()).publish());
    assert!(matches!(
        short.latest().unwrap().status(),
        Status::Failed(_)
    ));
    let drawn = |preview: u64| {
        let controller = Controller::default();
        let answer = controller.begin().preview(
            &rod(),
            &PreviewOptions::default(),
            &MeshOptions::default(),
            WorkAllocation {
                preview,
                proof: 19_000_000,
            },
            &mut Decider::default(),
        );
        assert!(answer.unwrap().is_some());
        controller.latest().unwrap()
    };
    let whole = drawn(allocation().preview).work().preview.used;
    let preview = drawn(whole - 1);
    assert!(matches!(preview.status(), Status::Unproved));
    assert!(!preview.preview().brep().unwrap().mesh.triangles.is_empty());
    assert!(preview.work().preview.used < whole);
}

#[test]
fn zero_caller_allowance_and_overflow_never_publish() {
    for caps in [
        allocation(),
        WorkAllocation {
            preview: u64::MAX,
            proof: 1,
        },
    ] {
        let controller = Controller::default();
        let (answer, work) = with_operation_budget(0, || {
            controller.begin().preview(
                &recipe(4),
                &PreviewOptions::default(),
                &MeshOptions::default(),
                caps,
                &mut Decider::default(),
            )
        });
        assert!(matches!(answer, Err(Error::Allocation(_))));
        assert_eq!(work.used, 0);
        assert!(controller.latest().is_none());
    }
}

#[test]
fn proof_refusal_keeps_the_current_preview_but_cannot_export_it() {
    let controller = Controller::default();
    let first = start(&controller, 4, allocation(), &MeshOptions::default());
    assert!(first.prove(&mut Decider::default()).publish());
    let proved = controller.displayed().unwrap();
    assert_eq!(
        controller.confirmed().unwrap().checkpoint.built().recipe(),
        &recipe(4)
    );

    let failing = start(
        &controller,
        8,
        WorkAllocation {
            preview: 1_000_000,
            proof: 0,
        },
        &MeshOptions::default(),
    );
    let before = controller.displayed().unwrap();
    let requested = before.revision();
    assert!(controller.confirmed().is_none());
    assert!(failing.prove(&mut Decider::default()).publish());
    let displayed = controller.displayed().unwrap();
    assert!(matches!(
        displayed.status(),
        Status::Failed(Error::Display(_))
    ));
    assert_eq!(displayed.revision(), requested);
    assert_eq!(
        displayed.preview().brep().unwrap().mesh,
        before.preview().brep().unwrap().mesh
    );
    assert!(controller.confirmed().is_none());

    let restored = controller.cancel().unwrap();
    assert_eq!(restored.revision(), proved.revision());
    assert_eq!(
        controller.confirmed().unwrap().checkpoint.built().recipe(),
        &recipe(4)
    );
}

#[test]
fn proof_reuses_the_last_confirmed_faces_not_a_failed_edit() {
    let controller = Controller::default();
    let options = MeshOptions::default();
    let prove = |width, caps| {
        assert!(
            start(&controller, width, caps, &options)
                .prove(&mut Decider::default())
                .publish()
        );
    };
    prove(4, allocation());
    let first = controller.confirmed().unwrap();
    prove(
        8,
        WorkAllocation {
            preview: allocation().preview,
            proof: 0,
        },
    );
    assert!(controller.confirmed().is_none());

    prove(4, allocation());
    let retained = controller.confirmed().unwrap();
    assert_eq!(retained.reused_faces(), first.display.value.faces.len());
    assert_eq!(retained.meshed_faces(), 0);
    assert_eq!(retained.display.value, first.display.value);
    assert_eq!(retained.display.marks, first.display.marks);

    let finer = MeshOptions {
        chord_tolerance: options.chord_tolerance.mul_pow2(-1),
        ..options
    };
    assert!(
        start(&controller, 4, allocation(), &finer)
            .prove(&mut Decider::default())
            .publish()
    );
    let refined = controller.confirmed().unwrap();
    assert_eq!(refined.reused_faces(), 0);
    assert_eq!(refined.meshed_faces(), first.display.value.faces.len());
}

#[test]
fn cancellation_rejects_queued_success_and_failure_without_losing_last_proof() {
    for fail in [false, true] {
        let controller = Controller::default();
        let first = start(&controller, 4, allocation(), &MeshOptions::default());
        assert!(first.prove(&mut Decider::default()).publish());
        let proved = controller.latest().unwrap();
        let mut caps = allocation();
        if fail {
            caps.proof = 0;
        }
        let pending = start(&controller, 8, caps, &MeshOptions::default());
        let completion = pending.prove(&mut Decider::default());
        assert_eq!(controller.cancel().unwrap().revision(), proved.revision());
        assert!(!completion.publish());
        assert_eq!(
            controller.confirmed().unwrap().checkpoint.built().recipe(),
            &recipe(4)
        );

        let next = controller.begin();
        assert!(controller.confirmed().is_none());
        assert_eq!(
            controller.displayed().unwrap().revision(),
            proved.revision()
        );
        drop(next);
        controller.cancel();
        let newest = start(&controller, 12, allocation(), &MeshOptions::default());
        assert!(newest.prove(&mut Decider::default()).publish());
        assert_eq!(
            controller.confirmed().unwrap().checkpoint.built().recipe(),
            &recipe(12)
        );
    }
    let empty = Controller::default();
    let unproved = start(&empty, 4, allocation(), &MeshOptions::default());
    assert!(empty.cancel().is_none());
    assert!(!unproved.prove(&mut Decider::default()).publish());
    assert!(empty.displayed().is_none());
    assert!(empty.confirmed().is_none());
}

#[test]
fn early_construction_delivers_edited_geometry_and_origins_before_exact_proof() {
    let controller = Controller::default();
    let mut input = recipe(4);
    let job = controller
        .begin()
        .construct(
            &input,
            &catallax_field::display::PreviewOptions::default(),
            &MeshOptions::default(),
            allocation(),
            &mut Decider::default(),
        )
        .unwrap()
        .unwrap();
    let pending = controller.latest().unwrap();
    let display = pending.preview().construction().unwrap();
    let bounds = display.mesh.positions.iter().fold(
        ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]),
        |(mut lo, mut hi), point| {
            for i in 0..3 {
                lo[i] = lo[i].min(point[i]);
                hi[i] = hi[i].max(point[i]);
            }
            (lo, hi)
        },
    );
    assert_eq!(bounds, ([-2.0, -1.0, 0.0], [2.0, 1.0, 3.0]));
    let origin = display.origins.values().next().unwrap();
    let selected = pending.select_origin(origin).unwrap();
    assert!(pending.resolve(&selected).is_none());
    assert!(controller.confirmed().is_none());
    input = recipe(12);
    assert!(job.prove(&mut Decider::default()).publish());
    let proved = controller.latest().unwrap();
    let Status::Confirmed(body) = proved.status() else {
        panic!("exact model must prove")
    };
    assert_eq!(body.checkpoint.built().recipe(), &recipe(4));
    assert_ne!(body.checkpoint.built().recipe(), &input);
    let expected = body
        .names
        .faces
        .iter()
        .filter_map(|(&face, origins)| origins.contains(origin).then_some(face))
        .collect::<Vec<_>>();
    assert_eq!(
        proved.resolve(&selected),
        Some(ResolvedSelection::Faces(expected))
    );
}

#[test]
fn incomplete_construction_preview_never_replaces_a_proved_shape() {
    let controller = Controller::default();
    let first = start(&controller, 4, allocation(), &MeshOptions::default());
    assert!(first.prove(&mut Decider::default()).publish());
    let proved = controller.latest().unwrap();
    let refused = controller.begin().construct(
        &recipe(8),
        &catallax_field::display::PreviewOptions {
            max_cells: 1,
            ..Default::default()
        },
        &MeshOptions::default(),
        allocation(),
        &mut Decider::default(),
    );
    assert!(matches!(
        refused,
        Err(Error::ConstructionPreview(refusal)) if refusal.code == "application.preview-incomplete"
    ));
    assert!(controller.latest().is_none());
    assert!(controller.confirmed().is_none());
    assert_eq!(
        controller.displayed().unwrap().revision(),
        proved.revision()
    );
}

fn progressive_options(first_paint_work: u64) -> catallax_app::ProgressiveOptions {
    catallax_app::ProgressiveOptions {
        first_paint_work,
        limits: Default::default(),
    }
}

fn cylinder_recipe() -> Recipe {
    use catallax_recipe::{Operation, Pose, Step, StepId};
    let id = StepId::new("cylinder").unwrap();
    Recipe::new(
        "refinement",
        vec![Step {
            id: id.clone(),
            op: Operation::Cylinder {
                radius: 2.into(),
                height: 5.into(),
                pose: Pose::identity(),
            },
        }],
        id,
    )
}

#[test]
fn progressive_construction_refines_the_same_unproved_revision_before_proof() {
    let controller = Controller::default();
    let recipe = cylinder_recipe();
    let job = controller
        .begin()
        .construct_progressive(
            &recipe,
            &progressive_options(400_000),
            &MeshOptions::default(),
            allocation(),
            &mut Decider::default(),
        )
        .unwrap()
        .unwrap();
    let first = controller.latest().unwrap();
    assert!(matches!(first.status(), Status::Unproved));
    assert_eq!(first.work().allocation.preview, allocation().preview);
    assert!(controller.confirmed().is_none());
    let job = job.refine(&mut Decider::default()).unwrap().unwrap();
    let fine = controller.latest().unwrap();
    assert_eq!(fine.revision(), first.revision());
    assert!(matches!(fine.status(), Status::Unproved));
    assert!(controller.confirmed().is_none());
    let first_mesh = &first.preview().construction().unwrap().mesh;
    let fine_mesh = &fine.preview().construction().unwrap().mesh;
    assert!(first_mesh.triangles.len() < fine_mesh.triangles.len());
    let expected =
        catallax_app::construction_preview(&recipe, &Default::default(), &mut Decider::default())
            .unwrap();
    assert_eq!(fine_mesh, &expected.mesh);
    assert!(fine.work().preview.used > first.work().preview.used);
    assert!(fine.work().preview.used <= allocation().preview);
    assert!(job.prove(&mut Decider::default()).publish());
    assert!(matches!(
        controller.latest().unwrap().status(),
        Status::Confirmed(_)
    ));
}

#[test]
fn late_refinement_cannot_replace_a_newer_edit() {
    let controller = Controller::default();
    let job = controller
        .begin()
        .construct_progressive(
            &recipe(4),
            &progressive_options(400_000),
            &MeshOptions::default(),
            allocation(),
            &mut Decider::default(),
        )
        .unwrap()
        .unwrap();
    let next = start(&controller, 8, allocation(), &MeshOptions::default());
    let revision = controller.latest().unwrap().revision();
    assert!(job.refine(&mut Decider::default()).unwrap().is_none());
    assert_eq!(controller.latest().unwrap().revision(), revision);
    assert!(next.prove(&mut Decider::default()).publish());
}

#[test]
fn progressive_work_is_reserved_once_and_refinement_cannot_reset_it() {
    let controller = Controller::default();
    let (answer, work) = with_operation_budget(catallax_app::DEFAULT_BUILD_WORK, || {
        controller.begin().construct_progressive(
            &recipe(4),
            &progressive_options(allocation().preview),
            &MeshOptions::default(),
            allocation(),
            &mut Decider::default(),
        )
    });
    assert!(!work.exhausted);
    assert_eq!(work.used, catallax_app::DEFAULT_BUILD_WORK);
    let error = match answer.unwrap().unwrap().refine(&mut Decider::default()) {
        Err(error) => error,
        Ok(_) => panic!("zero refinement cap must refuse"),
    };
    assert_eq!(error.code(), "numbers.operation-budget");
    assert!(matches!(
        controller.latest().unwrap().status(),
        Status::Failed(_)
    ));
    assert!(controller.confirmed().is_none());
}

#[test]
fn progressive_preview_obeys_the_enclosing_callers_allowance() {
    let controller = Controller::default();
    let (answer, work) = with_operation_budget(100, || {
        controller.begin().construct_progressive(
            &recipe(4),
            &progressive_options(400_000),
            &MeshOptions::default(),
            allocation(),
            &mut Decider::default(),
        )
    });
    assert!(work.exhausted);
    assert!(matches!(answer, Err(Error::Allocation(_))));
    assert!(controller.latest().is_none());
}

#[test]
fn invalid_first_paint_allocation_refuses_without_publishing() {
    let controller = Controller::default();
    let answer = controller.begin().construct_progressive(
        &recipe(4),
        &progressive_options(allocation().preview + 1),
        &MeshOptions::default(),
        allocation(),
        &mut Decider::default(),
    );
    assert!(matches!(answer, Err(Error::Allocation(_))));
    assert!(controller.latest().is_none());
}

#[test]
#[ignore = "shared-machine diagnostics, not an application qualification"]
fn progressive_target_diagnostics() {
    for (part, source) in [
        ("P1", include_str!("../../../parts/P1-bracket.json")),
        ("P2", include_str!("../../../parts/P2-collar.json")),
        ("P3", include_str!("../../../parts/P3-filleted-boss.json")),
        ("P4", include_str!("../../../parts/P4-shelled-tray.json")),
    ] {
        let recipe = Recipe::parse(source).unwrap();
        let controller = Controller::default();
        let start = std::time::Instant::now();
        let answer = controller.begin().construct_progressive(
            &recipe,
            &progressive_options(5_000_000),
            &MeshOptions::default(),
            WorkAllocation::application(10_000_000).unwrap(),
            &mut Decider::default(),
        );
        let mut row = json!({"part":part, "environment":"shared machine; informational only; unloaded machine not guaranteed",
            "total_cap":catallax_app::DEFAULT_BUILD_WORK, "preview_cap":10_000_000, "proof_cap":catallax_app::DEFAULT_BUILD_WORK - 10_000_000,
            "first_paint_ms":start.elapsed().as_secs_f64()*1000.0});
        match answer {
            Err(error) => {
                row["first_paint_refusal"] = json!(error.code());
            }
            Ok(None) => panic!("no competing revision"),
            Ok(Some(job)) => {
                let first = controller.latest().unwrap();
                assert!(matches!(first.status(), Status::Unproved));
                row["first_paint_work"] = json!(first.work().preview.used);
                row["first_paint_triangles"] =
                    json!(first.preview().construction().unwrap().mesh.triangles.len());
                let start = std::time::Instant::now();
                match job.refine(&mut Decider::default()) {
                    Err(error) => {
                        row["refinement_refusal"] = json!(error.code());
                    }
                    Ok(None) => panic!("no competing revision"),
                    Ok(Some(_proof)) => {
                        let fine = controller.latest().unwrap();
                        assert!(matches!(fine.status(), Status::Unproved));
                        row["refined_triangles"] =
                            json!(fine.preview().construction().unwrap().mesh.triangles.len());
                    }
                }
                row["refinement_ms"] = json!(start.elapsed().as_secs_f64() * 1000.0);
                row["preview_work"] = json!(controller.latest().unwrap().work().preview.used);
            }
        }
        assert!(controller.confirmed().is_none());
        println!("{row}");
    }
}

#[test]
fn target_budget_callers_reserve_explicit_preview_and_proof_caps() {
    let controller = Controller::default();
    let caps = WorkAllocation {
        preview: 10_000_000,
        proof: 10_000_000,
    };
    let (job, work) = with_operation_budget(catallax_app::TARGET_BUILD_WORK, || {
        start(&controller, 4, caps, &MeshOptions::default())
    });
    assert!(!work.exhausted);
    assert_eq!(work.used, catallax_app::TARGET_BUILD_WORK);
    assert!(job.prove(&mut Decider::default()).publish());
    let snapshot = controller.latest().unwrap();
    assert!(matches!(snapshot.status(), Status::Confirmed(_)));
    assert!(!snapshot.work().over_target());
    assert_eq!(snapshot.work().allocation.proof, 10_000_000);
}
