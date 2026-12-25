use super::*;
use crate::{
    geometry_source, sha256_hex,
    tolerant::{ToleranceOptions, opened::open_step},
};
use catallax_numbers::with_operation_budget;
use catallax_recipe::StepId;
use std::f64::consts::TAU;

use crate::incidence_features::common::{self, BoxFixture, box_step, r};

#[path = "../../../../tests/common/selected_ellipse.rs"]
mod selected_ellipse;
use selected_ellipse::{assert_selected_ellipse, selected_faces};

fn two_ellipses_and_box(box_in_middle: bool) -> String {
    fn shifted(records: &str, offset: u64) -> String {
        use std::fmt::Write;
        let mut result = String::new();
        for record in records.split('#').skip(1) {
            let digits = record.bytes().take_while(u8::is_ascii_digit).count();
            let (id, rest) = record.split_at(digits);
            write!(result, "#{}{rest}", id.parse::<u64>().unwrap() + offset).unwrap();
        }
        result
    }

    let mut source = common::elliptical_extrusion::SOURCE
        .replace("(-2.,0.,", "(-1.,0.,")
        .replace(",2.,1.);", ",1.,0.5);");
    let mut sibling = BoxFixture::new(["2", "3", "4"]);
    sibling.origin = [r("10"), r("0"), r("0")];
    let sibling = box_step(sibling);
    let (_, records) = sibling.split_once("\nDATA;\n").unwrap();
    let (records, _) = records.split_once("ENDSEC;").unwrap();
    let sibling_root: u64 = records
        .lines()
        .find(|line| line.contains("=MANIFOLD_SOLID_BREP("))
        .unwrap()[1..]
        .split_once('=')
        .unwrap()
        .0
        .parse()
        .unwrap();
    let second = source
        .split_once("\nDATA;\n")
        .unwrap()
        .1
        .split_once("#42=")
        .unwrap()
        .0;
    let second_offset = if box_in_middle { 1000 } else { 60 };
    let second = shifted(second, second_offset);
    let b = 41 + second_offset;
    let certified = sibling_root + 200;
    let roots = if box_in_middle {
        format!("(#41,#{certified},#{b}),#45")
    } else {
        format!("(#41,#{b},#{certified}),#45")
    };
    source = source.replace("(#41),#45", &roots);
    source.insert_str(source.rfind("ENDSEC;").unwrap(), &second);
    source.insert_str(source.rfind("ENDSEC;").unwrap(), &shifted(records, 200));
    source
}

#[test]
fn only_the_unfunded_prototype_falls_back() {
    let source = two_ellipses_and_box(false);
    let opened = open_for_selected_export(&source);
    let export = |unfunded: &[usize]| {
        let (file, work) = with_operation_budget(2_000_000, || {
            opened.compose_selected_step(&mut Decider::default(), None, unfunded)
        });
        assert!(!work.exhausted);
        file.unwrap()
    };
    let native = export(&[0, 1]);
    let promoted = export(&[]);
    for index in 0..2 {
        assert_eq!(native.bodies()[index].proof, "native_sampled");
        assert_eq!(promoted.bodies()[index].proof, "numerical");
        let mixed = export(&[index]);
        let bodies = mixed.bodies();
        assert_eq!(bodies.len(), 3);
        assert_eq!(
            (bodies[index].tier, bodies[index].proof),
            (Tier::TolerantSolid, "native_sampled")
        );
        assert_eq!(bodies[index].roots, native.bodies()[index].roots);
        assert_eq!(
            (bodies[1 - index].tier, bodies[1 - index].proof),
            (Tier::RepairedSolid, "numerical")
        );
        assert_eq!(bodies[2].proof, "certified");
        assert_eq!(bodies[2].roots, promoted.bodies()[2].roots);
        assert_mixed_prototypes(&source, &mixed, index);
        assert!(matches!(opened.body(index), Some(BodyView::Numerical(_))));
    }
}

#[test]
fn earlier_promotion_wins_across_a_certified_body() {
    use crate::numerical::StepImport;
    let mut opened = open_for_selected_export(&two_ellipses_and_box(true));
    // Give each numerical export a genuine extra byte cost. With the small
    // source names, emitting both numerical ellipses is cheaper than either mix.
    for index in [0, 2] {
        let Storage::PromotedNative(admitted, _) = &mut opened.bodies[index].storage else {
            panic!("expected promotable ellipse {index}");
        };
        let StepImport::Numerical(admitted) = admitted.as_mut() else {
            panic!("expected a numerical ellipse");
        };
        let body = &mut admitted.bodies_mut()[0].1;
        let mut definition = body.definition().clone();
        definition.name = "x".repeat(800_000);
        *body = body
            .rebuild(definition, body.options().clone(), &mut Decider::default())
            .unwrap();
    }
    let priced = |unfunded: &[usize]| {
        let (file, work) = with_operation_budget(10_000_000, || {
            opened.compose_selected_step(&mut Decider::default(), None, unfunded)
        });
        (file.unwrap(), work.used)
    };
    let (a, cost_a) = priced(&[2]);
    let (b, cost_b) = priced(&[0]);
    let (_, both) = priced(&[]);
    let limit = cost_a.max(cost_b);
    assert!(limit < both);
    assert_eq!(a.bodies()[0].proof, "numerical");
    assert_eq!(b.bodies()[2].proof, "numerical");
    let (actual, work) = with_operation_budget(limit, || {
        opened.export_step_document(&mut Decider::default())
    });
    assert!(!work.exhausted);
    let actual = actual.unwrap();
    let parsed = ParsedStep::read(actual.bytes(), &mut Decider::default()).unwrap();
    let [first, certified, last] = actual.bodies() else {
        panic!("expected ellipse, box, ellipse");
    };
    assert_eq!((first.source_entity, last.source_entity), (41, 1041));
    assert_eq!(first.roots, [assert_selected_ellipse(&parsed, 41, true)]);
    assert_eq!(certified.proof, "certified");
    assert_eq!(certified.roots, b.bodies()[1].roots);
    assert_eq!(last.roots, [assert_selected_ellipse(&parsed, 1041, false)]);
}

#[test]
fn selected_export_keeps_the_native_ellipse_when_written_axes_coincide() {
    let source = two_ellipses_and_box(false).replacen(",1.,0.5);", ",1.,0.999999999999999999);", 3);
    let opened = open_for_selected_export(&source);
    let Some(BodyView::Numerical(body)) = opened.body(0) else {
        panic!("distinct source axes must still be numerically admitted");
    };
    let mut dec = Decider::default();
    let refused = catallax_step::numerical::build(body, &Default::default(), &mut dec).unwrap_err();
    assert_eq!(refused.code, "step.numerical-rounding-topology");
    assert_eq!(refused.detail, "written ellipse axes collapse");
    let selected = opened.export_step_document(&mut dec).unwrap();
    assert_eq!(selected.bodies()[0].proof, "native_sampled");
    assert_eq!(selected.bodies()[1].proof, "numerical");
    assert_eq!(selected.bodies()[2].proof, "certified");
    assert_mixed_prototypes(&source, &selected, 0);
}

#[test]
fn rotated_ellipse_keeps_native_when_decimal_anchors_leave_the_generator() {
    use catallax_step::numerical::{audit_written, build};
    // q is 1/13 to 18 decimal places. Both input anchors are exact
    // multiples of q: (12,0,-5)q and (17,0,7)q. Their displacement
    // (5,0,12)q lies exactly on the 5-12-13 extrusion direction.
    let source = common::elliptical_extrusion::SOURCE
        .replace(
            "(0.,0.,3.)",
            "(0.384615384615384615,0.,0.923076923076923076)",
        )
        .replace(
            "(-2.,0.,0.)",
            "(0.923076923076923076,0.,-0.384615384615384615)",
        )
        .replace(
            "(-2.,0.,3.)",
            "(1.307692307692307691,0.,0.538461538461538461)",
        )
        .replace("DIRECTION('',(0.,0.,1.))", "DIRECTION('',(5.,0.,12.))")
        .replace("DIRECTION('',(0.,0.,-1.))", "DIRECTION('',(-5.,0.,-12.))")
        .replace("DIRECTION('',(1.,0.,0.))", "DIRECTION('',(12.,0.,-5.))")
        .replace(",2.,1.);", ",1.,0.5);")
        .replace("#23=VECTOR('',#5,3.)", "#23=VECTOR('',#5,1.)");
    let mut opened = open_for_selected_export(&source);
    let Storage::PromotedNative(_, slot) = opened.bodies[0].storage else {
        panic!("rotated source must have both numerical and native geometry");
    };
    let Some(BodyView::Numerical(body)) = opened.body(0) else {
        unreachable!()
    };
    let mut dec = Decider::default();
    let error = build(body, &Default::default(), &mut dec).unwrap_err();
    let audited = audit_written(body, &Default::default(), &mut dec).unwrap_err();
    for error in [&error, &audited] {
        assert_eq!(error.code, "numerical.invalid-trim");
        assert_eq!(
            error.detail,
            "elliptic rim anchors must share one generatrix"
        );
        assert!(error.is_representation_limit());
    }
    let selected = opened.export_step_document(&mut dec).unwrap();
    assert_eq!(selected.bodies()[0].proof, "native_sampled");
    let parsed = ParsedStep::read(selected.bytes(), &mut dec).unwrap();
    assert_eq!(
        selected.bodies()[0].roots,
        [assert_selected_ellipse(&parsed, 41, false)]
    );
    opened.bodies[0].storage = Storage::Tolerant(slot);
    opened.bodies[0].tier = Tier::TolerantSolid;
    assert_eq!(
        selected.bytes(),
        opened.export_step_document(&mut dec).unwrap().bytes()
    );
}

/// The elliptical bore moved 1e10 mm up, so a vertex needs more than the
/// numerical writer's 17 significant digits.
fn translated_bore() -> String {
    let mut source = common::elliptical_extrusion::SOURCE
        .replace("(-2.,0.,", "(-1.,0.,")
        .replace(",2.,1.);", ",1.,0.5);");
    for (id, x, z, translated) in [
        (1, "0.", "0.", "10000000000.0000004"),
        (2, "0.", "3.", "10000000003.0000004"),
        (3, "-1.", "0.", "10000000000.0000004"),
        (4, "-1.", "3.", "10000000003.0000004"),
    ] {
        let point = |height: &str| format!("#{id}=CARTESIAN_POINT('',({x},0.,{height}));");
        source = source.replace(&point(z), &point(translated));
    }
    source
}

#[test]
fn translated_bore_keeps_native_when_a_vertex_exceeds_the_writer_precision() {
    let source = translated_bore();
    // Sampled at the initial precision, the self-loop endpoints of this
    // translation cannot prove closure within 1e-7 mm. The opening takes the
    // loop at the width binary64 has there, so the numerical body that
    // replaces it has a native one behind it.
    let mut dec = Decider::default();
    let default = open_for_selected_export(&source);
    assert!(matches!(
        default.bodies[0].storage,
        Storage::PromotedNative(..)
    ));
    let selected = default.export_step_document(&mut dec).unwrap();
    assert_eq!(selected.bodies()[0].proof, "native_sampled");
    // This opening accepts the loop as measured. Do not loosen the numerical
    // writer: the same 17-digit token still misses the vertex by 4e-7 mm.
    let opened = open_with_options(
        &source,
        ToleranceOptions {
            initial_mm: r("0.001"),
            ..Default::default()
        },
    );
    assert!(
        matches!(opened.bodies[0].storage, Storage::PromotedNative(..)),
        "native opening: {:?}",
        opened.bodies[0].checked_refusal()
    );
    let Some(BodyView::Numerical(body)) = opened.body(0) else {
        unreachable!()
    };
    let refused = catallax_step::numerical::build(body, &Default::default(), &mut dec).unwrap_err();
    assert_eq!(refused.code, "step.numerical-rounding-limit");
    let selected = opened.export_step_document(&mut dec).unwrap();
    let parsed = ParsedStep::read(selected.bytes(), &mut dec).unwrap();
    assert_eq!(selected.bodies()[0].proof, "native_sampled");
    assert_eq!(
        selected.bodies()[0].roots,
        [assert_selected_ellipse(&parsed, 41, false)]
    );
}

/// A numerical admission that replaced a native tolerant body, as the
/// default opening's upgrade does, keeps that body as the document's backup
/// when its own writer refuses. Before, one such body refused the whole
/// document and every sibling with it.
#[test]
fn a_numerical_upgrade_keeps_its_native_body_when_the_writer_refuses() {
    let mut opened = open_with_options(
        &translated_bore(),
        ToleranceOptions {
            initial_mm: r("0.001"),
            ..Default::default()
        },
    );
    let Storage::PromotedNative(admitted, slot) =
        std::mem::replace(&mut opened.bodies[0].storage, Storage::Source)
    else {
        panic!("the native opening keeps both representations");
    };
    opened.bodies[0].storage = Storage::Numerical(admitted);
    assert_eq!(opened.native_backup(0), Some(slot));
    let mut dec = Decider::default();
    let Some(BodyView::Numerical(body)) = opened.body(0) else {
        unreachable!()
    };
    let refused = catallax_step::numerical::build(body, &Default::default(), &mut dec).unwrap_err();
    assert_eq!(refused.code, "step.numerical-rounding-limit");
    let selected = opened.export_step_document(&mut dec).unwrap();
    assert_eq!(
        (selected.bodies()[0].tier, selected.bodies()[0].proof),
        (Tier::TolerantSolid, "native_sampled")
    );
    // Byte for byte the document the native body writes by itself.
    opened.bodies[0].storage = Storage::Tolerant(slot);
    opened.bodies[0].tier = Tier::TolerantSolid;
    assert_eq!(
        selected.bytes(),
        opened.export_step_document(&mut dec).unwrap().bytes()
    );
}

/// A body the opening admitted before any native admission ran has no
/// backup. When its own writer refuses, that body alone is admitted natively
/// and written from there, as a body with a kept backup is. Before, it
/// refused the whole document.
#[test]
fn a_body_admitted_without_a_native_backup_gets_one_when_its_writer_refuses() {
    let mut opened = open_with_options(
        &translated_bore(),
        ToleranceOptions {
            initial_mm: r("0.001"),
            ..Default::default()
        },
    );
    let Storage::PromotedNative(admitted, slot) =
        std::mem::replace(&mut opened.bodies[0].storage, Storage::Source)
    else {
        panic!("the native opening keeps both representations");
    };
    let tier = opened.bodies[0].tier;
    let mut dec = Decider::default();
    // The document the kept native body writes by itself.
    opened.bodies[0].storage = Storage::Tolerant(slot);
    opened.bodies[0].tier = Tier::TolerantSolid;
    let native = opened.export_step_document(&mut dec).unwrap();
    // As an opening that admits every body before the native admission
    // leaves it.
    opened.bodies[0].storage = Storage::Numerical(admitted);
    opened.bodies[0].tier = tier;
    opened.native_admission = None;
    assert_eq!(opened.native_backup(0), None);
    let selected = opened.export_step_document(&mut dec).unwrap();
    assert_eq!(
        (selected.bodies()[0].tier, selected.bodies()[0].proof),
        (Tier::TolerantSolid, "native_sampled")
    );
    assert_eq!(selected.bytes(), native.bytes());
}

#[test]
fn only_control_refusals_stop_a_document_with_a_native_backup() {
    use catallax_step::numerical::SelectionWriteError as E;
    for (code, allowed) in [
        ("step.numerical-unsupported", true),
        ("step.numerical-rounding-topology", true),
        ("import.selected-document", true),
        ("numbers.operation-budget", false),
        ("numbers.deadline", false),
    ] {
        let error = E::Refused(Refusal::new(code, "test"));
        assert_eq!(native_backup_allowed(&error), allowed, "{code}");
    }
    assert!(native_backup_allowed(&E::PrivateWorkExhausted));
    assert!(native_backup_allowed(&E::UnprovedSourceWinding));
}

#[test]
fn a_small_zero_phase_bore_keeps_native_when_the_written_rim_misses_a_turn() {
    let source = two_ellipses_and_box(false)
        .replace("(-1.,0.,", "(0.02,0.,")
        .replace(",1.,0.5);", ",0.02,0.01);");
    let opened = open_for_selected_export(&source);
    let mut dec = Decider::default();
    let written = opened
        .compose_selected_step(&mut dec, Some(1), &[])
        .unwrap();
    let parsed = ParsedStep::read(written.bytes(), &mut dec).unwrap();
    for (index, root) in [41, 101].into_iter().enumerate() {
        assert!(matches!(opened.body(index), Some(BodyView::Numerical(_))));
        assert_eq!(written.bodies()[index].proof, "native_sampled");
        assert_eq!(
            written.bodies()[index].roots,
            [assert_selected_ellipse(&parsed, root, false)]
        );
    }
    assert_eq!(written.bodies()[2].proof, "certified");
}

#[test]
fn coarse_zero_phase_ellipses_keep_their_native_prototypes() {
    let source = two_ellipses_and_box(false).replace("(-1.,0.,", "(1.,0.,");
    let opened = open_for_selected_export(&source);
    let mut dec = Decider::default();
    let precise = opened.export_step_document(&mut dec).unwrap();
    // Price the document with the actual native representations installed,
    // independently of both the numerical writer and its fallback accounting.
    let mut native_only = open_for_selected_export(&source);
    for outcome in &mut native_only.bodies[..2] {
        let Storage::PromotedNative(_, slot) = outcome.storage else {
            panic!("expected a native backup for each ellipse");
        };
        outcome.storage = Storage::Tolerant(slot);
        outcome.tier = Tier::TolerantSolid;
    }
    let (native, price) = with_operation_budget(u64::MAX, || {
        native_only.export_step_document(&mut Decider::default())
    });
    let native = native.unwrap();
    assert!(!price.exhausted);
    // The export above has read some of its source already, so this one gets an
    // opening of its own, as the priced one did.
    let fresh = open_for_selected_export(&source);
    let (coarse, work) = with_operation_budget(price.used, || {
        fresh.compose_selected_step(&mut Decider::default(), Some(1), &[])
    });
    let coarse = coarse.unwrap();
    assert!(!work.exhausted);
    assert!(work.refunded > 0);
    assert_eq!(work.used, price.used);
    assert_eq!(coarse.bytes(), native.bytes());
    eprintln!(
        "zero-phase two-ellipse and certified box native export: {} units",
        price.used
    );
    let p = ParsedStep::read(precise.bytes(), &mut dec).unwrap();
    let c = ParsedStep::read(coarse.bytes(), &mut dec).unwrap();
    for (index, root) in [41, 101].into_iter().enumerate() {
        assert_eq!(
            precise.bodies()[index].roots,
            [assert_selected_ellipse(&p, root, true)]
        );
        assert_eq!(coarse.bodies()[index].proof, "native_sampled");
        assert_eq!(
            coarse.bodies()[index].roots,
            [assert_selected_ellipse(&c, root, false)]
        );
    }
    assert_eq!(coarse.bodies()[2].proof, "certified");
    assert_eq!(coarse.bodies()[2].roots, precise.bodies()[2].roots);
}

use crate::numerical::{periodic_fixture as fixture, unit_circle};
#[path = "../../../../../catallax-topology/tests/common/winding_bore.rs"]
mod winding_bore;

#[test]
fn selected_winding_requires_the_exact_seam_even_when_rounding_closes_it() {
    use crate::numerical::{NumericalImport, StepImport};
    use catallax_shapes::{BSplineSurface, Curve, RationalAtlas, SplineSupport, Surface};
    use catallax_step::numerical::build;
    use catallax_topology::Sense;

    let mut dec = Decider::default();
    for axis in 0..2 {
        let base = winding_bore::body(axis, false, &mut dec);
        let mut definition = base.definition().clone();
        let wall = definition.faces.len() - 1;
        let Surface::BSpline(SplineSupport::RationalAtlas(atlas)) = &definition.faces[wall].surface
        else {
            unreachable!()
        };
        let carrier = atlas.source().clone();
        let [nu, nv] = carrier.control_count();
        // An asymmetric weight at each interior knot keeps the same control
        // grid in the emitted seed, without changing the two boundary rows.
        let weights = |ratio, corner| {
            (0..nu)
                .flat_map(move |i| {
                    (0..nv).map(move |j| {
                        let (around, height) = if axis == 0 { (i, j) } else { (j, i) };
                        match (around, height) {
                            (0, 1) | (12, 0) => ratio,
                            (12, 1) => corner,
                            _ if around % 2 == 1 => "1.000001",
                            _ => "1",
                        }
                    })
                })
                .collect::<Vec<&str>>()
        };
        let stock = |d: &catallax_topology::numerical::NumericalDefinition,
                     values: &[&str],
                     dec: &mut Decider| {
            let sheet = BSplineSurface::new(
                carrier.degrees(),
                carrier.knots().map(<[_]>::to_vec),
                [nu, nv],
                carrier.controls().to_vec(),
                values.iter().map(|v| r(v).into()).collect(),
                dec,
            )
            .unwrap();
            let [atlas]: [_; 1] =
                RationalAtlas::partition_with_polynomial_bounds(sheet, [false; 2], dec)
                    .unwrap()
                    .try_into()
                    .unwrap();
            let mut d = d.clone();
            d.faces[wall].surface = Surface::BSpline(atlas.into());
            base.rebuild(d, base.options().clone(), dec).unwrap()
        };
        for descending in [false, true] {
            if descending {
                for (index, edge) in definition.edges.iter_mut().enumerate() {
                    if !matches!(edge.curve, Curve::Circle(_)) {
                        continue;
                    }
                    edge.parameters.reverse();
                    for trim in definition
                        .faces
                        .iter_mut()
                        .flat_map(|face| face.loops.iter_mut().flatten())
                        .filter(|t| t.edge == index)
                    {
                        trim.sense = if trim.sense == Sense::Same {
                            Sense::Reversed
                        } else {
                            Sense::Same
                        };
                    }
                }
            }
            let seed = stock(&definition, &weights("1", "1"), &mut dec);
            let written = build(&seed, &Default::default(), &mut dec).unwrap();
            let bytes = std::str::from_utf8(written.bytes()).unwrap();
            let (before, tail) = bytes.split_once("RATIONAL_B_SPLINE_SURFACE(").unwrap();
            let (old, after) = tail.split_once(")REPRESENTATION_ITEM").unwrap();
            assert_eq!(old.matches(',').count(), nu * nv - 1);
            for (ratio, corner, proved) in [
                (
                    "1.00000000000000004",
                    "1.0000000000000000800000000000000016",
                    true,
                ),
                (
                    "1.00000000000000004",
                    "1.0000000000000000800000000000000017",
                    false,
                ),
                // The two exact end rows are not proportional, but every
                // written end weight is 1: the decimal seam alone would pass.
                ("1.00000000000000001", "1.00000000000000003", false),
            ] {
                let values = weights(ratio, corner);
                let grid = values
                    .chunks(nv)
                    .map(|row| format!("({})", row.join(",")))
                    .collect::<Vec<_>>()
                    .join(",");
                let source = format!(
                    "{before}RATIONAL_B_SPLINE_SURFACE(({grid}))REPRESENTATION_ITEM{after}"
                );
                let mut opened = open_for_selected_export(&source);
                let slot = match opened.bodies[0].storage {
                    Storage::Tolerant(slot) | Storage::PromotedNative(_, slot) => slot,
                    _ => panic!("the source needs a checked native backup"),
                };
                let body = stock(&definition, &values, &mut dec);
                let refusal = build(&body, &Default::default(), &mut dec).unwrap_err();
                assert_eq!(refusal.code, "step.numerical-unsupported");
                assert!(
                    refusal.detail.contains("full-period knot domain"),
                    "{refusal}"
                );
                let reason = catallax_step::numerical::build_for_selection(
                    &body,
                    &Default::default(),
                    &mut dec,
                )
                .unwrap_err();
                assert_eq!(
                    matches!(
                        reason,
                        catallax_step::numerical::SelectionWriteError::UnprovedSourceWinding
                    ),
                    !proved
                );
                assert!(reason.allows_native_fallback());
                opened.bodies[0].storage = Storage::Tolerant(slot);
                let native = opened.export_step_document(&mut dec).unwrap();
                let numerical =
                    NumericalImport::authored_body(&sha256_hex(source.as_bytes()), body);
                opened.bodies[0].storage = Storage::PromotedNative(
                    Box::new(StepImport::Numerical(Box::new(numerical))),
                    slot,
                );
                opened.bodies[0].tier = Tier::RepairedSolid;
                let file = opened.export_step_document(&mut dec).unwrap();
                assert_eq!(file.bytes(), native.bytes());
                let body = &file.bodies()[0];
                assert_eq!(body.proof, "native_sampled");
                let parsed = ParsedStep::read(file.bytes(), &mut dec).unwrap();
                let (root, faces) = selected_faces(&parsed, body.source_entity);
                assert_eq!(body.roots, [root]);
                assert_eq!(faces.len(), 7);
            }
        }
    }
}

#[test]
fn one_unit_at_the_winding_proof_recovers_the_native_prototype() {
    use crate::numerical::{NumericalImport, StepImport};
    use catallax_step::numerical::{build, winding_work_test};
    let mut dec = Decider::default();
    let body = winding_bore::body(0, false, &mut dec);
    let written = build(&body, &Default::default(), &mut dec).unwrap();
    let mut source = std::str::from_utf8(written.bytes()).unwrap().to_owned();
    let root = source
        .lines()
        .find(|l| l.contains("=MANIFOLD_SOLID_BREP("))
        .unwrap();
    let (id, record) = root.split_once('=').unwrap();
    let occurrences = [id[1..].parse::<u64>().unwrap(), 90000];
    let rep = source
        .lines()
        .find(|l| l.contains("=ADVANCED_BREP_SHAPE_REPRESENTATION("))
        .unwrap();
    let second = format!("#90000={record}\n");
    source = source.replace(
        rep,
        &rep.replace(&format!("{id})"), &format!("{id},#90000)")),
    );
    source.insert_str(source.rfind("ENDSEC;").unwrap(), &second);
    let mut opened = open_for_selected_export(&source);
    assert_eq!(opened.bodies.len(), 2);
    let native = opened.export_step_document(&mut dec).unwrap();
    // These are the very bodies from which we wrote the source. Keep the
    // native admissions as backups and install their checked winding geometry.
    let digest = sha256_hex(source.as_bytes());
    for outcome in &mut opened.bodies {
        let Storage::Tolerant(slot) = outcome.storage else {
            panic!("expected native stock")
        };
        let checked = NumericalImport::authored_body(&digest, body.clone());
        outcome.storage =
            Storage::PromotedNative(Box::new(StepImport::Numerical(Box::new(checked))), slot);
        outcome.tier = Tier::RepairedSolid;
    }
    let promoted = opened.export_step_document(&mut dec).unwrap();
    assert_eq!(promoted.bodies().len(), occurrences.len());
    let parsed = ParsedStep::read(promoted.bytes(), &mut dec).unwrap();
    for (chosen, occurrence) in promoted.bodies().iter().zip(occurrences) {
        assert_eq!(chosen.source_entity, occurrence);
        assert_eq!(chosen.proof, "numerical");
        assert_eq!(
            chosen.roots,
            [assert_selected_winding_bore(&parsed, occurrence)]
        );
    }
    assert!(!catallax_numbers::operation_budget_active());
    let selected =
        winding_work_test::with_one_unit(|| opened.export_step_document(&mut dec)).unwrap();
    let [first, second] = selected.bodies() else {
        panic!("two winding stocks")
    };
    assert_eq!([first.source_entity, second.source_entity], occurrences);
    assert_eq!(first.proof, "native_sampled");
    assert_eq!(second.proof, "numerical");
    let parsed = ParsedStep::read(selected.bytes(), &mut dec).unwrap();
    let baseline = ParsedStep::read(native.bytes(), &mut dec).unwrap();
    let (native_root, native_faces) = selected_faces(&baseline, occurrences[0]);
    let (first_root, _) = selected_faces(&parsed, occurrences[0]);
    assert_eq!(native_faces.len(), 7);
    assert_eq!(first.roots, [first_root]);
    assert_eq!(first_root, native_root);
    let closure = |step: &ParsedStep, root, dec: &mut Decider| {
        step_reachable(step.source_graph(), &Graph::new(), &[root], dec).unwrap()
    };
    let native_records = closure(&baseline, native_root, &mut dec);
    assert_eq!(closure(&parsed, first_root, &mut dec), native_records);
    for id in native_records {
        assert_eq!(
            parsed.source_graph()[&id],
            baseline.source_graph()[&id],
            "native record #{id}"
        );
    }
    assert_eq!(
        second.roots,
        [assert_selected_winding_bore(&parsed, occurrences[1])]
    );
}

fn assert_selected_winding_bore(parsed: &ParsedStep, occurrence: u64) -> u64 {
    use geometry_source::{Curve, Geometry, Surface, Topology, TrimSelect, TrimmingPreference};

    let mut dec = Decider::default();
    let (root, faces) = selected_faces(parsed, occurrence);
    assert_eq!(faces.len(), 7);
    let walls: Vec<_> = faces
        .into_iter()
        .filter_map(|face| match parsed.topology(face, &mut dec).unwrap() {
            Topology::Face {
                surface: Some(wall),
                bounds,
                ..
            } if matches!(
                parsed.geometry(wall, &mut dec),
                Ok(Geometry::Surface(Surface::BSpline(_)))
            ) =>
            {
                Some((wall, bounds))
            }
            _ => None,
        })
        .collect();
    let [(wall, bounds)] = walls.as_slice() else {
        panic!("expected one spline wall on solid #{root}");
    };
    let carrier = parsed
        .spline_surface(*wall, &r("1"), &mut dec)
        .unwrap()
        .to_surface(&mut dec)
        .unwrap();
    let knots = carrier.knots();
    let [bound] = bounds.as_slice() else {
        panic!("expected one wall bound");
    };
    let Topology::FaceBound { loop_id, .. } = parsed.topology(*bound, &mut dec).unwrap() else {
        panic!("expected a face bound");
    };
    let Topology::EdgeLoop(uses) = parsed.topology(loop_id, &mut dec).unwrap() else {
        panic!("expected a wall edge loop");
    };
    let mut rims = Vec::new();
    for edge_use in uses {
        let Topology::OrientedEdge(edge, _) = parsed.topology(edge_use, &mut dec).unwrap() else {
            panic!("expected an oriented edge");
        };
        let Topology::Edge {
            vertices,
            curve: Some(curve),
            ..
        } = parsed.topology(edge, &mut dec).unwrap()
        else {
            panic!("expected an edge curve");
        };
        let Geometry::Curve(Curve::SurfaceCurve(space, associated, ..)) =
            parsed.geometry(curve, &mut dec).unwrap()
        else {
            panic!("expected curves on the wall");
        };
        let Geometry::Curve(Curve::Circle(placement, radius)) =
            parsed.geometry(space, &mut dec).unwrap()
        else {
            continue;
        };
        assert_eq!(vertices[0], vertices[1]);
        assert_eq!(radius, r("1"));
        let Geometry::Axis2Placement3d(center, Some(axis), _) =
            parsed.geometry(placement, &mut dec).unwrap()
        else {
            panic!("expected a circle placement");
        };
        assert_eq!(
            parsed.geometry(axis, &mut dec).unwrap(),
            Geometry::Direction(vec![r("0"), r("0"), r("1")])
        );
        let unit_scales = [r("1"), r("1"), r("1")];
        let [x, y, z] = parsed
            .cartesian_point(center, &unit_scales, &mut dec)
            .unwrap();
        assert_eq!([x, y], [r("0"), r("0")]);
        let definitions: Vec<_> = associated
            .into_iter()
            .filter_map(|id| match parsed.geometry(id, &mut dec).unwrap() {
                Geometry::Curve(Curve::Pcurve(surface, definition)) if surface == *wall => {
                    Some(definition)
                }
                _ => None,
            })
            .collect();
        let [definition] = definitions.as_slice() else {
            panic!("expected one pcurve for each winding rim on the wall");
        };
        let Geometry::DefinitionalRepresentation(items, _) =
            parsed.geometry(*definition, &mut dec).unwrap()
        else {
            panic!("expected a pcurve definition");
        };
        let [curve] = items.as_slice() else {
            panic!("expected one curve in the pcurve definition");
        };
        let Geometry::Curve(Curve::Trimmed(basis, [lo, hi], true, TrimmingPreference::Parameter)) =
            parsed.geometry(*curve, &mut dec).unwrap()
        else {
            panic!("expected finite selectors on the winding rim");
        };
        let ([TrimSelect::Parameter(lo)], [TrimSelect::Parameter(hi)]) =
            (lo.as_slice(), hi.as_slice())
        else {
            panic!("expected one finite parameter per rim endpoint");
        };
        let spline = parsed.spline_curve(basis, &unit_scales, &mut dec).unwrap();
        assert_eq!(spline.degree(), 1);
        assert_eq!(spline.weights(), &[r("1"), r("1")]);
        assert_eq!([lo, hi], spline.domain());
        assert_eq!(*lo, r("0"));
        assert!((hi.to_f64_nearest() - std::f64::consts::TAU).abs() < 1e-14);
        assert_eq!(
            spline.controls(),
            &[[r("0"), z.clone(), r("0")], [r("4"), z.clone(), r("0")]]
        );
        let pcurve = spline.to_curve(&mut dec).unwrap();
        let middle = &(lo + hi) / &r("2");
        let samples = [lo.clone(), middle, hi.clone()].map(|parameter| {
            let uv = pcurve.point_at(&parameter.into(), &mut dec).unwrap();
            let [u, v, _] = uv.rational_components().unwrap();
            let point = [u, v];
            let span = carrier
                .span_indices()
                .find(|span| {
                    (0..2).all(|axis| {
                        let i = span[axis];
                        &knots[axis][i] <= point[axis] && point[axis] <= &knots[axis][i + 1]
                    })
                })
                .unwrap_or_else(|| panic!("rim parameter maps outside wall #{wall}: {point:?}"));
            carrier
                .rational_point_on_span(span, point, &mut dec)
                .unwrap()
        });
        rims.push((z, samples));
    }
    rims.sort_by(|a, b| a.0.cmp(&b.0));
    assert_eq!(
        rims,
        [r("0"), r("1")].map(|height| {
            let anchor = [r("1"), r("0"), height.clone()];
            let opposite = [r("-1"), r("0"), height.clone()];
            (height, [anchor.clone(), opposite, anchor])
        }),
        "winding rim heights and carrier points at both selectors and their midpoint on solid #{root}"
    );
    root
}

fn open_for_selected_export(source: &str) -> OpenedStep {
    open_with_options(source, ToleranceOptions::default())
}

fn open_with_options(source: &str, options: ToleranceOptions) -> OpenedStep {
    let (opened, work) = with_operation_budget(u64::MAX, || {
        open_step(
            source.as_bytes(),
            &sha256_hex(source.as_bytes()),
            &StepId::new("ellipse-with-sibling").unwrap(),
            options,
            &mut Decider::default(),
        )
    });
    assert!(!work.exhausted);
    opened.unwrap()
}

fn assert_mixed_prototypes(source: &str, selected: &SelectedStepFile, native_index: usize) {
    let mut dec = Decider::default();
    let original = ParsedStep::read(source.as_bytes(), &mut dec).unwrap();
    let models = original.model_declarations(&mut dec).unwrap();
    assert_eq!(models.len(), 3);
    assert_eq!([models[0].entity, models[1].entity], [41, 101]);
    let box_occurrence = models[2].entity;
    let parsed = ParsedStep::read(selected.bytes(), &mut dec).unwrap();
    assert_eq!(
        parsed.representation(46).unwrap().items,
        [41, 101, box_occurrence]
    );
    for (index, occurrence) in [41, 101].into_iter().enumerate() {
        let root = assert_selected_ellipse(&parsed, occurrence, index != native_index);
        assert_eq!(selected.bodies()[index].roots, [root]);
    }
    let (box_root, faces) = selected_faces(&parsed, box_occurrence);
    assert_eq!(faces.len(), 6);
    assert_eq!(selected.bodies()[2].roots, [box_root]);
}

#[test]
fn selected_export_falls_back_after_private_numerical_work_exhaustion() {
    use crate::numerical::StepImport;
    use catallax_step::numerical::build;
    use catallax_topology::numerical::DEFAULT_WORK;

    let source = two_ellipses_and_box(false);
    let mut opened = open_for_selected_export(&source);
    let Storage::PromotedNative(admitted, _) = &mut opened.bodies[0].storage else {
        panic!("the first ellipse needs an available native fallback");
    };
    let StepImport::Numerical(admitted) = admitted.as_mut() else {
        panic!("expected a numerical import");
    };
    let body = &mut admitted.bodies_mut()[0].1;
    let mut definition = body.definition().clone();
    // The check of the written bytes costs a unit for each machine word.
    definition.name = "x".repeat(size_of::<u64>() * DEFAULT_WORK as usize);
    let mut dec = Decider::default();
    let (rebuilt, work) = with_operation_budget(u64::MAX, || {
        body.rebuild(definition, body.options().clone(), &mut dec)
    });
    assert!(!work.exhausted);
    *body = rebuilt.unwrap();
    assert!(!catallax_numbers::operation_budget_active());
    assert_eq!(
        build(body, &Default::default(), &mut dec).unwrap_err().code,
        "numbers.operation-budget"
    );
    let selected = opened.export_step_document(&mut dec).unwrap();
    assert_mixed_prototypes(&source, &selected, 0);
}

/// The elliptic extrusion with its side surface placed 500 m along its
/// axis, as on ABC 00001999, exported through the native sampled writer.
fn far_placed_native_extrusion() -> Vec<u8> {
    let source = common::elliptical_extrusion::SOURCE.replace(
        "#8=AXIS2_PLACEMENT_3D('',#1,#5,#7);",
        "#8=AXIS2_PLACEMENT_3D('',#60,#5,#7);#60=CARTESIAN_POINT('',(0.,0.,-500000.));",
    );
    let opened = open_for_selected_export(&source);
    let (written, work) = with_operation_budget(2_000_000, || {
        opened.compose_selected_step(&mut Decider::default(), None, &[0])
    });
    assert!(!work.exhausted);
    let written = written.unwrap();
    assert_eq!(written.bodies()[0].proof, "native_sampled");
    written.bytes().to_vec()
}

/// The first and last control points of each B-spline PCURVE written for a
/// closed edge.
fn closed_edge_traces(bytes: &[u8]) -> Vec<[[f64; 2]; 2]> {
    let text = std::str::from_utf8(bytes).unwrap();
    let records: std::collections::BTreeMap<u64, &str> = text
        .lines()
        .flat_map(|line| line.split_inclusive(';'))
        .filter_map(|record| {
            let (id, rest) = record.trim().strip_prefix('#')?.split_once('=')?;
            Some((id.parse().ok()?, rest))
        })
        .collect();
    let refs = |record: &str| -> Vec<u64> {
        record
            .split('#')
            .skip(1)
            .map(|part| {
                part.split(|c: char| !c.is_ascii_digit())
                    .next()
                    .unwrap()
                    .parse()
                    .unwrap()
            })
            .collect()
    };
    let point = |id: u64| -> [f64; 2] {
        let list = records[&id].rsplit_once('(').unwrap().1;
        let (u, v) = list.split_once(')').unwrap().0.split_once(',').unwrap();
        [u.parse().unwrap(), v.parse().unwrap()]
    };
    let mut traces = Vec::new();
    for record in records.values() {
        let Some(edge) = record.strip_prefix("EDGE_CURVE(") else {
            continue;
        };
        let edge = refs(edge);
        if edge[0] != edge[1] || !records[&edge[2]].starts_with("SURFACE_CURVE(") {
            continue;
        }
        for pcurve in refs(records[&edge[2]]).into_iter().skip(1) {
            if !records[&pcurve].starts_with("PCURVE(") {
                continue;
            }
            let spline = records[&refs(records[&refs(records[&pcurve])[1]])[0]];
            if !spline.starts_with("B_SPLINE_CURVE_WITH_KNOTS(") {
                continue;
            }
            let controls = refs(
                spline
                    .split_once(",(")
                    .unwrap()
                    .1
                    .split_once(')')
                    .unwrap()
                    .0,
            );
            traces.push([point(controls[0]), point(*controls.last().unwrap())]);
        }
    }
    traces
}

#[test]
fn a_closed_edge_round_a_far_placed_surface_writes_exactly_one_turn() {
    // ABC 00001999: the two ends of a closed rim were projected separately
    // and missed a whole turn by about 1e-8, which default STEP transfer
    // healed into two bands of zero height.
    let traces = closed_edge_traces(&far_placed_native_extrusion());
    assert_eq!(traces.len(), 2);
    for [first, last] in traces {
        assert!(
            [first[0] + TAU, first[0] - TAU].contains(&last[0])
                || [last[0] + TAU, last[0] - TAU].contains(&first[0]),
            "trace from {first:?} to {last:?} is not one exact turn"
        );
    }
}
