use super::*;
use crate::Sense;
use crate::numerical::CopyTag;
use crate::numerical::certified_edge_keys;
use catallax_numbers::Real;
use catallax_shapes::{Plane, Point3, Vector3};

fn q(value: i64) -> Rational {
    Rational::from(value)
}

fn point(x: i64, y: i64, z: i64) -> Point3 {
    Point3 {
        x: Real::from(x),
        y: Real::from(y),
        z: Real::from(z),
    }
}

#[test]
fn a_gap_away_from_the_midpoint_is_not_admitted_as_a_certificate() {
    let mut dec = Decider::default();
    let spline = BSplineCurve::new(
        3,
        [0, 0, 0, 0, 1, 1, 1, 1].map(q).to_vec(),
        vec![
            point(0, 0, 0),
            point(1, 0, 0),
            point(2, 0, 1),
            point(3, 0, 0),
        ],
        vec![Real::from(1); 4],
        &mut dec,
    )
    .unwrap();
    let edge = NumericalEdge {
        key: "bump".into(),
        curve: Curve::BSpline(spline),
        vertices: [0, 1],
        parameters: [q(0), q(1)],
    };
    let face = NumericalFace {
        key: "plane".into(),
        surface: Surface::Plane(Plane {
            origin: point(0, 0, 0),
            normal: Vector3 {
                x: Real::from(0),
                y: Real::from(0),
                z: Real::from(1),
            },
            ref_dir: Vector3 {
                x: Real::from(1),
                y: Real::from(0),
                z: Real::from(0),
            },
        }),
        sense: Sense::Same,
        loops: Vec::new(),
    };
    let trim = NumericalTrim {
        edge: 0,
        sense: Sense::Reversed,
        uv: [[q(3), q(0)], [q(0), q(0)]],
        tag: CopyTag::Independent,
    };
    let cancel = AtomicBool::new(false);
    let mut prove = |limit: &Rational, left| {
        prove_use(
            &edge,
            &face,
            &trim,
            None,
            &(limit * limit),
            &mut Work {
                left,
                cancel: &cancel,
                charged: false,
            },
            &mut dec,
        )
    };
    // The gap is 3t²(1-t): zero at the endpoints, 3/8 at the midpoint,
    // and 4/9 at t=2/3. The midpoint and endpoints alone miss the violation.
    assert_eq!(
        prove(&(&q(2) / &q(5)), 256),
        Err(EdgeProofFailure::AboveLimit)
    );
    let limit = &q(9) / &q(20);
    assert_eq!(prove(&limit, 3), Err(EdgeProofFailure::WorkCap));
    let upper = prove(&limit, 256).unwrap();
    assert!(upper >= &q(16) / &q(81));
    assert!(upper <= &limit * &limit);
}

/// A cubic with a double knot keeps its slope, so the second-order bound
/// may span the knot. A triple knot is a corner, and the bound stops there.
#[test]
fn the_second_order_bound_spans_only_knots_that_keep_the_slope() {
    use catallax_shapes::{BSplineSurface, RationalPatch, SplineSupport};
    let mut dec = Decider::default();
    let half = || Rational::from_ratio(1, 2).unwrap();
    let carrier = BSplineSurface::new(
        [1, 1],
        [[0, 0, 1, 1].map(q).to_vec(), [0, 0, 1, 1].map(q).to_vec()],
        [2, 2],
        vec![
            point(0, 0, 0),
            point(0, 1, 0),
            point(1, 0, 0),
            point(1, 1, 0),
        ],
        vec![Real::from(1); 4],
        &mut dec,
    )
    .unwrap();
    let surface = Surface::BSpline(SplineSupport::RationalPatch(
        RationalPatch::new(carrier, &mut dec).unwrap(),
    ));
    let pcurve = BSplineCurve::new(
        1,
        [0, 0, 1, 1].map(q).to_vec(),
        vec![point(0, 0, 0), point(1, 1, 0)],
        vec![Real::from(1); 2],
        &mut dec,
    )
    .unwrap();
    let cubic = |inner: usize, dec: &mut Decider| {
        let mut knots = vec![q(0); 4];
        knots.extend(std::iter::repeat_n(half(), inner));
        knots.extend([q(1), q(1), q(1), q(1)]);
        let controls = (0..knots.len() - 4)
            .map(|i| point(i as i64, i as i64, i64::from(i % 2 == 1)))
            .collect::<Vec<_>>();
        let weights = vec![Real::from(1); controls.len()];
        Curve::BSpline(BSplineCurve::new(3, knots, controls, weights, dec).unwrap())
    };
    let acceleration = |curve: &Curve, t: [&Rational; 2], dec: &Decider| {
        Copies {
            curve,
            surface: &surface,
            map: ParameterMap::Native(&pcurve),
            optimized: true,
            monotone_uv: false,
        }
        .spline_residual_acceleration(t, dec)
    };
    let quarter = Rational::from_ratio(1, 4).unwrap();
    let smooth = cubic(2, &mut dec);
    assert!(acceleration(&smooth, [&q(0), &q(1)], &dec).is_some());
    let corner = cubic(3, &mut dec);
    assert!(acceleration(&corner, [&q(0), &q(1)], &dec).is_none());
    assert!(acceleration(&corner, [&q(0), &quarter], &dec).is_some());
    assert!(acceleration(&corner, [&half(), &q(1)], &dec).is_some());
}

/// A rail made from its blend carrier's end row has no gap by construction.
/// The proof recognises the identity and spends no work. A curve one
/// micrometre off the row is measured as before.
#[test]
fn a_carrier_end_row_is_its_own_face_copy() {
    use catallax_shapes::{BSplineSurface, RationalPatch, SplineSupport};
    let mut dec = Decider::default();
    let carrier = BSplineSurface::new(
        [1, 1],
        [[0, 0, 1, 1].map(q).to_vec(), [0, 0, 1, 1].map(q).to_vec()],
        [2, 2],
        vec![
            point(0, 0, 0),
            point(0, 1, 1),
            point(2, 0, 1),
            point(2, 1, 0),
        ],
        vec![Real::from(1); 4],
        &mut dec,
    )
    .unwrap();
    let face = NumericalFace {
        key: "blend".into(),
        surface: Surface::BSpline(SplineSupport::RationalPatch(
            RationalPatch::new(carrier.clone(), &mut dec).unwrap(),
        )),
        sense: Sense::Same,
        loops: Vec::new(),
    };
    let line = |controls: Vec<Point3>, dec: &mut Decider| {
        BSplineCurve::new(
            1,
            [0, 0, 1, 1].map(q).to_vec(),
            controls,
            vec![Real::from(1); 2],
            dec,
        )
        .unwrap()
    };
    let pcurve = line(vec![point(0, 0, 0), point(1, 0, 0)], &mut dec);
    let trim = NumericalTrim {
        edge: 0,
        sense: Sense::Same,
        uv: [[q(0), q(0)], [q(1), q(0)]],
        tag: CopyTag::Independent,
    };
    let row = line(
        vec![carrier.controls()[0].clone(), carrier.controls()[2].clone()],
        &mut dec,
    );
    let mut lifted = carrier.controls()[2].clone();
    lifted.z = Real::from_rational(Rational::from_ratio(1_000_001, 1_000_000).unwrap());
    let off = line(vec![carrier.controls()[0].clone(), lifted], &mut dec);
    let cancel = AtomicBool::new(false);
    let mut prove = |curve: &BSplineCurve, left| {
        let edge = NumericalEdge {
            key: "rail".into(),
            curve: Curve::BSpline(curve.clone()),
            vertices: [0, 1],
            parameters: [q(0), q(1)],
        };
        prove_use_on(
            &edge,
            &face,
            &trim,
            Some(&pcurve),
            &Rational::from_ratio(1, 100).unwrap(),
            &mut Work {
                left,
                cancel: &cancel,
                charged: false,
            },
            &mut dec,
            ProofMode::Boolean,
        )
    };
    assert_eq!(prove(&row, 0), Ok(Rational::zero()));
    assert_eq!(prove(&off, 0), Err(EdgeProofFailure::WorkCap));
    assert!(prove(&off, 256).unwrap() > Rational::zero());
}

/// A gap of steady size proved cell by cell from a predicted depth: every
/// leaf passes as in the plain halving, with fewer cells that only split.
#[test]
fn a_sectioned_proof_starts_each_cell_near_its_neighbours_depth() {
    use catallax_shapes::{BSplineSurface, RationalPatch, SplineSupport};
    let mut dec = Decider::default();
    let carrier = BSplineSurface::new(
        [1, 1],
        [[0, 0, 1, 1].map(q).to_vec(), [0, 0, 1, 1].map(q).to_vec()],
        [2, 2],
        vec![
            point(0, 0, 0),
            point(0, 1, 1),
            point(2, 0, 1),
            point(2, 1, 0),
        ],
        vec![Real::from(1); 4],
        &mut dec,
    )
    .unwrap();
    let face = NumericalFace {
        key: "blend".into(),
        surface: Surface::BSpline(SplineSupport::RationalPatch(
            RationalPatch::new(carrier, &mut dec).unwrap(),
        )),
        sense: Sense::Same,
        loops: Vec::new(),
    };
    let pcurve = BSplineCurve::new(
        1,
        [0, 0, 1, 1].map(q).to_vec(),
        vec![point(0, 0, 0), point(1, 0, 0)],
        vec![Real::from(1); 2],
        &mut dec,
    )
    .unwrap();
    // The row (2t, 0, t) with a sine-like wave of 1/1000 in z: a cubic
    // through the row's ends whose gap changes sign once.
    let wave = Rational::from_ratio(1, 1000).unwrap();
    let lifted = |x: i64, z: Rational| {
        Point3::new(
            Real::from_rational(Rational::from_ratio(x, 3).unwrap()),
            Real::from(0),
            Real::from_rational(z),
        )
    };
    let curve = BSplineCurve::new(
        3,
        [0, 0, 0, 0, 1, 1, 1, 1].map(q).to_vec(),
        vec![
            point(0, 0, 0),
            lifted(2, &Rational::from_ratio(1, 3).unwrap() + &wave),
            lifted(4, &Rational::from_ratio(2, 3).unwrap() - &wave),
            point(2, 0, 1),
        ],
        vec![Real::from(1); 4],
        &mut dec,
    )
    .unwrap();
    let edge = NumericalEdge {
        key: "section".into(),
        curve: Curve::BSpline(curve),
        vertices: [0, 1],
        parameters: [q(0), q(1)],
    };
    let trim = NumericalTrim {
        edge: 0,
        sense: Sense::Same,
        uv: [[q(0), q(0)], [q(1), q(0)]],
        tag: CopyTag::Independent,
    };
    // Tight enough for several levels of halving.
    let limit_sq = Rational::from_ratio(86, 1_000_000_000).unwrap();
    let cancel = AtomicBool::new(false);
    let mut prove = |mode| {
        let mut work = Work {
            left: 1_000_000,
            cancel: &cancel,
            charged: false,
        };
        let bound = prove_use_on(
            &edge,
            &face,
            &trim,
            Some(&pcurve),
            &limit_sq,
            &mut work,
            &mut dec,
            mode,
        )
        .unwrap();
        (bound, 1_000_000 - work.left)
    };
    let (plain, plain_cells) = prove(ProofMode::Boolean);
    let (sectioned, sectioned_cells) = prove(ProofMode::Sectioned);
    // The largest gap, about 2.9e-4 mm, squared.
    let gap_sq = Rational::from_ratio(8, 100_000_000).unwrap();
    for bound in [&plain, &sectioned] {
        assert!(&gap_sq < bound && bound <= &limit_sq, "{bound}");
    }
    assert!(
        sectioned_cells < plain_cells,
        "{sectioned_cells} cells against {plain_cells}"
    );
}

#[test]
fn boolean_reads_the_bow_on_an_exact_carrier_edge() {
    use super::super::{
        NumericalOptions, build_with_native_trims,
        test_fixture::{bowed_copy, quarter},
        tolerance::EntityKind,
    };
    let definition = quarter();
    let (copy, key) = bowed_copy(&definition, "0.006");
    let mut dec = Decider::default();
    let body = build_with_native_trims(
        definition,
        vec![copy],
        NumericalOptions::default(),
        &mut dec,
    )
    .unwrap();
    assert!(body.stored_tolerance(EntityKind::Edge, &key).is_none());
    let bounds = body.boolean_edge_bounds(&mut dec).unwrap();
    assert!(bounds.as_map()[key.as_str()] >= Rational::from_ratio(45, 10_000).unwrap());
}

/// An edge that ordinary admission stored as exact from its samples, left
/// as it is by a certified rebuild. It is published with the gap proved for
/// it, and the edges with no gap stay as they were.
#[test]
fn an_unchanged_edge_carries_its_proved_bow() {
    use super::super::{
        NumericalOptions, build_with_native_trims,
        test_fixture::{bowed_copy, quarter},
        tolerance::EntityKind,
    };
    let definition = quarter();
    let (copy, key) = bowed_copy(&definition, "0.006");
    let mut dec = Decider::default();
    let body = build_with_native_trims(
        definition.clone(),
        vec![copy.clone()],
        NumericalOptions::default(),
        &mut dec,
    )
    .unwrap();
    assert!(body.stored_tolerance(EntityKind::Edge, &key).is_none());
    let bow = Rational::from_ratio(45, 10_000).unwrap();
    let (smaller, _) = bowed_copy(&definition, "0.001");
    let other = build_with_native_trims(
        definition.clone(),
        vec![smaller],
        NumericalOptions::default(),
        &mut dec,
    )
    .unwrap();
    let wrong = other.boolean_edge_bounds(&mut dec).unwrap();
    let refusal = body
        .rebuild_with_certified_edges(definition.clone(), vec![copy.clone()], &wrong, &mut dec)
        .expect_err("a different body's proof must be refused");
    assert_eq!(refusal.code, "numerical.edge-proof");

    let proved = body.boolean_edge_bounds(&mut dec).unwrap();
    let next = body
        .rebuild_with_certified_edges(definition.clone(), vec![copy], &proved, &mut dec)
        .unwrap();
    let stored = next
        .stored_tolerance(EntityKind::Edge, &key)
        .expect("the bowed rim is not exact");
    assert!(stored.mm() >= &bow);
    assert!(certified_edge_keys(next.evidence()).any(|scope| scope == key));
    for edge in definition.edges.iter().filter(|edge| edge.key != key) {
        assert_eq!(
            next.stored_tolerance(EntityKind::Edge, &edge.key),
            body.stored_tolerance(EntityKind::Edge, &edge.key),
            "{}",
            edge.key
        );
    }
}

#[test]
fn ordinary_continuation_keeps_main_format_handover() {
    use super::super::{
        NumericalOptions, build_with_native_trims,
        test_fixture::{bowed_copy, quarter},
    };
    use catallax_numbers::transfer::{Codec, Reader, Registry, Writer, decode, encode, invalid};

    struct MainFormat(NumericalBody);

    impl Codec for MainFormat {
        fn write(&self, writer: &mut Writer<'_>) -> Result<(), Refusal> {
            self.0.write(writer)
        }

        fn read(reader: &mut Reader<'_>) -> Result<Self, Refusal> {
            if reader.take(8)? != b"CXNUMB04" {
                return Err(invalid("expected the main numerical body layout"));
            }
            Ok(Self(NumericalBody {
                source: Codec::read(reader)?,
                source_native_trims: Codec::read(reader)?,
                source_sampled_carriers: Codec::read(reader)?,
                sampled_carriers: Codec::read(reader)?,
                native_trims: Codec::read(reader)?,
                history: Codec::read(reader)?,
                definition: Codec::read(reader)?,
                options: Codec::read(reader)?,
                model: Codec::read(reader)?,
                body: Codec::read(reader)?,
                evidence: Codec::read(reader)?,
                tolerances: Codec::read(reader)?,
                import_gaps: Vec::new(),
            }))
        }

        fn register(registry: &mut Registry) {
            NumericalBody::register(registry);
        }
    }

    let mut dec = Decider::default();
    let mut definition = quarter();
    definition.name = "original quarter".into();
    let (original, _) = bowed_copy(&definition, "0.001");
    let options = NumericalOptions::default();
    let source = build_with_native_trims(
        definition.clone(),
        vec![original.clone()],
        options.clone(),
        &mut dec,
    )
    .unwrap();
    definition.name = "edited quarter".into();
    let (edited, _) = bowed_copy(&definition, "0.002");
    let next = source
        .rebuild_with_native_trims(definition, vec![edited.clone()], options, &mut dec)
        .unwrap();

    let bytes = encode(&MainFormat(next.clone()), &mut dec).unwrap();
    let MainFormat(decoded) = decode(&bytes, &mut dec).unwrap();
    assert_eq!(decoded.source_definition().name, "original quarter");
    assert_eq!(decoded.definition().name, "edited quarter");
    let [previous] = decoded.history() else {
        panic!("one previous admission must be retained");
    };
    assert_eq!(previous.definition.name, "original quarter");
    for (trims, expected) in [
        (decoded.source_native_trims.as_slice(), &original),
        (decoded.native_trims(), &edited),
        (previous.native_trims.as_slice(), &original),
    ] {
        let [trim] = trims else {
            panic!("one native trim must be retained");
        };
        assert_eq!(trim.face, expected.face);
        assert_eq!(trim.edge, expected.edge);
        assert_eq!(trim.boundary, expected.boundary);
        assert_eq!(trim.use_index, expected.use_index);
        assert!(trim.curve.same_definition(&expected.curve));
    }
    assert_eq!(decoded.counts(), next.counts());
    assert_eq!(decoded.tolerances().entities, next.tolerances().entities);
}

#[test]
fn certified_boolean_admits_a_gap_just_under_the_cap() {
    use super::super::{
        NumericalOptions, build, build_with_native_trims,
        test_fixture::{bowed_copy, quarter},
        tolerance::EntityKind,
    };

    let definition = quarter();
    let (copy, key) = bowed_copy(&definition, "0.0076");
    let options = NumericalOptions {
        tolerance_mm: Rational::parse("0.006").unwrap(),
        vertex_tolerance_mm: Some(Rational::parse("0.01").unwrap()),
    };
    let mut dec = Decider::default();
    let source = build(definition.clone(), options.clone(), &mut dec).unwrap();
    let ordinary = build_with_native_trims(
        definition.clone(),
        vec![copy.clone()],
        options.clone(),
        &mut dec,
    )
    .expect_err("ordinary admission pads the midpoint gap past the cap");
    assert_eq!(ordinary.code, "numbers.numerical-tolerance-exceeded");

    let proved = source.boolean_edge_bounds(&mut dec).unwrap();
    let next = source
        .rebuild_with_certified_edges(definition, vec![copy], &proved, &mut dec)
        .unwrap();
    let certified_bytes = catallax_numbers::transfer::encode(&next, &mut dec).unwrap();
    let next: NumericalBody =
        catallax_numbers::transfer::decode(&certified_bytes, &mut dec).unwrap();
    let stored = next.stored_tolerance(EntityKind::Edge, &key).unwrap().mm();
    let midpoint_gap = Rational::parse("0.0057").unwrap();
    assert!(stored >= &midpoint_gap && stored <= &options.tolerance_mm);

    let edge = next
        .definition()
        .edges
        .iter()
        .find(|edge| edge.key == key)
        .unwrap();
    let (index, vertex) = next
        .definition()
        .vertices
        .iter()
        .enumerate()
        .find(|(index, _)| !edge.vertices.contains(index))
        .unwrap();
    let mut moved = next.definition().vertices[index].position.clone();
    moved[0] = &moved[0] + &Rational::from_ratio(1, 100_000_000).unwrap();
    let repaired = next.repair_vertex(&vertex.key, moved, &mut dec).unwrap();
    assert_eq!(
        repaired
            .stored_tolerance(EntityKind::Edge, &key)
            .unwrap()
            .mm(),
        stored
    );
}

#[test]
fn published_bound_covers_the_bow_on_the_second_face() {
    use super::super::tolerance::EntityKind;
    use super::super::{
        NumericalOptions, build,
        test_fixture::{bowed_copy, quarter},
    };
    use catallax_numbers::with_operation_budget;

    let definition = quarter();
    let (mut copy, key) = bowed_copy(&definition, "0.006");
    let mut controls: Vec<_> = copy.curve.controls().cloned().collect();
    controls[1].y = controls[0].y.clone();
    copy.curve = BSplineCurve::new(
        3,
        copy.curve.knots().to_vec(),
        controls,
        copy.curve.weights().cloned().collect(),
        &mut Decider::default(),
    )
    .unwrap();
    let index = definition
        .edges
        .iter()
        .position(|edge| edge.key == key)
        .unwrap();
    let mut dec = Decider::default();
    let body = build(definition.clone(), NumericalOptions::default(), &mut dec).unwrap();
    let selected = BTreeSet::from([index]);
    let checked = body
        .rebuild_with_certified_edges(
            definition.clone(),
            vec![copy.clone()],
            &body.boolean_edge_bounds(&mut dec).unwrap(),
            &mut dec,
        )
        .unwrap();
    // The axial gap is 3 * 0.006 * t² * (1-t), maximized at t=2/3.
    let interior_gap = Rational::from_ratio(1, 375).unwrap();
    let stored = checked.stored_tolerance(EntityKind::Edge, &key).unwrap();
    let bound = checked.boolean_edge_bounds(&mut dec).unwrap();
    assert!(bound.as_map()[key.as_str()] >= interior_gap);
    assert!(stored.mm() >= &interior_gap);
    let use_bounds = super::super::tolerance::proved_uses(checked.definition(), checked.evidence());
    for (&(face, _, _), upper) in &use_bounds[&index] {
        if face == 4 {
            assert!(upper >= &interior_gap);
        } else {
            assert!(upper < &Rational::from_ratio(1, 1_000).unwrap());
        }
    }
    assert_eq!(use_bounds[&index].len(), 2);
    assert!(certified_edge_keys(checked.evidence()).any(|scope| scope == key));

    let vertex = (0..definition.vertices.len())
        .find(|i| !definition.edges[index].vertices.contains(i))
        .unwrap();
    let vertex = &definition.vertices[vertex];
    let mut moved = vertex.position.clone();
    moved[0] = &moved[0] + &Rational::from_ratio(1, 100_000_000).unwrap();
    let repaired = checked.repair_vertex(&vertex.key, moved, &mut dec).unwrap();
    assert!(certified_edge_keys(repaired.evidence()).any(|scope| scope == key));
    assert_eq!(
        repaired.stored_tolerance(EntityKind::Edge, &key),
        Some(stored)
    );

    let (refitted, rows) = checked
        .refit_face_copies(&Rational::from_ratio(1, 1000).unwrap(), &mut dec)
        .unwrap();
    assert!(rows.iter().any(|row| row.edge == key));
    assert!(certified_edge_keys(refitted.evidence()).any(|scope| scope == key));
    assert!(refitted.stored_tolerance(EntityKind::Edge, &key).unwrap() < stored);

    let sample_cap = Rational::from_ratio(265, 100_000).unwrap();
    let grid_max = (0..=8)
        .map(|i| {
            let t = Rational::from_ratio(i, 8).unwrap();
            &Rational::from_ratio(18, 1000).unwrap() * &(&(&t * &t) * &(Rational::one() - t))
        })
        .max()
        .unwrap();
    assert!(grid_max < sample_cap && sample_cap < interior_gap);
    let refusal = certified_bounds(
        &definition,
        std::slice::from_ref(&copy),
        &selected,
        &sample_cap,
        ProofMode::Boolean,
        &mut dec,
    )
    .unwrap_err();
    assert_eq!(refusal.code, "numerical.edge-proof");

    let before = dec.stats().work;
    let tight_cap = Rational::from_ratio(268, 100_000).unwrap();
    let proof = certified_bounds(
        &definition,
        std::slice::from_ref(&copy),
        &selected,
        &tight_cap,
        ProofMode::Boolean,
        &mut dec,
    )
    .unwrap();
    let upper = proof[&index].values().max().unwrap();
    assert!(upper >= &interior_gap && upper <= &tight_cap);
    assert!(dec.stats().work > before);

    let (limited, work) = with_operation_budget(1, || {
        certified_bounds(
            &definition,
            &[copy],
            &selected,
            &body.options().tolerance_mm,
            ProofMode::Boolean,
            &mut dec,
        )
    });
    assert_eq!(limited.unwrap_err().code, "numbers.operation-budget");
    assert!(work.exhausted);
}

#[test]
fn public_circle_proof_keeps_its_interval_work_limit() {
    let definition = super::super::test_fixture::quarter();
    let (copy, key) = super::super::test_fixture::bowed_copy(&definition, "0.006");
    let mut dec = Decider::default();
    let body =
        super::super::build_with_native_trims(definition, vec![copy], Default::default(), &mut dec)
            .unwrap();
    let limit = Tolerance::new(Rational::from_ratio(1, 100).unwrap()).unwrap();
    let public = prove_numerical_edges(&body, &limit, 1_000, &AtomicBool::new(false));
    let edge = public
        .edges
        .iter()
        .find(|edge| edge.edge == EdgeProofKey::Numerical(key.clone()))
        .unwrap();
    assert_eq!(
        edge.outcome,
        EdgeProofOutcome::CouldNotProve(EdgeProofFailure::WorkCap)
    );
    assert!(body.boolean_edge_bounds(&mut dec).unwrap().as_map()[key.as_str()] <= *limit.mm());
    let bounds = body.edge_edit_bounds(&mut dec).unwrap();
    let bound = &bounds.as_map()[key.as_str()];
    assert!(*bound >= Rational::from_ratio(45, 10_000).unwrap());
    assert!(bound <= limit.mm());
}
