//! Native admission must not inherit proof gates or invent material closure.
mod common;
#[path = "common/elliptic_body.rs"]
mod elliptic_body;
#[path = "common/selected_ellipse.rs"]
mod selected_ellipse;
#[path = "common/shared_curve.rs"]
mod shared_curve;

use catallax_import::{
    geometry_source::{self, ParsedStep, Topology},
    sha256_hex,
    tolerant::{
        self,
        opened::{self, BodyView, Tier},
    },
};
use catallax_numbers::{Decider, with_operation_budget};
use catallax_recipe::StepId;
use common::{BoxFixture, box_step, r};

fn checks() -> catallax_topology::numerical::NumericalOptions {
    Default::default()
}

fn open(source: &str) -> opened::OpenedStep {
    let (result, work) = with_operation_budget(20_000_000, || {
        opened::open_step(
            source.as_bytes(),
            &sha256_hex(source.as_bytes()),
            &StepId::new("native-case").unwrap(),
            Default::default(),
            &mut Decider::default(),
        )
    });
    assert!(
        !work.exhausted,
        "the regression must exercise geometry, not a resource cutoff"
    );
    result.unwrap()
}

#[test]
fn native_entity_tolerances_absorb_shared_vertex_error_beyond_the_checked_cap() {
    let original = box_step(BoxFixture::new(["2", "3", "4"]));
    let mut dec = Decider::default();
    let parsed = ParsedStep::read(original.as_bytes(), &mut dec).unwrap();
    let vertex = parsed
        .entities()
        .find(|&entity| {
            parsed
                .entity_types(entity)
                .unwrap()
                .contains(&"VERTEX_POINT")
        })
        .unwrap();
    let Topology::Vertex(point) = parsed.topology(vertex, &mut dec).unwrap() else {
        unreachable!()
    };
    let prefix = format!("#{point}=");
    let source = original
        .lines()
        .map(|line| {
            if line.starts_with(&prefix) {
                format!("#{point}=CARTESIAN_POINT('',(0.1,0.,0.));")
            } else {
                line.to_owned()
            }
        })
        .collect::<Vec<_>>()
        .join("\n");
    let open_at = |budget| {
        with_operation_budget(budget, || {
            opened::open_step(
                source.as_bytes(),
                &sha256_hex(source.as_bytes()),
                &StepId::new("native-case").unwrap(),
                Default::default(),
                &mut Decider::default(),
            )
        })
        .0
        .unwrap()
    };
    let minimum_base_work = 427_829;
    assert_eq!(
        open_at(minimum_base_work).bodies()[0].tier(),
        Tier::TolerantSolid
    );
    let opened = open(&source);
    assert_eq!(opened.bodies()[0].tier(), Tier::TolerantSolid);
    assert!(opened.bodies()[0].checked_refusal().is_some());
    assert!(opened.bodies()[0].refusal().is_none());
    let BodyView::Tolerant { import, body } = opened.body(0).unwrap() else {
        panic!("measured native geometry required")
    };
    let solid = &import.bodies()[body];
    let counts = solid.counts();
    assert_eq!((counts.faces, counts.edges, counts.vertices), (6, 12, 8));
    assert!(
        solid
            .definition()
            .vertices()
            .iter()
            .any(|vertex| vertex.tolerance_mm() > &r("0.01"))
    );
    assert!(
        import
            .evidence()
            .sampled_checks
            .iter()
            .any(|check| check.maximum_residual_mm > 0.09)
    );
    let controls = opened.saved_controls();
    let replayed = opened::reopen(
        source.as_bytes(),
        &controls,
        &StepId::new("native-case").unwrap(),
        &mut Decider::default(),
    )
    .unwrap();
    assert_eq!(replayed.bodies()[0].tier(), Tier::TolerantSolid);
    let BodyView::Tolerant { import: replay, .. } = replayed.body(0).unwrap() else {
        unreachable!()
    };
    assert_eq!(
        serde_json::to_value(import.evidence()).unwrap(),
        serde_json::to_value(replay.evidence()).unwrap()
    );
}

const TUBE: &str = "ISO-10303-21;\nHEADER;FILE_SCHEMA(('AUTOMOTIVE_DESIGN'));ENDSEC;DATA;\n\
#1=CARTESIAN_POINT('',(0.,0.,0.));#2=CARTESIAN_POINT('',(0.,0.,1.));\n\
#3=CARTESIAN_POINT('',(1.,0.,0.));#4=CARTESIAN_POINT('',(1.,0.,1.));\n\
#5=CARTESIAN_POINT('',(0.,1.,0.));#6=CARTESIAN_POINT('',(0.,1.,1.));\n\
#7=CARTESIAN_POINT('',(0.,0.,0.));#8=CARTESIAN_POINT('',(0.,0.,1.));\n\
#9=B_SPLINE_SURFACE_WITH_KNOTS('',1,1,((#1,#2),(#3,#4),(#5,#6),(#7,#8)),.UNSPECIFIED.,.T.,.F.,.F.,(2,1,1,2),(2,2),(0.,1.,2.,3.),(0.,1.),.UNSPECIFIED.);\n\
#10=ADVANCED_FACE('',(),#9,.T.);#11=CLOSED_SHELL('',(#10));#12=MANIFOLD_SOLID_BREP('',#11);\n\
#90=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));\n\
#91=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNIT_ASSIGNED_CONTEXT((#90))REPRESENTATION_CONTEXT('',''));\n\
ENDSEC;END-ISO-10303-21;";

#[test]
fn declared_closed_spline_directions_do_not_cap_an_edgeless_open_tube() {
    for source in [
        TUBE.to_owned(),
        TUBE.replace(".UNSPECIFIED.,.T.,.F.,.F.,", ".UNSPECIFIED.,.T.,.T.,.F.,"),
    ] {
        let opened = open(&source);
        assert_eq!(opened.bodies()[0].tier(), Tier::SurfaceBody);
        let BodyView::Surfaces { source, .. } = opened.body(0).unwrap() else {
            panic!("open tube must remain retained geometry")
        };
        let source = source.materialize(&mut Decider::default()).unwrap();
        assert_eq!(source.shells()[0].faces.len(), 1);
        assert!(
            matches!(opened.bodies()[0].refusal(), Some(tolerant::Error::Numerical(error)) if error.code == "import.tolerant-broken-topology")
        );
    }
}

#[test]
fn sewing_does_not_match_bowed_spline_edges_by_endpoints_alone() {
    let source = "ISO-10303-21;HEADER;FILE_SCHEMA(('AUTOMOTIVE_DESIGN'));ENDSEC;DATA;\n\
#1=CARTESIAN_POINT('',(0.,0.,0.));#2=CARTESIAN_POINT('',(1.,0.,0.));\n\
#3=CARTESIAN_POINT('',(0.5,1.,0.));#4=CARTESIAN_POINT('',(0.5,-1.,0.));\n\
#5=DIRECTION('',(1.,0.,0.));#6=DIRECTION('',(-1.,0.,0.));#7=DIRECTION('',(0.,0.,1.));\n\
#8=VECTOR('',#5,1.);#9=VECTOR('',#6,1.);#10=AXIS2_PLACEMENT_3D('',#1,#7,#5);#11=PLANE('',#10);\n\
#12=B_SPLINE_CURVE_WITH_KNOTS('',2,(#1,#3,#2),.UNSPECIFIED.,.F.,.F.,(3,3),(0.,1.),.UNSPECIFIED.);\n\
#13=B_SPLINE_CURVE_WITH_KNOTS('',2,(#1,#4,#2),.UNSPECIFIED.,.F.,.F.,(3,3),(0.,1.),.UNSPECIFIED.);\n\
#14=LINE('',#2,#9);#15=LINE('',#1,#8);#16=VERTEX_POINT('',#1);#17=VERTEX_POINT('',#2);\n\
#18=EDGE_CURVE('',#16,#17,#12,.T.);#19=EDGE_CURVE('',#17,#16,#14,.T.);\n\
#20=EDGE_CURVE('',#17,#16,#13,.F.);#21=EDGE_CURVE('',#16,#17,#15,.T.);\n\
#22=ORIENTED_EDGE('',*,*,#18,.T.);#23=ORIENTED_EDGE('',*,*,#19,.T.);\n\
#24=ORIENTED_EDGE('',*,*,#20,.T.);#25=ORIENTED_EDGE('',*,*,#21,.T.);\n\
#26=EDGE_LOOP('',(#22,#23));#27=EDGE_LOOP('',(#24,#25));#28=FACE_OUTER_BOUND('',#26,.T.);#29=FACE_OUTER_BOUND('',#27,.T.);\n\
#30=ADVANCED_FACE('',(#28),#11,.T.);#31=ADVANCED_FACE('',(#29),#11,.F.);\n\
#32=CLOSED_SHELL('',(#30,#31));#33=MANIFOLD_SOLID_BREP('',#32);\n\
#90=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));\n\
#91=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNIT_ASSIGNED_CONTEXT((#90))REPRESENTATION_CONTEXT('',''));ENDSEC;END-ISO-10303-21;";
    let opened = open(source);
    assert_eq!(opened.bodies()[0].tier(), Tier::SurfaceBody);
    let BodyView::Surfaces { source, .. } = opened.body(0).unwrap() else {
        panic!("different finite spline images must not become a closed solid")
    };
    let source = source.materialize(&mut Decider::default()).unwrap();
    assert_eq!(source.shells()[0].faces.len(), 2);
    assert_eq!(source.edges().len(), 4);
}

#[test]
fn selected_elliptical_extrusion_export() {
    let source = common::elliptical_extrusion::SOURCE
        .replace("(-2.,0.,", "(-1.,0.,")
        .replace(",2.,1.);", ",1.,0.5);");
    for allowance in [20_000_000, u64::MAX] {
        let (opened, work) = with_operation_budget(allowance, || {
            opened::open_step(
                source.as_bytes(),
                &sha256_hex(source.as_bytes()),
                &StepId::new("aligned-ellipse").unwrap(),
                Default::default(),
                &mut Decider::default(),
            )
        });
        assert!(!work.exhausted);
        let opened = opened.unwrap();
        assert!(matches!(opened.body(0), Some(BodyView::Tolerant { .. })));
        let (file, work) = with_operation_budget(allowance, || {
            opened.export_step_document(&mut Decider::default())
        });
        assert!(!work.exhausted);
        let file = file.unwrap();
        let parsed = ParsedStep::read(file.bytes(), &mut Decider::default()).unwrap();
        assert_eq!(parsed.representation(46).unwrap().items, [41]);
        let root = selected_ellipse::assert_selected_ellipse(&parsed, 41, false);
        assert_eq!(file.bodies()[0].roots, [root]);
        if let Ok(folder) = std::env::var("CATALLAX_HEALING_EVIDENCE") {
            std::fs::create_dir_all(&folder).unwrap();
            std::fs::write(
                std::path::Path::new(&folder).join(format!("ellipse-{allowance}.step")),
                file.bytes(),
            )
            .unwrap();
        }
    }
}

#[test]
fn tighter_receiver_reports_the_elliptic_seam_instead_of_installing_a_spline() {
    use catallax_shapes::{Curve, Surface};
    use catallax_step::numerical::{NumericalStepOptions, ReceiverProfile};

    let mut definition = elliptic_body::definition();
    let wall = definition
        .faces
        .iter_mut()
        .find(|face| matches!(face.surface, Surface::EllipticCylinder(_)))
        .unwrap();
    let shift = r("0.002");
    for point in wall.loops[0].iter_mut().flat_map(|trim| &mut trim.uv) {
        point[0] = &point[0] + &shift;
    }
    let seam = wall.loops[0]
        .iter()
        .map(|trim| &definition.edges[trim.edge])
        .find(|edge| matches!(edge.curve, Curve::Line(_)))
        .unwrap()
        .key
        .clone();
    let mut dec = Decider::default();
    let mut options = checks();
    options.tolerance_mm = r("0.01");
    let shifted = catallax_topology::numerical::build(definition, options, &mut dec).unwrap();
    let receiver = ReceiverProfile {
        name: "tight".into(),
        tolerance_mm: r("0.0001"),
    };
    let file = catallax_step::numerical::build(
        &shifted,
        &NumericalStepOptions {
            receiver: Some(receiver),
            ..Default::default()
        },
        &mut dec,
    )
    .unwrap();
    let report = file.report().receiver.as_ref().unwrap();
    assert!(report.refits.iter().all(|row| row.edge != seam));
    assert!(
        report
            .residuals
            .iter()
            .any(|row| row.entity.key == seam && row.receiver_tolerance_mm > r("0.0001"))
    );
}

#[test]
fn shifted_elliptic_wall_writes_an_elementary_seam_on_both_sheets() {
    use catallax_shapes::{BSplineCurve, Curve, Point3, Surface};
    use catallax_topology::{Sense, numerical as n};

    let mut definition = elliptic_body::definition();
    let mut dec = Decider::default();
    let period = catallax_numbers::Ball::pi(128).mid() * r("2");
    let wall = definition
        .faces
        .iter_mut()
        .find(|face| matches!(face.surface, Surface::EllipticCylinder(_)))
        .unwrap();
    let minimum_u = wall.loops[0]
        .iter()
        .flat_map(|trim| &trim.uv)
        .map(|point| &point[0])
        .min()
        .unwrap();
    let shift = &period - minimum_u;
    let mut bindings = Vec::new();
    for (use_index, trim) in wall.loops[0].iter_mut().enumerate() {
        for point in &mut trim.uv {
            point[0] = &point[0] + &shift;
        }
        let edge = &definition.edges[trim.edge];
        if !matches!(edge.curve, Curve::Line(_)) {
            continue;
        }
        let mut parameters = edge.parameters.clone();
        parameters.sort();
        let [lo, hi] = parameters.each_ref();
        let mut ends = trim.uv.clone();
        if (trim.sense == Sense::Same) != (edge.parameters[0] < edge.parameters[1]) {
            ends.reverse();
        }
        let controls = ends
            .map(|[u, v]| Point3::new(u.into(), v.into(), 0.into()))
            .to_vec();
        let curve = BSplineCurve::new(
            1,
            vec![lo.clone(), lo.clone(), hi.clone(), hi.clone()],
            controls,
            vec![catallax_numbers::Real::one(); 2],
            &mut dec,
        )
        .unwrap();
        bindings.push(n::NumericalNativeTrim {
            face: wall.key.clone(),
            boundary: 0,
            use_index,
            edge: edge.key.clone(),
            tag: n::CopyTag::Independent,
            curve,
        });
    }
    assert_eq!(bindings.len(), 2);
    let shifted = n::build(definition.clone(), checks(), &mut dec).unwrap();
    for binding in bindings {
        let error =
            n::build_with_native_trims(definition.clone(), vec![binding], checks(), &mut dec)
                .unwrap_err();
        assert_eq!(error.code, "numerical.invalid-trim");
        assert_eq!(
            error.detail,
            "an elliptic wall seam requires its elementary trim"
        );
    }
    let file = catallax_step::numerical::build(&shifted, &Default::default(), &mut dec).unwrap();
    // The raw reader test inspects the two pcurves attached to its oriented
    // edge occurrences, not the order of references in the STEP entity.
    if let Some(folder) = std::env::var_os("CATALLAX_HEALING_EVIDENCE") {
        std::fs::write(
            std::path::Path::new(&folder).join("shifted-ellipse.step"),
            file.bytes(),
        )
        .unwrap();
    }
}

#[test]
fn exported_ellipse_extrusion_has_a_continuous_side_uv_wire() {
    use catallax_import::geometry_source::{AngleUnit, Curve, Geometry, Surface};
    use catallax_import::tolerant::native::NativeUvCurve;
    use std::collections::BTreeMap;

    let source = common::elliptical_extrusion::SOURCE.as_bytes();
    let (import, work) = with_operation_budget(20_000_000, || {
        tolerant::admission::import_step(
            source,
            &sha256_hex(source),
            Default::default(),
            &mut Decider::default(),
        )
    });
    assert!(!work.exhausted);
    let import = import.unwrap();
    for tolerance in import
        .evidence()
        .tolerances
        .iter()
        .filter(|row| row.kind == "vertex")
    {
        assert!(
            tolerance.maximum_sample_residual_mm < 1e-6,
            "a closed conic must start at its fitted source vertex: {tolerance:?}"
        );
    }
    let mut dec = Decider::default();
    let bytes = import.export_body(0, &mut dec).unwrap().into_bytes();
    if let Ok(folder) = std::env::var("CATALLAX_HEALING_EVIDENCE") {
        std::fs::write(
            std::path::Path::new(&folder).join("native-ellipse.step"),
            &bytes,
        )
        .unwrap();
    }
    let parsed = ParsedStep::read(&bytes, &mut dec).unwrap();
    let side = parsed
        .entities()
        .find(|&id| {
            matches!(
                parsed.geometry(id, &mut dec),
                Ok(Geometry::Surface(Surface::Extrusion(..)))
            )
        })
        .unwrap();
    let bounds = parsed
        .entities()
        .find_map(|id| match parsed.topology(id, &mut dec) {
            Ok(Topology::Face {
                surface: Some(surface),
                bounds,
                ..
            }) if surface == side => Some(bounds),
            _ => None,
        })
        .unwrap();
    let Topology::FaceBound { loop_id, .. } = parsed.topology(bounds[0], &mut dec).unwrap() else {
        unreachable!()
    };
    let Topology::EdgeLoop(uses) = parsed.topology(loop_id, &mut dec).unwrap() else {
        unreachable!()
    };
    let mut occurrences = BTreeMap::<u64, usize>::new();
    let mut segments = Vec::new();
    for edge_use in uses {
        let Topology::OrientedEdge(edge, forward) = parsed.topology(edge_use, &mut dec).unwrap()
        else {
            unreachable!()
        };
        let Topology::Edge {
            curve: Some(curve),
            same_sense: Some(sense),
            ..
        } = parsed.topology(edge, &mut dec).unwrap()
        else {
            unreachable!()
        };
        let Geometry::Curve(Curve::SurfaceCurve(_, associated, _, _)) =
            parsed.geometry(curve, &mut dec).unwrap()
        else {
            panic!("export must supply the side's curve-on-surface geometry");
        };
        let pcurves = associated
            .into_iter()
            .filter(|&id| {
                matches!(
                    parsed.geometry(id, &mut dec),
                    Ok(Geometry::Curve(Curve::Pcurve(surface, _))) if surface == side
                )
            })
            .collect::<Vec<_>>();
        let occurrence = occurrences.entry(edge).or_default();
        let pcurve = pcurves[*occurrence];
        *occurrence += 1;
        let charts = parsed
            .curve_charts(pcurve, &r("1"), AngleUnit::Radians, &mut dec)
            .unwrap();
        let limits = charts
            .iter()
            .fold([f64::INFINITY, f64::NEG_INFINITY], |limits, chart| {
                [
                    limits[0].min(chart.domain()[0][0].as_ref().unwrap().to_f64_nearest()),
                    limits[1].max(chart.domain()[0][1].as_ref().unwrap().to_f64_nearest()),
                ]
            });
        let carrier =
            NativeUvCurve::from_source(&parsed, pcurve, AngleUnit::Radians, &mut dec).unwrap();
        let mut endpoints = limits.map(|limit| carrier.sample(limit, &mut dec).unwrap().0);
        if forward != sense {
            endpoints.reverse();
        }
        segments.push(endpoints);
    }
    for index in 0..segments.len() {
        let end = segments[index][1];
        let next = segments[(index + 1) % segments.len()][0];
        assert!(
            (end[0] - next[0]).hypot(end[1] - next[1]) < 1e-5,
            "UV wire jumps sheets: {end:?} -> {next:?}"
        );
    }
}

#[test]
fn selected_body_step_report_does_not_disclose_sibling_geometry_or_repairs() {
    let mut first = BoxFixture::new(["2", "3", "4"]);
    first.shift = Some((0, [r("0.001"), r("0"), r("0")]));
    let mut second = BoxFixture::new(["2", "3", "4"]);
    second.shift = Some((0, [r("0.001"), r("0"), r("0")]));
    second.origin = [r("20"), r("0"), r("0")];
    let source = common::boxes_step(&[first, second]);
    let mut dec = Decider::default();
    let native = tolerant::admission::import_step(
        source.as_bytes(),
        &sha256_hex(source.as_bytes()),
        Default::default(),
        &mut dec,
    )
    .unwrap();
    let selected = native.bodies()[0].name();
    let sibling = native.bodies()[1].name();
    assert!(
        native
            .evidence()
            .native_trims
            .iter()
            .any(|trim| trim.body == sibling)
    );
    assert!(
        serde_json::to_value(&native.evidence().repairs)
            .unwrap()
            .as_array()
            .unwrap()
            .iter()
            .any(|repair| repair["body"] == sibling)
    );
    let bytes = native.export_body(0, &mut dec).unwrap().into_bytes();
    let parsed = ParsedStep::read(&bytes, &mut dec).unwrap();
    let roots = parsed
        .entities()
        .filter(|&entity| {
            matches!(
                parsed.topology(entity, &mut dec),
                Ok(Topology::Solid { .. } | Topology::SurfaceModel(_) | Topology::FaceModel(_))
            )
        })
        .collect::<Vec<_>>();
    assert_eq!(
        roots,
        vec![selected.strip_prefix('#').unwrap().parse::<u64>().unwrap()],
        "body-local STEP exposed an unselected body root"
    );
    let text = std::str::from_utf8(&bytes).unwrap();
    let json = text
        .split("/* CATALLAX_REPORT_JSON ")
        .skip(1)
        .map(|part| part.split_once(" */").unwrap().0)
        .collect::<String>();
    let report: serde_json::Value = serde_json::from_str(&json).unwrap();
    let evidence = &report["source_document_evidence"];
    for field in [
        "tolerances",
        "sampled_checks",
        "repairs",
        "topology_checks",
        "topology_measurements",
        "warnings",
        "native_domains",
    ] {
        for record in evidence[field].as_array().unwrap() {
            if !record["body"].is_null() {
                assert_eq!(
                    record["body"], selected,
                    "sibling record escaped through {field}"
                );
            }
        }
    }
    // The file's own curves say where the edges lie on their faces.
    assert!(evidence.get("native_trims").is_none());
    assert!(
        evidence["repairs"]
            .as_array()
            .unwrap()
            .iter()
            .any(|repair| repair["body"] == selected)
    );
    for check in report["export_checks"].as_array().unwrap() {
        assert_eq!(check["body"], selected);
    }
}

/// A box that its file gives as loose surfaces, whose faces share no edge and are marked
/// inside out. It is a solid only once it is sewn, so only then can it be told where its
/// material is. What is saved of
/// it must say so.
#[test]
fn a_sewn_body_is_saved_with_its_faces_the_right_way_round() {
    let mut own = 5000;
    let mut copies = String::new();
    let boxed = box_step(BoxFixture::new(["2", "3", "4"]));
    let lines: Vec<&str> = boxed.lines().collect();
    let edge_of = |id: &str| {
        let line = lines
            .iter()
            .find(|line| line.starts_with(&format!("#{id}=")));
        line.expect("an edge").split_once('=').unwrap().1.to_owned()
    };
    let mut seen = std::collections::BTreeSet::new();
    let mut source = String::new();
    for line in &lines {
        let mut line = (*line).to_owned();
        if line.contains("=ORIENTED_EDGE(") {
            let from = line.rfind('#').unwrap() + 1;
            let to = from + line[from..].find(',').unwrap();
            let id = line[from..to].to_owned();
            if !seen.insert(id.clone()) {
                own += 1;
                copies += &format!("#{own}={}\n", edge_of(&id));
                line.replace_range(from..to, &own.to_string());
            }
        } else if line.contains("=ADVANCED_FACE(") || line.contains("BOUND(") {
            let at = line.rfind(",.").unwrap() + 2;
            let turned = if &line[at..=at] == "T" { "F" } else { "T" };
            line.replace_range(at..=at, turned);
        } else if line.starts_with("END-ISO") {
            let end = source.rfind("ENDSEC;").unwrap();
            source.insert_str(end, &copies);
        }
        source += &line;
        source.push('\n');
    }
    let source = {
        let at = source.find("MANIFOLD_SOLID_BREP(").expect("a solid");
        let from = at + source[at..].find('#').unwrap();
        let to = from + source[from..].find(')').unwrap();
        format!(
            "{}SHELL_BASED_SURFACE_MODEL('',({})){}",
            &source[..at],
            &source[from..to],
            &source[to + 1..]
        )
        .replace("CLOSED_SHELL", "OPEN_SHELL")
    };
    let native = tolerant::admission::import_step(
        source.as_bytes(),
        &sha256_hex(source.as_bytes()),
        Default::default(),
        &mut Decider::default(),
    )
    .unwrap();
    assert!(native.bodies()[0].counts().closed);
    let saved = native.export_body(0, &mut Decider::default()).unwrap();
    let parsed = ParsedStep::read(saved.bytes(), &mut Decider::default()).unwrap();
    let bodies = parsed.model_declarations(&mut Decider::default()).unwrap();
    assert_eq!(bodies.len(), 1);
    assert!(parsed.turned_faces(bodies[0].entity).is_empty());
    assert!(parsed.unsure_side(bodies[0].entity).is_none());
}

/// A file with thousands of bodies is saved one body after the other. Each save must
/// cost what the body costs, however many others the file has.
#[test]
fn saving_a_body_costs_the_same_beside_many_others() {
    let work = |count: usize| {
        let boxes: Vec<_> = (0..count)
            .map(|index| {
                let mut own = BoxFixture::new(["2", "3", "4"]);
                own.origin[0] = r(&(10 * index).to_string());
                own
            })
            .collect();
        let source = common::boxes_step(&boxes);
        let native = tolerant::admission::import_step(
            source.as_bytes(),
            &sha256_hex(source.as_bytes()),
            Default::default(),
            &mut Decider::default(),
        )
        .unwrap();
        let (saved, work) = with_operation_budget(20_000_000, || {
            native.export_body(0, &mut Decider::default())
        });
        saved.unwrap();
        work.used
    };
    let (alone, among) = (work(1), work(60));
    // The entity numbers of the larger file have more digits.
    assert!(
        among < alone + alone / 10,
        "{alone} alone, {among} among 60"
    );
}

#[test]
fn a_finite_open_spline_cannot_become_closed_by_repeating_its_vertex() {
    let source = common::elliptical_extrusion::SOURCE.replace(
        "#12=ELLIPSE('opposite-axis lower ellipse',#9,2.,1.);",
        "#12=B_SPLINE_CURVE_WITH_KNOTS('',1,(#3,#100),.UNSPECIFIED.,.F.,.F.,(2,2),(0.,1.),.UNSPECIFIED.);",
    ).replace("ENDSEC;\nEND-ISO-10303-21;",
        "#100=CARTESIAN_POINT('',(8.,0.,0.));\nENDSEC;\nEND-ISO-10303-21;");
    let result = tolerant::admission::import_step(
        source.as_bytes(),
        &sha256_hex(source.as_bytes()),
        Default::default(),
        &mut Decider::default(),
    );
    assert!(matches!(&result, Err(tolerant::Error::Numerical(error))
        if error.code == "import.tolerant-broken-topology"));
}

#[test]
fn mixed_angular_contexts_refuse_before_the_default_checked_upgrade() {
    let source = common::declare_degree_unit(common::elliptical_extrusion::SOURCE).replace(
        "ENDSEC;\nEND-ISO-10303-21;",
        "#99994=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNIT_ASSIGNED_CONTEXT((#42,#99990,#44))REPRESENTATION_CONTEXT('',''));\n#99995=ADVANCED_BREP_SHAPE_REPRESENTATION('conflicting prototype units',(#41),#99994);\nENDSEC;\nEND-ISO-10303-21;",
    );
    let (result, work) = with_operation_budget(20_000_000, || {
        opened::open_step(
            source.as_bytes(),
            &sha256_hex(source.as_bytes()),
            &StepId::new("mixed-units").unwrap(),
            Default::default(),
            &mut Decider::default(),
        )
    });
    assert!(!work.exhausted);
    assert!(matches!(&result, Err(tolerant::Error::Numerical(error))
        if error.code == "import.tolerant-ambiguous-units"));
}

#[test]
fn shared_curve_pcurves_stay_with_each_exported_body() {
    use catallax_import::geometry_source::{Curve as SourceCurve, Geometry};
    use std::collections::BTreeSet;

    let fixture = shared_curve::boxes();
    let mut dec = Decider::default();
    let native = tolerant::admission::import_step(
        fixture.source.as_bytes(),
        &sha256_hex(fixture.source.as_bytes()),
        Default::default(),
        &mut dec,
    )
    .unwrap();
    let selected = native.export_body(1, &mut dec).unwrap().into_bytes();
    let parsed = ParsedStep::read(&selected, &mut dec).unwrap();
    for surface in fixture.first_surfaces {
        assert!(
            parsed.entity_types(surface).is_err(),
            "a sibling-only carrier remained reachable from body-local STEP"
        );
    }
    let document = native.export_step(&mut dec).unwrap();
    let parsed = ParsedStep::read(document.bytes(), &mut dec).unwrap();
    for root in fixture.roots {
        for (edge, surfaces) in shared_curve::uses(&parsed, root, &mut dec) {
            let Topology::Edge {
                curve: Some(curve), ..
            } = parsed.topology(edge, &mut dec).unwrap()
            else {
                unreachable!()
            };
            let Geometry::Curve(SourceCurve::SurfaceCurve(_, associated, _, _)) =
                parsed.geometry(curve, &mut dec).unwrap()
            else {
                panic!("each body's edge needs its own surface associations");
            };
            let actual = associated
                .into_iter()
                .map(|id| match parsed.geometry(id, &mut dec).unwrap() {
                    Geometry::Curve(SourceCurve::Pcurve(surface, _)) => surface,
                    Geometry::Surface(_) => id,
                    _ => panic!("invalid curve-on-surface association"),
                })
                .collect::<BTreeSet<_>>();
            assert_eq!(
                actual,
                surfaces.into_iter().collect::<BTreeSet<_>>(),
                "the writer reused another body's pcurve associations"
            );
        }
    }
}

#[test]
fn a_bad_first_body_cannot_refuse_a_usable_later_sibling() {
    let mut later = BoxFixture::new(["2", "3", "4"]);
    later.origin[0] = r("20");
    let source = common::boxes_step(&[BoxFixture::new(["2", "3", "4"]), later]).replacen(
        "MANIFOLD_SOLID_BREP",
        "CSG_SOLID",
        1,
    );
    let opened = open(&source);
    assert_eq!(opened.bodies()[0].tier(), Tier::SurfaceBody);
    assert_eq!(
        opened.bodies()[0].first_blocker(),
        Some(tolerant::admission::NativeStage::BodyBuild)
    );
    assert_eq!(opened.bodies()[1].tier(), Tier::ValidSolid);
    assert!(matches!(opened.body(1), Some(BodyView::Certified { .. })));
    let native = tolerant::admission::import_step(
        source.as_bytes(),
        &sha256_hex(source.as_bytes()),
        Default::default(),
        &mut Decider::default(),
    )
    .unwrap();
    assert_eq!(native.bodies().len(), 1);
    assert_eq!(native.bodies()[0].source_index(), 1);
    let name = native.bodies()[0].name();
    assert!(
        native
            .evidence()
            .tolerances
            .iter()
            .all(|row| row.body == name)
    );
    assert!(native.export_step(&mut Decider::default()).is_err());
    let file = native.export_body(0, &mut Decider::default()).unwrap();
    let parsed = ParsedStep::read(file.bytes(), &mut Decider::default()).unwrap();
    let declarations = parsed.model_declarations(&mut Decider::default()).unwrap();
    assert_eq!(declarations.len(), 1);
    assert_eq!(format!("#{}", declarations[0].entity), name);
}

#[test]
fn main_admission_keeps_a_complete_checked_file_before_optional_boundary_work() {
    let boxes: Vec<_> = (0..20)
        .map(|index| {
            let mut fixture = BoxFixture::new(["2", "3", "4"]);
            fixture.origin[0] = r(&(index * 20).to_string());
            fixture
        })
        .collect();
    let source = common::boxes_step(&boxes);
    let (opened, work) = with_operation_budget(20_000_000, || {
        opened::open_step(
            source.as_bytes(),
            &sha256_hex(source.as_bytes()),
            &StepId::new("boxes").unwrap(),
            Default::default(),
            &mut Decider::default(),
        )
    });
    let opened = opened.unwrap();
    assert!(!work.exhausted);
    assert_eq!(opened.bodies().len(), boxes.len());
    for index in 0..boxes.len() {
        assert_eq!(opened.bodies()[index].tier(), Tier::ValidSolid);
        let BodyView::Certified { model, body } = opened.body(index).unwrap() else {
            panic!("the existing checked result must survive optional boundary work");
        };
        assert_eq!(model.body(body).kind, catallax_topology::BodyKind::Solid);
    }
}

#[test]
fn missing_sphere_pole_edges_are_reconstructed_from_measured_collapse() {
    let source = include_str!("fixtures/half-sphere-missing-poles.step");
    let (native, work) = with_operation_budget(20_000_000, || {
        tolerant::admission::import_step(
            source.as_bytes(),
            &sha256_hex(source.as_bytes()),
            Default::default(),
            &mut Decider::default(),
        )
    });
    let native = native.unwrap();
    assert!(!work.exhausted);
    let inserted = native
        .evidence()
        .repairs
        .iter()
        .filter(|change| {
            matches!(
                change,
                tolerant::healing::HealingChange::DegenerateEdgeInserted { .. }
            )
        })
        .count();
    assert_eq!(inserted, 2);
    assert_eq!(native.bodies()[0].counts().edges, 5);
    let file = native.export_body(0, &mut Decider::default()).unwrap();
    catallax_step::check_seams(file.bytes()).expect("a face copy for each meridian and pole");
    if let Ok(folder) = std::env::var("CATALLAX_HEALING_EVIDENCE") {
        std::fs::write(
            std::path::Path::new(&folder).join("native-poles.step"),
            file.bytes(),
        )
        .unwrap();
    }
}

/// A countersink whose rim touches the plate's edge at a vertex between two
/// collinear lines. OpenCASCADE 8.0.1 calls the top face's two wires
/// intersecting where it finds the touch at the end of the closed rim, and
/// reads the solid as valid once the rim is two edges.
#[test]
fn a_rim_touching_the_boundary_beside_it_is_written_as_two_halves() {
    let source = include_str!("fixtures/countersink-touching-its-edge.step");
    let native = tolerant::admission::import_step(
        source.as_bytes(),
        &sha256_hex(source.as_bytes()),
        Default::default(),
        &mut Decider::default(),
    )
    .unwrap();
    let edges = |bytes: &[u8]| {
        let dec = &mut Decider::default();
        let parsed = ParsedStep::read(bytes, dec).unwrap();
        let mut edges = Vec::new();
        for entity in parsed.entities() {
            if parsed.entity_types(entity).unwrap().contains(&"EDGE_CURVE")
                && let Topology::Edge {
                    vertices, curve, ..
                } = parsed.topology(entity, dec).unwrap()
            {
                edges.push((vertices, curve));
            }
        }
        let closed = edges.iter().filter(|([start, end], _)| start == end);
        let curves = edges.iter().map(|(_, curve)| curve);
        [
            edges.len(),
            closed.count(),
            curves.collect::<std::collections::BTreeSet<_>>().len(),
        ]
    };
    assert_eq!(edges(source.as_bytes()), [16, 2, 16]);
    let file = native.export_body(0, &mut Decider::default()).unwrap();
    // The countersink's floor meets nothing but its seam, and stays one edge.
    // Each half of the rim has traces of its own: a reader finds both ends of
    // a trace that goes once round the cone in the same place.
    assert_eq!(edges(file.bytes()), [17, 1, 17]);
    catallax_step::check_seams(file.bytes()).expect("a face copy for each half");
    let opened = open(std::str::from_utf8(file.bytes()).unwrap());
    assert_eq!(opened.bodies().len(), 1);
    assert_ne!(opened.bodies()[0].tier(), Tier::SurfaceBody);
}

/// The faces, edges, vertices and shells of a file's one body, which opens as a
/// tolerant solid, and the bytes it is saved as.
fn counts_and_saved(source: &str) -> ([usize; 4], String) {
    let opened = open(source);
    assert_eq!(opened.bodies()[0].tier(), Tier::TolerantSolid, "{source}");
    let Some(BodyView::Tolerant { import, body }) = opened.body(0) else {
        panic!("a tolerant solid");
    };
    let saved = import.export_body(body, &mut Decider::default()).unwrap();
    let counts = import.bodies()[body].counts();
    (
        [counts.faces, counts.edges, counts.vertices, counts.shells],
        String::from_utf8(saved.into_bytes()).unwrap(),
    )
}

/// Half a ball with no edges at its poles. One of its circles is written ten
/// nanometres too wide, further than an exact solid may move it.
fn half_ball() -> String {
    let source = include_str!("fixtures/half-sphere-missing-poles.step");
    let wide = source.replace("#59 = CIRCLE('',#60,1.);", "#59 = CIRCLE('',#60,1.00001);");
    assert_ne!(wide, source);
    wide
}

/// The half ball with an edge of `curve` at its lower pole, from the vertex
/// there to `end`, where the edge after it starts.
fn half_ball_with_an_edge_at_the_pole(curve: &str, end: &str) -> String {
    half_ball()
        .replace("EDGE_LOOP('',(#20,#56))", "EDGE_LOOP('',(#20,#200,#56))")
        .replace(
            "#57 = EDGE_CURVE('',#22,",
            &format!("#57 = EDGE_CURVE('',{end},"),
        )
        .replace(
            "ENDSEC;\nEND-ISO",
            &format!(
                "#200=ORIENTED_EDGE('',*,*,#201,.T.);\n\
                 #201=EDGE_CURVE('',#22,{end},#202,.T.);\n\
                 #202={curve};\n\
                 #203=VERTEX_POINT('',#204);\n\
                 #204=CARTESIAN_POINT('',(0.,0.,-1.));\n\
                 #205=CARTESIAN_POINT('',(1.E-05,0.,-1.));\n\
                 #206=AXIS2_PLACEMENT_3D('',#204,#30,#31);\n\
                 #207=CARTESIAN_POINT('',(1.E-09,0.,-1.));\n\
                 #208=VERTEX_POINT('',#207);\n\
                 #209=CARTESIAN_POINT('',(5.,0.,-1.));\n\
                 #210=DIRECTION('',(0.,-1.,0.));\n\
                 #211=DIRECTION('',(0.,0.,-1.));\n\
                 #212=CARTESIAN_POINT('',(0.,0.,9.));\n\
                 #213=AXIS2_PLACEMENT_3D('',#212,#210,#211);\n\
                 #214=CIRCLE('',#213,10.);\n\
                 ENDSEC;\nEND-ISO"
            ),
        )
}

const POINT_TWICE: &str =
    "B_SPLINE_CURVE_WITH_KNOTS('',1,(#23,#204),.UNSPECIFIED.,.F.,.F.,(2,2),(0.,1.),.UNSPECIFIED.)";

#[test]
fn an_edge_of_no_length_bounds_nothing() {
    let (plain, _) = counts_and_saved(&half_ball());
    for (curve, end) in [
        (POINT_TWICE, "#22"),
        (POINT_TWICE, "#203"),
        ("POLYLINE('',(#23,#204))", "#22"),
        ("CIRCLE('',#206,1.E-09)", "#22"),
        ("LINE('',#23,#91)", "#22"),
        ("LINE('',#23,#91)", "#203"),
        ("TRIMMED_CURVE('',#89,(#23),(#23),.T.,.CARTESIAN.)", "#22"),
        // A little of a long curve.
        ("CIRCLE('',#213,10.)", "#208"),
        (
            "TRIMMED_CURVE('',#214,(#23),(PARAMETER_VALUE(1.)),.T.,.PARAMETER.)",
            "#208",
        ),
        ("POLYLINE('',(#23,#209))", "#208"),
    ] {
        let source = half_ball_with_an_edge_at_the_pole(curve, end);
        assert_eq!(counts_and_saved(&source).0, plain, "{curve} to {end}");
    }
    // One that goes somewhere is an edge, and with one face beside it the body
    // is open there.
    for (curve, end) in [
        ("POLYLINE('',(#23,#205,#23))", "#22"),
        ("CIRCLE('',#213,10.)", "#22"),
    ] {
        let source = half_ball_with_an_edge_at_the_pole(curve, end);
        assert_eq!(open(&source).bodies()[0].tier(), Tier::SurfaceBody);
    }
    // The long way round between the same two ends.
    let source = half_ball_with_an_edge_at_the_pole("CIRCLE('',#213,10.)", "#208")
        .replace("#208,#202,.T.)", "#208,#202,.F.)");
    assert_eq!(open(&source).bodies()[0].tier(), Tier::SurfaceBody);
}

/// The edges put in at the poles cost the others nothing of what was measured.
#[test]
fn a_part_closed_at_a_pole_says_how_far_its_edges_are_from_its_faces() {
    let opened = open(&half_ball());
    let Some(BodyView::Tolerant { import, body }) = opened.body(0) else {
        panic!("a tolerant solid");
    };
    let edges = import.bodies()[body].definition().edges();
    let gaps = opened.gaps(0).expect("a body within a tolerance");
    let poles = edges.iter().filter(|edge| edge.degenerate).count();
    assert_eq!((edges.len(), poles), (5, 2));
    for (edge, gap) in edges.iter().zip(gaps) {
        assert_eq!(edge.name, gap.edge);
        assert_eq!(edge.degenerate, gap.faces.is_empty(), "{gap:?}");
    }
    let widest = gaps.iter().flat_map(|edge| &edge.faces);
    let widest = widest.map(|face| face.widest.gap_mm).fold(0.0, f64::max);
    assert!((widest - 1e-5).abs() < 1e-7, "{widest}");
}

/// A result states its widest gap as the accuracy of its file, with some room. The
/// solid weighs as surely as its edges are measured to be. An accuracy that no gap
/// explains counts for all of it.
#[test]
fn an_accuracy_stated_for_the_widest_gap_makes_no_weight_less_sure() {
    let source = include_str!("fixtures/rod-loose-corner-occt.step");
    let volume = |file: &opened::OpenedStep| {
        let weight = tolerant::edit::weigh_opened(file, 0, 1e-9, &mut Decider::default());
        weight.unwrap().0.volume
    };
    let plain = open(source);
    let gaps = plain.gaps(0).unwrap().iter();
    let gaps = gaps.flat_map(|edge| edge.faces.iter().map(|face| face.widest).chain(edge.corner));
    let widest = gaps.map(|gap| gap.gap_mm).fold(0.0, f64::max);
    let own = volume(&plain);
    for (stated, as_sure) in [(1.1 * widest, true), (0.05, false)] {
        let found = volume(&open(&stating(source, &format!("{stated:?}"))));
        assert!((found.value - own.value).abs() < 1e-9, "{found:?} {own:?}");
        assert_eq!(found.error < 1.01 * own.error, as_sure, "{found:?} {own:?}");
    }
}

/// A file as a result writes it, with the accuracy it states.
fn stating(source: &str, stated: &str) -> String {
    let (before, header) = source.split_once("FILE_DESCRIPTION").unwrap();
    let (_, after) = header.split_once("FILE_NAME").unwrap();
    let (start, rest) = after.split_once("LENGTH_MEASURE(").unwrap();
    let (_, rest) = rest.split_once(')').unwrap();
    format!(
        "{before}FILE_DESCRIPTION(('catallax numerical approximate','catallax recorded tolerance;\
         rounding_error_mm=0.0000001;recorded_tolerance_mm={stated}'),'2;1');\n\
         FILE_NAME{start}LENGTH_MEASURE({stated}){rest}"
    )
}

#[test]
fn a_part_closed_at_a_pole_opens_again_from_its_own_saved_file() {
    let (first, saved) = counts_and_saved(&half_ball());
    let (again, saved_again) = counts_and_saved(&saved);
    assert_eq!(first, again);
    // The same from a file taken as written, at the tolerance it records.
    let recorded = stating(&saved, "0.00001");
    let opened = open(&recorded);
    let Some(BodyView::Tolerant { import, body }) = opened.body(0) else {
        panic!("a tolerant solid");
    };
    assert!(import.bodies()[body].recorded_tolerance_mm().is_some());
    assert_eq!(counts_and_saved(&recorded).0, first);
    // A pole is the surface's own, and no edge of a file.
    for file in [saved, saved_again] {
        let dec = &mut Decider::default();
        let parsed = ParsedStep::read(file.as_bytes(), dec).unwrap();
        for entity in parsed.entities() {
            if parsed.entity_types(entity).unwrap().contains(&"EDGE_CURVE")
                && let Topology::Edge { vertices, .. } = parsed.topology(entity, dec).unwrap()
            {
                assert_ne!(vertices[0], vertices[1], "#{entity}");
            }
        }
    }
}

#[test]
fn a_rebuilt_trace_is_exported_instead_of_an_inconsistent_authored_trace() {
    use catallax_import::geometry_source::{Curve, Geometry};
    let source = common::elliptical_extrusion::SOURCE
        .replace(
            "#20=EDGE_CURVE('lower ellipse edge',#18,#18,#12,.F.);",
            "#20=EDGE_CURVE('lower ellipse edge',#18,#18,#100,.F.);",
        )
        .replace(
            "ENDSEC;\nEND-ISO-10303-21;",
            concat!(
                "#100=SURFACE_CURVE('',#12,(#101,#15),.PCURVE_S1.);\n",
                "#101=PCURVE('',#16,#102);\n",
                "#102=DEFINITIONAL_REPRESENTATION('',(#103),#107);\n",
                "#103=LINE('',#104,#105);\n",
                "#104=CARTESIAN_POINT('',(100.,100.));\n",
                "#105=VECTOR('',#106,1.);\n",
                "#106=DIRECTION('',(1.,0.));\n",
                "#107=(GEOMETRIC_REPRESENTATION_CONTEXT(2)",
                "PARAMETRIC_REPRESENTATION_CONTEXT()REPRESENTATION_CONTEXT('',''));\n",
                "ENDSEC;\nEND-ISO-10303-21;",
            ),
        );
    let (native, work) = with_operation_budget(20_000_000, || {
        tolerant::admission::import_step(
            source.as_bytes(),
            &sha256_hex(source.as_bytes()),
            Default::default(),
            &mut Decider::default(),
        )
    });
    let native = native.unwrap();
    assert!(!work.exhausted);
    let trace = native
        .evidence()
        .native_trims
        .iter()
        .find(|trace| trace.face == "#37" && trace.edge == "#20")
        .unwrap();
    assert!(trace.reconstructed);
    assert!(trace.source_pcurve.is_none());
    let tolerance = native.bodies()[0]
        .definition()
        .edges()
        .iter()
        .find(|edge| edge.name == "#20")
        .unwrap()
        .tolerance_mm()
        .to_f64_nearest();
    let surface = native.native_surface(16).unwrap();
    let curve = native.native_curve(100).unwrap();
    let file = native.export_body(0, &mut Decider::default()).unwrap();
    let mut dec = Decider::default();
    let parsed = ParsedStep::read(file.bytes(), &mut dec).unwrap();
    let emitted_pcurve = parsed
        .entities()
        .find_map(|entity| {
            let Topology::Edge {
                curve: Some(curve), ..
            } = parsed.topology(entity, &mut dec).ok()?
            else {
                return None;
            };
            let Geometry::Curve(Curve::SurfaceCurve(12, associated, _, _)) =
                parsed.geometry(curve, &mut dec).ok()?
            else {
                return None;
            };
            associated.into_iter().find(|&pcurve| {
                matches!(
                    parsed.geometry(pcurve, &mut dec),
                    Ok(Geometry::Curve(Curve::Pcurve(16, _)))
                )
            })
        })
        .expect("exported curved edge needs its cap pcurve");
    let Geometry::Curve(Curve::Pcurve(_, representation)) =
        parsed.geometry(emitted_pcurve, &mut dec).unwrap()
    else {
        unreachable!()
    };
    let representation = parsed.representation(representation).unwrap();
    let Geometry::Curve(Curve::Replica(conic, transform)) =
        parsed.geometry(representation.items[0], &mut dec).unwrap()
    else {
        panic!("projected conic needs its emitted UV frame");
    };
    let Geometry::Transformation(transform) = parsed.geometry(transform, &mut dec).unwrap() else {
        unreachable!()
    };
    let Geometry::Point(origin) = parsed.geometry(transform.origin, &mut dec).unwrap() else {
        unreachable!()
    };
    let axes: [[f64; 2]; 2] = std::array::from_fn(|axis| {
        let Geometry::Direction(direction) = parsed
            .geometry(transform.axes[axis].unwrap(), &mut dec)
            .unwrap()
        else {
            unreachable!()
        };
        let direction = [direction[0].to_f64_nearest(), direction[1].to_f64_nearest()];
        let length = direction[0].hypot(direction[1]);
        direction.map(|coordinate| coordinate / length)
    });
    let scale = transform.scales[0].as_ref().unwrap().to_f64_nearest();
    let Geometry::Curve(Curve::Ellipse(placement, major, minor)) =
        parsed.geometry(conic, &mut dec).unwrap()
    else {
        panic!("exported trace must retain the analytic ellipse");
    };
    let Geometry::Axis2Placement2d(centre, Some(x_axis)) =
        parsed.geometry(placement, &mut dec).unwrap()
    else {
        unreachable!()
    };
    let Geometry::Point(centre) = parsed.geometry(centre, &mut dec).unwrap() else {
        unreachable!()
    };
    let Geometry::Direction(x_axis) = parsed.geometry(x_axis, &mut dec).unwrap() else {
        unreachable!()
    };
    let x_axis = [x_axis[0].to_f64_nearest(), x_axis[1].to_f64_nearest()];
    let length = x_axis[0].hypot(x_axis[1]);
    let x_axis = x_axis.map(|coordinate| coordinate / length);
    let y_axis = [-x_axis[1], x_axis[0]];
    let radii = [major.to_f64_nearest(), minor.to_f64_nearest()];
    let centre = [centre[0].to_f64_nearest(), centre[1].to_f64_nearest()];
    let origin = [origin[0].to_f64_nearest(), origin[1].to_f64_nearest()];
    for sample in &trace.samples {
        let angle = sample.curve.parameters[0];
        let x = radii[0] * angle.cos();
        let y = radii[1] * angle.sin();
        let uv: [f64; 2] =
            std::array::from_fn(|axis| centre[axis] + x_axis[axis] * x + y_axis[axis] * y);
        let uv = std::array::from_fn(|axis| {
            origin[axis] + scale * (axes[0][axis] * uv[0] + axes[1][axis] * uv[1])
        });
        let actual = surface
            .sample(surface.location(uv).unwrap(), &mut dec)
            .unwrap();
        let expected = curve.sample(sample.curve, &mut dec).unwrap();
        let residual = (0..3).fold(0.0_f64, |distance, axis| {
            distance.hypot(actual.point_mm[axis] - expected.point_mm[axis])
        }) + actual.uncertainty_mm
            + expected.uncertainty_mm;
        assert!(
            residual <= tolerance,
            "emitted pcurve leaves the 3D edge by {residual}"
        );
    }
    if let Ok(folder) = std::env::var("CATALLAX_HEALING_EVIDENCE") {
        std::fs::write(
            std::path::Path::new(&folder).join("native-rebuilt-ellipse-trace.step"),
            file.bytes(),
        )
        .unwrap();
    }
}

#[test]
fn an_out_of_domain_source_trace_is_rebuilt_from_the_actual_curve() {
    let source = include_str!("fixtures/half-sphere-missing-poles.step").replace(
        "#40 = CARTESIAN_POINT('',(0.,-6.28318530718));",
        "#40 = CARTESIAN_POINT('',(0.,100.));",
    );
    let (native, work) = with_operation_budget(20_000_000, || {
        tolerant::admission::import_step(
            source.as_bytes(),
            &sha256_hex(source.as_bytes()),
            Default::default(),
            &mut Decider::default(),
        )
    });
    let native = native.unwrap();
    assert!(!work.exhausted);
    let trace = native
        .evidence()
        .native_trims
        .iter()
        .find(|trace| trace.face == "#17" && trace.edge == "#21")
        .unwrap();
    assert!(trace.reconstructed);
    assert!(trace.source_pcurve.is_none());
    let tolerance = native.bodies()[0]
        .definition()
        .edges()
        .iter()
        .find(|edge| edge.name == "#21")
        .unwrap()
        .tolerance_mm()
        .to_f64_nearest();
    let surface = native.native_surface(33).unwrap();
    assert!(surface.location([0.0, 100.0]).is_err());
    let curve = native.native_curve(26).unwrap();
    for sample in &trace.samples {
        let actual = surface
            .sample(sample.surface, &mut Decider::default())
            .unwrap();
        let expected = curve.sample(sample.curve, &mut Decider::default()).unwrap();
        let residual = (0..3).fold(0.0_f64, |distance, axis| {
            distance.hypot(actual.point_mm[axis] - expected.point_mm[axis])
        }) + actual.uncertainty_mm
            + expected.uncertainty_mm;
        assert!(
            residual <= tolerance,
            "rebuilt trace residual {residual} exceeds {tolerance}"
        );
    }
    let file = native.export_body(0, &mut Decider::default()).unwrap();
    if let Ok(folder) = std::env::var("CATALLAX_HEALING_EVIDENCE") {
        std::fs::write(
            std::path::Path::new(&folder).join("native-rebuilt-trace.step"),
            file.bytes(),
        )
        .unwrap();
    }
}

#[test]
fn pole_aligned_endpoints_report_their_final_curve_and_vertex_incidence() {
    let source = include_str!("fixtures/half-sphere-missing-poles.step").replace(
        "#40 = CARTESIAN_POINT('',(0.,-6.28318530718));",
        "#40 = CARTESIAN_POINT('',(3.14159265359,-6.28318530718));",
    );
    let (native, work) = with_operation_budget(20_000_000, || {
        tolerant::admission::import_step(
            source.as_bytes(),
            &sha256_hex(source.as_bytes()),
            Default::default(),
            &mut Decider::default(),
        )
    });
    let native = native.unwrap();
    assert!(!work.exhausted);
    let trace = native
        .evidence()
        .native_trims
        .iter()
        .find(|trace| trace.face == "#17" && trace.edge == "#21")
        .unwrap();
    let body = native.bodies()[0].definition();
    let edge = body.edges().iter().find(|edge| edge.name == "#21").unwrap();
    let surface = native.native_surface(33).unwrap();
    let curve = native.native_curve(26).unwrap();
    for (endpoint, sample) in [
        trace.samples.first().unwrap(),
        trace.samples.last().unwrap(),
    ]
    .into_iter()
    .enumerate()
    {
        assert!(sample.surface.parameters[0].cos() > 1.0 - 1e-10);
        let actual = surface
            .sample(sample.surface, &mut Decider::default())
            .unwrap();
        let expected = curve.sample(sample.curve, &mut Decider::default()).unwrap();
        let curve_residual = (0..3).fold(0.0_f64, |distance, axis| {
            distance.hypot(actual.point_mm[axis] - expected.point_mm[axis])
        }) + actual.uncertainty_mm
            + expected.uncertainty_mm;
        assert!((sample.residual_mm - curve_residual).abs() < 1e-12);
        assert!(edge.tolerance_mm().to_f64_nearest() >= sample.residual_mm);
        let vertex = &body.vertices()[edge.vertices[if trace.forward {
            endpoint
        } else {
            1 - endpoint
        }]];
        let point = vertex
            .source
            .point
            .each_ref()
            .map(|value| value.to_f64_nearest());
        let vertex_residual = (0..3).fold(0.0_f64, |distance, axis| {
            distance.hypot(actual.point_mm[axis] - point[axis])
        }) + actual.uncertainty_mm;
        let recorded = sample.vertex_residual_mm.unwrap();
        assert!((recorded - vertex_residual).abs() < 1e-12);
        assert!(vertex.tolerance_mm().to_f64_nearest() >= recorded);
    }
}

/// A census file reverses a cubic edge over the knots
/// `(0.122096730856935, 0.877903269143065)`. The edge's last sample,
/// `0.877903269143065 + (0.122096730856935 - 0.877903269143065)`, rounds to
/// 0.12209673085693495, below the first knot, and the edge fit refused the
/// body: "periodic parameters are outside the source chart cover".
#[test]
fn a_reversed_edge_samples_its_curve_up_to_the_first_knot() {
    let original = box_step(BoxFixture::new(["3", "3", "3"]));
    let entity = |id: &str| {
        let prefix = format!("{id}=");
        original
            .lines()
            .find_map(|line| line.strip_prefix(&prefix))
            .unwrap()
            .trim_end_matches(';')
            .to_owned()
    };
    let arguments = |body: &str| {
        let open = body.find('(').unwrap();
        body[open + 1..body.len() - 1]
            .split(',')
            .map(str::to_owned)
            .collect::<Vec<_>>()
    };
    let (line_id, line) = original
        .lines()
        .find_map(|line| {
            let (id, body) = line.split_once('=')?;
            body.starts_with("LINE(")
                .then(|| (id.to_owned(), line.to_owned()))
        })
        .unwrap();
    let edge = original
        .lines()
        .find(|text| text.contains("EDGE_CURVE(") && text.contains(&format!(",{line_id},")))
        .unwrap()
        .to_owned();
    let edge_arguments = arguments(edge.split_once('=').unwrap().1.trim_end_matches(';'));
    let corner = |vertex: &str| -> [f64; 3] {
        let point = arguments(&entity(vertex))[1].clone();
        let text = entity(&point);
        let open = text.rfind('(').unwrap();
        let values: Vec<f64> = text[open + 1..text.find(')').unwrap()]
            .split(',')
            .map(|value| value.trim_end_matches('.').parse().unwrap())
            .collect();
        [values[0], values[1], values[2]]
    };
    let (start, end) = (corner(&edge_arguments[1]), corner(&edge_arguments[2]));
    // The curve runs from the edge's end to its start, so the edge, from its
    // start to its end, runs the knots from last to first.
    let points = (0..4)
        .map(|k| {
            let at: [f64; 3] =
                std::array::from_fn(|axis| end[axis] + (start[axis] - end[axis]) * k as f64 / 3.0);
            format!(
                "#{}=CARTESIAN_POINT('',({:?},{:?},{:?}));",
                1000 + k,
                at[0],
                at[1],
                at[2]
            )
        })
        .collect::<Vec<_>>()
        .join("\n");
    let source = original
        .replace(
            &line,
            &format!(
                "{line_id}=B_SPLINE_CURVE_WITH_KNOTS('',3,(#1000,#1001,#1002,#1003),.UNSPECIFIED.,.F.,.F.,(4,4),(0.122096730856935,0.877903269143065),.UNSPECIFIED.);"
            ),
        )
        .replace(&edge, &edge.replace(".T.)", ".F.)"))
        .replace("ENDSEC;\nEND-ISO-10303-21;", &format!("{points}\nENDSEC;\nEND-ISO-10303-21;"));
    assert_ne!(source, original);
    let import = tolerant::admission::import_step(
        source.as_bytes(),
        &sha256_hex(source.as_bytes()),
        Default::default(),
        &mut Decider::default(),
    )
    .unwrap();
    assert!(
        import.body_failure(0).is_none(),
        "{:?}",
        import
            .body_failure(0)
            .map(|failure| (failure.stage, &failure.error))
    );
    assert_eq!(import.bodies().len(), 1);
}
