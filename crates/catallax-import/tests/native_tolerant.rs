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
        edit::write_opened,
        opened::{self, OpenedStep, Tier},
    },
};
use catallax_numbers::{Decider, with_operation_budget};
use catallax_recipe::StepId;
use common::{BoxFixture, box_step, r};

fn checks() -> catallax_topology::numerical::NumericalOptions {
    Default::default()
}

fn open(source: &str) -> OpenedStep {
    open_within(source, 20_000_000)
}

/// Opens a file with no work left for a proof, so that its bodies stay as they were read.
fn unproved(source: &str) -> OpenedStep {
    let whole = open(source);
    let read = whole.read_work_used() + whole.native_admission_work_used();
    open_within(source, read + 50)
}

fn open_within(source: &str, allowance: u64) -> OpenedStep {
    let (result, work) = with_operation_budget(allowance, || {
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

/// The faces, edges, vertices and shells of an opened body.
fn counts(opened: &OpenedStep, index: usize) -> [usize; 4] {
    let solid = opened.solid(index, &mut Decider::default()).unwrap();
    let counts = solid.model.counts(solid.body);
    [counts.faces, counts.edges, counts.vertices, counts.shells]
}

/// How far each corner of an opened body may be from its edges, 0 where it is exact.
fn corners_mm(opened: &OpenedStep, index: usize) -> Vec<f64> {
    let solid = opened.solid(index, &mut Decider::default()).unwrap();
    let corners = solid.model.vertices_of_body(solid.body).into_iter();
    corners
        .map(|corner| solid.model.vertex(corner).tolerance.as_ref())
        .map(|tolerance| tolerance.map_or(0.0, |own| own.mm().to_f64_nearest()))
        .collect()
}

/// The widest gap measured between an edge of an opened body and its faces or corners.
fn widest_gap_mm(opened: &OpenedStep, index: usize) -> f64 {
    let gaps = opened.gaps(index).expect("a body within a tolerance");
    gaps.iter()
        .flat_map(|edge| edge.faces.iter().map(|face| face.widest).chain(edge.corner))
        .map(|gap| gap.gap_mm)
        .fold(0.0, f64::max)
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
    assert_eq!(counts(&opened, 0), [6, 12, 8, 1]);
    assert!(corners_mm(&opened, 0).into_iter().any(|own| own > 0.01));
    assert!(widest_gap_mm(&opened, 0) > 0.09);
    let controls = opened.saved_controls();
    let replayed = opened::reopen(
        source.as_bytes(),
        &controls,
        &StepId::new("native-case").unwrap(),
        &mut Decider::default(),
    )
    .unwrap();
    assert_eq!(replayed.bodies()[0].tier(), Tier::TolerantSolid);
    assert_eq!(opened.gaps(0), replayed.gaps(0));
    assert_eq!(corners_mm(&opened, 0), corners_mm(&replayed, 0));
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
        let definition = opened.source().definition(&mut Decider::default()).unwrap();
        assert_eq!(definition.named_faces().count(), 1);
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
    let definition = opened.source().definition(&mut Decider::default()).unwrap();
    let faces = definition.named_faces().map(|(_, face)| face);
    let edges: Vec<_> = faces.map(|face| face.loops[0].edges.len()).collect();
    assert_eq!(edges, [2, 2]);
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
        assert_eq!(opened.bodies()[0].tier(), Tier::TolerantSolid);
        let (file, work) = with_operation_budget(allowance, || {
            opened.export_step_document(&mut Decider::default())
        });
        assert!(!work.exhausted);
        let file = file.unwrap();
        let parsed = ParsedStep::read(file.bytes(), &mut Decider::default()).unwrap();
        assert_eq!(parsed.representation(46).unwrap().items, [41]);
        let root = selected_ellipse::assert_selected_ellipse(&parsed, 41);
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
fn an_elliptic_wall_is_written_wherever_its_turn_starts() {
    use catallax_import::tolerant::edit::EditSolid;
    use catallax_shapes::Surface;

    let mut dec = Decider::default();
    let period = catallax_numbers::Ball::pi(128).mid() * r("2");
    for shift in [r("0"), r("0.002"), period.clone()] {
        let mut definition = elliptic_body::definition();
        let wall = definition
            .faces
            .iter_mut()
            .find(|face| matches!(face.surface, Surface::EllipticCylinder(_)))
            .unwrap();
        for point in wall.loops[0].iter_mut().flat_map(|trim| &mut trim.uv) {
            point[0] = &point[0] + &shift;
        }
        let mut options = checks();
        options.tolerance_mm = r("0.01");
        let body = catallax_topology::numerical::build(definition, options, &mut dec).unwrap();
        let written = EditSolid::of_numerical(&body, &|_| Vec::new(), &mut dec)
            .unwrap()
            .publish(&mut dec)
            .unwrap();
        // The raw reader test inspects the two curves in the wall that go with the
        // two uses of its seam.
        if let Some(folder) = std::env::var_os("CATALLAX_HEALING_EVIDENCE")
            && shift == period
        {
            let path = std::path::Path::new(&folder).join("shifted-ellipse.step");
            std::fs::write(path, &written.bytes).unwrap();
        }
        let step = StepId::new("elliptic").unwrap();
        let again = EditSolid::of_opened(&written.opened, &step, None, &mut dec).unwrap();
        let weight = again.weigh(1e-9, &mut dec).unwrap();
        // Semi-axes 1 and 1/2 mm, 3 mm high.
        let volume = std::f64::consts::PI * 1.5;
        assert!((weight.volume.value - volume).abs() <= weight.volume.error + 1e-9);
        assert_eq!(weight.faces.len(), 3);
    }
}

#[test]
fn a_closed_ellipse_starts_at_its_vertex() {
    let opened = open(common::elliptical_extrusion::SOURCE);
    let corners = corners_mm(&opened, 0);
    assert!(!corners.is_empty());
    assert!(corners.iter().all(|&own| own < 1e-6), "{corners:?}");
}

#[test]
fn a_saved_body_holds_nothing_of_its_sibling() {
    let mut first = BoxFixture::new(["2", "3", "4"]);
    first.shift = Some((0, [r("0.001"), r("0"), r("0")]));
    let mut second = BoxFixture::new(["2", "3", "4"]);
    second.shift = Some((0, [r("0.001"), r("0"), r("0")]));
    second.origin = [r("20"), r("0"), r("0")];
    let source = common::boxes_step(&[first, second]);
    let mut dec = Decider::default();
    let opened = unproved(&source);
    assert_eq!(opened.bodies()[1].tier(), Tier::TolerantSolid);
    let bytes = write_opened(&opened, 0, &mut dec).unwrap().bytes;
    let parsed = ParsedStep::read(&bytes, &mut dec).unwrap();
    assert_eq!(parsed.model_declarations(&mut dec).unwrap().len(), 1);
    // The sibling stands 20 mm along x, and the body itself ends at 2 mm.
    let mut vertices = 0;
    for entity in parsed.entities() {
        if let Ok(Topology::Vertex(point)) = parsed.topology(entity, &mut dec) {
            let ones = [r("1"), r("1"), r("1")];
            let at = parsed.cartesian_point(point, &ones, &mut dec).unwrap();
            assert!(at[0] < r("3"), "{at:?}");
            vertices += 1;
        }
    }
    assert_eq!(vertices, 8);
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
    let opened = open(&source);
    assert_ne!(opened.bodies()[0].tier(), Tier::SurfaceBody);
    let saved = write_opened(&opened, 0, &mut Decider::default()).unwrap();
    let parsed = ParsedStep::read(&saved.bytes, &mut Decider::default()).unwrap();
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
                own.shift = Some((0, [r("0.001"), r("0"), r("0")]));
                own
            })
            .collect();
        let source = common::boxes_step(&boxes);
        let opened = unproved(&source);
        assert_eq!(opened.bodies()[0].tier(), Tier::TolerantSolid);
        let (saved, work) = with_operation_budget(20_000_000, || {
            write_opened(&opened, 0, &mut Decider::default())
        });
        saved.unwrap();
        work.used
    };
    let (alone, among) = (work(1), work(60));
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
    let opened = open(&source);
    assert_eq!(opened.bodies()[0].tier(), Tier::SurfaceBody);
    assert!(
        matches!(opened.bodies()[0].refusal(), Some(tolerant::Error::Numerical(error))
        if error.code == "import.tolerant-broken-topology")
    );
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
fn a_curve_that_two_bodies_share_names_no_face_of_the_other_in_either_file() {
    use catallax_import::geometry_source::{Curve as SourceCurve, Geometry};

    let source = shared_curve::boxes();
    let mut dec = Decider::default();
    let opened = open(&source);
    let document = opened.export_step_document(&mut dec).unwrap();
    let mut files: Vec<_> = (0..2)
        .map(|index| write_opened(&opened, index, &mut dec).unwrap().bytes)
        .map(|bytes| (bytes, 1))
        .collect();
    files.push((document.into_bytes(), 2));
    for (bytes, count) in files {
        let parsed = ParsedStep::read(&bytes, &mut dec).unwrap();
        let solids: Vec<_> = parsed
            .entities()
            .filter(|&id| matches!(parsed.topology(id, &mut dec), Ok(Topology::Solid { .. })))
            .collect();
        assert_eq!(solids.len(), count);
        for root in solids {
            for (edge, surfaces) in shared_curve::uses(&parsed, root, &mut dec) {
                let Topology::Edge {
                    curve: Some(curve), ..
                } = parsed.topology(edge, &mut dec).unwrap()
                else {
                    unreachable!()
                };
                // Flat faces need no curve in their parameters. Any there is, is its own.
                let Geometry::Curve(SourceCurve::SurfaceCurve(_, associated, _, _)) =
                    parsed.geometry(curve, &mut dec).unwrap()
                else {
                    continue;
                };
                for id in associated {
                    let Geometry::Curve(SourceCurve::Pcurve(surface, _)) =
                        parsed.geometry(id, &mut dec).unwrap()
                    else {
                        panic!("a copy on a surface");
                    };
                    assert!(surfaces.contains(&surface));
                }
            }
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
        Some(tolerant::Stage::BodyBuild)
    );
    assert_eq!(opened.bodies()[1].tier(), Tier::ValidSolid);
    assert!(opened.exact(1).is_some());
    let file = write_opened(&opened, 1, &mut Decider::default()).unwrap();
    let parsed = ParsedStep::read(&file.bytes, &mut Decider::default()).unwrap();
    let declarations = parsed.model_declarations(&mut Decider::default()).unwrap();
    assert_eq!(declarations.len(), 1);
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
        let (model, body) = opened.exact(index).expect("an exact body");
        assert_eq!(model.body(body).kind, catallax_topology::BodyKind::Solid);
    }
}

#[test]
fn a_ball_without_edges_at_its_poles_is_closed_there() {
    let source = include_str!("fixtures/half-sphere-missing-poles.step");
    let opened = open(source);
    // Two meridians and the flat side's seam, and a pole is a corner alone.
    assert_eq!(counts(&opened, 0)[1], 3);
    let file = write_opened(&opened, 0, &mut Decider::default()).unwrap();
    catallax_step::check_seams(&file.bytes).expect("a face copy for each meridian and pole");
    if let Ok(folder) = std::env::var("CATALLAX_HEALING_EVIDENCE") {
        std::fs::write(
            std::path::Path::new(&folder).join("native-poles.step"),
            &file.bytes,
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
    let opened = open(source);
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
    let file = write_opened(&opened, 0, &mut Decider::default()).unwrap();
    // The countersink's floor meets nothing but its seam, and stays one edge.
    // Each half of the rim has traces of its own: a reader finds both ends of
    // a trace that goes once round the cone in the same place.
    assert_eq!(edges(&file.bytes), [17, 1, 17]);
    catallax_step::check_seams(&file.bytes).expect("a face copy for each half");
    let opened = open(std::str::from_utf8(&file.bytes).unwrap());
    assert_eq!(opened.bodies().len(), 1);
    assert_ne!(opened.bodies()[0].tier(), Tier::SurfaceBody);
}

/// The faces, edges, vertices and shells of a file's one body, which opens as a
/// tolerant solid, and the bytes it is saved as.
fn counts_and_saved(source: &str) -> ([usize; 4], String) {
    let opened = open(source);
    assert_eq!(opened.bodies()[0].tier(), Tier::TolerantSolid, "{source}");
    let saved = write_opened(&opened, 0, &mut Decider::default()).unwrap();
    (counts(&opened, 0), String::from_utf8(saved.bytes).unwrap())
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

/// A pole is a corner and no edge, so every edge has the faces it was measured on.
#[test]
fn a_part_closed_at_a_pole_says_how_far_its_edges_are_from_its_faces() {
    let opened = open(&half_ball());
    let gaps = opened.gaps(0).expect("a body within a tolerance");
    let solid = opened.solid(0, &mut Decider::default()).unwrap();
    let edges = solid.model.edges_of_body(solid.body);
    assert_eq!((edges.len(), gaps.len()), (3, 3));
    assert!(gaps.iter().all(|edge| !edge.faces.is_empty()), "{gaps:?}");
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
    let widest = widest_gap_mm(&plain, 0);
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
    let (_, saved) = counts_and_saved(&half_ball());
    // The ball is written in parts, so that no edge goes through a pole of its face. The
    // parts are one face to the writer, which cuts them again elsewhere: the corners of
    // the last cut stay on the rim, so only the faces and the shell are the same.
    let (again, saved_again) = counts_and_saved(&saved);
    let same = |[faces, _, _, shells]: [usize; 4]| {
        assert_eq!([faces, shells], [again[0], again[3]]);
    };
    same(counts_and_saved(&saved_again).0);
    let volume = |source: &str| {
        let weight = tolerant::edit::weigh_opened(&open(source), 0, 1e-9, &mut Decider::default());
        weight.unwrap().0.volume
    };
    let half = 2.0 * std::f64::consts::PI / 3.0;
    for source in [&half_ball(), &saved, &saved_again] {
        let found = volume(source);
        assert!(
            (found.value - half).abs() <= found.error + 1e-9,
            "{found:?}"
        );
    }
    // The same from a file taken as written, at the tolerance it records.
    let recorded = stating(&saved, "0.00001");
    let opened = open(&recorded);
    let solid = opened.solid(0, &mut Decider::default()).unwrap();
    for edge in solid.model.edges_of_body(solid.body) {
        let own = solid.model.edge(edge).tolerance.as_ref();
        assert_eq!(own.map(|own| own.mm()), Some(&r("0.00001")));
    }
    same(counts_and_saved(&recorded).0);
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

/// The curves that a file gives in the parameters of a face are not read: an edge
/// lies where its curve in space lies.
#[test]
fn a_copy_of_an_edge_that_lies_elsewhere_changes_nothing() {
    let half_ball = include_str!("fixtures/half-sphere-missing-poles.step");
    let start = "#40 = CARTESIAN_POINT('',(0.,-6.28318530718));";
    let ellipse = common::elliptical_extrusion::SOURCE;
    let elsewhere = ellipse
        .replace("#18,#18,#12,.F.);", "#18,#18,#100,.F.);")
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
    let moved = |to: &str| half_ball.replace(start, &format!("#40 = CARTESIAN_POINT('',({to}));"));
    for (plain, source) in [
        (ellipse, elsewhere),
        (half_ball, moved("0.,100.")),
        (half_ball, moved("3.14159265359,-6.28318530718")),
    ] {
        assert_ne!(plain, source);
        let (plain, opened) = (open(plain), open(&source));
        assert_ne!(opened.bodies()[0].tier(), Tier::SurfaceBody);
        assert_eq!(counts(&opened, 0), counts(&plain, 0));
        assert_eq!(opened.gaps(0), plain.gaps(0));
        let written = write_opened(&opened, 0, &mut Decider::default()).unwrap();
        assert_ne!(written.opened.bodies()[0].tier(), Tier::SurfaceBody);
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
    let opened = open(&source);
    let body = &opened.bodies()[0];
    assert_ne!(body.tier(), Tier::SurfaceBody, "{:?}", body.refusal());
}
