//! What the reader mends of a body, what it leaves as it is, and what of a file it refuses.
//! The expected sizes and counts are those that the files were written with.
mod common;

use catallax_import::{
    ImportRefusal, StepFile, read_step, sha256_hex,
    tolerant::{
        Change, Error, Stage, ToleranceOptions, ToleranceRecord,
        edit::write_opened,
        opened::{OpenedStep, Tier, open_step, reopen},
    },
};
use catallax_numbers::{Decider, with_operation_budget};
use catallax_recipe::StepId;
use catallax_topology::BodyKind;
use common::{BoxFixture, Soup, box_step, boxes_step, r};

fn step() -> StepId {
    StepId::new("repair").unwrap()
}

fn open_with(
    text: &str,
    hash: &str,
    options: ToleranceOptions,
    dec: &mut Decider,
) -> Result<OpenedStep, Error> {
    let (result, work) = with_operation_budget(20_000_000, || {
        open_step(text.as_bytes(), hash, &step(), options, dec)
    });
    assert!(!work.exhausted);
    result
}

fn open(text: &str) -> OpenedStep {
    let hash = sha256_hex(text.as_bytes());
    open_with(text, &hash, Default::default(), &mut Decider::default()).unwrap()
}

/// What a body is, with the numbers of its faces, edges and corners.
fn shape(file: &OpenedStep, index: usize) -> (BodyKind, [usize; 3]) {
    let solid = file.solid(index, &mut Decider::default()).unwrap();
    let counts = solid.model.counts(solid.body);
    (
        solid.model.body(solid.body).kind,
        [counts.faces, counts.edges, counts.vertices],
    )
}

const BOX: (BodyKind, [usize; 3]) = (BodyKind::Solid, [6, 12, 8]);

fn sewn(file: &OpenedStep, index: usize) -> Vec<[&str; 2]> {
    let changes = file.bodies()[index].changes().iter();
    changes
        .filter_map(|change| match change {
            Change::EdgesSewn {
                retained, replaced, ..
            } => Some([retained.as_str(), replaced.as_str()]),
            _ => None,
        })
        .collect()
}

fn joined(file: &OpenedStep) -> usize {
    let changes = file.bodies()[0].changes().iter();
    changes
        .filter(|change| matches!(change, Change::VerticesJoined { .. }))
        .count()
}

/// A box of 2 by 3 by 4 mm whose first face lies off the others by `shift`.
fn shifted(shift: [&str; 3]) -> BoxFixture {
    let mut fixture = BoxFixture::new(["2", "3", "4"]);
    fixture.shift = Some((0, shift.map(r)));
    fixture
}

/// The bodies of a file with their faces, and with the way round each and its corners.
fn outline(file: &StepFile) -> Vec<(String, Vec<String>)> {
    let sheets = (file.surface_models.iter()).map(|body| {
        (
            &body.name,
            body.shells.iter().flat_map(|s| &s.faces).collect(),
        )
    });
    let solids = file
        .solids
        .iter()
        .map(|body| (&body.name, body.faces.iter().collect()));
    let face = |face: &catallax_import::Face| {
        let steps = face.loops.iter().flat_map(|ring| &ring.edges);
        let steps = steps.map(|e| (&e.edge, e.forward, e.curve_same_sense, &e.start, &e.end));
        format!(
            "{} {} {:?}",
            face.name,
            face.same_sense,
            steps.collect::<Vec<_>>()
        )
    };
    let own =
        |(name, faces): (&String, Vec<_>)| (name.clone(), faces.into_iter().map(face).collect());
    solids.chain(sheets).map(own).collect()
}

/// The numbers of the entities that a line of a file names.
fn refs(line: &str) -> Vec<usize> {
    let number = |s: &str| s.split(|c: char| !c.is_ascii_digit()).next()?.parse().ok();
    line.split('#').skip(1).filter_map(number).collect()
}

/// The line of a file that gives an entity.
fn line_of(text: &str, entity: &str) -> String {
    let start = format!("{entity}=");
    let line = text.lines().find(|line| line.starts_with(&start));
    line.unwrap().to_owned()
}

fn with_entities(text: &str, more: &str) -> String {
    let end = "ENDSEC;\nEND-ISO-10303-21;";
    text.replacen(end, &format!("{more}\n{end}"), 1)
}

/// Two faces share a chord, and each has a circle edge of its own over it. With the same
/// ends, the two circle edges are the quarter and the rest of the circle where their senses
/// differ, though no gap is between their ends.
#[test]
fn circle_edges_with_the_same_ends_are_sewn_only_where_they_are_the_same_arc() {
    for sense in [false, true] {
        for reverse in [false, true] {
            let (start, end) = if reverse { (13, 12) } else { (12, 13) };
            let text = format!(
                "ISO-10303-21;\nHEADER;\nENDSEC;\nDATA;\n\
                 #1=CARTESIAN_POINT('',(0.,0.,0.));\n\
                 #2=DIRECTION('',(0.,0.,1.));\n\
                 #3=DIRECTION('',(1.,0.,0.));\n\
                 #4=AXIS2_PLACEMENT_3D('',#1,#2,#3);\n\
                 #5=CIRCLE('',#4,1.);\n#6=PLANE('',#4);\n\
                 #10=CARTESIAN_POINT('',(1.,0.,0.));\n\
                 #11=CARTESIAN_POINT('',(0.,1.,0.));\n\
                 #12=VERTEX_POINT('',#10);\n#13=VERTEX_POINT('',#11);\n\
                 #14=DIRECTION('',(-1.,1.,0.));\n\
                 #15=VECTOR('',#14,1.);\n#16=LINE('',#10,#15);\n\
                 #20=EDGE_CURVE('',#12,#13,#5,.T.);\n\
                 #21=EDGE_CURVE('',#{start},#{end},#5,.{}.);\n\
                 #22=EDGE_CURVE('',#12,#13,#16,.T.);\n\
                 #30=ORIENTED_EDGE('',*,*,#20,.T.);\n\
                 #31=ORIENTED_EDGE('',*,*,#22,.F.);\n\
                 #32=ORIENTED_EDGE('',*,*,#21,.{}.);\n\
                 #33=ORIENTED_EDGE('',*,*,#22,.F.);\n\
                 #40=EDGE_LOOP('',(#30,#31));\n\
                 #41=FACE_OUTER_BOUND('',#40,.T.);\n\
                 #42=ADVANCED_FACE('',(#41),#6,.T.);\n\
                 #43=EDGE_LOOP('',(#32,#33));\n\
                 #44=FACE_OUTER_BOUND('',#43,.T.);\n\
                 #45=ADVANCED_FACE('',(#44),#6,.T.);\n\
                 #50=CLOSED_SHELL('',(#42,#45));\n\
                 #51=MANIFOLD_SOLID_BREP('',#50);\n\
                 #60=(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.));\n\
                 #61=(GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNIT_ASSIGNED_CONTEXT((#60)) REPRESENTATION_CONTEXT('',''));\n\
                 ENDSEC;\nEND-ISO-10303-21;\n",
                if sense { 'T' } else { 'F' },
                if reverse { 'F' } else { 'T' }
            );
            let file = open(&text);
            let met = sewn(&file, 0)
                .iter()
                .any(|pair| pair.iter().any(|name| ["#20", "#21"].contains(name)));
            assert_eq!(met, sense != reverse, "sense {sense}, reverse {reverse}");
        }
    }
}

#[test]
fn a_face_a_little_off_the_others_is_sewn_to_them() {
    // Moved along its own normal, the face still meets the others in lines the file has.
    // Moved within itself, it leaves corners that lie on none of them.
    for (shift, tier) in [
        (["0.001", "0", "0"], Tier::RepairedSolid),
        (["0", "0", "0.001"], Tier::TolerantSolid),
    ] {
        let text = box_step(shifted(shift));
        let file = open(&text);
        assert_eq!(sewn(&file, 0).len(), 4, "{shift:?}");
        assert_eq!(joined(&file), 4, "{shift:?}");
        let body = &file.bodies()[0];
        assert_eq!(body.tier(), tier, "{shift:?}");
        assert!(body.approximate());
        assert_eq!(shape(&file, 0), BOX);
        // The file is as it was written, and what is saved is one box again.
        let declared = file.source().definition(&mut Decider::default()).unwrap();
        assert_eq!(
            outline(&declared),
            outline(&read_step(text.as_bytes()).unwrap())
        );
        let written = write_opened(&file, 0, &mut Decider::default()).unwrap();
        let again = open(std::str::from_utf8(&written.bytes).unwrap());
        assert_eq!(again.bodies().len(), 1);
        assert_eq!(shape(&again, 0), BOX);
    }
}

#[test]
fn edges_a_little_askew_are_sewn_over_their_whole_length() {
    let text = box_step(shifted(["0.001", "0", "0"]));
    let file = open(&text);
    let replaced = sewn(&file, 0)[0][1].to_owned();
    // An edge names its corners and then its line, a line its point and then its vector.
    let last = |line: &str| format!("#{}", refs(line).last().unwrap());
    let line = line_of(&text, &last(&line_of(&text, &replaced)));
    let direction = line_of(&text, &last(&line_of(&text, &last(&line))));
    let askew = text.replace(&direction, &direction.replacen("0.", "0.0001", 1));
    assert_ne!(askew, text);
    let file = open(&askew);
    assert_eq!(sewn(&file, 0).len(), 4);
    assert_eq!(shape(&file, 0), BOX);
}

/// An edge whose line lies 170 mm off its corners keeps the body from closing, and its
/// tolerance says so. That holds for the edge that sewing would leave out too.
#[test]
fn an_edge_whose_line_is_far_off_is_not_hidden_by_sewing() {
    let text = box_step(shifted(["0", "0", "0.001"]));
    let replaced = sewn(&open(&text), 0)[0][1].to_owned();
    let first = text.lines().find(|l| l.contains("=LINE(")).unwrap();
    let of_replaced = line_of(&text, &format!("#{}", refs(&line_of(&text, &replaced))[3]));
    for line in [first, of_replaced.as_str()] {
        let origin = format!(",#{}", refs(line)[1]);
        let far = text.replacen(line, &line.replacen(&origin, ",#900001", 1), 1);
        let far = with_entities(&far, "#900001=CARTESIAN_POINT('',(100.,100.,100.));");
        let file = open(&far);
        let body = &file.bodies()[0];
        assert_eq!(body.tier(), Tier::SurfaceBody);
        assert!(body.refusal().is_some() && body.changes().is_empty());
        assert_eq!(shape(&file, 0), (BodyKind::Solid, [6, 16, 12]));
        let solid = file.solid(0, &mut Decider::default()).unwrap();
        let widest = solid.model.largest_tolerance(solid.body).unwrap();
        assert!(widest.mm().to_f64_nearest() > 100.0, "{widest:?}");
    }
}

#[test]
fn a_face_too_far_off_is_not_sewn() {
    let file = open(&box_step(shifted(["0", "0", "0.02"])));
    assert!(sewn(&file, 0).is_empty());
    assert_eq!(
        file.bodies()[0].first_blocker(),
        Some(Stage::ShellIncidence)
    );
    assert_eq!(file.bodies()[0].tier(), Tier::SurfaceBody);
}

#[test]
fn sewing_one_body_leaves_the_other_alone() {
    let text = boxes_step(&[
        shifted(["0.001", "0", "0"]),
        BoxFixture::new(["2", "3", "4"]),
    ]);
    let file = open(&text);
    assert_eq!(file.bodies().len(), 2);
    assert_eq!(sewn(&file, 0).len(), 4);
    assert!(file.bodies()[1].changes().is_empty());
    assert_eq!(file.bodies()[1].tier(), Tier::ValidSolid);
    assert_eq!([shape(&file, 0), shape(&file, 1)], [BOX, BOX]);
}

#[test]
fn a_loop_in_the_wrong_order_is_put_in_order_with_every_edge() {
    let text = box_step(BoxFixture::new(["2", "3", "4"]));
    let line = text.lines().find(|l| l.contains("=EDGE_LOOP(")).unwrap();
    let (prefix, tail) = line.split_once(",(").unwrap();
    let mut uses: Vec<_> = tail.split(')').next().unwrap().split(',').collect();
    uses.swap(1, 2);
    let text = text.replacen(line, &format!("{prefix},({}));", uses.join(",")), 1);
    let file = open(&text);
    let changes = file.bodies()[0].changes();
    assert!(
        matches!(changes, [Change::WireReordered { order, .. }] if order.len() == 4),
        "{changes:?}"
    );
    assert_eq!(shape(&file, 0), BOX);
}

fn reverse_last_flag(line: &str) -> String {
    if let Some(prefix) = line.strip_suffix(".T.);") {
        format!("{prefix}.F.);")
    } else if let Some(prefix) = line.strip_suffix(".F.);") {
        format!("{prefix}.T.);")
    } else {
        panic!("authored boolean flag")
    }
}

/// The faces of the one solid of a file that it has the wrong way round.
fn turned_faces(text: &str) -> Vec<catallax_import::geometry_source::TurnedFace> {
    use catallax_import::geometry_source::{ModelDeclarationKind, ParsedStep};
    let dec = &mut Decider::default();
    let parsed = ParsedStep::read(text.as_bytes(), dec).unwrap();
    let solids = parsed.model_declarations(dec).unwrap();
    let solid = solids
        .iter()
        .find(|model| model.kind == ModelDeclarationKind::Solid)
        .unwrap();
    parsed.turned_faces(solid.entity).to_vec()
}

#[test]
fn a_reversed_face_boundary_is_turned_before_anything_reads_it() {
    let text = box_step(BoxFixture::new(["2", "3", "4"]));
    let bound = text.lines().find(|l| l.contains("=FACE_OUTER_BOUND("));
    let bound = bound.unwrap();
    let text = text.replacen(bound, &reverse_last_flag(bound), 1);
    let turned = turned_faces(&text);
    assert_eq!(turned.len(), 1, "{turned:?}");
    assert_eq!((turned[0].normal, &turned[0].bounds[..]), (false, &[0][..]));
    assert_eq!(shape(&open(&text), 0), BOX);
}

#[test]
fn an_inside_out_shell_is_turned_outwards_before_anything_reads_it() {
    let text = box_step(BoxFixture::new(["2", "3", "4"]))
        .lines()
        .map(|line| {
            if line.contains("=FACE_OUTER_BOUND(") || line.contains("=ADVANCED_FACE(") {
                reverse_last_flag(line)
            } else {
                line.to_owned()
            }
        })
        .collect::<Vec<_>>()
        .join("\n");
    let turned = turned_faces(&text);
    assert_eq!(turned.len(), 6, "{turned:?}");
    assert!(turned.iter().all(|face| face.normal && face.bounds == [0]));
    assert_eq!(shape(&open(&text), 0), BOX);
}

#[test]
fn a_boundary_that_crosses_itself_makes_no_solid() {
    let mut soup = Soup::new();
    let ring = [
        ["0", "0", "0"],
        ["2", "2", "0"],
        ["0", "2", "0"],
        ["2", "0", "0"],
    ]
    .map(|p| p.map(r));
    soup.plane_face(&ring, &[], 2, true, &[r("0"), r("0"), r("0")]);
    let file = open(&soup.finish());
    assert_eq!(file.bodies()[0].tier(), Tier::SurfaceBody);
    assert!(file.bodies()[0].first_blocker().is_some());
}

/// One square face. The first edge ends `gap` past the corner that the next one starts at.
fn split_wire_endpoint(gap: &str) -> String {
    let mut soup = Soup::new();
    let ring = [
        ["0", "0", "0"],
        ["2", "0", "0"],
        ["2", "2", "0"],
        ["0", "2", "0"],
    ]
    .map(|p| p.map(r));
    soup.plane_face(&ring, &[], 2, true, &[r("0"), r("0"), r("0")]);
    let mut text = soup.finish();
    let file = read_step(text.as_bytes()).unwrap();
    let edge = &file.solids[0].faces[0].loops[0].edges[0];
    assert!(edge.forward);
    let line = text
        .lines()
        .find(|l| l.starts_with(&format!("{}=", edge.edge)))
        .unwrap()
        .to_owned();
    let mut fields: Vec<_> = line.split(',').map(str::to_owned).collect();
    fields[2] = "#900004".into();
    let x = (&r("2") + &r(gap)).to_decimal_exact().unwrap();
    let points = format!(
        "#900003=CARTESIAN_POINT('',({x},0.,0.));\n#900004=VERTEX_POINT('',#900003);\nENDSEC;\nEND-ISO-10303-21;"
    );
    text = text.replacen(&line, &fields.join(","), 1).replacen(
        "ENDSEC;\nEND-ISO-10303-21;",
        &points,
        1,
    );
    text
}

#[test]
fn a_gap_in_a_loop_is_closed_only_where_it_is_small() {
    let file = open(&split_wire_endpoint("0.000001"));
    let blocker = file.bodies()[0].first_blocker();
    assert_eq!(blocker, Some(Stage::ShellIncidence));
    let file = open(&split_wire_endpoint("0.02"));
    assert!(file.bodies()[0].changes().is_empty());
    let blocker = file.bodies()[0].first_blocker();
    assert_eq!(blocker, Some(Stage::WireConnection));
}

/// A box one edge of which is cut in two at a part of its length.
fn split_box_edge(fraction: &str) -> String {
    let text = box_step(BoxFixture::new(["2", "3", "4"]));
    let file = read_step(text.as_bytes()).unwrap();
    let edge = &file.solids[0].faces[0].loops[0].edges[0];
    let point: [catallax_numbers::Rational; 3] = std::array::from_fn(|i| {
        &edge.start.point[i] + &((&edge.end.point[i] - &edge.start.point[i]) * r(fraction))
    });
    let edge_line = text
        .lines()
        .find(|l| l.starts_with(&format!("{}=", edge.edge)))
        .unwrap();
    let mut fields: Vec<_> = edge_line.split(',').map(str::to_owned).collect();
    let end = fields[2].clone();
    fields[2] = "#900004".into();
    let mut additions = vec![
        format!(
            "#900003=CARTESIAN_POINT('',({},{},{}));",
            common::dec(&point[0]),
            common::dec(&point[1]),
            common::dec(&point[2])
        ),
        "#900004=VERTEX_POINT('',#900003);".into(),
        format!(
            "#900006=EDGE_CURVE('',#900004,{end},{},{}",
            fields[3], fields[4]
        ),
    ];
    let mut uses = std::collections::BTreeMap::new();
    for line in text
        .lines()
        .filter(|l| l.contains("=ORIENTED_EDGE(") && l.contains(&format!(",{},", edge.edge)))
    {
        let (id, _) = line.split_once('=').unwrap();
        let forward = line.ends_with(".T.);");
        let next = format!("#{}", 900010 + uses.len());
        additions.push(format!(
            "{next}=ORIENTED_EDGE('',*,*,#900006,{});",
            if forward { ".T." } else { ".F." }
        ));
        uses.insert(id.to_owned(), (next, forward));
    }
    let text = text
        .lines()
        .map(|line| {
            if line == edge_line {
                return fields.join(",");
            }
            if line.contains("=EDGE_LOOP(") {
                let (prefix, tail) = line.split_once(",(").unwrap();
                let mut expanded = Vec::new();
                for reference in tail.split(')').next().unwrap().split(',') {
                    if let Some((next, forward)) = uses.get(reference) {
                        if *forward {
                            expanded.extend([reference.to_owned(), next.clone()]);
                        } else {
                            expanded.extend([next.clone(), reference.to_owned()]);
                        }
                    } else {
                        expanded.push(reference.to_owned());
                    }
                }
                return format!("{prefix},({}));", expanded.join(","));
            }
            line.to_owned()
        })
        .collect::<Vec<_>>()
        .join("\n");
    text.replacen(
        "ENDSEC;\nEND-ISO-10303-21;",
        &format!("{}\nENDSEC;\nEND-ISO-10303-21;", additions.join("\n")),
        1,
    )
}

#[test]
fn only_a_line_shorter_than_the_reading_is_sure_of_is_removed() {
    for (fraction, removed) in [("0", 1), ("0.000000001", 1), ("0.000001", 0)] {
        let file = open(&split_box_edge(fraction));
        let changes = file.bodies()[0].changes().iter();
        let found = changes
            .filter(|change| matches!(change, Change::SmallLineRemoved { .. }))
            .count();
        assert_eq!(found, removed, "{fraction}");
        let want = (BodyKind::Solid, [6, 13 - removed, 9 - removed]);
        assert_eq!(shape(&file, 0), want, "{fraction}");
    }
}

#[test]
fn a_whole_circle_is_not_a_small_line() {
    let mut soup = Soup::new();
    soup.cylinder(["0", "0", "0"], 2, "2", "1", common::Caps::Both);
    let file = open(&soup.finish());
    assert!(file.bodies()[0].changes().is_empty());
    assert_eq!(file.bodies()[0].tier(), Tier::ValidSolid);
}

/// What the reader says a file declares is what it says, whatever is made of it.
#[test]
fn a_file_is_kept_as_it_was_written() {
    let mut open_box = shifted(["0.001", "0", "0"]);
    open_box.omit = Some(5);
    let mut metres = BoxFixture::new(["1", "2", "3"]);
    metres.unit = common::Unit::Metre;
    let mut ball = Soup::new();
    ball.vertex_loop_sphere(["1", "2", "3"], "2");
    let mut plane = Soup::new();
    plane.unbounded_plane(["0", "0", "0"], 2);
    let solid = box_step(BoxFixture::new(["1", "2", "3"]));
    for text in [
        box_step(open_box),
        box_step(metres),
        ball.finish(),
        plane.finish(),
        solid,
    ] {
        let file = open(&text);
        let declared = file.source().definition(&mut Decider::default()).unwrap();
        assert_eq!(
            outline(&declared),
            outline(&read_step(text.as_bytes()).unwrap())
        );
        assert_eq!(file.source().source_sha256(), sha256_hex(text.as_bytes()));
        assert!(file.source().bodies()[0].declared_solid());
    }
}

#[test]
fn limits_and_the_hash_of_a_file_are_looked_at_first() {
    let text = box_step(BoxFixture::new(["1", "1", "1"]));
    let hash = sha256_hex(text.as_bytes());
    let dec = &mut Decider::default();
    for (initial, maximum) in [("-1", "0.01"), ("0.02", "0.01"), ("0", "0")] {
        let options = ToleranceOptions {
            initial_mm: r(initial),
            maximum_mm: r(maximum),
        };
        assert!(open_with(&text, &hash, options, dec).is_err());
    }
    let other = "0".repeat(64);
    assert!(matches!(
        open_with(&text, &other, Default::default(), dec),
        Err(Error::Source(ImportRefusal::HashMismatch { .. }))
    ));
    let (result, work) = with_operation_budget(0, || {
        open_step(text.as_bytes(), &hash, &step(), Default::default(), dec)
    });
    assert!(result.is_err() && work.exhausted);
}

#[test]
fn a_deadline_holds_from_the_first_look_into_a_file() {
    use catallax_numbers::{TestDeadline, TestDeadlinePoint};
    let text = box_step(BoxFixture::new(["1", "2", "3"]));
    let hash = sha256_hex(text.as_bytes());
    let clock = TestDeadline::after(TestDeadlinePoint::Enclosure, 2);
    let mut dec = Decider::default();
    dec.set_deadline(Some(clock.instant()));
    let result = open_with(&text, &hash, Default::default(), &mut dec);
    clock.assert_expired();
    assert!(matches!(
        result,
        Err(Error::Source(ImportRefusal::ResourceLimit))
    ));
}

fn reopened(text: &str, record: &ToleranceRecord) -> Result<OpenedStep, Error> {
    reopen(text.as_bytes(), record, &step(), &mut Decider::default())
}

#[test]
fn a_saved_part_opens_as_it_was_and_no_other_file_does_for_it() {
    let text = box_step(shifted(["0.001", "0", "0"]));
    let file = open(&text);
    let saved = serde_json::to_value(file.saved_controls()).unwrap();
    let record = serde_json::from_value(saved.clone()).unwrap();
    let again = reopened(&text, &record).unwrap();
    assert_eq!(again.source(), file.source());
    assert_eq!(again.bodies()[0].changes(), file.bodies()[0].changes());
    assert_eq!(shape(&again, 0), BOX);

    // Earlier versions saved the tolerance of every corner and edge with each body.
    let mut older = saved;
    let body = older["bodies"][0].as_object_mut().unwrap();
    body.insert("vertices".into(), serde_json::json!([["#1", "1/10000000"]]));
    body.insert("edges".into(), serde_json::json!([["#2", "1/10000000"]]));
    body.insert("changes".into(), serde_json::json!([]));
    let older = serde_json::from_value(older).unwrap();
    assert_eq!(reopened(&text, &older).unwrap().source(), file.source());

    // The same shape under other numbers is another file.
    let renumbered = text
        .replace("#1=", "#99999=")
        .replace("#1,", "#99999,")
        .replace("#1)", "#99999)");
    assert_ne!(renumbered, text);
    assert!(matches!(
        reopened(&renumbered, &record),
        Err(Error::Source(ImportRefusal::HashMismatch { .. }))
    ));
    for change in [
        |record: &mut ToleranceRecord| record.format.push('0'),
        |record: &mut ToleranceRecord| record.initial_mm = "2/4".into(),
        |record: &mut ToleranceRecord| record.maximum_mm = "1e100000".into(),
        |record: &mut ToleranceRecord| record.bodies[0].name.push('0'),
        |record: &mut ToleranceRecord| record.bodies.clear(),
    ] {
        let mut bad = file.saved_controls();
        change(&mut bad);
        let refused = reopened(&text, &bad).unwrap_err();
        assert!(
            matches!(&refused, Error::Numerical(e) if e.code == "import.invalid-tolerances"),
            "{refused:?}"
        );
    }
}

#[test]
fn saved_text_is_paid_for_before_it_is_read() {
    let text = box_step(BoxFixture::new(["1", "2", "3"]));
    let file = open(&text);
    for change in [
        |record: &mut ToleranceRecord| record.initial_mm = "9".repeat(5_000),
        |record: &mut ToleranceRecord| record.maximum_mm = "9".repeat(5_000),
        |record: &mut ToleranceRecord| record.bodies[0].name = "x".repeat(100_000),
    ] {
        let mut large = file.saved_controls();
        change(&mut large);
        let (result, work) = with_operation_budget(50_000, || reopened(&text, &large));
        assert!(result.is_err() && work.exhausted);
    }
}
