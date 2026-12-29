//! Every way a STEP file states where a part goes, opened body by body.

mod common;

use std::collections::BTreeSet;
use std::sync::Arc;

use catallax_import::direct::DirectSolid;
use catallax_import::geometry_source::{Geometry, ParsedStep};
use catallax_import::tolerant::opened::{self, OpenedStep, Tier};
use catallax_import::{read_step_pmi, sha256_hex};
use catallax_numbers::{Decider, Rational};
use catallax_recipe::StepId;
use common::{BoxFixture, boxes_step, r};

type Point = [Rational; 3];

/// A box from (1, 0, 0) to (3, 3, 4) in its own coordinates, twice: the second
/// for files with two parts. The part's frame #1004 and the frame #1007 it goes
/// to: a quarter turn about z, then (10, 20, 30).
fn part(records: &str) -> String {
    let mut fixture = BoxFixture::new(["2", "3", "4"]);
    fixture.origin[0] = r("1");
    let other = BoxFixture::new(["1", "1", "1"]);
    let text = boxes_step(&[fixture, other]);
    let mut ids = text.lines().filter_map(|line| line.split_once('='));
    let mut find = |kind: &str| ids.find(|line| line.1.contains(kind)).unwrap().0;
    let solids = [find("MANIFOLD_SOLID_BREP"), find("MANIFOLD_SOLID_BREP")];
    let context = find("GEOMETRIC_REPRESENTATION_CONTEXT");
    let common = "#1001=CARTESIAN_POINT('',(0.,0.,0.));
#1002=DIRECTION('',(0.,0.,1.));
#1003=DIRECTION('',(1.,0.,0.));
#1004=AXIS2_PLACEMENT_3D('',#1001,#1002,#1003);
#1005=CARTESIAN_POINT('',(10.,20.,30.));
#1006=DIRECTION('',(0.,1.,0.));
#1007=AXIS2_PLACEMENT_3D('',#1005,#1002,#1006);
#1008=SHAPE_REPRESENTATION('part',(SOLID,#1004),CONTEXT);
#1009=SHAPE_REPRESENTATION('assembly',(#1004,#1007),CONTEXT);
#1010=ITEM_DEFINED_TRANSFORMATION('','',#1004,#1007);
#1011=REPRESENTATION_MAP(#1004,#1008);
#1012=DIRECTION('',(-1.,0.,0.));
#1013=SHAPE_REPRESENTATION('beside',(OTHER),CONTEXT);
";
    let added = format!("{common}{records}ENDSEC;\nEND-ISO")
        .replace("OTHER", solids[1])
        .replace("SOLID", solids[0])
        .replace("CONTEXT)", &format!("{context})"));
    text.replacen("ENDSEC;\nEND-ISO", &added, 1)
}

/// A product with a shape: its definition is `#<at>`.
fn product(at: u64, shape: &str) -> String {
    format!(
        "#{at}=PRODUCT_DEFINITION('','',#{f},$);
#{f}=PRODUCT_DEFINITION_FORMATION('','',#{p});
#{p}=PRODUCT('{at}','part {at}','',());
#{s}=PRODUCT_DEFINITION_SHAPE('','',#{at});
#{r}=SHAPE_DEFINITION_REPRESENTATION(#{s},{shape});
",
        f = at + 1,
        p = at + 2,
        s = at + 3,
        r = at + 4,
    )
}

/// The part #1100 used in the assembly #1200, and the relation #1303 as its place.
fn used(relation: &str) -> String {
    format!(
        "{}{}#1300=NEXT_ASSEMBLY_USAGE_OCCURRENCE('1','','',#1200,#1100,$);
#1301=PRODUCT_DEFINITION_SHAPE('','',#1300);
#1302=CONTEXT_DEPENDENT_SHAPE_REPRESENTATION(#1303,#1301);
#1303={relation};
",
        product(1100, "#1008"),
        product(1200, "#1009")
    )
}

fn related(first: &str, second: &str, transform: &str) -> String {
    format!(
        "(REPRESENTATION_RELATIONSHIP('','',{first},{second})\
         REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION({transform})\
         SHAPE_REPRESENTATION_RELATIONSHIP())"
    )
}

fn without(records: &str, id: &str) -> String {
    let kept = records.lines().filter(|line| !line.starts_with(id));
    kept.map(|line| line.to_owned() + "\n").collect()
}

fn open(source: &str) -> Arc<OpenedStep> {
    let step = StepId::new("source").unwrap();
    let hash = sha256_hex(source.as_bytes());
    let dec = &mut Decider::default();
    let opened = opened::open_step(source.as_bytes(), &hash, &step, Default::default(), dec);
    Arc::new(opened.unwrap_or_else(|error| panic!("{error:?}\n{source}")))
}

/// The corners of every body, each checked as an exact solid.
fn corners(opened: &Arc<OpenedStep>) -> Vec<BTreeSet<Point>> {
    let body = |(index, body): (usize, &opened::BodyOutcome)| {
        assert_eq!(body.tier(), Tier::ValidSolid, "{:?}", body.refusal());
        let solid = DirectSolid::from_opened(opened.clone(), index, &mut Decider::default());
        let solid = solid.unwrap();
        let edges = solid.faces().iter().flat_map(|face| &face.loops);
        let ends = edges
            .flat_map(|l| &l.edges)
            .flat_map(|e| [&e.start, &e.end]);
        ends.map(|end| end.point.clone()).collect()
    };
    opened.bodies().iter().enumerate().map(body).collect()
}

fn moved(by: impl Fn([Rational; 3]) -> [Rational; 3]) -> BTreeSet<Point> {
    let ends = [["1", "3"], ["0", "3"], ["0", "4"]];
    (0..8)
        .map(|i| by([0, 1, 2].map(|axis| r(ends[axis][(i >> axis) & 1]))))
        .collect()
}

type Move = fn(Point) -> Point;

fn still(p: Point) -> Point {
    p
}

fn there([x, y, z]: Point) -> Point {
    [r("10") - y, r("20") + x, r("30") + z]
}

#[test]
fn a_body_opens_where_the_file_puts_it_however_it_says_so() {
    let operator = |axes: &str, scale: &str| {
        format!(
            "#1400=CARTESIAN_TRANSFORMATION_OPERATOR_3D('','','',{axes},#1005,{scale},#1002);\n"
        )
    };
    let turn = operator("#1006,#1012", "1.");
    let mapped = |target: &str| {
        format!(
            "#1401=MAPPED_ITEM('',#1011,{target});
#1402=SHAPE_REPRESENTATION('',(#1401),CONTEXT);
"
        )
    };
    let products = product(1100, "#1008") + &product(1200, "#1009");
    let plain = "SHAPE_REPRESENTATION_RELATIONSHIP('','',#1008,#1009)";
    let apart = |unit: &str| {
        // The assembly's frames in a unit of their own.
        used(&related("#1008", "#1009", "#1010"))
            + &format!(
                "#1500={unit};
#1501=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNIT_ASSIGNED_CONTEXT((#1500))\
REPRESENTATION_CONTEXT('',''));
"
            )
    };
    let centimetres = part(&apart(
        "(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.CENTI.,.METRE.))",
    ));
    let line = |id: &str| centimetres.lines().find(|l| l.starts_with(id)).unwrap();
    let context = line("#1009=").rsplit_once(',').unwrap().1;
    let assembly = line("#1009=").replace(context, "#1501);");
    let part_in_cm = line("#1008=").replace(context, "#1501);");

    let placed = used(&related("#1008", "#1009", "#1010"));
    let reversed = "#1304=SHAPE_REPRESENTATION_RELATIONSHIP('','',#1009,#1008);\n";
    let usage = "#1300=NEXT_ASSEMBLY_USAGE_OCCURRENCE('1','','',#1200,#1100,$);\n";
    let restated =
        |second: &str| placed.clone() + &format!("#1304={};\n", related("#1008", "#1009", second));

    let cases: Vec<(&str, String, Vec<Move>)> = vec![
        (
            "a usage",
            part(&used(&related("#1008", "#1009", "#1010"))),
            vec![there as Move],
        ),
        (
            "a usage related from the assembly to the part",
            part(
                &used(&related("#1009", "#1008", "#1010"))
                    .replace("#1004,#1007);", "#1007,#1004);"),
            ),
            vec![there as Move],
        ),
        (
            "that with the two frames in the other order",
            part(&used(&related("#1009", "#1008", "#1010"))),
            vec![there as Move],
        ),
        (
            "a usage with an operator",
            part(&(turn.clone() + &used(&related("#1008", "#1009", "#1400")))),
            vec![there as Move],
        ),
        (
            "a usage whose context does not name the relation",
            part(&without(
                &used(&related("#1008", "#1009", "#1010")),
                "#1302=",
            )),
            vec![there as Move],
        ),
        (
            "an assembly without a shape of its own",
            part(&without(
                &used(&related("#1008", "#1009", "#1010")),
                "#1204=",
            )),
            vec![there as Move],
        ),
        (
            "two products and a relation",
            part(&format!(
                "{products}#1303={};\n",
                related("#1008", "#1009", "#1010")
            )),
            vec![there as Move],
        ),
        (
            "a relation and no products",
            part(&format!("#1303={};\n", related("#1008", "#1009", "#1010"))),
            vec![there as Move],
        ),
        (
            "a usage related without a transformation",
            part(&used(plain)),
            vec![still as Move],
        ),
        (
            "a mapped item of a product",
            part(&(mapped("#1007") + &product(1200, "#1402"))),
            vec![there as Move],
        ),
        (
            "a mapped item of another product",
            part(&(turn + &mapped("#1400") + &product(1100, "#1008") + &product(1200, "#1402"))),
            vec![there as Move],
        ),
        (
            "a mapped item and no products",
            part(&mapped("#1007")),
            vec![there as Move],
        ),
        (
            "a drawing that shows the part",
            part(
                &(product(1100, "#1008")
                    + &mapped("#1007").replace("SHAPE_REPRESENTATION(", "DRAUGHTING_MODEL(")),
            ),
            vec![still as Move],
        ),
        (
            "a sub-assembly used twice",
            part(
                &(used(&related("#1008", "#1009", "#1010"))
                    + &product(1600, "#1609")
                    + "#1609=SHAPE_REPRESENTATION('',(#1004,#1007),CONTEXT);
#1610=NEXT_ASSEMBLY_USAGE_OCCURRENCE('2','','',#1600,#1200,$);
#1611=PRODUCT_DEFINITION_SHAPE('','',#1610);
#1612=CONTEXT_DEPENDENT_SHAPE_REPRESENTATION(#1613,#1611);
#1613=" + &related("#1009", "#1609", "#1010")
                    + ";
#1620=NEXT_ASSEMBLY_USAGE_OCCURRENCE('3','','',#1600,#1200,$);
"),
            ),
            vec![|p| there(there(p)), there as Move],
        ),
        (
            "an assembly in centimetres",
            centimetres.replace(line("#1009="), &assembly),
            vec![|[x, y, z]| [r("100") - y, r("200") + x, r("300") + z]],
        ),
        (
            "a part in centimetres",
            centimetres.replace(line("#1008="), &part_in_cm),
            vec![|p| there(p.map(|c| c * r("10")))],
        ),
        (
            "a mirrored part",
            part(&(operator("#1006,#1003", "1.") + &mapped("#1400"))),
            vec![|[x, y, z]| [r("10") + y, r("20") + x, r("30") + z]],
        ),
        (
            "a part at twice its size",
            part(&(operator("#1003,#1006", "2.") + &mapped("#1400"))),
            vec![|p| {
                let [x, y, z] = p.map(|c| c * r("2"));
                [r("10") + x, r("20") + y, r("30") + z]
            }],
        ),
        (
            "a plain relation of the two shapes and no context",
            part(&without(&used(plain), "#1302=")),
            vec![still as Move],
        ),
        (
            "a usage and a plain relation of the two shapes",
            part(&(placed.clone() + reversed)),
            vec![there as Move],
        ),
        (
            "that without products",
            part(&format!(
                "#1303={};\n{reversed}",
                related("#1008", "#1009", "#1010")
            )),
            vec![there as Move],
        ),
        (
            "a usage and plain relations through a third shape",
            part(
                &(placed.clone()
                    + "#1304=SHAPE_REPRESENTATION('',(#1004),CONTEXT);
#1305=SHAPE_REPRESENTATION_RELATIONSHIP('','',#1009,#1304);
#1306=SHAPE_REPRESENTATION_RELATIONSHIP('','',#1304,#1008);
"),
            ),
            vec![there as Move],
        ),
        (
            "an assembly with a solid of its own, which the part's shape names too",
            part(
                &(placed.replace("#1008", "#1304")
                    + "#1206=SHAPE_DEFINITION_REPRESENTATION(#1203,#1008);
#1304=SHAPE_REPRESENTATION('',(#1004),CONTEXT);
#1305=SHAPE_REPRESENTATION_RELATIONSHIP('','',#1304,#1008);
"),
            ),
            vec![still as Move],
        ),
        (
            "a second product with the part's shape, which nothing uses",
            part(&(placed.clone() + &product(1150, "#1008"))),
            vec![there as Move],
        ),
        (
            "that ahead of the part, and no context",
            part(&(without(&placed, "#1302=") + &product(1050, "#1008"))),
            vec![there as Move],
        ),
        (
            "a second product whose own shape lists the part's solid",
            part(
                &(placed.clone()
                    + "#1304=SHAPE_REPRESENTATION('',(SOLID,#1004),CONTEXT);\n"
                    + &product(1050, "#1304")),
            ),
            vec![there as Move],
        ),
        (
            "two products with one shape and a drawing",
            part(
                &(product(1100, "#1008")
                    + &product(1150, "#1008")
                    + &mapped("#1007").replace("SHAPE_REPRESENTATION(", "DRAUGHTING_MODEL(")),
            ),
            vec![still as Move],
        ),
        (
            "two used products with one shape",
            part(
                &(placed.clone()
                    + &product(1150, "#1008")
                    + "#1310=NEXT_ASSEMBLY_USAGE_OCCURRENCE('2','','',#1200,#1150,$);\n"),
            ),
            vec![there as Move, still],
        ),
        (
            "a second product joined to the assembly's shape, and no context",
            part(
                &(without(&placed, "#1302=")
                    + &product(1150, "#1008")
                    + "#1304=SHAPE_REPRESENTATION('',(#1004),CONTEXT);
#1305=SHAPE_REPRESENTATION_RELATIONSHIP('','',#1009,#1304);
#1306=SHAPE_REPRESENTATION_RELATIONSHIP('','',#1304,#1008);
"),
            ),
            vec![there as Move],
        ),
        (
            "two usages without a context, two relations and a mapped item",
            part(
                &(without(&restated("#1306"), "#1302=")
                    + "#1306=ITEM_DEFINED_TRANSFORMATION('','',#1004,#1004);
#1307=MAPPED_ITEM('',#1011,#1007);
#1310=NEXT_ASSEMBLY_USAGE_OCCURRENCE('2','','',#1200,#1100,$);
"),
            )
            .replace("'assembly',(#1004,", "'assembly',(#1307,#1004,"),
            vec![there as Move, still],
        ),
        (
            "two contexts that name one relation",
            part(
                &(placed.clone() + "#1304=CONTEXT_DEPENDENT_SHAPE_REPRESENTATION(#1303,#1301);\n"),
            ),
            vec![there as Move],
        ),
        (
            "two contexts whose relations state one place",
            part(
                &(restated("#1010")
                    + "#1305=CONTEXT_DEPENDENT_SHAPE_REPRESENTATION(#1304,#1301);\n"),
            ),
            vec![there as Move],
        ),
        (
            "one usage and two mapped items",
            part(
                &(mapped("#1007").replace("(#1401)", "(#1401,#1403)")
                    + "#1403=MAPPED_ITEM('',#1011,#1004);\n"
                    + &product(1100, "#1008")
                    + &product(1200, "#1402")
                    + usage),
            ),
            vec![there as Move, still],
        ),
        (
            "one usage and a relation that states another place",
            part(&(restated("#1305") + "#1305=ITEM_DEFINED_TRANSFORMATION('','',#1004,#1004);\n")),
            vec![there as Move, still],
        ),
        (
            "a usage, a relation and a mapped item that state one place",
            part(&(restated("#1010").replace("#1009", "#1402") + &mapped("#1007"))),
            vec![there as Move],
        ),
    ];
    for (name, source, moves) in cases {
        // Nothing places the second box, so it stays.
        let mut found = corners(&open(&source));
        let beside = found.remove(1);
        assert!(
            beside.contains(&[r("1"), r("1"), r("1")]),
            "{name}: {beside:?}"
        );
        let expected: Vec<_> = moves.iter().map(moved).collect();
        assert_eq!(found, expected, "{name}");
    }
}

#[test]
fn parts_in_two_units_open_together_and_a_place_that_cannot_be_read_is_refused() {
    let two = part(
        "#1500=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT($,.METRE.));
#1501=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNIT_ASSIGNED_CONTEXT((#1500))\
REPRESENTATION_CONTEXT('',''));
#1502=SHAPE_REPRESENTATION('metres',(OTHER),#1501);
",
    );
    let two = without(&two, "#1013=");
    let found = corners(&open(&two));
    assert_eq!(found[0], moved(|p| p));
    assert!(found[1].contains(&[r("1000"), r("1000"), r("1000")]));

    let placed = used(&related("#1008", "#1009", "#1010"));
    let broken = part(&placed).replace("#1005,#1002,#1006", "#1005,#1001,#1006");
    let two_places = placed.clone()
        + &format!("#1304={};\n", related("#1008", "#1009", "#1306"))
        + "#1305=CONTEXT_DEPENDENT_SHAPE_REPRESENTATION(#1304,#1301);
#1306=ITEM_DEFINED_TRANSFORMATION('','',#1004,#1004);
";
    // Each used in the other, by usages and by mapped items.
    let circle = placed + "#1310=NEXT_ASSEMBLY_USAGE_OCCURRENCE('2','','',#1100,#1200,$);\n";
    let mapped_circle = part(
        "#1401=MAPPED_ITEM('',#1011,#1007);
#1402=REPRESENTATION_MAP(#1004,#1009);
#1403=MAPPED_ITEM('',#1402,#1007);
",
    )
    .replace(",#1004),#", ",#1004,#1403),#")
    .replace("(#1004,#1007),#", "(#1004,#1007,#1401),#");
    for (source, reason) in [
        (broken, "position this assembly gives a part cannot be read"),
        (
            part(&two_places),
            "position this assembly gives a part cannot be read",
        ),
        (part(&circle), "contains itself"),
        (mapped_circle, "contains itself"),
    ] {
        let hash = sha256_hex(source.as_bytes());
        let step = StepId::new("source").unwrap();
        let dec = &mut Decider::default();
        let refused = opened::open_step(source.as_bytes(), &hash, &step, Default::default(), dec);
        let said = format!("{:?}", refused.map(|_| ()).unwrap_err());
        assert!(said.contains(reason), "{said}");
    }
}

/// Notes, a saved view, a datum target and the centre a writer states are in the
/// part's own coordinates and in representations no usage places.
#[test]
fn what_a_file_says_of_a_part_goes_where_the_part_goes() {
    let said = "#1701=DRAUGHTING_MODEL('view',(#1710,#1720,#1740),CONTEXT);
#1702=MECHANICAL_DESIGN_AND_DRAUGHTING_RELATIONSHIP('','',#1701,#1008);
#1710=DRAUGHTING_CALLOUT('note',(#1711));
#1711=ANNOTATION_CURVE_OCCURRENCE('',(#1712),#1713);
#1712=PRESENTATION_STYLE_ASSIGNMENT((NULL_STYLE(.NULL.)));
#1713=GEOMETRIC_CURVE_SET('flatness',(#1714));
#1714=POLYLINE('',(#1715,#1716));
#1715=CARTESIAN_POINT('',(5.,0.,0.));
#1716=CARTESIAN_POINT('',(6.,1.,0.));
#1720=ANNOTATION_PLANE('',(#1712),#1721,(#1710));
#1721=PLANE('',#1004);
#1730=PROPERTY_DEFINITION('geometric validation property','',#1100);
#1731=PROPERTY_DEFINITION_REPRESENTATION(#1730,#1732);
#1732=REPRESENTATION('',(#1733),CONTEXT);
#1733=CARTESIAN_POINT('centre point',(2.,1.5,2.));
#1734=PROPERTY_DEFINITION('geometric validation property','',#1200);
#1735=PROPERTY_DEFINITION_REPRESENTATION(#1734,#1736);
#1736=REPRESENTATION('',(#1733),CONTEXT);
#1740=CAMERA_MODEL_D3('view',#1745,#1741);
#1741=VIEW_VOLUME(.PARALLEL.,#1001,50.,0.,.F.,0.,.F.,.F.,#1742);
#1742=PLANAR_BOX('',20.,10.,#1743);
#1743=AXIS2_PLACEMENT_3D('',#1744,#1002,#1003);
#1744=CARTESIAN_POINT('',(-10.,-5.,50.));
#1745=AXIS2_PLACEMENT_3D('',#1746,#1002,#1003);
#1746=CARTESIAN_POINT('',(0.,0.,0.));
#1750=SHAPE_ASPECT('','',#1103,.T.);
#1751=PRODUCT_DEFINITION_SHAPE('','',#1750);
#1752=SHAPE_DEFINITION_REPRESENTATION(#1751,#1753);
#1753=SHAPE_REPRESENTATION('datum target',(#1754),CONTEXT);
#1754=AXIS2_PLACEMENT_3D('',#1733,#1002,#1003);
";
    let point = |p: [&str; 3]| p.map(r);
    let operator = |axes: &str, scale: &str| {
        format!(
            "#1400=CARTESIAN_TRANSFORMATION_OPERATOR_3D('','','',{axes},#1005,{scale},#1002);\n"
        )
    };
    let cases: [(String, Move, &str); 3] = [
        (used(&related("#1008", "#1009", "#1010")), there, "1"),
        (
            operator("#1006,#1003", "1.") + &used(&related("#1008", "#1009", "#1400")),
            |[x, y, z]| [r("10") + y, r("20") + x, r("30") + z],
            "1",
        ),
        (
            operator("#1003,#1006", "2.") + &used(&related("#1008", "#1009", "#1400")),
            |p| {
                let [x, y, z] = p.map(|c| c * r("2"));
                [r("10") + x, r("20") + y, r("30") + z]
            },
            "2",
        ),
    ];
    for (placed, to, scale) in cases {
        let source = part(&(placed + said));
        let read = read_step_pmi(source.as_bytes()).unwrap();
        let [note] = read.graphics.as_slice() else {
            panic!("{read:?}");
        };
        let origin = to(point(["0", "0", "0"]));
        // Where a direction of the part points.
        let along = |v: [&str; 3]| {
            let end = to(point(v));
            [0, 1, 2].map(|i| (&end[i] - &origin[i]).checked_div(&r(scale)).unwrap())
        };
        let strokes = [["5", "0", "0"], ["6", "1", "0"]].map(|p| to(point(p)));
        assert_eq!(note.polylines_mm, [strokes]);
        assert_eq!(note.planes[0].origin_mm, origin);
        assert_eq!(note.planes[0].reference, along(["1", "0", "0"]));
        let [view] = read.pmi.views.as_slice() else {
            panic!("{read:?}");
        };
        let camera = &view.camera;
        assert_eq!(camera.eye, origin);
        assert_eq!(camera.direction, along(["0", "0", "1"]));
        assert_eq!(camera.up, along(["0", "1", "0"]));
        let sizes = [&camera.distance, &camera.window[0], &camera.window[1]];
        assert_eq!(
            sizes.map(|size| size.checked_div(&r(scale)).unwrap()),
            point(["50", "20", "10"])
        );

        let dec = &mut Decider::default();
        let read = ParsedStep::read(source.as_bytes(), dec).unwrap();
        let mut centre = |id| {
            let mut item = read.representation(id).unwrap().items[0];
            if let Ok(Geometry::Axis2Placement3d(origin, ..)) = read.geometry(item, dec) {
                item = origin;
            }
            let units = [r("1"), r("1"), r("1")];
            read.cartesian_point(item, &units, dec).unwrap()
        };
        let written = point(["2", "1.5", "2"]);
        assert_eq!(centre(1732), to(written.clone()));
        assert_eq!(centre(1753), to(written.clone()));
        // The assembly's own is not the part's, though they share a point.
        assert_eq!(centre(1736), written);
    }
}
