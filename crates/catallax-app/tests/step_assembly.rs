//! STEP assembly exchange through the application entries.
//!
//! Set `CATALLAX_ASSEMBLY_OUT` to keep the files for
//! `step_assembly_readback.py`, which reads them with OpenCASCADE.

use std::collections::BTreeMap;

use catallax_app::step_assembly::{
    OpenedStepAssembly, StepAssembly, StepComponent, StepContent, StepDefinition, open, write,
};
use catallax_import::assembly::read_step_assembly;
use catallax_import::tolerant::opened::{BodyView, Tier};
use catallax_measure::{Accuracy, volume};
use catallax_numbers::{Decider, Rational};
use catallax_shapes::Pose;
use catallax_step::{StepOptions, write_step};
use catallax_topology::{BodyId, Model, block, cylinder};

fn keep(name: &str, bytes: &[u8]) {
    if let Some(directory) = std::env::var_os("CATALLAX_ASSEMBLY_OUT") {
        std::fs::write(std::path::Path::new(&directory).join(name), bytes).unwrap();
    }
}

fn single_part(model: &Model, body: BodyId) -> Vec<u8> {
    let mut bytes = Vec::new();
    write_step(
        model,
        &[body],
        &StepOptions::default(),
        &mut Decider::default(),
        &mut bytes,
    )
    .unwrap();
    bytes
}

/// A 40 x 30 x 5 mm plate and a pin of radius 2 and length 12.
fn parts() -> [Vec<u8>; 2] {
    let mut model = Model::new();
    let q = Rational::from_i64;
    let plate = block(&mut model, [q(40), q(30), q(5)], &Pose::identity()).unwrap();
    let pin = cylinder(&mut model, q(2), q(12), &Pose::identity()).unwrap();
    [single_part(&model, plate), single_part(&model, pin)]
}

fn part(name: &str, number: &str, step: &[u8], colour: Option<[f64; 3]>) -> StepDefinition {
    StepDefinition {
        name: name.into(),
        part_number: number.into(),
        content: StepContent::Part {
            step: step.to_vec(),
            colour,
        },
    }
}

fn group(name: &str, number: &str, components: Vec<StepComponent>) -> StepDefinition {
    StepDefinition {
        name: name.into(),
        part_number: number.into(),
        content: StepContent::Assembly(components),
    }
}

fn place(
    name: &str,
    definition: usize,
    translation_mm: [f64; 3],
    rotation: [f64; 4],
) -> StepComponent {
    StepComponent {
        name: name.into(),
        definition,
        translation_mm,
        rotation,
    }
}

const STILL: [f64; 4] = [0., 0., 0., 1.];

/// A rig with a bracket subassembly used twice and a pin used five times.
fn rig(plate: &[u8], pin: &[u8]) -> StepAssembly {
    let quarter = std::f64::consts::FRAC_1_SQRT_2;
    StepAssembly {
        root: 0,
        definitions: vec![
            group(
                "Rig",
                "ASM-001",
                vec![
                    place("Base", 2, [0., 0., 0.], STILL),
                    place(
                        "Left bracket",
                        1,
                        [-25., 0., 5.],
                        [0., 0., quarter, quarter],
                    ),
                    place("Right bracket", 1, [25., 0.5, 5.], [0.5, 0.5, 0.5, 0.5]),
                    place("Loose pin", 3, [1.25, -7., 30.], [0.6, 0., 0., 0.8]),
                ],
            ),
            group(
                "Bracket",
                "ASM-002",
                vec![
                    place("Foot", 2, [0., 0., 0.], STILL),
                    place("Pin A", 3, [8., 8., 5.], STILL),
                    place("Pin B", 3, [30., 8., 5.], [1., 0., 0., 0.]),
                ],
            ),
            part("Jörg's plate", "PL-40x30", plate, None),
            part("Ø4 pin", "PIN-4", pin, Some([0.75, 0.25, 0.])),
        ],
        problems: Vec::new(),
    }
}

fn turn([x, y, z, w]: [f64; 4], v: [f64; 3]) -> [f64; 3] {
    let q = [x, y, z];
    let cross = |a: [f64; 3], b: [f64; 3]| {
        [
            a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0],
        ]
    };
    let t = cross(q, v).map(|c| 2. * c);
    let u = cross(q, t);
    std::array::from_fn(|i| v[i] + w * t[i] + u[i])
}

/// Every occurrence as its path of instance names, with its definition's name,
/// part number and world position of the origin and the x and z unit points.
type Occurrences = BTreeMap<String, (String, String, [[f64; 3]; 3])>;

fn occurrences(assembly: &StepAssembly) -> Occurrences {
    fn walk(
        assembly: &StepAssembly,
        definition: usize,
        path: &str,
        chain: &mut Vec<([f64; 4], [f64; 3])>,
        out: &mut Occurrences,
    ) {
        let StepContent::Assembly(components) = &assembly.definitions[definition].content else {
            return;
        };
        for component in components {
            let path = format!("{path}/{}", component.name);
            chain.push((component.rotation, component.translation_mm));
            let points = [[0.; 3], [1., 0., 0.], [0., 0., 1.]].map(|start| {
                chain.iter().rev().fold(start, |point, &(rotation, moved)| {
                    let turned = turn(rotation, point);
                    std::array::from_fn(|i| turned[i] + moved[i])
                })
            });
            let child = &assembly.definitions[component.definition];
            out.insert(
                path.clone(),
                (child.name.clone(), child.part_number.clone(), points),
            );
            walk(assembly, component.definition, &path, chain, out);
            chain.pop();
        }
    }
    let mut out = BTreeMap::new();
    walk(assembly, assembly.root, "", &mut Vec::new(), &mut out);
    out
}

fn assert_same(found: &StepAssembly, expected: &StepAssembly) {
    assert_eq!(found.definitions.len(), expected.definitions.len());
    let (found, expected) = (occurrences(found), occurrences(expected));
    assert_eq!(
        found.keys().collect::<Vec<_>>(),
        expected.keys().collect::<Vec<_>>()
    );
    for (path, (name, number, points)) in &expected {
        let other = &found[path];
        assert_eq!((&other.0, &other.1), (name, number), "{path}");
        for (a, b) in other.2.as_flattened().iter().zip(points.as_flattened()) {
            assert!((a - b).abs() < 1e-9, "{path}: {:?} != {points:?}", other.2);
        }
    }
}

/// The volume of every part that opened as an exact solid, by name.
fn volumes(opened: &OpenedStepAssembly) -> BTreeMap<String, f64> {
    opened
        .parts
        .iter()
        .filter_map(|(&index, part)| {
            let part = part.as_ref().ok()?;
            let Some(BodyView::Certified { model, body }) = part.body(0) else {
                return None;
            };
            assert_eq!(part.bodies()[0].tier(), Tier::ValidSolid);
            let measured = volume(model, body, &Accuracy::default(), &mut Decider::default())
                .unwrap()
                .value;
            Some((
                opened.assembly.definitions[index].name.clone(),
                measured.lo.to_f64_nearest(),
            ))
        })
        .collect()
}

#[test]
fn a_nested_assembly_round_trips_with_one_definition_per_part() {
    let [plate, pin] = parts();
    let source = rig(&plate, &pin);
    let mut dec = Decider::default();
    let written = write(&source, &mut dec).unwrap();
    keep("rig.step", &written);

    let opened = open(&written, &mut dec).unwrap();
    assert!(
        opened.assembly.problems.is_empty(),
        "{:?}",
        opened.assembly.problems
    );
    assert_same(&opened.assembly, &source);
    assert_eq!(occurrences(&opened.assembly).len(), 4 + 2 * 3);
    assert_eq!(opened.parts.len(), 2);
    let found = volumes(&opened);
    assert!((found["Jörg's plate"] - 6000.).abs() < 1e-3, "{found:?}");
    assert!(
        (found["Ø4 pin"] - 48. * std::f64::consts::PI).abs() < 1e-3,
        "{found:?}"
    );
    let colour = opened
        .assembly
        .definitions
        .iter()
        .find_map(|d| match &d.content {
            StepContent::Part { colour, .. } if d.name == "Ø4 pin" => *colour,
            _ => None,
        });
    assert_eq!(colour, Some([0.75, 0.25, 0.]));

    // Writing what was opened gives the same structure again.
    let again = write(&opened.assembly, &mut dec).unwrap();
    keep("rig-again.step", &again);
    let reopened = open(&again, &mut dec).unwrap();
    assert_same(&reopened.assembly, &source);
    assert_eq!(volumes(&reopened), found);
    assert_eq!(write(&source, &mut dec).unwrap(), written);

    // The strict exact reader accepts the same file.
    assert_eq!(
        read_step_assembly(&written, &mut dec)
            .unwrap()
            .products
            .len(),
        4
    );

    // A file of one part is that part, byte for byte, both ways.
    let single = open(&pin, &mut dec).unwrap();
    let [definition] = single.assembly.definitions.as_slice() else {
        panic!("expected one definition")
    };
    assert!(matches!(&definition.content, StepContent::Part { step, .. } if *step == pin));
    assert_eq!(write(&single.assembly, &mut dec).unwrap(), pin);
}

/// The number of the first entity of `kind` in a file.
fn entity(file: &str, kind: &str) -> String {
    file.lines()
        .find_map(|line| {
            let (id, record) = line.split_once('=')?;
            record.starts_with(kind).then(|| id.to_owned())
        })
        .unwrap()
}

/// The pin's file with a second product that places it by mapped items: once
/// rigidly in a metre context, once mirrored and once scaled.
fn mapped_assembly(pin: &[u8]) -> Vec<u8> {
    let file = std::str::from_utf8(pin).unwrap();
    let representation = entity(file, "ADVANCED_BREP_SHAPE_REPRESENTATION(");
    let origin = entity(file, "AXIS2_PLACEMENT_3D(");
    let context = entity(file, "PRODUCT_CONTEXT(");
    let definition = entity(file, "PRODUCT_DEFINITION_CONTEXT(");
    let added = format!(
        "#9000=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT($,.METRE.));
#9001=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNIT_ASSIGNED_CONTEXT((#9000))REPRESENTATION_CONTEXT('',''));
#9002=CARTESIAN_POINT('',(0.1,0.,0.));
#9003=DIRECTION('',(1.,0.,0.));
#9004=DIRECTION('',(0.,-1.,0.));
#9005=DIRECTION('',(0.,0.,1.));
#9006=AXIS2_PLACEMENT_3D('',#9002,#9003,#9005);
#9007=REPRESENTATION_MAP({origin},{representation});
#9008=MAPPED_ITEM('placed',#9007,#9006);
#9009=CARTESIAN_TRANSFORMATION_OPERATOR_3D('','','',#9003,#9004,#9002,1.,#9005);
#9010=MAPPED_ITEM('mirrored',#9007,#9009);
#9011=CARTESIAN_TRANSFORMATION_OPERATOR_3D('','','',$,$,#9002,2.,$);
#9012=MAPPED_ITEM('scaled',#9007,#9011);
#9013=SHAPE_REPRESENTATION('',(#9008,#9010,#9012),#9001);
#9014=PRODUCT('TOP-1','Mapped top','',({context}));
#9015=PRODUCT_DEFINITION_FORMATION('','',#9014);
#9016=PRODUCT_DEFINITION('design','',#9015,{definition});
#9017=PRODUCT_DEFINITION_SHAPE('','',#9016);
#9018=SHAPE_DEFINITION_REPRESENTATION(#9017,#9013);
ENDSEC;
END-ISO"
    );
    file.replacen("ENDSEC;\nEND-ISO", &added, 1).into_bytes()
}

#[test]
fn other_writers_units_and_copies_that_are_not_rigid() {
    let [plate, pin] = parts();
    let mut dec = Decider::default();

    // Mapped items, a metre context, and a mirrored and a scaled copy.
    let opened = open(&mapped_assembly(&pin), &mut dec).unwrap();
    let assembly = &opened.assembly;
    let StepContent::Assembly(components) = &assembly.definitions[assembly.root].content else {
        panic!("expected an assembly")
    };
    let [placed, mirrored, scaled] = components.as_slice() else {
        panic!("expected three copies: {components:?}")
    };
    assert_eq!(placed.name, "placed");
    assert_eq!(placed.translation_mm, [100., 0., 0.]);
    // Axis x and reference z make a half turn about (1, 0, 1).
    let half = std::f64::consts::FRAC_1_SQRT_2;
    for (found, expected) in placed.rotation.iter().zip([half, 0., half, 0.]) {
        assert!((found - expected).abs() < 1e-12, "{placed:?}");
    }
    // A mirror and a scale are no position, so each is in a part of its own.
    assert!(assembly.problems.is_empty(), "{:?}", assembly.problems);
    for (copy, name) in [(mirrored, "mirrored"), (scaled, "scaled")] {
        assert_eq!(copy.name, name);
        assert_ne!(copy.definition, placed.definition);
        assert_eq!(copy.translation_mm, [100., 0., 0.]);
    }
    let found = volumes(&opened);
    let pin_volume = 48. * std::f64::consts::PI;
    let names: Vec<&String> = found.keys().collect();
    assert_eq!(names.len(), 3, "{found:?}");
    for (volume, times) in found.values().zip([1., 1., 8.]) {
        assert!((volume - times * pin_volume).abs() < 1e-2, "{found:?}");
    }

    // A part in inches inside a millimetre assembly, and a part that cannot
    // be read beside one that can.
    let inches = String::from_utf8(plate.clone()).unwrap();
    let millimetre = entity(&inches, "(LENGTH_UNIT()");
    let inches = inches.replacen(
        &format!("{millimetre}=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));"),
        &format!(
            "#9100=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));
#9101=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),#9100);
#9102=DIMENSIONAL_EXPONENTS(1.,0.,0.,0.,0.,0.,0.);
{millimetre}=(CONVERSION_BASED_UNIT('INCH',#9101)LENGTH_UNIT()NAMED_UNIT(#9102));"
        ),
        1,
    );
    let broken = String::from_utf8(pin.clone()).unwrap().replacen(
        "=CYLINDRICAL_SURFACE(",
        "=UNKNOWN_SURFACE(",
        1,
    );
    let source = StepAssembly {
        root: 0,
        definitions: vec![
            group(
                "Mixed",
                "M-1",
                vec![
                    place("inch", 1, [10., 0., 0.], STILL),
                    place("broken", 2, [0., 0., 50.], STILL),
                ],
            ),
            part("Inch plate", "IN-1", inches.as_bytes(), None),
            part("Broken pin", "BR-1", broken.as_bytes(), None),
        ],
        problems: Vec::new(),
    };
    let written = write(&source, &mut dec).unwrap();
    keep("mixed.step", &written);
    let opened = open(&written, &mut dec).unwrap();
    assert_same(&opened.assembly, &source);
    let found = volumes(&opened);
    assert!(
        (found["Inch plate"] - 6000. * 25.4f64.powi(3)).abs() < 1.,
        "{found:?}"
    );
    assert_eq!(found.len(), 1);
    let [problem] = opened.assembly.problems.as_slice() else {
        panic!("expected the broken part: {:?}", opened.assembly.problems)
    };
    assert_eq!(problem.name, "Broken pin");
}

#[test]
fn a_frame_without_an_x_axis_takes_the_part_readers_default() {
    let [_, pin] = parts();
    // A frame and an operator about a tilted axis near +X, and an operator
    // about +X itself, all without their x axis.
    let mut file = String::from_utf8(mapped_assembly(&pin)).unwrap();
    for (from, to) in [
        ("(0.,-1.,0.)", "(0.95,0.,0.31224989991992)"),
        ("#9002,#9003,#9005);", "#9002,#9004,$);"),
        ("#9003,#9004,#9002,1.,#9005);", "$,$,#9002,1.,#9004);"),
        ("$,$,#9002,2.,$);", "$,$,#9002,1.,#9003);"),
    ] {
        assert!(file.contains(from), "{from}");
        file = file.replacen(from, to, 1);
    }
    let assembly = open(file.as_bytes(), &mut Decider::default())
        .unwrap()
        .assembly;
    assert!(assembly.problems.is_empty(), "{:?}", assembly.problems);
    let StepContent::Assembly(components) = &assembly.definitions[assembly.root].content else {
        panic!("expected an assembly")
    };
    let c = 0.312_249_899_919_92;
    let tilted = [[c, 0., -0.95], [0.95, 0., c]];
    let along = [[0., 1., 0.], [1., 0., 0.]];
    assert_eq!(components.len(), 3);
    for (component, expected) in components.iter().zip([tilted, tilted, along]) {
        let found = [[1., 0., 0.], [0., 0., 1.]].map(|axis| turn(component.rotation, axis));
        for (a, b) in found.as_flattened().iter().zip(expected.as_flattened()) {
            assert!((a - b).abs() < 1e-12, "{}: {found:?}", component.name);
        }
    }
}

/// The numbers of the entities of `kind` in a file.
fn entities(file: &str, kind: &str) -> Vec<String> {
    file.lines()
        .filter_map(|line| {
            let (id, record) = line.split_once('=')?;
            record.starts_with(kind).then(|| id.to_owned())
        })
        .collect()
}

#[test]
fn a_list_that_covers_every_part_is_trimmed_to_each_parts_own_entries() {
    let [plate, pin] = parts();
    let mut dec = Decider::default();
    let source = StepAssembly {
        root: 0,
        definitions: vec![
            group(
                "Pair",
                "P-1",
                vec![
                    place("plate", 1, [0., 0., 0.], STILL),
                    place("pin", 2, [0., 0., 50.], STILL),
                ],
            ),
            part("Plate", "PL", &plate, None),
            part("Pin", "PIN", &pin, None),
        ],
        problems: Vec::new(),
    };
    let file = String::from_utf8(write(&source, &mut dec).unwrap()).unwrap();
    // One presentation list and one layer over the faces of both parts, as
    // some writers lay them out.
    let faces = entities(&file, "ADVANCED_FACE(");
    assert_eq!(faces.len(), 6 + 3);
    let context = entities(&file, "(GEOMETRIC_REPRESENTATION_CONTEXT(");
    let styled: Vec<String> = (0..faces.len()).map(|i| format!("#{}", 9100 + i)).collect();
    let mut added = String::from(
        "#9000=COLOUR_RGB('',1.,0.,0.);
#9001=FILL_AREA_STYLE_COLOUR('',#9000);
#9002=FILL_AREA_STYLE('',(#9001));
#9003=SURFACE_STYLE_FILL_AREA(#9002);
#9004=SURFACE_SIDE_STYLE('',(#9003));
#9005=SURFACE_STYLE_USAGE(.BOTH.,#9004);
#9006=PRESENTATION_STYLE_ASSIGNMENT((#9005));
",
    );
    for (id, face) in styled.iter().zip(&faces) {
        added += &format!("{id}=STYLED_ITEM('',(#9006),{face});\n");
    }
    added += &format!(
        "#9007=MECHANICAL_DESIGN_GEOMETRIC_PRESENTATION_REPRESENTATION('',({}),{});
#9008=PRESENTATION_LAYER_ASSIGNMENT('faces','',({}));
ENDSEC;
END-ISO",
        styled.join(","),
        context[0],
        faces.join(",")
    );
    let file = file.replacen("ENDSEC;\nEND-ISO", &added, 1);

    let opened = open(file.as_bytes(), &mut dec).unwrap();
    assert!(
        opened.assembly.problems.is_empty(),
        "{:?}",
        opened.assembly.problems
    );
    assert_eq!(opened.parts.len(), 2);
    for definition in &opened.assembly.definitions {
        let StepContent::Part { step, colour } = &definition.content else {
            continue;
        };
        let own = if definition.name == "Plate" { 6 } else { 3 };
        let step = std::str::from_utf8(step).unwrap();
        for kind in ["ADVANCED_FACE(", "STYLED_ITEM("] {
            assert_eq!(
                entities(step, kind).len(),
                own,
                "{} {kind}",
                definition.name
            );
        }
        assert_eq!(entities(step, "CLOSED_SHELL(").len(), 1);
        for kind in [
            "MECHANICAL_DESIGN_GEOMETRIC_PRESENTATION_REPRESENTATION(",
            "PRESENTATION_LAYER_ASSIGNMENT(",
        ] {
            let [list] = entities(step, kind).try_into().unwrap();
            let line = step
                .lines()
                .find(|line| line.starts_with(&format!("{list}=")))
                .unwrap();
            let members = line.split_once(",(").unwrap().1.split_once(')').unwrap().0;
            assert_eq!(members.split(',').count(), own, "{line}");
        }
        assert_eq!(*colour, Some([1., 0., 0.]));
    }
    let again = String::from_utf8(write(&opened.assembly, &mut dec).unwrap()).unwrap();
    assert_eq!(entities(&again, "ADVANCED_FACE(").len(), faces.len());
}

#[test]
fn an_entity_number_too_large_to_renumber_is_refused() {
    let [_, pin] = parts();
    let file = String::from_utf8(pin).unwrap();
    let point = entity(&file, "CARTESIAN_POINT(");
    // Renumber every mention of one point, and nothing that starts like it.
    let mut huge = file.clone();
    for end in ["=", ",", ")"] {
        huge = huge.replace(
            &format!("{point}{end}"),
            &format!("#18446744073709551615{end}"),
        );
    }
    assert_ne!(huge, file);
    let source = StepAssembly {
        root: 0,
        definitions: vec![
            group("One", "O-1", vec![place("pin", 1, [0.; 3], STILL)]),
            part("Huge pin", "HP", huge.as_bytes(), None),
        ],
        problems: Vec::new(),
    };
    let refused = write(&source, &mut Decider::default()).unwrap_err();
    assert!(refused.to_string().contains("Huge pin"), "{refused}");
}

#[test]
fn every_copy_of_an_empty_subassembly_is_named() {
    let [_, pin] = parts();
    let mut dec = Decider::default();
    let source = StepAssembly {
        root: 0,
        definitions: vec![
            group(
                "Top",
                "T-1",
                vec![
                    place("first", 1, [0.; 3], STILL),
                    place("second", 1, [0., 0., 50.], STILL),
                    place("pin", 2, [0., 0., 100.], STILL),
                ],
            ),
            group("Sub", "S-1", vec![place("inner", 2, [0.; 3], STILL)]),
            part("Pin", "PIN", &pin, None),
        ],
        problems: Vec::new(),
    };
    // The subassembly is written first, so its placement is the first one.
    // Where that cannot be read, the subassembly holds nothing to place.
    let file = String::from_utf8(write(&source, &mut dec).unwrap()).unwrap();
    let placed = entity(&file, "ITEM_DEFINED_TRANSFORMATION(");
    let broken = |line: &str| {
        if line.starts_with(&format!("{placed}=")) {
            format!("{placed}=ITEM_DEFINED_TRANSFORMATION('','',$,$);\n")
        } else {
            format!("{line}\n")
        }
    };
    let file: String = file.lines().map(broken).collect();
    let problems = open(file.as_bytes(), &mut dec).unwrap().assembly.problems;
    let names: Vec<_> = problems.iter().map(|p| p.name.as_str()).collect();
    assert_eq!(names, ["inner", "Sub", "second"], "{problems:?}");
}
