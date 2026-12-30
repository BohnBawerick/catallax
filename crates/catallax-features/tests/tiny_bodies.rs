//! Tiny bodies keep their weight, and a sliver face on a large body is still one without
//! width. The line between the two is the body's own size and the tolerances on its edges.

use catallax_features::{EvaluationOutcome, ImportFiles, evaluate_incremental_outcome};
use catallax_import::tolerant::{edit, opened};
use catallax_measure::weigh::WITHIN;
use catallax_numbers::Decider;
use catallax_recipe::{FORMAT_V6, Recipe, StepId};
use serde_json::{Value, json};
use std::f64::consts::PI;

fn part(steps: &[Value]) -> Recipe {
    let result = steps.last().unwrap()["id"].clone();
    let recipe = json!({"format": FORMAT_V6, "name": "part", "steps": steps, "result": result});
    Recipe::parse(&recipe.to_string()).unwrap()
}

fn evaluated(recipe: &Recipe) -> EvaluationOutcome {
    let dec = &mut Decider::default();
    evaluate_incremental_outcome(recipe, None, &ImportFiles::new(), dec)
        .unwrap_or_else(|error| panic!("{}: {error:?}", recipe.name))
}

/// The STEP text of the exact result of a recipe.
fn step_text(recipe: &Recipe) -> String {
    let EvaluationOutcome::Exact(built) = evaluated(recipe) else {
        panic!("{} is exact", recipe.name)
    };
    let (model, body) = (&built.built().model, built.built().result);
    let mut bytes = Vec::new();
    catallax_step::write_step(
        model,
        &[body],
        &Default::default(),
        &mut Decider::default(),
        &mut bytes,
    )
    .unwrap_or_else(|refusal| panic!("{}: {}", recipe.name, refusal.code));
    String::from_utf8(bytes).unwrap()
}

fn open(text: &str) -> opened::OpenedStep {
    let dec = &mut Decider::default();
    opened::open_step(
        text.as_bytes(),
        &catallax_import::sha256_hex(text.as_bytes()),
        &StepId::new("part").unwrap(),
        Default::default(),
        dec,
    )
    .unwrap_or_else(|error| panic!("open: {error:?}\n{text}"))
}

fn holds(what: &str, found: catallax_measure::weigh::Measured, known: f64) {
    let room = 1e-4 * known.abs();
    assert!(
        (found.value - known).abs() <= found.error + room,
        "{what}: {:?} for {known}",
        found
    );
}

fn weighed(what: &str, text: &str, index: usize, known: f64) {
    let opened = open(text);
    let dec = &mut Decider::default();
    let (found, _) = edit::weigh_opened(&opened, index, WITHIN, dec)
        .unwrap_or_else(|refusal| panic!("{what}: {}", refusal.code));
    holds(what, found.volume, known);
}

fn number(x: f64) -> String {
    format!("{x:.12}")
}

/// Boxes, cylinders, cones and rings with a short side from 0.0001 mm to 0.01 mm weigh
/// what their formulas give.
#[test]
fn a_tiny_body_keeps_its_weight() {
    let up = json!({"rotation": ["1", "0", "0", "0"], "translation": ["0", "0", "0"]});
    for short in [0.0001_f64, 0.0003, 0.001, 0.003, 0.01] {
        let s = number(short);
        let cases = [
            (
                "box",
                json!({"id": "body", "op": "block",
                    "size": [s.clone(), number(1.3 * short), number(0.7 * short)], "pose": up.clone()}),
                0.91 * short * short * short,
            ),
            (
                "cylinder",
                json!({"id": "body", "op": "cylinder", "radius": number(0.6 * short),
                    "height": s.clone(), "pose": up.clone()}),
                PI * 0.36 * short * short * short,
            ),
            (
                "cone",
                json!({"id": "body", "op": "cone", "base_radius": number(0.6 * short),
                    "top_radius": number(0.3 * short), "height": s.clone(), "pose": up.clone()}),
                0.21 * PI * short * short * short,
            ),
            (
                "ring",
                json!({"id": "body", "op": "torus", "major": number(1.5 * short),
                    "minor": number(0.5 * short), "pose": up.clone()}),
                0.75 * PI * PI * short * short * short,
            ),
        ];
        for (what, step, volume) in cases {
            let text = step_text(&part(&[step]));
            let name = format!("{what} with short side {short}");
            weighed(&name, &text, 0, volume);
            let opened = open(&text);
            let dec = &mut Decider::default();
            edit::EditSolid::of_opened(&opened, &StepId::new("part").unwrap(), None, dec)
                .unwrap_or_else(|refusal| panic!("{name}: edit: {}", refusal.code));
        }
    }
}

/// The tiny box that was lost: a moved copy saves and reopens with the same weight.
#[test]
fn a_tiny_box_survives_a_move_and_a_reopen() {
    let text = step_text(&part(&[json!({"id": "body", "op": "block",
        "size": ["0.001", "0.0013", "0.0007"],
        "pose": {"rotation": ["1", "0", "0", "0"], "translation": ["0", "0", "0"]}})]));
    let known = 0.001 * 0.0013 * 0.0007;
    let opened = open(&text);
    let step = StepId::new("part").unwrap();
    let dec = &mut Decider::default();
    let (found, _) = edit::weigh_opened(&opened, 0, WITHIN, dec).unwrap();
    holds("tiny box", found.volume, known);
    let body = edit::EditSolid::of_opened(&opened, &step, None, dec).unwrap();
    let rows = [[-1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    let moved = body.placed(rows, [0.01, -0.02, 0.03], &|own| own.clone());
    let saved = moved.publish(dec).unwrap();
    let again = open(std::str::from_utf8(&saved.bytes).unwrap());
    let (found, _) = edit::weigh_opened(&again, 0, WITHIN, dec).unwrap();
    holds("moved tiny box reopened", found.volume, known);
}

/// One entity per line, numbered from one.
struct Builder {
    lines: Vec<String>,
}

impl Builder {
    fn new() -> Self {
        Self { lines: Vec::new() }
    }

    fn add(&mut self, line: String) -> String {
        self.lines.push(line);
        format!("#{}", self.lines.len())
    }

    fn point(&mut self, p: [f64; 3]) -> String {
        self.add(format!(
            "CARTESIAN_POINT('',({},{},{}))",
            number(p[0]),
            number(p[1]),
            number(p[2])
        ))
    }

    fn direction(&mut self, p: [f64; 3]) -> String {
        self.add(format!(
            "DIRECTION('',({},{},{}))",
            number(p[0]),
            number(p[1]),
            number(p[2])
        ))
    }

    fn vertex(&mut self, p: [f64; 3]) -> (String, String) {
        let at = self.point(p);
        let vertex = self.add(format!("VERTEX_POINT('',{at})"));
        (vertex, at)
    }

    /// A straight edge from one vertex to another, in the given direction.
    fn line_edge(&mut self, ends: [&str; 2], origin: [f64; 3], direction: [f64; 3]) -> String {
        let axis = self.direction(direction);
        let step = self.add(format!("VECTOR('',{axis},1.)"));
        let at = self.point(origin);
        let line = self.add(format!("LINE('',{at},{step})"));
        self.add(format!("EDGE_CURVE('',{},{},{line},.T.)", ends[0], ends[1]))
    }

    fn used(&mut self, edge: &str, forward: bool) -> String {
        let way = if forward { "T." } else { "F." };
        self.add(format!("ORIENTED_EDGE('',*,*,{edge},.{way})"))
    }

    fn face(
        &mut self,
        edges: &[String],
        origin: [f64; 3],
        normal: [f64; 3],
        along: [f64; 3],
    ) -> String {
        let row = self.add(format!("EDGE_LOOP('',({}))", edges.join(",")));
        let bound = self.add(format!("FACE_OUTER_BOUND('',{row},.T.)"));
        let at = self.point(origin);
        let axis = self.direction(normal);
        let reference = self.direction(along);
        let placement = self.add(format!("AXIS2_PLACEMENT_3D('',{at},{axis},{reference})"));
        let plane = self.add(format!("PLANE('',{placement})"));
        self.add(format!("ADVANCED_FACE('',({bound}),{plane},.T.)"))
    }

    fn text(&self) -> String {
        let data: String = (self.lines.iter().enumerate())
            .map(|(k, line)| format!("#{}={line};\n", k + 1))
            .collect();
        format!(
            "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\nFILE_NAME('block','2026-01-01T00:00:00',(''),(''),'','','');\nFILE_SCHEMA(('AUTOMOTIVE_DESIGN'));\nENDSEC;\nDATA;\n{data}ENDSEC;\nEND-ISO-10303-21;\n"
        )
    }
}

/// A block `lx` by `ly` by `lz` with one top edge written twice, straight and as a wave of
/// amplitude `amp`, and a sliver face between them.
fn wavy_block(lx: f64, ly: f64, lz: f64, amp: f64) -> String {
    let mut b = Builder::new();
    let corners = [
        [0.0, 0.0, 0.0],
        [0.0, 0.0, lz],
        [0.0, ly, 0.0],
        [0.0, ly, lz],
        [lx, 0.0, 0.0],
        [lx, 0.0, lz],
        [lx, ly, 0.0],
        [lx, ly, lz],
    ];
    let mut vertex = Vec::new();
    for p in corners {
        vertex.push(b.vertex(p).0);
    }
    let a = vertex[0].as_str();
    let c = vertex[2].as_str();
    let e = vertex[4].as_str();
    let g = vertex[6].as_str();
    let f = vertex[5].as_str();
    let b0 = vertex[1].as_str();
    let d = vertex[3].as_str();
    let h = vertex[7].as_str();
    let bottom_ab = b.line_edge([a, c], corners[0], [0.0, 1.0, 0.0]);
    let bottom_cg = b.line_edge([c, g], corners[2], [1.0, 0.0, 0.0]);
    let bottom_ge = b.line_edge([g, e], corners[6], [0.0, -1.0, 0.0]);
    let bottom_ea = b.line_edge([e, a], corners[4], [-1.0, 0.0, 0.0]);
    let edge_ef = b.line_edge([e, f], corners[4], [0.0, 0.0, 1.0]);
    let edge_fb = b.line_edge([f, b0], corners[5], [-1.0, 0.0, 0.0]);
    let edge_ba = b.line_edge([b0, a], corners[1], [0.0, 0.0, -1.0]);
    let edge_gh = b.line_edge([g, h], corners[6], [0.0, 0.0, 1.0]);
    let edge_hf = b.line_edge([h, f], corners[7], [0.0, -1.0, 0.0]);
    let edge_cd = b.line_edge([c, d], corners[2], [0.0, 0.0, 1.0]);
    let edge_dh = b.line_edge([d, h], corners[3], [1.0, 0.0, 0.0]);
    let edge_bd = b.line_edge([b0, d], corners[1], [0.0, 1.0, 0.0]);
    let faces = {
        let row = [
            b.used(&bottom_ab, true),
            b.used(&bottom_cg, true),
            b.used(&bottom_ge, true),
            b.used(&bottom_ea, true),
        ];
        let mut faces = vec![b.face(&row, [0.0, 0.0, 0.0], [0.0, 0.0, -1.0], [1.0, 0.0, 0.0])];
        let row = [
            b.used(&bottom_ea, false),
            b.used(&edge_ef, true),
            b.used(&edge_fb, true),
            b.used(&edge_ba, true),
        ];
        faces.push(b.face(&row, [0.0, 0.0, 0.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]));
        let row = [
            b.used(&bottom_ge, false),
            b.used(&edge_gh, true),
            b.used(&edge_hf, true),
            b.used(&edge_ef, false),
        ];
        faces.push(b.face(&row, [lx, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]));
        let row = [
            b.used(&bottom_cg, false),
            b.used(&edge_cd, true),
            b.used(&edge_dh, true),
            b.used(&edge_gh, false),
        ];
        faces.push(b.face(&row, [0.0, ly, 0.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]));
        let row = [
            b.used(&bottom_ab, false),
            b.used(&edge_ba, false),
            b.used(&edge_bd, true),
            b.used(&edge_cd, false),
        ];
        faces.push(b.face(&row, [0.0, 0.0, 0.0], [-1.0, 0.0, 0.0], [0.0, 1.0, 0.0]));
        faces
    };
    // The wavy copy of the top edge at y = 0, from x = 0 to x = lx.
    let count = 26usize;
    let mut controls = Vec::with_capacity(count);
    for k in 0..count {
        let x = lx * k as f64 / (count - 1) as f64;
        let y = if k == 0 || k == count - 1 {
            0.0
        } else if k % 2 == 1 {
            -amp
        } else {
            amp
        };
        controls.push(b.point([x, y, lz]));
    }
    let mut knots = vec!["4".to_owned()];
    knots.extend((0..count - 4).map(|_| "1".to_owned()));
    knots.push("4".to_owned());
    let distinct = count - 2;
    let values: Vec<String> = (0..distinct)
        .map(|k| number(k as f64 / (distinct - 1) as f64))
        .collect();
    let spline = b.add(format!(
        "B_SPLINE_CURVE_WITH_KNOTS('',3,({}),.UNSPECIFIED.,.F.,.F.,({}),({}),.UNSPECIFIED.)",
        controls.join(","),
        knots.join(","),
        values.join(",")
    ));
    let edge_bf = b.add(format!("EDGE_CURVE('',{b0},{f},{spline},.T.)"));
    let row = [
        b.used(&edge_bf, true),
        b.used(&edge_hf, false),
        b.used(&edge_dh, false),
        b.used(&edge_bd, false),
    ];
    let top_bulk = b.face(&row, [0.0, 0.0, lz], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let row = [b.used(&edge_fb, false), b.used(&edge_bf, false)];
    let sliver = b.face(&row, [0.0, 0.0, lz], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let mut shell_faces = faces;
    shell_faces.push(top_bulk);
    shell_faces.push(sliver);
    let shell = b.add(format!("CLOSED_SHELL('',({}))", shell_faces.join(",")));
    let solid = b.add(format!("MANIFOLD_SOLID_BREP('block',{shell})"));
    let length = b.add("(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.))".into());
    let angle = b.add("(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.))".into());
    let round = b.add("(NAMED_UNIT(*)SI_UNIT($,.STERADIAN.)SOLID_ANGLE_UNIT())".into());
    let uncertainty = b.add(format!(
        "UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-7),{length},'','')"
    ));
    let context = b.add(format!(
        "(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT(({uncertainty}))GLOBAL_UNIT_ASSIGNED_CONTEXT(({length},{angle},{round}))REPRESENTATION_CONTEXT('',''))"
    ));
    let origin = b.point([0.0, 0.0, 0.0]);
    let up = b.direction([0.0, 0.0, 1.0]);
    let right = b.direction([1.0, 0.0, 0.0]);
    let frame = b.add(format!("AXIS2_PLACEMENT_3D('',{origin},{up},{right})"));
    let representation = b.add(format!(
        "ADVANCED_BREP_SHAPE_REPRESENTATION('block',({frame},{solid}),{context})"
    ));
    let application = b.add("APPLICATION_CONTEXT('mechanical design')".into());
    let _ = b.add(format!(
        "APPLICATION_PROTOCOL_DEFINITION('international standard','automotive_design',2000,{application})"
    ));
    let product_context = b.add(format!("PRODUCT_CONTEXT('',{application},'mechanical')"));
    let product = b.add(format!("PRODUCT('block','block','',({product_context}))"));
    let formation = b.add(format!("PRODUCT_DEFINITION_FORMATION('','',{product})"));
    let definition_context = b.add(format!(
        "PRODUCT_DEFINITION_CONTEXT('part definition',{application},'design')"
    ));
    let definition = b.add(format!(
        "PRODUCT_DEFINITION('design','',{formation},{definition_context})"
    ));
    let shape = b.add(format!("PRODUCT_DEFINITION_SHAPE('','',{definition})"));
    let _ = b.add(format!(
        "SHAPE_DEFINITION_REPRESENTATION({shape},{representation})"
    ));
    b.text()
}

/// Splits a STEP file into its DATA entities, without headers or terminators.
fn data_entities(text: &str) -> Vec<String> {
    let start = text.find("DATA;").unwrap() + "DATA;".len();
    let end = text.rfind("ENDSEC;").unwrap();
    text[start..end]
        .split(';')
        .map(str::trim)
        .filter(|line| !line.is_empty())
        .map(str::to_owned)
        .collect()
}

/// Adds one body's entities to another file's, numbering them on.
fn merge(first: &str, second: &str) -> String {
    let mut entities = data_entities(first);
    let offset = entities
        .iter()
        .flat_map(|entity| referenced(entity))
        .max()
        .unwrap_or(0);
    for entity in data_entities(second) {
        let mut out = String::new();
        let mut rest = entity.as_str();
        while let Some(at) = rest.find('#') {
            out.push_str(&rest[..at]);
            rest = &rest[at + 1..];
            let digits: String = rest.chars().take_while(char::is_ascii_digit).collect();
            if digits.is_empty() {
                out.push('#');
            } else {
                let id: u64 = digits.parse().unwrap();
                out.push('#');
                out.push_str(&(id + offset).to_string());
                rest = &rest[digits.len()..];
            }
        }
        out.push_str(rest);
        entities.push(out);
    }
    let header_end = first.find("DATA;").unwrap() + "DATA;".len();
    let mut text = first[..header_end].to_owned();
    text.push('\n');
    for entity in entities {
        text.push_str(&entity);
        text.push_str(";\n");
    }
    text.push_str("ENDSEC;\nEND-ISO-10303-21;\n");
    text
}

/// Every `#` number in an entity.
fn referenced(text: &str) -> Vec<u64> {
    let mut out = Vec::new();
    let mut rest = text;
    while let Some(at) = rest.find('#') {
        rest = &rest[at + 1..];
        let digits: String = rest.chars().take_while(char::is_ascii_digit).collect();
        if let Ok(id) = digits.parse::<u64>() {
            out.push(id);
            rest = &rest[digits.len()..];
        }
    }
    out
}

/// A sliver face on a body from 10 mm to 1000 mm, narrow enough to have no width under
/// the old micrometre, still leaves the weight of the body.
#[test]
fn a_sliver_face_on_a_large_body_leaves_its_weight() {
    for side in [10.0_f64, 100.0, 1000.0] {
        let (lx, ly, lz) = (side, 0.5 * side, 0.5 * side);
        let known = lx * ly * lz;
        let text = wavy_block(lx, ly, lz, 0.001);
        weighed(&format!("sized sliver on {side} mm"), &text, 0, known);
    }
    for amp in [0.00016_f64, 0.001] {
        let (lx, ly, lz) = (10.0, 5.0, 5.0);
        let text = wavy_block(lx, ly, lz, amp);
        weighed(
            &format!("fixed sliver {amp} on 10 mm"),
            &text,
            0,
            lx * ly * lz,
        );
    }
}

/// A thin plate whose thin face has one bound written the wrong way round opens, weighs
/// and edits. A width share wider than the old micrometre would take that face as having
/// no width on a 1000 mm body.
#[test]
fn a_wide_part_with_one_bound_wrong_still_weighs() {
    let text = include_str!("fixtures/thin-plate-wide-wrong-bound.step");
    let known = 1000.0 * 600.0 * 0.05;
    weighed("thin plate with a wrong bound", text, 0, known);
    let opened = open(text);
    let dec = &mut Decider::default();
    edit::EditSolid::of_opened(&opened, &StepId::new("part").unwrap(), None, dec)
        .unwrap_or_else(|refusal| panic!("thin plate edit: {}", refusal.code));
}

/// A tiny body beside a sliver face on a large body is weighed by its own size, and the
/// large body by its own.
#[test]
fn a_tiny_body_beside_a_large_body_keeps_both_weights() {
    let up = json!({"rotation": ["1", "0", "0", "0"], "translation": ["200", "0", "0"]});
    let sliver = wavy_block(100.0, 50.0, 50.0, 0.001);
    let large = 100.0 * 50.0 * 50.0;
    for short in [0.0001_f64, 0.01] {
        let s = number(short);
        let cases = [
            (
                "box",
                json!({"id": "body", "op": "block",
                    "size": [s.clone(), number(1.3 * short), number(0.7 * short)], "pose": up.clone()}),
                0.91 * short * short * short,
            ),
            (
                "cylinder",
                json!({"id": "body", "op": "cylinder", "radius": number(0.6 * short),
                    "height": s.clone(), "pose": up.clone()}),
                PI * 0.36 * short * short * short,
            ),
            (
                "cone",
                json!({"id": "body", "op": "cone", "base_radius": number(0.6 * short),
                    "top_radius": number(0.3 * short), "height": s.clone(), "pose": up.clone()}),
                0.21 * PI * short * short * short,
            ),
            (
                "ring",
                json!({"id": "body", "op": "torus", "major": number(1.5 * short),
                    "minor": number(0.5 * short), "pose": up.clone()}),
                0.75 * PI * PI * short * short * short,
            ),
        ];
        for (what, step, tiny) in cases {
            let name = format!("{what} with short side {short} beside a sliver");
            let text = merge(&step_text(&part(&[step])), &sliver);
            let opened = open(&text);
            assert_eq!(opened.bodies().len(), 2, "{name}");
            let dec = &mut Decider::default();
            let mut found = Vec::new();
            for index in 0..2 {
                let (weight, _) = edit::weigh_opened(&opened, index, WITHIN, dec)
                    .unwrap_or_else(|refusal| panic!("{name}: {}", refusal.code));
                found.push(weight.volume);
            }
            let close = |a: f64, b: f64| (a - b).abs() <= 1e-4 * b.abs() + 1e-18;
            assert!(
                found.iter().any(|v| close(v.value, tiny))
                    && found.iter().any(|v| close(v.value, large)),
                "{name}: {found:?} for {tiny} and {large}"
            );
            edit::EditSolid::of_opened(&opened, &StepId::new("part").unwrap(), None, dec)
                .unwrap_or_else(|refusal| panic!("{name}: edit: {}", refusal.code));
        }
    }
}
