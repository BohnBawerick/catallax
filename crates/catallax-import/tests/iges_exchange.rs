//! IGES exchange cases from SolidCraft's import kernel cases: trimmed
//! surfaces (type 144) on rational B-spline patches, read into the shared
//! exact builder. Each expected value is the case's closed-form answer.

use std::collections::{BTreeMap, BTreeSet};

use catallax_iges::{IgesAppearance, IgesError, IgesOptions, write_iges, write_iges_styled};
use catallax_import::{
    Face, ImportRefusal, StepFile, Surface, build_file, import_iges_bodies, read_iges,
    read_iges_assembly, read_iges_names, read_iges_styles, sha256_hex,
};
use catallax_measure::{Accuracy, area, volume};
use catallax_numbers::{Decider, Rational};
use catallax_recipe::StepId;
use catallax_shapes::{PointDef, RPoint3};
use catallax_step::assembly::ProductContent;
use catallax_topology::{BodyId, BodyKind, FaceId, FaceStyle, Loop, Model};

fn case(name: &str) -> Vec<u8> {
    std::fs::read(format!("tests/fixtures/iges/exchange/{name}.igs")).unwrap()
}

fn import(name: &str) -> Result<(Model, Vec<BodyId>), ImportRefusal> {
    let bytes = case(name);
    let mut model = Model::new();
    let bodies = import_iges_bodies(
        &mut model,
        &bytes,
        &sha256_hex(&bytes),
        &StepId::new("exchange").unwrap(),
    )?;
    Ok((model, bodies))
}

fn r(n: i64) -> Rational {
    Rational::from_i64(n)
}

#[test]
fn trimmed_spline_boxes_build_as_exact_solids() {
    for (name, solids) in [
        ("3359-iges-trim-pieces-written-end-to-start", 1),
        ("3886-iges-bspline-curve-over-tiny-knot-span", 1),
        ("3913-iges-trim-curve-first-piece-reversed", 1),
        ("3972-iges-two-separate-closed-boxes", 2),
    ] {
        let (model, bodies) = import(name).unwrap_or_else(|e| panic!("{name}: {e:?}"));
        assert_eq!(bodies.len(), solids, "{name}");
        for body in bodies {
            assert_eq!(model.body(body).kind, BodyKind::Solid, "{name}");
            assert_eq!(model.faces_of_body(body).len(), 6, "{name}");
            // A 10 x 20 x 30 box of whole bilinear patches.
            let accuracy = Accuracy::default();
            let v = volume(&model, body, &accuracy, &mut Decider::default())
                .unwrap()
                .value;
            assert!(v.lo <= r(6000) && r(6000) <= v.hi, "{name}: {v:?}");
            let a = area(&model, body, &accuracy, &mut Decider::default())
                .unwrap()
                .value;
            assert!(a.lo <= r(2200) && r(2200) <= a.hi, "{name}: {a:?}");
        }
    }
}

#[test]
fn a_trimmed_sheet_with_a_hole_stays_an_open_surface() {
    let name = "3912-iges-hole-trim-first-piece-reversed";
    let (model, bodies) = import(name).unwrap_or_else(|e| panic!("{e:?}"));
    assert_eq!(bodies.len(), 1);
    assert_eq!(model.body(bodies[0]).kind, BodyKind::Surface);
    assert_eq!(model.faces_of_body(bodies[0]).len(), 1);
    // A 10 x 10 patch less its 4 x 4 hole.
    let a = area(
        &model,
        bodies[0],
        &Accuracy::default(),
        &mut Decider::default(),
    )
    .unwrap()
    .value;
    assert!(a.lo <= r(84) && r(84) <= a.hi, "{a:?}");
}

#[test]
fn inexact_exchange_cases_keep_named_refusals() {
    // The dome is a surface of revolution (120) whose generating arc carries
    // binary noise (24.999999999999996 for 25): its ends are not equidistant
    // from its centre, and nothing is moved.
    assert!(matches!(
        import("3806-iges-revolved-arc-spherical-cap-dome"),
        Err(ImportRefusal::Unsupported { type_name, .. })
            if type_name.contains("120") && type_name.contains("not equidistant")
    ));
    // One edge stops 0.01 mm short of its corner.
    assert!(matches!(
        import("3845-iges-trim-pieces-miss-by-a-gap"),
        Err(ImportRefusal::NotSolid { detail, .. }) if detail.contains("do not meet exactly")
    ));
}

/// Writes bodies as IGES and builds the file again into a fresh model.
fn again(model: &Model, bodies: &[BodyId]) -> (Model, Vec<BodyId>, catallax_import::StepFile) {
    let mut bytes = Vec::new();
    write_iges(
        model,
        bodies,
        &IgesOptions::default(),
        &mut Decider::default(),
        &mut bytes,
    )
    .unwrap_or_else(|e| panic!("{e:?}"));
    let file = read_iges(&bytes).unwrap_or_else(|e| panic!("{e:?}"));
    let mut rebuilt = Model::new();
    let built = build_file(&mut rebuilt, &file, None).unwrap_or_else(|e| panic!("{e:?}"));
    (rebuilt, built, file)
}

#[test]
fn exchange_cases_keep_structure_and_geometry_through_iges_export() {
    for name in [
        "3359-iges-trim-pieces-written-end-to-start",
        "3886-iges-bspline-curve-over-tiny-knot-span",
        "3913-iges-trim-curve-first-piece-reversed",
        "3972-iges-two-separate-closed-boxes",
        "3912-iges-hole-trim-first-piece-reversed",
    ] {
        let (model, bodies) = import(name).unwrap();
        let (rebuilt, built, file) = again(&model, &bodies);
        assert_eq!(built.len(), bodies.len(), "{name}");
        for (a, b) in bodies.iter().zip(&built) {
            let kind = model.body(*a).kind;
            assert_eq!(rebuilt.body(*b).kind, kind, "{name}");
            assert_eq!(
                rebuilt.faces_of_body(*b).len(),
                model.faces_of_body(*a).len(),
                "{name}"
            );
            let measure = if kind == BodyKind::Solid {
                volume
            } else {
                area
            };
            let accuracy = Accuracy::default();
            let x = measure(&model, *a, &accuracy, &mut Decider::default())
                .unwrap()
                .value;
            let y = measure(&rebuilt, *b, &accuracy, &mut Decider::default())
                .unwrap()
                .value;
            assert!(x.lo <= y.hi && y.lo <= x.hi, "{name}: {x:?} {y:?}");
        }
        // Whole spline patches stay spline faces; the trimmed sheet is planar.
        let splines = file
            .named_faces()
            .filter(|(_, f)| matches!(f.surface, Surface::BSpline(_)))
            .count();
        let expected = if name.starts_with("3912") {
            0
        } else {
            6 * bodies.len()
        };
        assert_eq!(splines, expected, "{name}");
        // The sheet is written as an open shell outside any solid.
        assert_eq!(
            file.surface_models.len(),
            usize::from(name.starts_with("3912"))
        );
    }
}

type Point = [Rational; 3];

/// A model face's corners: the geometry that identifies it in a file.
fn corners(model: &Model, face: FaceId) -> BTreeSet<Point> {
    let mut out = BTreeSet::new();
    for id in &model.face(face).loops {
        let Loop::Coedges(coedges) = model.loop_(*id) else {
            continue;
        };
        for coedge in coedges {
            let edge = model.edge(model.coedge(*coedge).edge);
            for vertex in [edge.start, edge.end].into_iter().flatten() {
                let PointDef::Explicit(p) = model.geom().point(model.vertex(vertex).point) else {
                    panic!("an imported vertex is explicit");
                };
                let p = p.as_rational().expect("a rational vertex");
                out.insert([p.x, p.y, p.z]);
            }
        }
    }
    out
}

/// A file face's corners.
fn file_corners(face: &Face) -> BTreeSet<Point> {
    face.loops
        .iter()
        .flat_map(|l| &l.edges)
        .flat_map(|e| [e.start.point.clone(), e.end.point.clone()])
        .collect()
}

#[test]
fn face_colours_and_levels_survive_iges_export() {
    let (model, bodies) = import("3359-iges-trim-pieces-written-end-to-start").unwrap();
    let faces = model.faces_of_body(bodies[0]);
    let q = |n: i64, d: i64| Rational::from_ratio(n, d).unwrap();
    let red = [q(1, 1), q(0, 1), q(0, 1)];
    let defined = [q(1, 4), q(1, 2), q(3, 4)];
    let styles = BTreeMap::from([
        (
            faces[0],
            FaceStyle {
                colour: Some(red.clone()),
                layer: None,
            },
        ),
        (
            faces[1],
            FaceStyle {
                colour: Some(defined.clone()),
                layer: Some("7".into()),
            },
        ),
        (
            faces[2],
            FaceStyle {
                colour: None,
                layer: Some("12".into()),
            },
        ),
    ]);
    let appearance = IgesAppearance {
        faces: styles.clone(),
        bodies: BTreeMap::new(),
    };
    let mut bytes = Vec::new();
    write_iges_styled(
        &model,
        &bodies,
        &IgesOptions::default(),
        &appearance,
        &mut Decider::default(),
        &mut bytes,
    )
    .unwrap_or_else(|e| panic!("{e:?}"));
    // Each style comes back on the face with the same corners.
    let read = read_iges_styles(&bytes).unwrap();
    let file = read_iges(&bytes).unwrap();
    let keys: BTreeMap<_, _> = file
        .named_faces()
        .map(|(_, f)| (file_corners(f), f.name.clone()))
        .collect();
    assert_eq!(keys.len(), faces.len());
    for face in &faces {
        let key = &keys[&corners(&model, *face)];
        assert_eq!(read.get(key), styles.get(face), "{key}");
    }
    // A layer name that is not a number has no IGES level.
    let named = IgesAppearance {
        faces: BTreeMap::from([(
            faces[0],
            FaceStyle {
                colour: None,
                layer: Some("Holes".into()),
            },
        )]),
        bodies: BTreeMap::new(),
    };
    let refused = write_iges_styled(
        &model,
        &bodies,
        &IgesOptions::default(),
        &named,
        &mut Decider::default(),
        &mut Vec::new(),
    );
    assert!(matches!(
        refused,
        Err(IgesError::UnrepresentableDefinition(_))
    ));
}

#[test]
fn body_names_survive_iges_export() {
    let (model, bodies) = import("3972-iges-two-separate-closed-boxes").unwrap();
    // A name longer than a parameter record continues into the next one.
    let long = "Right box ".repeat(10);
    let appearance = IgesAppearance {
        faces: BTreeMap::new(),
        bodies: BTreeMap::from([(bodies[0], "Left box".into()), (bodies[1], long.clone())]),
    };
    let mut bytes = Vec::new();
    write_iges_styled(
        &model,
        &bodies,
        &IgesOptions::default(),
        &appearance,
        &mut Decider::default(),
        &mut bytes,
    )
    .unwrap_or_else(|e| panic!("{e:?}"));
    // Solids are read in the order the bodies were written.
    let file = read_iges(&bytes).unwrap();
    let names = read_iges_names(&bytes).unwrap();
    assert_eq!(file.solids.len(), 2);
    assert_eq!(
        names,
        BTreeMap::from([
            (file.solids[0].name.clone(), "Left box".to_string()),
            (file.solids[1].name.clone(), long),
        ])
    );
}

/// A hand-made IGES file, written as the reader's fixtures in `iges.rs`.
struct Fixture {
    entities: Vec<(u32, u32, usize, String)>,
}

impl Fixture {
    fn new() -> Self {
        Self {
            entities: Vec::new(),
        }
    }

    /// Adds an entity and returns its directory sequence number.
    fn add(&mut self, kind: u32, form: u32, transform: usize, params: &str) -> usize {
        self.entities.push((kind, form, transform, params.into()));
        2 * self.entities.len() - 1
    }

    fn bytes(&self) -> Vec<u8> {
        let record = |out: &mut String, text: &str, section: char, n: usize| {
            out.push_str(&format!("{text:<72}{section}{n:>7}\n"));
        };
        let global = "1H,,1H;,4Htest,7Hfixture,4Htest,4Htest,32,38,6,308,15,4Htest,1.0,2,2HMM,1,1.0,15H19700101.000000,1.0E-9,1.0E3,0H,0H,11,0,15H19700101.000000;";
        let mut out = String::new();
        record(&mut out, "hand-made fixture", 'S', 1);
        let global: Vec<char> = global.chars().collect();
        let g = global.chunks(72).count();
        for (i, chunk) in global.chunks(72).enumerate() {
            record(&mut out, &chunk.iter().collect::<String>(), 'G', i + 1);
        }
        let mut directory = String::new();
        let mut parameters = String::new();
        let mut line = 1;
        for (i, (kind, form, transform, params)) in self.entities.iter().enumerate() {
            let sequence = 2 * i + 1;
            let text: Vec<char> = format!("{kind},{params};").chars().collect();
            let lines = text.chunks(64).count();
            directory.push_str(&format!(
                "{kind:>8}{line:>8}{:>8}{:>8}{:>8}{:>8}{transform:>8}{:>8}{:>8}D{sequence:>7}\n",
                0, 0, 0, 0, 0, "00000000"
            ));
            directory.push_str(&format!(
                "{kind:>8}{:>8}{:>8}{lines:>8}{form:>8}{:>8}{:>8}{:>8}{:>8}D{:>7}\n",
                0,
                0,
                "",
                "",
                "",
                0,
                sequence + 1
            ));
            for chunk in text.chunks(64) {
                let chunk: String = chunk.iter().collect();
                parameters.push_str(&format!("{chunk:<64} {sequence:>7}P{line:>7}\n"));
                line += 1;
            }
        }
        out.push_str(&directory);
        out.push_str(&parameters);
        let d = 2 * self.entities.len();
        record(
            &mut out,
            &format!("S{:>7}G{g:>7}D{d:>7}P{:>7}", 1, line - 1),
            'T',
            1,
        );
        out.into_bytes()
    }

    /// Six trimmed surfaces (144), each a whole bilinear patch (128), on the
    /// faces of the box from `low` to `high`. Returns the trimmed surfaces.
    fn box_faces(&mut self, low: [i64; 3], high: [i64; 3]) -> Vec<usize> {
        let mut faces = Vec::new();
        for axis in 0..3 {
            for side in [low[axis], high[axis]] {
                let (a, b) = ((axis + 1) % 3, (axis + 2) % 3);
                // Corners with the first parameter fastest.
                let mut controls = Vec::new();
                for v in [low[b], high[b]] {
                    for u in [low[a], high[a]] {
                        let mut p = [0; 3];
                        p[axis] = side;
                        p[a] = u;
                        p[b] = v;
                        controls.extend(p.map(|c| format!("{c}.")));
                    }
                }
                let patch = self.add(
                    128,
                    0,
                    0,
                    &format!(
                        "1,1,1,1,0,0,1,0,0,0.,0.,1.,1.,0.,0.,1.,1.,1.,1.,1.,1.,{},0.,1.,0.,1.",
                        controls.join(",")
                    ),
                );
                faces.push(self.add(144, 0, 0, &format!("{patch},0,0,0")));
            }
        }
        faces
    }
}

fn list(entities: &[usize]) -> String {
    let items: Vec<String> = entities.iter().map(usize::to_string).collect();
    format!("{},{}", entities.len(), items.join(","))
}

/// The least and greatest coordinates of a solid's corners.
fn extent(file: &StepFile, solid: usize) -> [Point; 2] {
    let points: Vec<Point> = file.solids[solid]
        .faces
        .iter()
        .flat_map(file_corners)
        .collect();
    let bound = |pick: fn(&Rational, &Rational) -> bool| {
        std::array::from_fn(|i| {
            points
                .iter()
                .map(|p| p[i].clone())
                .reduce(|x, y| if pick(&y, &x) { y } else { x })
                .unwrap()
        })
    };
    [bound(|y, x| y < x), bound(|y, x| y > x)]
}

fn at(c: [i64; 3]) -> Point {
    c.map(Rational::from_i64)
}

#[test]
fn subfigure_instances_are_placed_solids_and_occurrences() {
    let mut f = Fixture::new();
    let faces = f.box_faces([0, 0, 0], [10, 20, 30]);
    let definition = f.add(308, 0, 0, &format!("0,3HBox,{}", list(&faces)));
    // A quarter turn about z then 200 along y, after the instance's own shift.
    let turn = f.add(124, 0, 0, "0.,-1.,0.,0.,1.,0.,0.,200.,0.,0.,1.,0.");
    let first = f.add(408, 0, 0, &format!("{definition},100.,0.,0.,1."));
    let second = f.add(408, 0, turn, &format!("{definition},5.,0.,0.,1."));
    let bytes = f.bytes();

    let file = read_iges(&bytes).unwrap_or_else(|e| panic!("{e:?}"));
    assert_eq!(file.solids.len(), 2);
    assert!(file.surface_models.is_empty());
    assert_eq!(file.solids[0].name, format!("D{}/D{first}", faces[0]));
    assert_eq!(file.solids[1].name, format!("D{}/D{second}", faces[0]));
    assert_eq!(extent(&file, 0), [at([100, 0, 0]), at([110, 20, 30])]);
    // (x, y, z) goes to (-(y), x + 5, z) + (0, 200, 0).
    assert_eq!(extent(&file, 1), [at([-20, 205, 0]), at([0, 215, 30])]);
    let mut model = Model::new();
    for body in build_file(&mut model, &file, None).unwrap_or_else(|e| panic!("{e:?}")) {
        let v = volume(&model, body, &Accuracy::default(), &mut Decider::default())
            .unwrap()
            .value;
        assert!(v.lo <= r(6000) && r(6000) <= v.hi, "{v:?}");
    }

    let assembly =
        read_iges_assembly(&bytes, &mut Decider::default()).unwrap_or_else(|e| panic!("{e:?}"));
    let ProductContent::Assembly(children) = &assembly.products[assembly.root].content else {
        panic!("the root is an assembly");
    };
    assert_eq!(children.len(), 2);
    assert_eq!(children[0].product, children[1].product);
    let product = &assembly.products[children[0].product];
    assert_eq!(product.name, "Box");
    let ProductContent::Part(part) = &product.content else {
        panic!("the subfigure is a part");
    };
    assert_eq!(part.geometry.solids.len(), 1);
    let image = |child: usize, p: [i64; 3]| {
        let [x, y, z] = at(p);
        let q = children[child]
            .pose
            .apply_rational_point(&RPoint3::new(x, y, z))
            .expect("a rational pose");
        [q.x, q.y, q.z]
    };
    assert_eq!(image(0, [0, 0, 0]), at([100, 0, 0]));
    assert_eq!(image(1, [0, 0, 0]), at([0, 205, 0]));
    assert_eq!(image(1, [1, 0, 0]), at([0, 206, 0]));
}

#[test]
fn groups_keep_touching_boxes_apart() {
    let mut f = Fixture::new();
    let left = f.box_faces([0, 0, 0], [10, 20, 30]);
    let right = f.box_faces([10, 0, 0], [20, 20, 30]);
    let name = f.add(406, 15, 0, "1,4HLeft");
    f.add(402, 7, 0, &format!("{},0,1,{name}", list(&left)));
    f.add(402, 7, 0, &list(&right));
    let bytes = f.bytes();

    // Sewn together, the shared face's edges would join four faces.
    let file = read_iges(&bytes).unwrap_or_else(|e| panic!("{e:?}"));
    assert_eq!(file.solids.len(), 2);
    assert_eq!(extent(&file, 0), [at([0, 0, 0]), at([10, 20, 30])]);
    assert_eq!(extent(&file, 1), [at([10, 0, 0]), at([20, 20, 30])]);
    let mut model = Model::new();
    for body in build_file(&mut model, &file, None).unwrap_or_else(|e| panic!("{e:?}")) {
        let v = volume(&model, body, &Accuracy::default(), &mut Decider::default())
            .unwrap()
            .value;
        assert!(v.lo <= r(6000) && r(6000) <= v.hi, "{v:?}");
    }
    assert_eq!(
        read_iges_names(&bytes).unwrap(),
        BTreeMap::from([(file.solids[0].name.clone(), "Left".to_string())])
    );

    // A group with no faces, such as one of wireframe lines, adds nothing.
    let mut f = Fixture::new();
    f.box_faces([0, 0, 0], [10, 20, 30]);
    let lines = [
        f.add(110, 0, 0, "0.,0.,0.,5.,0.,0."),
        f.add(110, 0, 0, "0.,0.,0.,0.,5.,0."),
    ];
    f.add(402, 7, 0, &list(&lines));
    let bytes = f.bytes();
    assert_eq!(read_iges(&bytes).unwrap().solids.len(), 1);
    let assembly =
        read_iges_assembly(&bytes, &mut Decider::default()).unwrap_or_else(|e| panic!("{e:?}"));
    assert_eq!(assembly.products.len(), 2);
    let ProductContent::Assembly(children) = &assembly.products[assembly.root].content else {
        panic!("the root is an assembly");
    };
    assert_eq!(children.len(), 1);
    assert!(matches!(
        &assembly.products[children[0].product].content,
        ProductContent::Part(part) if part.geometry.solids.len() == 1
    ));
}

#[test]
fn a_body_takes_the_name_of_its_nearest_named_scope() {
    // An unnamed group inside a subfigure definition named Box.
    let mut f = Fixture::new();
    let faces = f.box_faces([0, 0, 0], [10, 20, 30]);
    let group = f.add(402, 7, 0, &list(&faces));
    let definition = f.add(308, 0, 0, &format!("0,3HBox,{}", list(&[group])));
    let instance = f.add(408, 0, 0, &format!("{definition},0.,0.,0.,1."));
    let bytes = f.bytes();
    assert_eq!(
        read_iges_names(&bytes).unwrap(),
        BTreeMap::from([(format!("D{}/D{instance}", faces[0]), "Box".to_string())])
    );
}
