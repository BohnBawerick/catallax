//! Nested STEP export, rebuild and re-export with shared definitions and PMI.

use std::{num::NonZeroUsize, path::PathBuf};

use catallax_import::assembly::{StepContent, read_step_assembly, split_step_assembly};
use catallax_import::read_step_pmi;
use catallax_numbers::{Decider, Rational};
use catallax_recipe::{Role, StepId};
use catallax_shapes::{Pose, RVector3, Rotation, Surface};
use catallax_step::{
    StepOptions,
    assembly::{Assembly, Occurrence, Part, Product, ProductContent, write_step_assembly},
    pmi::{
        Camera, Characteristic, Datum, DatumTarget, GeometricTolerance, Item, ItemKind, PartNotes,
        Pmi, SavedView, Size, SizeKind, TargetKind,
    },
};
use catallax_topology::{BodyId, FaceId, Model, block, cylinder};

fn q(value: &str) -> Rational {
    Rational::parse(value).unwrap()
}

fn annotation(model: &Model, body: BodyId, note: &str) -> Pmi<FaceId> {
    let faces = model.faces_of_body(body);
    Pmi {
        items: vec![
            Item {
                id: "Mounting datum".into(),
                kind: ItemKind::Datum(Datum {
                    letter: "A".into(),
                    feature: vec![faces[0]],
                }),
            },
            Item {
                id: "Mount parallelism".into(),
                kind: ItemKind::Tolerance(GeometricTolerance {
                    characteristic: Characteristic::Parallelism,
                    value: q("0.01"),
                    diameter_zone: false,
                    material: None,
                    datums: vec!["A".into()],
                    features: vec![vec![faces[1]]],
                }),
            },
        ],
        part: PartNotes {
            notes: vec![note.into()],
            ..PartNotes::default()
        },
        views: Vec::new(),
    }
}

fn instance(name: &str, product: usize, translation: [&str; 3], rotation: Rotation) -> Occurrence {
    let [x, y, z] = translation.map(q);
    Occurrence {
        name: name.into(),
        product,
        pose: Pose::from_rational(rotation, RVector3::new(x, y, z)),
    }
}

fn export_and_read(threads: usize) -> (Vec<u8>, Vec<u8>, u64) {
    catallax_numbers::set_threads(NonZeroUsize::new(threads));
    let mut model = Model::new();
    let base = block(&mut model, [q("6"), q("8"), q("3")], &Pose::identity()).unwrap();
    let shaft = cylinder(&mut model, q("1"), q("5"), &Pose::identity()).unwrap();
    let base_pmi = annotation(&model, base, "Base note #17");
    let mut shaft_pmi = annotation(&model, shaft, "Shaft note #8");
    let barrel = model
        .faces_of_body(shaft)
        .into_iter()
        .find(|&face| {
            matches!(
                model.geom().surface(model.face(face).surface),
                Surface::Cylinder(_)
            )
        })
        .unwrap();
    shaft_pmi.items.push(Item {
        id: "Shaft diameter".into(),
        kind: ItemKind::Size(Size {
            kind: SizeKind::Diameter,
            features: vec![vec![barrel]],
            limits: None,
            through: false,
            thread: None,
            nominal: None,
        }),
    });
    let quarter_turn = Rotation::from_quaternion(q("1"), q("0"), q("0"), q("1")).unwrap();
    let identity = Rotation::identity();
    let products = vec![
        Product {
            name: "Drive assembly".into(),
            content: ProductContent::Assembly(vec![
                instance("Rotated carrier", 2, ["10", "20", "30"], quarter_turn),
                instance("Fixed base", 1, ["4", "6", "8"], identity.clone()),
            ]),
        },
        Product {
            name: "Base's plate".into(),
            content: ProductContent::Part(Part {
                model: &model,
                body: base,
                colour: Some([q("0.125"), q("0.25"), q("0.5")]),
                pmi: Some(&base_pmi),
            }),
        },
        Product {
            name: "Carrier".into(),
            content: ProductContent::Assembly(vec![
                instance("Left shaft", 3, ["2", "0", "0"], identity.clone()),
                instance("Right shaft", 3, ["0", "3", "0"], identity),
            ]),
        },
        Product {
            name: "Shaft #17".into(),
            content: ProductContent::Part(Part {
                model: &model,
                body: shaft,
                colour: Some([q("0.75"), q("0.25"), q("0")]),
                pmi: Some(&shaft_pmi),
            }),
        },
    ];
    let mut dec = Decider::default();
    let mut first = Vec::new();
    let options = StepOptions::default();
    let report = write_step_assembly(
        &Assembly { root: 0, products },
        &options,
        &mut dec,
        &mut first,
    )
    .unwrap();
    assert_eq!(report.parts.len(), 2);
    assert_eq!(report.placements.len(), 4);
    assert!(
        report.placements.iter().all(|placement| {
            placement.origin_error.is_zero() && placement.basis_error.is_zero()
        })
    );
    assert!(report.marks.is_empty(), "{:?}", report.marks);

    let imported = read_step_assembly(&first, &mut dec).unwrap();
    assert_eq!(imported.products.len(), 4);
    assert_eq!(imported.products[imported.root].name, "Drive assembly");
    let ProductContent::Assembly(root) = &imported.products[imported.root].content else {
        panic!("missing root assembly");
    };
    assert_eq!(
        root.iter()
            .map(|occurrence| occurrence.name.as_str())
            .collect::<Vec<_>>(),
        ["Rotated carrier", "Fixed base"]
    );
    let carrier = &imported.products[root[0].product];
    assert_eq!(carrier.name, "Carrier");
    let ProductContent::Assembly(nested) = &carrier.content else {
        panic!("missing nested assembly");
    };
    assert_eq!(nested.len(), 2);
    assert_eq!(nested[0].product, nested[1].product);
    for (occurrence, (name, translation)) in nested.iter().zip([
        ("Left shaft", ["10", "22", "30"]),
        ("Right shaft", ["7", "20", "30"]),
    ]) {
        assert_eq!(occurrence.name, name);
        let pose = occurrence.pose.then(&root[0].pose);
        let [x, y, z] = translation.map(q);
        assert_eq!(
            pose.translation.as_rational().unwrap(),
            RVector3::new(x, y, z)
        );
    }

    let mut recovered_model = Model::new();
    let mut sources = Vec::new();
    for (index, product) in imported.products.iter().enumerate() {
        let ProductContent::Part(part) = &product.content else {
            continue;
        };
        assert_eq!(part.geometry.solids.len(), 1);
        let (name, colour, pmi) = if index == root[1].product {
            ("Base's plate", ["0.125", "0.25", "0.5"], &base_pmi)
        } else {
            assert_eq!(index, nested[0].product);
            ("Shaft #17", ["0.75", "0.25", "0"], &shaft_pmi)
        };
        assert_eq!(product.name, name);
        assert_eq!(part.colour, Some(colour.map(q)));
        assert!(part.pmi.skipped.is_empty(), "{:?}", part.pmi.skipped);
        assert_eq!(part.pmi.pmi.part, pmi.part);
        let step = StepId::new("import").unwrap();
        let body = catallax_import::build_solid(
            &mut recovered_model,
            &part.geometry.solids[0],
            Some(&step),
        )
        .unwrap();
        let pmi = part
            .pmi
            .pmi
            .try_map(|_, entity| {
                recovered_model
                    .faces_of_body(body)
                    .into_iter()
                    .find(|face| {
                        recovered_model.face_origins(*face).iter().any(|origin| {
                    matches!(&origin.role, Role::Imported { key } if key == entity)
                })
                    })
                    .ok_or("PMI face was not rebuilt")
            })
            .unwrap();
        assert_eq!(
            pmi.items.len(),
            if index == root[1].product { 2 } else { 3 }
        );
        let item = &pmi.items[0];
        assert_eq!(item.id, "Mounting datum");
        assert!(
            matches!(&item.kind, ItemKind::Datum(datum) if datum.letter == "A" && datum.feature.len() == 1)
        );
        let tolerance = pmi
            .items
            .iter()
            .find(|item| item.id == "Mount parallelism")
            .unwrap();
        let ItemKind::Tolerance(tolerance) = &tolerance.kind else {
            panic!("missing parallelism");
        };
        assert_eq!(tolerance.characteristic, Characteristic::Parallelism);
        assert_eq!(tolerance.value, q("0.01"));
        assert_eq!(tolerance.datums, ["A"]);
        assert_ne!(tolerance.features[0], *item.kind.features()[0]);
        if index == nested[0].product {
            let diameter = pmi
                .items
                .iter()
                .find(|item| item.id == "Shaft diameter")
                .unwrap();
            let ItemKind::Size(size) = &diameter.kind else {
                panic!("missing diameter");
            };
            assert_eq!(size.nominal, Some(q("2")));
        }
        sources.push((index, body, pmi));
    }

    let products = imported
        .products
        .into_iter()
        .enumerate()
        .map(|(index, product)| {
            let content = match product.content {
                ProductContent::Assembly(children) => ProductContent::Assembly(children),
                ProductContent::Part(part) => {
                    let (_, body, pmi) = sources.iter().find(|source| source.0 == index).unwrap();
                    ProductContent::Part(Part {
                        model: &recovered_model,
                        body: *body,
                        colour: part.colour,
                        pmi: Some(pmi),
                    })
                }
            };
            Product {
                name: product.name,
                content,
            }
        })
        .collect();
    let mut second = Vec::new();
    write_step_assembly(
        &Assembly {
            root: imported.root,
            products,
        },
        &options,
        &mut dec,
        &mut second,
    )
    .unwrap();
    assert_eq!(
        read_step_assembly(&second, &mut dec)
            .unwrap()
            .products
            .len(),
        4
    );
    let work = dec.stats().work;
    assert!(work < 20_000_000, "{work}");
    (first, second, work)
}

#[test]
fn a_leaf_datum_target_round_trips_through_assembly_discovery() {
    let mut model = Model::new();
    let body = block(&mut model, [q("6"), q("8"), q("3")], &Pose::identity()).unwrap();
    let bottom = model
        .faces_of_body(body)
        .into_iter()
        .find(|face| {
            let Surface::Plane(plane) = model.geom().surface(model.face(*face).surface) else {
                return false;
            };
            let [x, y, _] = plane.normal.rational_components().unwrap();
            x.is_zero() && y.is_zero() && plane.origin.z.rational_ref() == Some(&q("0"))
        })
        .unwrap();
    let pmi = Pmi {
        items: vec![
            Item {
                id: "Base datum".into(),
                kind: ItemKind::Datum(Datum {
                    letter: "A".into(),
                    feature: vec![bottom],
                }),
            },
            Item {
                id: "Base centre".into(),
                kind: ItemKind::DatumTarget(DatumTarget {
                    datum: "A".into(),
                    number: 1,
                    face: bottom,
                    point_mm: [q("3"), q("4"), q("0")],
                    kind: TargetKind::Point,
                }),
            },
            Item {
                id: "Base flatness".into(),
                kind: ItemKind::Tolerance(GeometricTolerance {
                    characteristic: Characteristic::Flatness,
                    value: q("0.1"),
                    material: None,
                    diameter_zone: false,
                    datums: Vec::new(),
                    features: vec![vec![bottom]],
                }),
            },
        ],
        ..Pmi::default()
    };
    let assembly = Assembly {
        root: 0,
        products: vec![
            Product {
                name: "Fixture".into(),
                content: ProductContent::Assembly(vec![instance(
                    "Base occurrence",
                    1,
                    ["0", "0", "0"],
                    Rotation::identity(),
                )]),
            },
            Product {
                name: "Base".into(),
                content: ProductContent::Part(Part {
                    model: &model,
                    body,
                    colour: None,
                    pmi: Some(&pmi),
                }),
            },
        ],
    };
    let mut bytes = Vec::new();
    write_step_assembly(
        &assembly,
        &StepOptions::default(),
        &mut Decider::default(),
        &mut bytes,
    )
    .unwrap();
    let read = read_step_assembly(&bytes, &mut Decider::default()).unwrap();
    // The target is on the outside of its face, also where the file has every face of the
    // part looking inwards.
    let text = String::from_utf8(bytes.clone()).unwrap();
    let inwards: Vec<String> = text
        .lines()
        .map(|line| match line.strip_suffix(".T.);") {
            Some(rest) if line.contains("=ADVANCED_FACE(") => format!("{rest}.F.);"),
            _ => match line.strip_suffix(".F.);") {
                Some(rest) if line.contains("=ADVANCED_FACE(") => format!("{rest}.T.);"),
                _ => line.to_owned(),
            },
        })
        .collect();
    let inwards = inwards.join("\n");
    assert_ne!(inwards, text);
    let turned = read_step_assembly(inwards.as_bytes(), &mut Decider::default()).unwrap();
    for (own, other) in read.products.iter().zip(&turned.products) {
        if let (ProductContent::Part(own), ProductContent::Part(other)) =
            (&own.content, &other.content)
        {
            assert_eq!(own.pmi, other.pmi);
            assert_eq!(own.geometry, other.geometry);
        }
    }
    assert_eq!(
        read_step_pmi(inwards.as_bytes()).unwrap(),
        read_step_pmi(text.as_bytes()).unwrap()
    );
    let leaf = read
        .products
        .iter()
        .find(|product| product.name == "Base")
        .unwrap();
    let ProductContent::Part(part) = &leaf.content else {
        panic!("expected the leaf part")
    };
    assert!(part.pmi.skipped.is_empty(), "{:?}", part.pmi.skipped);
    let [datum, target, _] = part.pmi.pmi.items.as_slice() else {
        panic!("expected datum and target")
    };
    let ItemKind::DatumTarget(target) = &target.kind else {
        panic!("expected the datum target")
    };
    assert_eq!(target.point_mm, [q("3"), q("4"), q("0")]);
    assert_eq!(target.number, 1);
    assert_eq!(target.datum, "A");
    assert_eq!(target.kind, TargetKind::Point);
    let (_, underside) = part
        .geometry
        .named_faces()
        .find(|(_, face)| {
            matches!(&face.surface, catallax_import::Surface::Plane(plane)
            if plane.origin[2].is_zero() && plane.axis[0].is_zero() && plane.axis[1].is_zero())
        })
        .unwrap();
    assert_eq!(target.face, underside.name);
    assert_eq!(datum.kind.faces(), [&underside.name]);

    let file = std::str::from_utf8(&bytes).unwrap();
    let sid = |kind: &str| {
        file.lines()
            .find_map(|line| {
                let (id, record) = line.split_once('=')?;
                record.starts_with(kind).then_some(id)
            })
            .unwrap()
    };
    let parameters = sid("SHAPE_REPRESENTATION_WITH_PARAMETERS(");
    let link = file
        .lines()
        .find(|line| {
            line.contains("=SHAPE_DEFINITION_REPRESENTATION(")
                && line.ends_with(&format!(",{parameters});"))
        })
        .unwrap();
    let property = link.split_once('(').unwrap().1.split(',').next().unwrap();
    let missing_property = file
        .lines()
        .find(|line| line.starts_with(&format!("{property}=PROPERTY_DEFINITION(")))
        .unwrap();
    let broken = file.replacen(&format!("{missing_property}\n"), "", 1);
    let read = read_step_assembly(broken.as_bytes(), &mut Decider::default()).unwrap();
    let ProductContent::Part(part) = &read
        .products
        .iter()
        .find(|product| product.name == "Base")
        .unwrap()
        .content
    else {
        panic!("expected the leaf part");
    };
    assert!(part.pmi.sources.contains_key("Base flatness"));
    assert!(!part.pmi.sources.contains_key("Base centre"));
    assert!(
        part.pmi
            .skipped
            .iter()
            .any(|skip| skip.kind == "PLACED_DATUM_TARGET_FEATURE"
                && skip.reason.contains("parameters")),
        "{:?}",
        part.pmi.skipped
    );
    for bad in ["#900000", sid("ADVANCED_BREP_SHAPE_REPRESENTATION(")] {
        let broken = file.replacen(link, &link.replace(parameters, bad), 1);
        let read = read_step_assembly(broken.as_bytes(), &mut Decider::default()).unwrap();
        let ProductContent::Part(part) = &read
            .products
            .iter()
            .find(|p| p.name == "Base")
            .unwrap()
            .content
        else {
            panic!("expected the leaf part");
        };
        assert_eq!(part.geometry.solids.len(), 1);
        assert_eq!(
            part.pmi
                .sources
                .keys()
                .map(String::as_str)
                .collect::<Vec<_>>(),
            ["Base flatness"]
        );
        assert!(
            part.pmi
                .skipped
                .iter()
                .any(|skip| skip.kind == "PLACED_DATUM_TARGET_FEATURE"
                    && skip.reason.contains("shape representation with parameters"))
        );
    }

    let datum = file.lines().find(|line| line.contains("=DATUM(")).unwrap();
    let owner = datum.split(',').nth(2).unwrap();
    let owner = file
        .lines()
        .find(|line| line.starts_with(&format!("{owner}=")))
        .unwrap();
    let leaf_definition = owner.rsplit_once(',').unwrap().1.trim_end_matches(");");
    let shape = sid("ADVANCED_BREP_SHAPE_REPRESENTATION(");
    let geometry = file
        .lines()
        .find(|line| line.starts_with(&format!("{shape}=")))
        .unwrap();
    let context = geometry.rsplit_once(',').unwrap().1.trim_end_matches(");");
    let note = format!(
        "#900000=PROPERTY_DEFINITION('semantic text','',{leaf_definition});\n#900001=DESCRIPTIVE_REPRESENTATION_ITEM('','Protect all finished faces');\n#900002=REPRESENTATION('',(#900001),{context});\n#900003=PROPERTY_DEFINITION_REPRESENTATION(#900000,#900002);\nENDSEC;\nEND-ISO"
    );
    let with_note = file.replacen("ENDSEC;\nEND-ISO", &note, 1);
    let read = read_step_assembly(with_note.as_bytes(), &mut Decider::default()).unwrap();
    let ProductContent::Part(part) = &read
        .products
        .iter()
        .find(|p| p.name == "Base")
        .unwrap()
        .content
    else {
        panic!("expected the leaf part");
    };
    assert_eq!(part.pmi.sources.len(), 3);
    assert!(
        part.pmi
            .skipped
            .iter()
            .any(|skip| skip.entity == "#900000" && skip.reason.contains("whole part"))
    );

    // One bad target or note never refuses the assembly: it is refused as an
    // item and the rest of the leaf's PMI is read.
    let base_part = |source: &str| {
        let read = read_step_assembly(source.as_bytes(), &mut Decider::default())
            .unwrap_or_else(|error| panic!("the assembly was refused: {error:?}"));
        let ProductContent::Part(part) = read
            .products
            .into_iter()
            .find(|p| p.name == "Base")
            .unwrap()
            .content
        else {
            panic!("expected the leaf part");
        };
        part
    };
    let target = file
        .lines()
        .find(|line| line.contains("=PLACED_DATUM_TARGET_FEATURE("))
        .unwrap();
    let target_id = target.split('=').next().unwrap();
    let target_owner = target.split(',').nth(2).unwrap();
    let target_datum_link = file
        .lines()
        .find(|line| {
            line.contains("=SHAPE_ASPECT_RELATIONSHIP(")
                && line.contains(&format!(",'datum target',{target_id},"))
        })
        .unwrap();
    let edit = catallax_import::PmiEdit::ToleranceValue {
        source: part.pmi.sources["Base flatness"].clone(),
        value: q("0.02"),
    };
    catallax_import::patch_step_pmi(file.as_bytes(), Some(&edit)).unwrap();
    let stale = file.replacen(
        target_datum_link,
        &target_datum_link.replacen("('',", "('MAX 0.1 mm',", 1),
        1,
    );
    let refusal = catallax_import::patch_step_pmi(stale.as_bytes(), Some(&edit)).unwrap_err();
    let relationship = target_datum_link.split_once('=').unwrap().0;
    assert!(
        refusal
            .detail
            .contains(&format!("{relationship} (SHAPE_ASPECT_RELATIONSHIP)")),
        "{refusal:?}"
    );
    for broken in [
        // The target is gone; its property, parameters and datum link stay.
        file.replacen(&format!("{target}\n"), "", 1),
        file.replacen(&format!("{target}\n"), "", 1).replacen(
            &format!("{target_datum_link}\n"),
            "",
            1,
        ),
        file.replacen(&format!("{target}\n"), "", 1).replacen(
            target_datum_link,
            &target_datum_link.replace("'datum target'", "$"),
            1,
        ),
        file.replacen(
            target,
            &format!("{target_id}=DESCRIPTIVE_REPRESENTATION_ITEM('','lost');"),
            1,
        )
        .replacen(
            target_datum_link,
            &target_datum_link.replace("'datum target'", "$"),
            1,
        ),
        // The target's own part reference is gone; its links name the leaf.
        file.replacen(
            target,
            &target.replacen(&format!(",{target_owner},"), ",#900009,", 1),
            1,
        ),
    ] {
        let part = base_part(&broken);
        assert!(part.pmi.sources.contains_key("Base flatness"));
        assert!(!part.pmi.sources.contains_key("Base centre"));
        assert!(!part.pmi.sources.contains_key("Base datum"));
        assert!(
            part.pmi
                .skipped
                .iter()
                .any(|skip| skip.entity == target_id || skip.reason.contains(target_id)),
            "{:?}",
            part.pmi.skipped
        );
    }
    let root_definition = file
        .lines()
        .filter_map(|line| {
            let (id, record) = line.split_once('=')?;
            record.starts_with("PRODUCT_DEFINITION('").then_some(id)
        })
        .find(|id| *id != leaf_definition)
        .unwrap();
    let root_note = format!(
        "#900000=PROPERTY_DEFINITION('semantic text','',{root_definition});\n#900001=DESCRIPTIVE_REPRESENTATION_ITEM('','Assembly note');\n#900002=REPRESENTATION('',(#900001),{context});\n#900003=PROPERTY_DEFINITION_REPRESENTATION(#900000,#900002);\nENDSEC;\nEND-ISO"
    );
    let part = base_part(&file.replacen("ENDSEC;\nEND-ISO", &root_note, 1));
    assert_eq!(part.pmi.sources.len(), 3);
    assert!(
        part.pmi
            .skipped
            .iter()
            .any(|skip| skip.entity == "#900000" && skip.reason.contains("no part")),
        "{:?}",
        part.pmi.skipped
    );

    let mut with_views = pmi.clone();
    with_views.views.push(SavedView {
        name: "Top".into(),
        camera: Camera {
            eye: [q("3"), q("4"), q("20")],
            direction: [q("0"), q("0"), q("-1")],
            up: [q("0"), q("1"), q("0")],
            window: [q("20"), q("20")],
            distance: q("20"),
            perspective: false,
        },
        items: vec!["Base datum".into()],
    });
    let leaf = |name: &str| Product {
        name: name.into(),
        content: ProductContent::Part(Part {
            model: &model,
            body,
            colour: None,
            pmi: Some(&with_views),
        }),
    };
    let assembly = Assembly {
        root: 0,
        products: vec![
            Product {
                name: "Two leaves".into(),
                content: ProductContent::Assembly(vec![
                    instance("First occurrence", 1, ["0", "0", "0"], Rotation::identity()),
                    instance(
                        "Second occurrence",
                        2,
                        ["10", "0", "0"],
                        Rotation::identity(),
                    ),
                ]),
            },
            leaf("First"),
            leaf("Second"),
        ],
    };
    let mut bytes = Vec::new();
    write_step_assembly(
        &assembly,
        &StepOptions::default(),
        &mut Decider::default(),
        &mut bytes,
    )
    .unwrap();
    let output = std::str::from_utf8(&bytes).unwrap();
    if let Some(directory) = std::env::var_os("CATALLAX_PMI_OUT") {
        std::fs::write(
            PathBuf::from(directory).join("c4c-assembly-views.step"),
            output,
        )
        .unwrap();
    }
    let names: Vec<_> = output
        .lines()
        .filter_map(|line| {
            line.split_once("=DRAUGHTING_MODEL(")?
                .1
                .split_once(",(")
                .map(|(name, _)| name)
        })
        .collect();
    assert_eq!(names.len(), 4);
    assert_eq!(
        names
            .iter()
            .collect::<std::collections::BTreeSet<_>>()
            .len(),
        names.len()
    );
    for name in ["Top", "Top (2)"] {
        let cameras: Vec<_> = output
            .lines()
            .filter_map(|line| {
                let (id, _) = line.split_once(&format!("=CAMERA_MODEL_D3('{name}',"))?;
                Some(id)
            })
            .collect();
        let [camera] = cameras.as_slice() else {
            panic!("expected one camera named {name}, got {cameras:?}");
        };
        assert!(
            output
                .lines()
                .any(|line| line.contains(&format!("=ITEM_DEFINED_TRANSFORMATION('',$,{camera},")))
        );
        assert!(output.lines().any(|line| {
            line.contains(&format!("=DRAUGHTING_MODEL('{name}',"))
                && line.contains(&format!(",{camera}),"))
        }));
    }

    let standalone = catallax_import::read_step_pmi(&bytes).unwrap();
    assert!(standalone.skipped.is_empty(), "{:?}", standalone.skipped);
    assert!(standalone.graphics.is_empty(), "{:?}", standalone.graphics);
    assert_eq!(standalone.pmi.items.len(), 6);
    let datum_ids: Vec<_> = output
        .lines()
        .filter_map(|line| line.split_once("=DATUM(").map(|(id, _)| id))
        .collect();
    assert_eq!(datum_ids.len(), 2);
    for (i, (view, datum, target)) in [
        ("Top", "Base datum", "Base centre"),
        ("Top (2)", "Base datum (2)", "Base centre (2)"),
    ]
    .into_iter()
    .enumerate()
    {
        assert_eq!(standalone.sources[datum], datum_ids[i]);
        assert_eq!(standalone.pmi.views[i].name, view);
        assert_eq!(standalone.pmi.views[i].items, [datum]);
        let item = |name| {
            &standalone
                .pmi
                .items
                .iter()
                .find(|item| item.id == name)
                .unwrap()
                .kind
        };
        let (ItemKind::Datum(datum), ItemKind::DatumTarget(target)) = (item(datum), item(target))
        else {
            panic!("expected the leaf's datum and its target");
        };
        assert_eq!(datum.letter, "A");
        assert_eq!(target.datum, "A");
        assert_eq!(datum.feature, std::slice::from_ref(&target.face));
    }

    let placed: Vec<_> = output
        .lines()
        .filter(|line| line.contains("=PLACED_DATUM_TARGET_FEATURE("))
        .collect();
    let [target, other] = placed.as_slice() else {
        panic!("expected one target per leaf");
    };
    let target_id = target.split_once('=').unwrap().0;
    let owner = target.split(',').nth(2).unwrap();
    let wrong_owner = other.split(',').nth(2).unwrap();
    let orphan = output
        .lines()
        .filter(|line| !line.contains(&format!(",'datum target',{target_id},")))
        .collect::<Vec<_>>()
        .join("\n")
        .replacen(*target, &target.replace(owner, wrong_owner), 1);
    let datum_link = |target: &str| {
        output
            .lines()
            .find(|line| line.contains(&format!(",'datum target',{target},")))
            .unwrap()
    };
    let first_link = datum_link(target_id);
    let second_link = datum_link(other.split_once('=').unwrap().0);
    let receiving = second_link.rsplit_once(',').unwrap().1;
    let redirected = output.replacen(
        first_link,
        &format!("{},{receiving}", first_link.rsplit_once(',').unwrap().0),
        1,
    );
    for specimen in [orphan, redirected] {
        let recovered = read_step_assembly(specimen.as_bytes(), &mut Decider::default()).unwrap();
        for (name, has_datum) in [("First", false), ("Second", true)] {
            let part = recovered
                .products
                .iter()
                .find_map(|product| match &product.content {
                    ProductContent::Part(part) if product.name == name => Some(part),
                    _ => None,
                })
                .unwrap();
            assert!(part.pmi.sources.contains_key("Base flatness"));
            assert_eq!(part.pmi.sources.contains_key("Base datum"), has_datum);
            assert_eq!(part.pmi.sources.contains_key("Base centre"), has_datum);
            assert_eq!(
                part.pmi.skipped.iter().any(|skip| skip.entity == target_id),
                !has_datum
            );
        }
    }

    let features: Vec<_> = output
        .lines()
        .filter_map(|line| line.split_once("=DATUM_FEATURE(").map(|(id, _)| id))
        .collect();
    let [first, second] = features.as_slice() else {
        panic!("expected one datum feature per leaf");
    };
    let link = output
        .lines()
        .find(|line| {
            line.contains("=SHAPE_ASPECT_RELATIONSHIP(") && line.contains(&format!(",{first},"))
        })
        .unwrap();
    let broken = output.replacen(link, &link.replace(first, second), 1);
    let read = read_step_assembly(broken.as_bytes(), &mut Decider::default()).unwrap();
    let leaf_pmi = |name| {
        read.products
            .iter()
            .find_map(|p| match &p.content {
                ProductContent::Part(part) if p.name == name => Some(&part.pmi),
                _ => None,
            })
            .unwrap()
    };
    let first = leaf_pmi("First");
    assert!(first.sources.contains_key("Base flatness"));
    assert!(!first.sources.contains_key("Base datum"));
    assert!(!first.sources.contains_key("Base centre"));
    assert!(
        first
            .skipped
            .iter()
            .any(|skip| skip.reason.contains("datum feature")
                && skip.reason.contains("another part")),
        "{:?}",
        first.skipped
    );
    let second = leaf_pmi("Second");
    assert!(second.sources.contains_key("Base datum"));
    assert!(second.sources.contains_key("Base centre"));
}

#[test]
fn nested_step_assembly_round_trips_part_placement_and_pmi() {
    let first = export_and_read(1);
    for threads in [2, 4] {
        assert_eq!(first, export_and_read(threads));
    }
    println!("Assembly exchange used {} work units", first.2);
    if let Some(directory) = std::env::var_os("CATALLAX_ASSEMBLY_FIXTURES") {
        let directory = PathBuf::from(directory);
        std::fs::create_dir_all(&directory).unwrap();
        std::fs::write(directory.join("first.step"), first.0).unwrap();
        std::fs::write(directory.join("roundtrip.step"), first.1).unwrap();
    }
}

#[test]
fn legacy_page_directives_decode_assembly_names() {
    let (file, _, _) = export_and_read(1);
    let source = String::from_utf8(file).unwrap();
    let mut lines = Vec::new();
    let mut product = false;
    let mut occurrence = false;
    let legacy = r"'\PE\\S\*\S\U\S\b'";
    for line in source.lines() {
        let mut line = line.to_owned();
        if line.contains("=PRODUCT(") && line.contains(BASE_STEP_NAME) {
            let (_, rest) = line.split_once("=PRODUCT(").unwrap();
            let start = line.len() - rest.len();
            let name = rest.find(BASE_STEP_NAME).unwrap() + start;
            let name = line[name + BASE_STEP_NAME.len()..]
                .find(BASE_STEP_NAME)
                .map(|next| name + BASE_STEP_NAME.len() + next)
                .unwrap_or(name);
            line.replace_range(name..name + BASE_STEP_NAME.len(), legacy);
            product = true;
        }
        if !occurrence && line.contains("=NEXT_ASSEMBLY_USAGE_OCCURRENCE(") {
            let mut fields = line.splitn(3, ',');
            line = format!("{},{legacy},{}", fields.next().unwrap(), {
                fields.next();
                fields.next().unwrap()
            });
            occurrence = true;
        }
        lines.push(line);
    }
    assert!(product && occurrence);
    let assembly =
        read_step_assembly(lines.join("\n").as_bytes(), &mut Decider::default()).unwrap();
    assert!(
        assembly
            .products
            .iter()
            .any(|product| product.name == "Њет")
    );
    assert!(assembly.products.iter().any(|product| matches!(&product.content,
        ProductContent::Assembly(members) if members.iter().any(|occurrence| occurrence.name == "Њет"))));
}

fn next_entity(source: &str) -> u64 {
    source
        .lines()
        .filter_map(|line| line.strip_prefix('#')?.split_once('='))
        .map(|(id, _)| id.parse::<u64>().unwrap())
        .max()
        .unwrap()
        + 1
}

const BASE_STEP_NAME: &str = "'Base''s plate'";

fn base_representation(source: &str) -> (&str, &str, &str, &str) {
    let brep = format!("ADVANCED_BREP_SHAPE_REPRESENTATION({BASE_STEP_NAME},(");
    source
        .lines()
        .find_map(|line| {
            let (id, definition) = line.split_once('=')?;
            let args = definition.strip_prefix(&brep)?.strip_suffix(");")?;
            let (items, context) = args.split_once("),")?;
            Some((line, id, items, context))
        })
        .expect("the base plate has a direct B-rep")
}

#[test]
fn distinct_leaves_share_a_linked_solid_and_keep_their_placements() {
    let mut model = Model::new();
    let body = block(&mut model, [q("6"), q("8"), q("3")], &Pose::identity()).unwrap();
    let pmi = annotation(&model, body, "Shared plate");
    let part = || {
        ProductContent::Part(Part {
            model: &model,
            body,
            colour: None,
            pmi: Some(&pmi),
        })
    };
    let assembly = Assembly {
        root: 0,
        products: vec![
            Product {
                name: "Fixture".into(),
                content: ProductContent::Assembly(vec![
                    instance("First", 1, ["0", "0", "0"], Rotation::identity()),
                    instance("Second", 2, ["10", "0", "0"], Rotation::identity()),
                    instance("Third", 3, ["20", "0", "0"], Rotation::identity()),
                ]),
            },
            Product {
                name: "Plate A".into(),
                content: part(),
            },
            Product {
                name: "Plate B".into(),
                content: part(),
            },
            Product {
                name: "Plate C".into(),
                content: part(),
            },
        ],
    };
    let mut bytes = Vec::new();
    write_step_assembly(
        &assembly,
        &StepOptions::default(),
        &mut Decider::default(),
        &mut bytes,
    )
    .unwrap();
    let file = String::from_utf8(bytes).unwrap();
    let parts: Vec<_> = file
        .lines()
        .filter_map(|line| {
            let (id, record) = line.split_once("=ADVANCED_BREP_SHAPE_REPRESENTATION(")?;
            let (_, items) = record.split_once(",(")?;
            let (items, context) = items.split_once("),")?;
            let (frame, _) = items.split_once(',')?;
            Some((line, id, frame, context.trim_end_matches(");")))
        })
        .collect();
    let [
        (first, a, frame_a, context),
        (second, b, frame_b, _),
        (third, c, frame_c, _),
    ] = parts.as_slice()
    else {
        panic!("expected three B-rep representations");
    };
    let unowned = format!("#{}", next_entity(&file));
    let relationship = next_entity(&file) + 1;
    let first_faces: Vec<_> = file
        .lines()
        .filter(|line| {
            line.contains("=GEOMETRIC_ITEM_SPECIFIC_USAGE(") && line.contains(&format!(",{a},"))
        })
        .map(|line| line.rsplit_once(',').unwrap().1.trim_end_matches(");"))
        .collect();
    for (same_frame, directly_owned) in [(true, false), (false, false), (false, true)] {
        let geometry: &str = if directly_owned { c } else { &unowned };
        let mut second_faces = first_faces.iter();
        let mut third_faces = first_faces.iter();
        let mut shared = String::new();
        use std::fmt::Write;
        for line in file.lines() {
            if line == *first {
                let frames = if same_frame {
                    format!("{frame_a},{frame_b}")
                } else {
                    frame_a.to_string()
                };
                writeln!(
                    shared,
                    "{a}=SHAPE_REPRESENTATION('Frame A',({frames}),{context});"
                )
                .unwrap();
                if !directly_owned {
                    writeln!(shared, "{geometry}={}", first.split_once('=').unwrap().1).unwrap();
                }
                writeln!(
                    shared,
                    "#{relationship}=SHAPE_REPRESENTATION_RELATIONSHIP('','',{a},{geometry});"
                )
                .unwrap();
            } else if line == *second {
                if !same_frame {
                    writeln!(
                        shared,
                        "{b}=SHAPE_REPRESENTATION('Frame B',({frame_b}),{context});"
                    )
                    .unwrap();
                    writeln!(
                        shared,
                        "#{}=SHAPE_REPRESENTATION_RELATIONSHIP('','',{geometry},{b});",
                        relationship + 1
                    )
                    .unwrap();
                }
            } else if line == *third && directly_owned {
                let plate = first
                    .split_once('=')
                    .unwrap()
                    .1
                    .replace(&format!("({frame_a},"), &format!("({frame_c},"));
                writeln!(shared, "{c}={plate}").unwrap();
            } else if line.contains("=GEOMETRIC_ITEM_SPECIFIC_USAGE(")
                && (line.contains(&format!(",{b},"))
                    || directly_owned && line.contains(&format!(",{c},")))
            {
                let (original, faces) = if line.contains(&format!(",{b},")) {
                    (b, &mut second_faces)
                } else {
                    (c, &mut third_faces)
                };
                let face = faces.next().unwrap();
                let (usage, _) = line.split_once(&format!(",{original},")).unwrap();
                writeln!(shared, "{usage},{geometry},{face});").unwrap();
            } else if line.contains("=GEOMETRIC_ITEM_SPECIFIC_USAGE(") {
                writeln!(
                    shared,
                    "{}",
                    line.replace(&format!(",{a},"), &format!(",{geometry},"))
                )
                .unwrap();
            } else if same_frame
                && (line.contains("=SHAPE_DEFINITION_REPRESENTATION(")
                    || line.contains("REPRESENTATION_RELATIONSHIP("))
            {
                let line = line
                    .replace(&format!(",{b})"), &format!(",{a})"))
                    .replace(&format!(",{b},"), &format!(",{a},"));
                writeln!(shared, "{line}").unwrap();
            } else {
                writeln!(shared, "{line}").unwrap();
            }
        }
        assert!(second_faces.next().is_none());
        assert!(!directly_owned || third_faces.next().is_none());
        // Splitting gives each of the two the solid they share.
        let split = split_step_assembly(shared.as_bytes(), &mut Decider::default()).unwrap();
        for definition in &split.definitions {
            if let StepContent::Part { step, .. } = &definition.content {
                let file = catallax_import::read_step(step).unwrap();
                assert_eq!(file.solids.len(), 1, "{}", definition.name);
            }
        }
        assert_eq!(split.definitions.len(), 4);
        let read = read_step_assembly(shared.as_bytes(), &mut Decider::default()).unwrap();
        let ProductContent::Assembly(occurrences) = &read.products[read.root].content else {
            panic!("expected an assembly");
        };
        assert_ne!(occurrences[0].product, occurrences[1].product);
        for (occurrence, (name, x)) in
            occurrences
                .iter()
                .zip([("Plate A", "0"), ("Plate B", "10"), ("Plate C", "20")])
        {
            let product = &read.products[occurrence.product];
            assert_eq!(product.name, name);
            assert_eq!(
                occurrence.pose.translation.as_rational().unwrap(),
                RVector3::new(q(x), q("0"), q("0"))
            );
            let ProductContent::Part(part) = &product.content else {
                panic!("expected a leaf part");
            };
            assert_eq!(part.geometry.solids.len(), 1);
            assert!(part.pmi.skipped.is_empty(), "{:?}", part.pmi.skipped);
            assert_eq!(part.pmi.pmi.items.len(), first_faces.len());
            if name != "Plate C" || directly_owned {
                for (item, face) in part.pmi.pmi.items.iter().zip(&first_faces) {
                    assert_eq!(item.kind.faces(), [*face]);
                }
            }
        }
    }
}

#[test]
fn a_mapped_leaf_with_its_own_translation_is_refused() {
    let (first, _, _) = export_and_read(1);
    let source = String::from_utf8(first).unwrap();
    let (direct, representation, items, context) = base_representation(&source);
    let (frame, _) = items.split_once(',').unwrap();
    let prototype = next_entity(&source);
    let map = prototype + 1;
    let origin = prototype + 2;
    let transform = prototype + 3;
    let mapped_item = prototype + 4;
    let mapped = source.replacen(
        direct,
        &format!(
            "{representation}=SHAPE_REPRESENTATION({BASE_STEP_NAME},({frame},#{mapped_item}),{context});\n\
             #{prototype}=ADVANCED_BREP_SHAPE_REPRESENTATION('',({items}),{context});\n\
             #{map}=REPRESENTATION_MAP({frame},#{prototype});\n\
             #{origin}=CARTESIAN_POINT('',(100.,0.,0.));\n\
             #{transform}=CARTESIAN_TRANSFORMATION_OPERATOR_3D('','','',$,$,#{origin},1.,$);\n\
             #{mapped_item}=MAPPED_ITEM('',#{map},#{transform});"
        ),
        1,
    );
    let refusal = read_step_assembly(mapped.as_bytes(), &mut Decider::default())
        .expect_err("the mapped leaf needs a transform this reader does not apply");
    assert!(
        matches!(
            &refusal,
            catallax_import::ImportRefusal::Unsupported { entity, type_name, .. }
                if entity == &format!("#{mapped_item}") && type_name == "MAPPED_ITEM"
        ),
        "{refusal:?}"
    );
}

#[test]
fn solid_colours_must_agree_on_both_sides() {
    let (first, _, _) = export_and_read(1);
    let source = String::from_utf8(first).unwrap();
    let (_, _, items, _) = base_representation(&source);
    let (_, solid) = items.split_once(',').unwrap();
    let styled_suffix = format!("),{solid});");
    let assignment_id = source
        .lines()
        .find_map(|line| {
            let (_, definition) = line.split_once('=')?;
            definition
                .strip_prefix("STYLED_ITEM('',(")?
                .strip_suffix(&styled_suffix)
        })
        .expect("the base plate's solid has a style assignment");
    let by_id = |id| {
        source
            .lines()
            .find(|line| line.split_once('=').is_some_and(|(label, _)| label == id))
            .unwrap()
    };
    let assignment = by_id(assignment_id);
    let usage_id = assignment
        .split_once("=PRESENTATION_STYLE_ASSIGNMENT((")
        .unwrap()
        .1
        .strip_suffix("));")
        .unwrap();
    let style = by_id(usage_id);
    let side = style
        .split_once("=SURFACE_STYLE_USAGE(.BOTH.,")
        .unwrap()
        .1
        .strip_suffix(");")
        .unwrap();
    let positive = format!("{usage_id}=SURFACE_STYLE_USAGE(.POSITIVE.,{side});");
    let one_side = source.replacen(style, &positive, 1);
    let mut dec = Decider::default();
    let refusal = read_step_assembly(one_side.as_bytes(), &mut dec)
        .expect_err("a positive-side colour must not become a uniform part colour");
    assert!(
        matches!(refusal, catallax_import::ImportRefusal::Malformed { detail }
        if detail.contains("both sides"))
    );

    let negative = next_entity(&one_side);
    let two_sides = one_side.replacen(
        assignment,
        &format!(
            "#{negative}=SURFACE_STYLE_USAGE(.NEGATIVE.,{side});\n\
             {assignment_id}=PRESENTATION_STYLE_ASSIGNMENT(({usage_id},#{negative}));"
        ),
        1,
    );
    let assembly = read_step_assembly(two_sides.as_bytes(), &mut Decider::default()).unwrap();
    let base = assembly
        .products
        .iter()
        .find(|p| p.name == "Base's plate")
        .unwrap();
    let ProductContent::Part(part) = &base.content else {
        panic!("expected a solid part");
    };
    assert_eq!(part.colour, Some([q("0.125"), q("0.25"), q("0.5")]));
}

#[test]
fn a_cyclic_assembly_leaves_the_sink_untouched() {
    let assembly = Assembly {
        root: 0,
        products: vec![Product {
            name: "Cycle".into(),
            content: ProductContent::Assembly(vec![instance(
                "Self",
                0,
                ["0", "0", "0"],
                Rotation::identity(),
            )]),
        }],
    };
    let mut out = b"prior output".to_vec();
    let refusal = write_step_assembly(
        &assembly,
        &StepOptions::default(),
        &mut Decider::default(),
        &mut out,
    )
    .err()
    .unwrap();
    assert_eq!(refusal.code, "step.assembly-invalid");
    assert_eq!(out, b"prior output");
}
