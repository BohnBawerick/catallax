//! Material endpoints, source units and transactional refusal at a crossed face.
mod common;
use catallax_import::{
    Surface,
    direct::{DirectSolid, Edit},
    numerical::ImportError,
    sha256_hex,
    tolerant::opened,
};
use catallax_numbers::{Decider, with_operation_budget};
use catallax_recipe::StepId;
use common::{BoxFixture, Unit, box_step, r};

fn source() -> DirectSolid {
    let mut fixture = BoxFixture::new(["0.002", "0.003", "0.004"]);
    fixture.unit = Unit::Metre;
    let text = box_step(fixture);
    let opened = opened::open_step(
        text.as_bytes(),
        &sha256_hex(text.as_bytes()),
        &StepId::new("direct-source").unwrap(),
        Default::default(),
        &mut Decider::default(),
    )
    .unwrap();
    DirectSolid::from_opened(std::sync::Arc::new(opened), 0, &mut Decider::default()).unwrap()
}
fn positive_x(solid: &DirectSolid) -> String {
    solid
        .faces()
        .iter()
        .find(|f| {
            matches!(&f.surface,
        Surface::Plane(p) if p.origin[0] == r("2") && !p.axis[0].is_zero())
        })
        .unwrap()
        .name
        .clone()
}
fn max_x(solid: &DirectSolid) -> String {
    let mut dec = Decider::default();
    let bytes = match solid.body() {
        opened::BodyView::Certified { model, body } => {
            let mut bytes = Vec::new();
            catallax_step::write_step(model, &[body], &Default::default(), &mut dec, &mut bytes)
                .unwrap();
            bytes
        }
        opened::BodyView::Numerical(body) => {
            catallax_step::numerical::build(body, &Default::default(), &mut dec)
                .unwrap()
                .bytes()
                .to_vec()
        }
        opened::BodyView::Tolerant { import, body } => {
            import.export_body(body, &mut dec).unwrap().into_bytes()
        }
        _ => panic!("material required"),
    };
    let file = catallax_import::read_step_with_decider(&bytes, &dec).unwrap();
    file.solids[0]
        .faces
        .iter()
        .flat_map(|f| &f.loops)
        .flat_map(|b| &b.edges)
        .flat_map(|e| [&e.start.point[0], &e.end.point[0]])
        .max()
        .unwrap()
        .to_string()
}

#[test]
fn imported_metre_units_do_not_scale_a_millimetre_edit() {
    let ((), work) = with_operation_budget(100_000_000, || {
        let before = source();
        let after = before
            .apply(
                Edit::OffsetFace {
                    face: positive_x(&before),
                    distance_mm: r("1"),
                },
                Default::default(),
                Default::default(),
                &mut Decider::default(),
            )
            .unwrap();
        assert_eq!(max_x(&before), "2");
        assert_eq!(max_x(&after), "3");
        assert_eq!(after.source_faces(), before.faces());
        assert_eq!(after.source_sha256(), before.source_sha256());
        assert!(before.history().is_empty());
    });
    assert!(!work.exhausted);
}

#[test]
fn crossing_the_opposite_support_refuses_without_corrupting_the_input() {
    let ((), work) = with_operation_budget(100_000_000, || {
        let before = source();
        let key = positive_x(&before);
        let refusal = before
            .apply(
                Edit::OffsetFace {
                    face: key.clone(),
                    distance_mm: r("-3"),
                },
                Default::default(),
                Default::default(),
                &mut Decider::default(),
            )
            .unwrap_err();
        assert!(matches!(refusal, ImportError::Numerical(r) if r.code == "direct.topology-change"));
        let after = before
            .apply(
                Edit::MoveFace {
                    face: key,
                    translation_mm: [r("1"), r("0"), r("0")],
                },
                Default::default(),
                Default::default(),
                &mut Decider::default(),
            )
            .unwrap();
        assert_eq!(max_x(&before), "2");
        assert_eq!(max_x(&after), "3");
        assert_eq!(before.faces(), before.source_faces());
    });
    assert!(!work.exhausted);
}

#[test]
fn inherited_line_gap_is_bounded_and_reconstructed_before_step_export() {
    let ((), work) = with_operation_budget(100_000_000, || {
        let mut text = box_step(BoxFixture::new(["2", "3", "4"]));
        let line = text
            .lines()
            .find(|line| line.contains("=LINE("))
            .unwrap()
            .to_owned();
        let (key, args) = line.split_once("=LINE(").unwrap();
        let args: Vec<_> = args.strip_suffix(");").unwrap().split(',').collect();
        let origin_key = args[1].trim();
        let origin = text
            .lines()
            .find(|line| line.starts_with(&format!("{origin_key}=")))
            .unwrap();
        let coordinates = origin
            .split_once(",(")
            .unwrap()
            .1
            .strip_suffix("));")
            .unwrap();
        let coordinates: Vec<_> = coordinates.split(',').map(r).collect();
        let next = 1 + text
            .lines()
            .filter_map(|line| {
                line.strip_prefix('#')?
                    .split_once('=')?
                    .0
                    .parse::<u64>()
                    .ok()
            })
            .max()
            .unwrap();
        let noise = [r("0.000001"), r("0.000002"), r("0.000003")];
        let point = format!(
            "#{next}=CARTESIAN_POINT('',({},{},{}));",
            common::dec(&(&coordinates[0] + &noise[0])),
            common::dec(&(&coordinates[1] + &noise[1])),
            common::dec(&(&coordinates[2] + &noise[2]))
        );
        text = text.replace(
            &line,
            &format!("{key}=LINE({},#{next},{});", args[0], args[2]),
        );
        text = text.replace(
            "ENDSEC;\nEND-ISO-10303-21;",
            &format!("{point}\nENDSEC;\nEND-ISO-10303-21;"),
        );
        let vertex_line = text
            .lines()
            .find(|line| line.contains("=CARTESIAN_POINT(") && line.ends_with(",0.0));"))
            .unwrap()
            .to_owned();
        let (prefix, coordinates) = vertex_line.split_once(",(").unwrap();
        let coordinates: Vec<_> = coordinates
            .strip_suffix("));")
            .unwrap()
            .split(',')
            .map(r)
            .collect();
        let replacement = format!(
            "{prefix},({},{},{}));",
            common::dec(&(&coordinates[0] + &noise[0])),
            common::dec(&(&coordinates[1] + &noise[1])),
            common::dec(&(&coordinates[2] + &noise[2]))
        );
        text = text.replace(&vertex_line, &replacement);
        let opened = opened::open_step(
            text.as_bytes(),
            &sha256_hex(text.as_bytes()),
            &StepId::new("line-gap").unwrap(),
            Default::default(),
            &mut Decider::default(),
        )
        .unwrap();
        let before =
            DirectSolid::from_opened(std::sync::Arc::new(opened), 0, &mut Decider::default())
                .unwrap();
        // The first source line lies on x=0; edit x=2 so its noisy carrier
        // remains untouched by the requested support reconstruction.
        let cap = positive_x(&before);
        let after = before
            .apply(
                Edit::OffsetFace {
                    face: cap,
                    distance_mm: r("1"),
                },
                Default::default(),
                Default::default(),
                &mut Decider::default(),
            )
            .unwrap();
        let repairs = &after.history()[0].line_repairs;
        assert!(
            repairs
                .iter()
                .any(|repair| !repair.error_upper_mm.is_zero())
        );
        assert!(
            repairs
                .iter()
                .all(|repair| repair.error_upper_mm <= r("0.01"))
        );
        let vertices = &after.history()[0].vertex_repairs;
        assert!(!vertices.is_empty());
        assert!(
            vertices
                .iter()
                .all(|repair| repair.error_upper_mm <= r("0.01"))
        );
        let opened::BodyView::Numerical(body) = after.body() else {
            panic!("numerical edit required")
        };
        let file =
            catallax_step::numerical::build(body, &Default::default(), &mut Decider::default())
                .unwrap();
        file.check_written(file.bytes(), &mut Decider::default())
            .unwrap();
        let emitted =
            catallax_import::read_step_with_decider(file.bytes(), &Decider::default()).unwrap();
        let highest = emitted.solids[0]
            .faces
            .iter()
            .flat_map(|f| &f.loops)
            .flat_map(|b| &b.edges)
            .flat_map(|e| [&e.start.point[0], &e.end.point[0]])
            .max()
            .unwrap();
        assert_eq!(highest, &r("3"));
        for edge in emitted.solids[0]
            .faces
            .iter()
            .flat_map(|f| &f.loops)
            .flat_map(|b| &b.edges)
        {
            let catallax_import::Curve::Line(origin, direction) = &edge.curve else {
                panic!("line box")
            };
            for vertex in [&edge.start, &edge.end] {
                let delta: [_; 3] = std::array::from_fn(|i| &vertex.point[i] - &origin[i]);
                for i in 0..3 {
                    let j = (i + 1) % 3;
                    assert_eq!(&delta[i] * &direction[j], &delta[j] * &direction[i]);
                }
            }
        }
        assert_eq!(before.source_faces(), after.source_faces());
    });
    assert!(!work.exhausted);
}

fn imported(text: &str) -> DirectSolid {
    let opened = opened::open_step(
        text.as_bytes(),
        &sha256_hex(text.as_bytes()),
        &StepId::new("review-control").unwrap(),
        Default::default(),
        &mut Decider::default(),
    )
    .unwrap();
    DirectSolid::from_opened(std::sync::Arc::new(opened), 0, &mut Decider::default()).unwrap()
}

fn shift_vertex_points(text: &str, delta: [catallax_numbers::Rational; 3]) -> String {
    let points: std::collections::BTreeSet<_> = text
        .lines()
        .filter(|line| line.contains("=VERTEX_POINT("))
        .map(|line| line.rsplit_once('#').unwrap().1.split(')').next().unwrap())
        .collect();
    text.lines()
        .map(|line| {
            let Some((id, _)) = line.strip_prefix('#').and_then(|line| line.split_once('=')) else {
                return line.to_owned();
            };
            if !points.contains(id) {
                return line.to_owned();
            }
            let (prefix, coords) = line.split_once(",(").unwrap();
            let coords: Vec<_> = coords
                .strip_suffix("));")
                .unwrap()
                .split(',')
                .map(r)
                .collect();
            format!(
                "{prefix},({},{},{}));",
                common::dec(&(&coords[0] + &delta[0])),
                common::dec(&(&coords[1] + &delta[1])),
                common::dec(&(&coords[2] + &delta[2]))
            )
        })
        .collect::<Vec<_>>()
        .join("\n")
}

#[test]
fn cylinder_resize_recomputes_noisy_radial_and_axial_endpoints() {
    use catallax_import::direct::Construction;
    let ((), work) = with_operation_budget(100_000_000, || {
        for tangent in ["0", "0.0003"] {
            let mut soup = common::Soup::new();
            soup.cylinder(["0", "0", "0"], 2, "4", "1", common::Caps::Both);
            let noisy = shift_vertex_points(&soup.finish(), [r("0.001"), r(tangent), r("0.0005")]);
            let before = imported(&noisy);
            assert!(matches!(before.body(), opened::BodyView::Numerical(_)));
            let wall = before
                .faces()
                .iter()
                .find(|face| matches!(face.surface, Surface::Cylinder(..)))
                .unwrap();
            let old_vertex = &wall.loops[0].edges[0].start.point;
            assert_ne!(
                &old_vertex[0] * &old_vertex[0] + &old_vertex[1] * &old_vertex[1],
                r("1")
            );
            let Surface::Cylinder(frame, _) = &wall.surface else {
                unreachable!()
            };
            let key = wall.name.clone();
            let after = before
                .apply(
                    Edit::ReplaceFace {
                        face: key.clone(),
                        surface: Box::new(Surface::Cylinder(frame.clone(), r("2"))),
                    },
                    Default::default(),
                    Default::default(),
                    &mut Decider::default(),
                )
                .unwrap();
            let wall = after.faces().iter().find(|face| face.name == key).unwrap();
            for edge in wall.loops.iter().flat_map(|bound| &bound.edges) {
                for vertex in [&edge.start, &edge.end] {
                    assert!(vertex.point[2].is_zero() || vertex.point[2] == r("4"));
                    let squared =
                        &vertex.point[0] * &vertex.point[0] + &vertex.point[1] * &vertex.point[1];
                    if tangent == "0" {
                        assert_eq!(squared, r("4"));
                    } else {
                        assert!((squared - r("4")).abs() < r("0.000000001"));
                    }
                }
            }
            if tangent == "0" {
                assert_eq!(after.history()[0].construction, Construction::Rational);
            } else {
                assert!(matches!(&after.history()[0].construction,
                    Construction::Numerical { offset_error_upper_mm, intersection_error_upper_mm }
                    if offset_error_upper_mm.is_zero() && intersection_error_upper_mm>&r("0")
                        && intersection_error_upper_mm<=&r("0.000000001")));
            }
            let opened::BodyView::Numerical(body) = after.body() else {
                panic!("numerical edit required")
            };
            let output =
                catallax_step::numerical::build(body, &Default::default(), &mut Decider::default())
                    .unwrap();
            output
                .check_written(output.bytes(), &mut Decider::default())
                .unwrap();
            assert_eq!(before.source_faces(), after.source_faces());
        }
    });
    assert!(!work.exhausted);
}

/// A 40 x 30 x 10 box with a boss on its top. The boss's east wall leans, a
/// three-sided facet cuts its south-west top corner and a chamfer runs along
/// its north top edge. Every corner has three faces.
fn box_with_boss() -> String {
    let mut faces: Vec<Vec<common::Ring>> = common::box_rings(["0", "0", "0"], ["40", "30", "10"])
        .into_iter()
        .take(5)
        .map(|ring| vec![ring])
        .collect();
    faces.push(vec![
        vec![
            ["0", "0", "10"],
            ["40", "0", "10"],
            ["40", "30", "10"],
            ["0", "30", "10"],
        ],
        vec![
            ["10", "10", "10"],
            ["10", "20", "10"],
            ["33", "20", "10"],
            ["33", "10", "10"],
        ],
    ]);
    for ring in [
        // top, z = 16
        vec![
            ["12", "10", "16"],
            ["30", "10", "16"],
            ["30", "18", "16"],
            ["10", "18", "16"],
            ["10", "12", "16"],
        ],
        // corner facet, -x - y + z = -6
        vec![["12", "10", "16"], ["10", "12", "16"], ["10", "10", "14"]],
        // west wall, x = 10
        vec![
            ["10", "10", "10"],
            ["10", "10", "14"],
            ["10", "12", "16"],
            ["10", "18", "16"],
            ["10", "20", "14"],
            ["10", "20", "10"],
        ],
        // south wall, y = 10
        vec![
            ["10", "10", "10"],
            ["33", "10", "10"],
            ["30", "10", "16"],
            ["12", "10", "16"],
            ["10", "10", "14"],
        ],
        // leaning east wall, 2x + z = 76
        vec![
            ["33", "10", "10"],
            ["33", "20", "10"],
            ["31", "20", "14"],
            ["30", "18", "16"],
            ["30", "10", "16"],
        ],
        // north wall, y = 20
        vec![
            ["10", "20", "10"],
            ["10", "20", "14"],
            ["31", "20", "14"],
            ["33", "20", "10"],
        ],
        // chamfer, y + z = 34
        vec![
            ["10", "18", "16"],
            ["30", "18", "16"],
            ["31", "20", "14"],
            ["10", "20", "14"],
        ],
    ] {
        faces.push(vec![ring]);
    }
    common::polyhedra_with_holes_step(&[faces])
}

/// A 40 x 30 x 10 box with a drafted boss whose four walls lean in at 45
/// degrees from a 20 x 8 footprint to a 16 x 4 top at height 12.
fn box_with_drafted_boss() -> String {
    let mut faces: Vec<Vec<common::Ring>> = common::box_rings(["0", "0", "0"], ["40", "30", "10"])
        .into_iter()
        .take(5)
        .map(|ring| vec![ring])
        .collect();
    faces.push(vec![
        vec![
            ["0", "0", "10"],
            ["40", "0", "10"],
            ["40", "30", "10"],
            ["0", "30", "10"],
        ],
        vec![
            ["10", "10", "10"],
            ["10", "18", "10"],
            ["30", "18", "10"],
            ["30", "10", "10"],
        ],
    ]);
    for ring in [
        vec![
            ["12", "12", "12"],
            ["28", "12", "12"],
            ["28", "16", "12"],
            ["12", "16", "12"],
        ],
        vec![
            ["10", "10", "10"],
            ["30", "10", "10"],
            ["28", "12", "12"],
            ["12", "12", "12"],
        ],
        vec![
            ["10", "18", "10"],
            ["12", "16", "12"],
            ["28", "16", "12"],
            ["30", "18", "10"],
        ],
        vec![
            ["10", "10", "10"],
            ["12", "12", "12"],
            ["12", "16", "12"],
            ["10", "18", "10"],
        ],
        vec![
            ["30", "10", "10"],
            ["30", "18", "10"],
            ["28", "16", "12"],
            ["28", "12", "12"],
        ],
    ] {
        faces.push(vec![ring]);
    }
    common::polyhedra_with_holes_step(&[faces])
}

/// The key of the planar face with this outward normal through this point.
fn planar_face(solid: &DirectSolid, normal: [&str; 3], point: [&str; 3]) -> String {
    let (normal, point) = (normal.map(r), point.map(r));
    let found: Vec<_> = solid
        .faces()
        .iter()
        .filter(|face| {
            let Surface::Plane(plane) = &face.surface else {
                return false;
            };
            let axis: [_; 3] = std::array::from_fn(|i| {
                if face.same_sense {
                    plane.axis[i].clone()
                } else {
                    -&plane.axis[i]
                }
            });
            let along = (0..3)
                .map(|i| &axis[i] * &normal[i])
                .fold(r("0"), |s, v| s + v);
            let across = (0..3).all(|i| {
                let j = (i + 1) % 3;
                &axis[i] * &normal[j] == &axis[j] * &normal[i]
            });
            let off = (0..3)
                .map(|i| &(&point[i] - &plane.origin[i]) * &plane.axis[i])
                .fold(r("0"), |s, v| s + v);
            across && along > r("0") && off.is_zero()
        })
        .map(|face| face.name.clone())
        .collect();
    assert_eq!(found.len(), 1, "{normal:?} through {point:?}");
    found[0].clone()
}

fn corners(solid: &DirectSolid) -> std::collections::BTreeSet<[catallax_numbers::Rational; 3]> {
    solid
        .faces()
        .iter()
        .flat_map(|face| &face.loops)
        .flat_map(|bound| &bound.edges)
        .flat_map(|edge| [edge.start.point.clone(), edge.end.point.clone()])
        .collect()
}

fn delete(solid: &DirectSolid, face: &str) -> DirectSolid {
    let after = solid
        .apply(
            Edit::DeleteFace {
                face: face.to_owned(),
            },
            Default::default(),
            Default::default(),
            &mut Decider::default(),
        )
        .unwrap();
    let opened::BodyView::Numerical(body) = after.body() else {
        panic!("numerical edit required")
    };
    let output =
        catallax_step::numerical::build(body, &Default::default(), &mut Decider::default())
            .unwrap();
    output
        .check_written(output.bytes(), &mut Decider::default())
        .unwrap();
    after
}

#[test]
fn deleting_a_boss_face_extends_its_planar_neighbours_to_meet() {
    use catallax_import::direct::Construction;
    let ((), work) = with_operation_budget(100_000_000, || {
        let before = imported(&box_with_boss());
        let top = planar_face(&before, ["0", "0", "1"], ["20", "15", "16"]);
        let facet = planar_face(&before, ["-1", "-1", "1"], ["10", "10", "14"]);
        let west = planar_face(&before, ["-1", "0", "0"], ["10", "15", "12"]);
        let south = planar_face(&before, ["0", "-1", "0"], ["20", "10", "12"]);
        let east = planar_face(&before, ["2", "0", "1"], ["33", "15", "10"]);
        let north = planar_face(&before, ["0", "1", "0"], ["20", "20", "12"]);
        let chamfer = planar_face(&before, ["0", "1", "1"], ["20", "19", "15"]);
        let point = |p: [&str; 3]| p.map(r);
        let sorted = |mut keys: Vec<String>| {
            keys.sort();
            keys
        };

        // Three neighbours of the facet meet at the boss's sharp corner.
        let cornered = delete(&before, &facet);
        let record = &cornered.history()[0];
        assert_eq!(record.construction, Construction::Rational);
        assert_eq!(record.deleted_faces, std::slice::from_ref(&facet));
        assert_eq!(
            sorted(record.modified_faces.clone()),
            sorted(vec![top.clone(), west.clone(), south.clone()])
        );
        let points = corners(&cornered);
        assert!(points.contains(&point(["10", "10", "16"])));
        for gone in [["12", "10", "16"], ["10", "12", "16"], ["10", "10", "14"]] {
            assert!(!points.contains(&point(gone)), "{gone:?}");
        }
        assert_eq!(cornered.faces().len() + 1, before.faces().len());

        // The chamfer ends on the west wall and the leaning east wall, which are
        // not parallel: the top and north wall still extend to one sharp edge.
        for source in [&before, &cornered] {
            let sharp = delete(source, &chamfer);
            let record = sharp.history().last().unwrap();
            assert_eq!(record.construction, Construction::Rational);
            assert_eq!(record.deleted_faces, std::slice::from_ref(&chamfer));
            assert_eq!(
                sorted(record.modified_faces.clone()),
                sorted(vec![top.clone(), north.clone(), west.clone(), east.clone()])
            );
            let points = corners(&sharp);
            assert!(points.contains(&point(["10", "20", "16"])));
            assert!(points.contains(&point(["30", "20", "16"])));
            for gone in [
                ["10", "18", "16"],
                ["30", "18", "16"],
                ["31", "20", "14"],
                ["10", "20", "14"],
            ] {
                assert!(!points.contains(&point(gone)), "{gone:?}");
            }
            assert_eq!(sharp.faces().len() + 1, source.faces().len());
            assert_eq!(sharp.source_faces(), before.source_faces());
        }
        assert_eq!(before.faces(), before.source_faces());

        // Deleting the drafted boss's top lets its four walls close into a ridge.
        // Both side and end assignments meet at points; only the long walls'
        // ridge runs the way their old top edges ran.
        let drafted = imported(&box_with_drafted_boss());
        let top = planar_face(&drafted, ["0", "0", "1"], ["20", "14", "12"]);
        let walls = [
            planar_face(&drafted, ["0", "-1", "1"], ["20", "10", "10"]),
            planar_face(&drafted, ["0", "1", "1"], ["20", "18", "10"]),
            planar_face(&drafted, ["-1", "0", "1"], ["10", "14", "10"]),
            planar_face(&drafted, ["1", "0", "1"], ["30", "14", "10"]),
        ];
        let ridged = delete(&drafted, &top);
        let record = &ridged.history()[0];
        assert_eq!(record.deleted_faces, std::slice::from_ref(&top));
        assert_eq!(
            sorted(record.modified_faces.clone()),
            sorted(walls.to_vec())
        );
        let points = corners(&ridged);
        assert!(points.contains(&point(["14", "14", "14"])));
        assert!(points.contains(&point(["26", "14", "14"])));
        assert!(!points.iter().any(|p| p[2] == r("12")));
    });
    assert!(!work.exhausted);
}
