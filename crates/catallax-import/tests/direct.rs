//! Material endpoints, source units and transactional refusal at a crossed face.
mod common;
use catallax_import::tolerant::edit::write_fitted;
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
    let bytes = if let Some(fitted) = solid.admission() {
        let body = fitted.body();
        let (name, within) = (fitted.name(), &body.options.tolerance_mm);
        let file = write_fitted(&body.model, body.body, name, within, &mut dec).unwrap();
        // The solid keeps the name that it has in its source.
        let bare = name.trim_start_matches('#');
        assert!(!bare.is_empty() && name == solid.source_body_name());
        let text = String::from_utf8_lossy(&file.bytes);
        assert!(
            text.contains(&format!("MANIFOLD_SOLID_BREP('{name}'")),
            "{name}"
        );
        file.bytes
    } else if let Some(stated) = solid.stated() {
        stated.bytes.clone()
    } else {
        let (opened, index) = solid.opened();
        let (model, body) = opened.exact(index).expect("an exact body");
        let mut bytes = Vec::new();
        catallax_step::write_step(model, &[body], &Default::default(), &mut dec, &mut bytes)
            .unwrap();
        bytes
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
        let ImportError::Numerical(refusal) = refusal else {
            panic!("{refusal:?}");
        };
        assert_eq!(refusal.code, "direct.move-face");
        assert!(
            refusal.detail.contains("it can move in by 1.9"),
            "{refusal:?}"
        );
        let after = before
            .apply(
                Edit::MoveFace {
                    face: key,
                    translation_mm: [r("1"), r("0"), r("0")],
                    turn: None,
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
        // The corner is off its flats, and opening puts it where they meet.
        assert!(opened.bodies()[0].changes().iter().any(|change| matches!(
            change,
            catallax_import::tolerant::Change::CornerPlaced { .. }
        )));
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
        assert!(after.history()[0].vertex_repairs.is_empty());
        let body = after.admission().expect("an edited solid is fitted").body();
        let file = write_fitted(
            &body.model,
            body.body,
            "",
            &body.options.tolerance_mm,
            &mut Decider::default(),
        )
        .unwrap();
        let emitted =
            catallax_import::read_step_with_decider(&file.bytes, &Decider::default()).unwrap();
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
            let (opened, index) = before.opened();
            assert!(opened.exact(index).is_none() && opened.gaps(index).is_some());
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
            let body = after.admission().expect("an edited solid is fitted").body();
            write_fitted(
                &body.model,
                body.body,
                "",
                &body.options.tolerance_mm,
                &mut Decider::default(),
            )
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
    edited(
        solid,
        Edit::DeleteFace {
            face: face.to_owned(),
        },
    )
}

/// Applies an edit and checks that the result writes a valid STEP file.
fn edited(solid: &DirectSolid, edit: Edit) -> DirectSolid {
    let after = solid
        .apply(
            edit,
            Default::default(),
            Default::default(),
            &mut Decider::default(),
        )
        .unwrap();
    let body = after.admission().expect("an edited solid is fitted").body();
    write_fitted(
        &body.model,
        body.body,
        "",
        &body.options.tolerance_mm,
        &mut Decider::default(),
    )
    .unwrap();
    after
}

/// Catallax's own exporter, like any STEP writer may, marks no bound as
/// `FACE_OUTER_BOUND`. The same parts written with plain `FACE_BOUND`s, the
/// outer bound first, take the same edits.
#[test]
fn plain_face_bounds_take_the_same_edits() {
    let plain = |text: String| text.replace("FACE_OUTER_BOUND", "FACE_BOUND");
    let ((), work) = with_operation_budget(100_000_000, || {
        let block = plain(box_step(BoxFixture::new(["2", "3", "4"])));
        assert!(!block.contains("FACE_OUTER_BOUND"));
        let before = imported(&block);
        for edit in [
            Edit::OffsetFace {
                face: positive_x(&before),
                distance_mm: r("1"),
            },
            Edit::MoveFace {
                face: positive_x(&before),
                translation_mm: [r("1"), r("0"), r("0")],
                turn: None,
            },
        ] {
            let after = before
                .apply(
                    edit,
                    Default::default(),
                    Default::default(),
                    &mut Decider::default(),
                )
                .unwrap();
            assert_eq!(max_x(&after), "3");
        }

        // The boss sits in a hole of the block's top face: that face's outer
        // bound is the one that encloses the larger area.
        let boss = imported(&plain(box_with_boss()));
        let facet = planar_face(&boss, ["-1", "-1", "1"], ["10", "10", "14"]);
        let cornered = delete(&boss, &facet);
        assert!(corners(&cornered).contains(&["10", "10", "16"].map(r)));
        assert_eq!(cornered.faces().len() + 1, boss.faces().len());
        let chamfer = planar_face(&boss, ["0", "1", "1"], ["20", "19", "15"]);
        let sharp = delete(&boss, &chamfer);
        assert!(corners(&sharp).contains(&["10", "20", "16"].map(r)));
    });
    assert!(!work.exhausted);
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

/// The agreed move-face case `transform-face-tilt`: the top of a 10 mm cube
/// turns 45 degrees about the x line at y = 0, z = 10, then rises 2 mm. Its four
/// walls stay, and the roof becomes z = 12 + y. A 30 degree turn has no rational
/// plane, so the roof is rounded within a stated bound.
#[test]
fn turning_a_face_tilts_it_between_its_planar_neighbours() {
    use catallax_import::direct::{Construction, Turn};
    let ((), work) = with_operation_budget(100_000_000, || {
        let cube = imported(&common::polyhedra_step(&[common::box_rings(
            ["0", "0", "0"],
            ["10", "10", "10"],
        )]));
        let top = planar_face(&cube, ["0", "0", "1"], ["5", "5", "10"]);
        let turn = |angle: &str| Edit::MoveFace {
            face: top.clone(),
            translation_mm: ["0", "0", "2"].map(r),
            turn: Some(Box::new(Turn {
                origin_mm: ["0", "0", "10"].map(r),
                axis: ["1", "0", "0"].map(r),
                angle_degrees: r(angle),
            })),
        };

        let tilted = edited(&cube, turn("45"));
        let record = &tilted.history()[0];
        assert_eq!(record.construction, Construction::Rational);
        assert_eq!(record.modified_faces.len(), 5);
        assert_eq!(tilted.faces().len(), 6);
        let expected: std::collections::BTreeSet<_> = [
            ["0", "0", "0"],
            ["10", "0", "0"],
            ["10", "10", "0"],
            ["0", "10", "0"],
            ["0", "0", "12"],
            ["10", "0", "12"],
            ["10", "10", "22"],
            ["0", "10", "22"],
        ]
        .map(|p| p.map(r))
        .into_iter()
        .collect();
        assert_eq!(corners(&tilted), expected);

        let steep = edited(&cube, turn("30"));
        let Construction::Numerical {
            offset_error_upper_mm,
            intersection_error_upper_mm,
        } = &steep.history()[0].construction
        else {
            panic!("a 30 degree turn has no rational plane")
        };
        assert!(intersection_error_upper_mm.is_zero());
        assert!(!offset_error_upper_mm.is_zero());
        assert!(offset_error_upper_mm < &r("0.000000001"));
        // The roof rises by tan 30 degrees per millimetre of y.
        let slope = r("0.57735026918962576451");
        let roof: Vec<_> = corners(&steep)
            .into_iter()
            .filter(|p| p[2] > r("10"))
            .collect();
        assert_eq!(roof.len(), 4);
        for p in roof {
            let error = &p[2] - &(r("12") + &p[1] * &slope);
            assert!(error.abs() < r("0.000000001"), "{p:?}");
        }

        // 20 degrees is built at a rational turn just past it. The record
        // states the difference, which over this face is a few 1e-17 mm.
        for angle in ["1", "20"] {
            let near = edited(&cube, turn(angle));
            let Construction::Numerical {
                offset_error_upper_mm,
                intersection_error_upper_mm,
            } = &near.history()[0].construction
            else {
                panic!("a face not at {angle} degrees is recorded as exact")
            };
            assert!(intersection_error_upper_mm.is_zero());
            assert!(offset_error_upper_mm > &r("0"));
            assert!(offset_error_upper_mm < &r("0.000000000000001"));
        }
    });
    assert!(!work.exhausted);
}

/// The agreed case `5182-delete-chamfered-hole-of-block`: a 40 x 40 x 20 block
/// with a 6 mm through hole whose top mouth has a 1 mm chamfer. Picking the
/// chamfer removes the whole hole, and the block's top and bottom close.
#[test]
fn deleting_a_chamfered_hole_closes_the_block() {
    let ((), work) =
        with_operation_budget(100_000_000, || {
            let centre = |z: &str| ["20", "20", z].map(r);
            let mut holes = std::collections::BTreeMap::new();
            holes.insert(4, vec![(centre("0"), 2, 0, r("3"), true)]);
            holes.insert(5, vec![(centre("20"), 2, 0, r("4"), false)]);
            let mut soup = common::Soup::new();
            soup.box_with_holes(["0", "0", "0"], ["40", "40", "20"], &holes);
            soup.hole_wall(["20", "20", "0"], 2, "19", "3");
            soup.hole_cone(["20", "20", "19"], 2, "1", ["3", "4"], "45.", true);
            let before = imported(&common::in_degrees(&soup.finish()));
            let chamfer = before
                .faces()
                .iter()
                .find(|face| matches!(face.surface, Surface::Cone45(..) | Surface::Cone(..)))
                .unwrap()
                .name
                .clone();
            let after = edited(
                &before,
                Edit::DeleteHole {
                    face: chamfer.clone(),
                },
            );
            let record = &after.history()[0];
            assert_eq!(record.deleted_faces.len(), 2);
            assert!(record.deleted_faces.contains(&chamfer));
            assert_eq!(after.faces().len(), 6);
            assert!(after.faces().iter().all(|face| {
                matches!(face.surface, Surface::Plane(_)) && face.loops.len() == 1
            }));
        });
    assert!(!work.exhausted);
}

/// The same block, but the countersink's small rim, the loop it shares with
/// the cylinder, is a FACE_BOUND. Picking the cylinder gives main's answer:
/// its two mouths are complete inner loops, so only the cylinder goes, and the
/// countersink left with one rim refuses admission.
#[test]
fn deleting_the_wall_under_an_inner_bound_countersink_keeps_mains_answer() {
    let ((), work) = with_operation_budget(100_000_000, || {
        let centre = |z: &str| ["20", "20", z].map(r);
        let mut holes = std::collections::BTreeMap::new();
        holes.insert(4, vec![(centre("0"), 2, 0, r("3"), true)]);
        holes.insert(5, vec![(centre("20"), 2, 0, r("4"), false)]);
        let mut soup = common::Soup::new();
        soup.box_with_holes(["0", "0", "0"], ["40", "40", "20"], &holes);
        soup.hole_wall(["20", "20", "0"], 2, "19", "3");
        soup.hole_cone(["20", "20", "19"], 2, "1", ["3", "4"], "45.", false);
        let before = imported(&common::in_degrees(&soup.finish()));
        let wall = before
            .faces()
            .iter()
            .find(|face| matches!(face.surface, Surface::Cylinder(..)))
            .unwrap()
            .name
            .clone();
        let refusal = before
            .apply(
                Edit::DeleteHole { face: wall },
                Default::default(),
                Default::default(),
                &mut Decider::default(),
            )
            .unwrap_err();
        assert!(
            matches!(&refusal, ImportError::Numerical(r) if r.code == "import.numerical-unsupported-family"),
            "{refusal:?}"
        );
    });
    assert!(!work.exhausted);
}

fn strs(p: &[String; 3]) -> [&str; 3] {
    p.each_ref().map(String::as_str)
}

/// A block from the origin to `size` whose four top edges have rounds of
/// `radius` and whose vertical edges are sharp. The rounds meet in elliptical
/// mitres at the corners. Coordinates are decimal text.
fn block_with_rounded_top(size: [&str; 3], radius: &str) -> String {
    let (size, rad) = (size.map(r), r(radius));
    let text = |q: catallax_numbers::Rational| common::dec(&q);
    let x = [r("0"), size[0].clone()];
    let y = [r("0"), size[1].clone()];
    let inner_x = [rad.clone(), &size[0] - &rad];
    let inner_y = [rad.clone(), &size[1] - &rad];
    let shoulder = &size[2] - &rad;
    // Where a round leaves its side wall, where it meets the top, and the base.
    let low = |i: usize, j: usize| [&x[i], &y[j], &shoulder].map(|q| text(q.clone()));
    let high = |i: usize, j: usize| [&inner_x[i], &inner_y[j], &size[2]].map(|q| text(q.clone()));
    let base = |i: usize, j: usize| [text(x[i].clone()), text(y[j].clone()), text(r("0"))];
    let mut soup = common::Soup::new();
    let corners = [(0, 0), (1, 0), (1, 1), (0, 1)];
    let ring = |points: Vec<[String; 3]>| -> Vec<[catallax_numbers::Rational; 3]> {
        points.iter().map(|p| p.each_ref().map(|v| r(v))).collect()
    };
    let bottom = ring(corners.iter().rev().map(|&(i, j)| base(i, j)).collect());
    soup.plane_face(&bottom, &[], 2, false, &bottom[0]);
    let top = ring(corners.iter().map(|&(i, j)| high(i, j)).collect());
    soup.plane_face(&top, &[], 2, true, &top[0]);
    // The walls y = 0, x = max, y = max and x = 0, each seen from outside.
    for k in 0..4 {
        let (a, b) = (corners[k], corners[(k + 1) % 4]);
        let wall = ring(vec![
            base(a.0, a.1),
            base(b.0, b.1),
            low(b.0, b.1),
            low(a.0, a.1),
        ]);
        let (axis, outward) = [(1, false), (0, true), (1, true), (0, false)][k];
        soup.plane_face(&wall, &[], axis, outward, &wall[0]);
    }
    // Each mitre runs from the wall's top edge, at parameter zero, to the top.
    let major = text(&rad * &r("1.41421356237309504880"));
    let mitres: Vec<u64> = corners
        .iter()
        .map(|&(i, j)| {
            let (sx, sy) = (["-1", "1"][i], ["-1", "1"][j]);
            let centre = [&inner_x[i], &inner_y[j], &shoulder].map(|q| text(q.clone()));
            // Across the mitre plane: (sy, -sx, 0), so that normal cross
            // reference points up.
            let normal = [sy, ["1", "-1"][i], "0"];
            soup.ellipse_edge(
                strs(&centre),
                normal,
                [sx, sy, "0"],
                [&major, radius],
                [strs(&low(i, j)), strs(&high(i, j))],
            )
        })
        .collect();
    let rounds = [
        (
            [text(r("0")), text(inner_y[0].clone())],
            ["1", "0", "0"],
            ["0", "-1", "0"],
        ),
        (
            [text(inner_x[1].clone()), text(r("0"))],
            ["0", "1", "0"],
            ["1", "0", "0"],
        ),
        (
            [text(r("0")), text(inner_y[1].clone())],
            ["1", "0", "0"],
            ["0", "1", "0"],
        ),
        (
            [text(inner_x[0].clone()), text(r("0"))],
            ["0", "1", "0"],
            ["-1", "0", "0"],
        ),
    ];
    let shoulder_text = text(shoulder.clone());
    for k in 0..4 {
        let (a, b) = (corners[k], corners[(k + 1) % 4]);
        let ([u, v], axis, reference) = &rounds[k];
        let origin = [u.as_str(), v.as_str(), shoulder_text.as_str()];
        let surface = soup.cylinder_surface(origin, *axis, *reference, radius);
        let uses = [
            soup.line_use(strs(&low(a.0, a.1)), strs(&low(b.0, b.1))),
            (mitres[(k + 1) % 4], true),
            soup.line_use(strs(&high(b.0, b.1)), strs(&high(a.0, a.1))),
            (mitres[k], false),
        ];
        soup.face(&uses, surface, true);
    }
    soup.finish()
}

/// The agreed case `5368-delete-rounds-of-block-top-edges`: a 35 x 25 x 25
/// block whose four top edges have r2 rounds and whose vertical edges are
/// sharp. Deleting one round deletes all four.
#[test]
fn deleting_a_round_removes_its_chain_and_restores_the_sharp_block() {
    use catallax_import::direct::Construction;
    let ((), work) = with_operation_budget(100_000_000, || {
        let before = imported(&block_with_rounded_top(["35", "25", "25"], "2"));
        let rounds: Vec<_> = before
            .faces()
            .iter()
            .filter(|face| matches!(face.surface, Surface::Cylinder(..)))
            .map(|face| face.name.clone())
            .collect();
        assert_eq!(rounds.len(), 4);
        let after = edited(
            &before,
            Edit::DeleteFillet {
                face: rounds[0].clone(),
            },
        );
        let record = &after.history()[0];
        assert_eq!(record.construction, Construction::Rational);
        let mut deleted = record.deleted_faces.clone();
        deleted.sort();
        let mut expected = rounds.clone();
        expected.sort();
        assert_eq!(deleted, expected);
        assert_eq!(record.modified_faces.len(), 5);
        assert_eq!(after.faces().len(), 6);
        let points: Vec<_> = corners(&after).into_iter().collect();
        let block: std::collections::BTreeSet<_> = ["0", "35"]
            .iter()
            .flat_map(|x| ["0", "25"].map(|y| (x, y)))
            .flat_map(|(x, y)| ["0", "25"].map(|z| [*x, y, z].map(r)))
            .collect();
        assert_eq!(
            points
                .into_iter()
                .collect::<std::collections::BTreeSet<_>>(),
            block
        );
    });
    assert!(!work.exhausted);
}

/// The agreed case `14412-offset-face-cone-cap-grows`: an r10 circle extruded
/// 30 mm with a 10 degree outward taper, whose top moves out 2 mm. The cone's
/// rims fix its generators, so the top's rim slides along them exactly.
#[test]
fn offsetting_a_cap_slides_its_rim_along_the_cone() {
    use catallax_import::{Curve, direct::Construction};
    let ((), work) = with_operation_budget(100_000_000, || {
        let mut soup = common::Soup::new();
        soup.cone(
            ["0", "0", "0"],
            "10",
            "10.",
            Ok(("30", "15.289809421253949")),
        );
        let before = imported(&common::in_degrees(&soup.finish()));
        let top = planar_face(&before, ["0", "0", "1"], ["0", "0", "30"]);
        let after = edited(
            &before,
            Edit::OffsetFace {
                face: top.clone(),
                distance_mm: r("2"),
            },
        );
        assert_eq!(after.history()[0].construction, Construction::Rational);
        let face = after.faces().iter().find(|f| f.name == top).unwrap();
        let Curve::Circle(frame, radius) = &face.loops[0].edges[0].curve else {
            panic!("the top's rim stays a circle")
        };
        assert_eq!(frame.origin, ["0", "0", "32"].map(r));
        let slope = (r("15.289809421253949") - r("10")) / r("30");
        assert_eq!(radius, &(r("10") + &slope * &r("32")));
    });
    assert!(!work.exhausted);
}

/// A 40 x 30 x 10 block with one r3 round along its top edge at y = 0. The
/// round ends in circular arcs on the end walls x = 0 and x = 40.
fn block_with_one_round() -> String {
    let mut soup = common::Soup::new();
    let ring = |points: &[[&str; 3]]| -> Vec<[catallax_numbers::Rational; 3]> {
        points.iter().map(|p| p.map(r)).collect()
    };
    let flat = |soup: &mut common::Soup, points: &[[&str; 3]], axis: usize, outward: bool| {
        let points = ring(points);
        soup.plane_face(&points, &[], axis, outward, &points[0]);
    };
    flat(
        &mut soup,
        &[
            ["0", "0", "0"],
            ["0", "30", "0"],
            ["40", "30", "0"],
            ["40", "0", "0"],
        ],
        2,
        false,
    );
    flat(
        &mut soup,
        &[
            ["0", "3", "10"],
            ["40", "3", "10"],
            ["40", "30", "10"],
            ["0", "30", "10"],
        ],
        2,
        true,
    );
    flat(
        &mut soup,
        &[
            ["0", "0", "0"],
            ["40", "0", "0"],
            ["40", "0", "7"],
            ["0", "0", "7"],
        ],
        1,
        false,
    );
    flat(
        &mut soup,
        &[
            ["40", "30", "0"],
            ["0", "30", "0"],
            ["0", "30", "10"],
            ["40", "30", "10"],
        ],
        1,
        true,
    );
    // Each end arc runs from the wall at y = 0, at parameter zero, to the top.
    let arcs = ["0", "40"].map(|x| {
        soup.arc_edge(
            [x, "3", "7"],
            ["-1", "0", "0"],
            ["0", "-1", "0"],
            "3",
            [[x, "0", "7"], [x, "3", "10"]],
        )
    });
    for (x, outward, k) in [("0", false, 0), ("40", true, 1)] {
        let low = [x, "0", "7"];
        let corners = [
            [x, "0", "0"],
            [x, "30", "0"],
            [x, "30", "10"],
            [x, "3", "10"],
        ];
        let mut uses = Vec::new();
        if outward {
            // Seen from +x: y = 0 on the left.
            uses.push(soup.line_use(corners[0], corners[1]));
            uses.push(soup.line_use(corners[1], corners[2]));
            uses.push(soup.line_use(corners[2], corners[3]));
            uses.push((arcs[k], false));
            uses.push(soup.line_use(low, corners[0]));
        } else {
            uses.push(soup.line_use(corners[1], corners[0]));
            uses.push(soup.line_use(corners[0], low));
            uses.push((arcs[k], true));
            uses.push(soup.line_use(corners[3], corners[2]));
            uses.push(soup.line_use(corners[2], corners[1]));
        }
        let plane = soup.plane_surface([x, "0", "0"], ["1", "0", "0"], ["0", "1", "0"]);
        soup.face(&uses, plane, outward);
    }
    let round = soup.cylinder_surface(["0", "3", "7"], ["1", "0", "0"], ["0", "-1", "0"], "3");
    let uses = [
        soup.line_use(["0", "0", "7"], ["40", "0", "7"]),
        (arcs[1], true),
        soup.line_use(["40", "3", "10"], ["0", "3", "10"]),
        (arcs[0], false),
    ];
    soup.face(&uses, round, true);
    soup.finish()
}

/// The agreed case `4492-offset-top-face-of-block-with-rounded-top-edges`
/// offsets a block's top 19 mm up past its rounds. A round cannot extend to
/// meet a plane 19 mm higher, so it rides up with the top and the walls grow
/// under it. Here the block has one round, whose ends are circular arcs.
#[test]
fn offsetting_a_face_carries_its_round_with_it() {
    use catallax_import::direct::Construction;
    let ((), work) = with_operation_budget(100_000_000, || {
        let before = imported(&block_with_one_round());
        let top = planar_face(&before, ["0", "0", "1"], ["20", "15", "10"]);
        let after = edited(
            &before,
            Edit::OffsetFace {
                face: top.clone(),
                distance_mm: r("19"),
            },
        );
        let record = &after.history()[0];
        assert_eq!(record.construction, Construction::Rational);
        assert!(record.deleted_faces.is_empty());
        // The top, its round and the four walls change; the bottom stays.
        assert_eq!(record.modified_faces.len(), 6);
        let heights: std::collections::BTreeSet<_> =
            corners(&after).into_iter().map(|p| p[2].clone()).collect();
        assert_eq!(heights, ["0", "26", "29"].map(r).into_iter().collect());
        let round = after
            .faces()
            .iter()
            .find(|f| matches!(f.surface, Surface::Cylinder(..)))
            .unwrap();
        assert!(matches!(&round.surface, Surface::Cylinder(frame, radius)
            if frame.origin == ["0", "3", "26"].map(r) && radius == &r("3")));
    });
    assert!(!work.exhausted);
}

/// The agreed case `3468-offset-face-boss-wall-next-to-fillet`: a 60 x 40 x 10
/// box with an r10 boss whose base has an r2 fillet. Offsetting the boss wall
/// out 1 mm grows the boss to r11, and the fillet follows: its torus keeps its
/// tube and its rim on the box's top grows from r12 to r13.
#[test]
fn offsetting_a_boss_wall_grows_its_base_fillet() {
    use catallax_import::{Curve, direct::Construction};
    let ((), work) = with_operation_budget(100_000_000, || {
        let mut holes = std::collections::BTreeMap::new();
        holes.insert(5, vec![(["20", "20", "10"].map(r), 2, 0, r("12"), false)]);
        let mut soup = common::Soup::new();
        soup.box_with_holes(["0", "0", "0"], ["60", "40", "10"], &holes);
        soup.base_fillet(["20", "20", "10"], 2, "10", "2");
        soup.cylinder(["20", "20", "12"], 2, "8", "10", common::Caps::TopOnly);
        let before = imported(&soup.finish());
        let wall = before
            .faces()
            .iter()
            .find(|f| matches!(f.surface, Surface::Cylinder(..)))
            .unwrap()
            .name
            .clone();
        let after = edited(
            &before,
            Edit::OffsetFace {
                face: wall,
                distance_mm: r("1"),
            },
        );
        let record = &after.history()[0];
        assert_eq!(record.construction, Construction::Rational);
        // The wall, the fillet, the boss's cap and the box's top change.
        assert_eq!(record.modified_faces.len(), 4);
        assert!(after.faces().iter().any(|f| matches!(&f.surface,
            Surface::Torus(_, major, minor) if major == &r("13") && minor == &r("2"))));
        let mut rims: Vec<_> = after
            .faces()
            .iter()
            .flat_map(|f| &f.loops)
            .flat_map(|b| &b.edges)
            .filter_map(|e| match &e.curve {
                Curve::Circle(frame, radius) => Some((frame.origin[2].clone(), radius.clone())),
                _ => None,
            })
            .collect();
        rims.sort();
        rims.dedup();
        assert_eq!(
            rims,
            [("10", "13"), ("12", "11"), ("20", "11")].map(|(z, radius)| (r(z), r(radius)))
        );
    });
    assert!(!work.exhausted);
}
