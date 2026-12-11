//! Face colours and layers written to STEP come back on the same faces.

use std::collections::{BTreeMap, BTreeSet};

use catallax_import::{read_step, read_step_styles};
use catallax_numbers::{Decider, Rational};
use catallax_shapes::{PointDef, Pose};
use catallax_step::{StepOptions, write_step_styled};
use catallax_topology::{FaceId, FaceStyle, Loop, Model, block};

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
                    panic!("a block vertex is explicit");
                };
                let p = p.as_rational().expect("a rational vertex");
                out.insert([p.x, p.y, p.z]);
            }
        }
    }
    out
}

#[test]
fn step_face_colours_and_layers_round_trip() {
    let mut model = Model::new();
    let r = Rational::from_i64;
    let body = block(&mut model, [r(2), r(3), r(5)], &Pose::identity()).unwrap();
    let faces = model.faces_of_body(body);
    let q = |n: i64, d: i64| Rational::from_ratio(n, d).unwrap();
    let style = |colour: Option<[Rational; 3]>, layer: Option<&str>| FaceStyle {
        colour,
        layer: layer.map(str::to_string),
    };
    let styles = BTreeMap::from([
        (
            faces[0],
            style(Some([q(1, 4), q(1, 2), q(3, 4)]), Some("Holes")),
        ),
        (faces[1], style(Some([q(1, 4), q(1, 2), q(3, 4)]), None)),
        (faces[2], style(None, Some("Holes"))),
        (
            faces[3],
            style(Some([r(1), r(0), r(0)]), Some("Datum faces")),
        ),
    ]);
    let mut bytes = Vec::new();
    write_step_styled(
        &model,
        &[body],
        &StepOptions::default(),
        &styles,
        &mut Decider::default(),
        &mut bytes,
    )
    .unwrap_or_else(|e| panic!("{e:?}"));
    // Each style comes back on the file face with the same corners.
    let read = read_step_styles(&bytes).unwrap();
    let file = read_step(&bytes).unwrap();
    let keys: BTreeMap<BTreeSet<Point>, String> = file
        .named_faces()
        .map(|(_, f)| {
            let points = f
                .loops
                .iter()
                .flat_map(|l| &l.edges)
                .flat_map(|e| [e.start.point.clone(), e.end.point.clone()])
                .collect();
            (points, f.name.clone())
        })
        .collect();
    assert_eq!(keys.len(), faces.len());
    for face in &faces {
        let key = &keys[&corners(&model, *face)];
        assert_eq!(read.get(key), styles.get(face), "{key}");
    }
}
