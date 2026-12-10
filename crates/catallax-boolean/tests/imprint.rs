//! Imprint and split as user operations on exact solids.
mod common;
use common::*;

fn rp(x: i64, y: i64, z: i64) -> RPoint3 {
    RPoint3::new(r(x), r(y), r(z))
}

/// A wire body of straight segments through `corners`, in this model.
fn polyline(m: &mut Model, corners: &[RPoint3]) -> BodyId {
    let mut dec = Decider::default();
    let vertices: Vec<_> = corners
        .iter()
        .map(|corner| {
            let point = m.geom_mut().add_point(PointDef::Explicit(corner.to_real()));
            m.add_vertex(Vertex {
                point,
                tolerance: None,
            })
        })
        .collect();
    let mut coedges = Vec::new();
    for (pair, ends) in corners.windows(2).zip(vertices.windows(2)) {
        let line = Line::new(
            pair[0].to_real(),
            pair[1].minus(&pair[0]).to_real(),
            &mut dec,
        )
        .unwrap();
        let curve = m.geom_mut().add_curve(Curve::Line(line));
        let edge = m.add_edge(Edge {
            curve,
            sense: Sense::Same,
            start: Some(ends[0]),
            end: Some(ends[1]),
            tolerance: None,
        });
        coedges.push(m.add_coedge(Coedge {
            edge,
            sense: Sense::Same,
        }));
    }
    m.add_body(Body {
        kind: BodyKind::Wire,
        lumps: Vec::new(),
        wires: vec![Wire { coedges }],
        marks: MarkLog::new(),
    })
}

fn cube(m: &mut Model) -> BodyId {
    block(m, [r(10), r(10), r(10)], &Pose::identity()).unwrap()
}

#[test]
fn a_segment_across_the_top_of_a_box_splits_that_face_in_two() {
    let mut m = Model::new();
    let target = cube(&mut m);
    let tool = polyline(&mut m, &[rp(3, 0, 10), rp(3, 10, 10)]);
    let before = topology_snapshot(&m, &[target, tool]);
    let mut dec = Decider::default();
    let answer = imprint_body(&mut m, target, tool, &mut dec).unwrap();
    assert!(answer.marks.is_empty(), "{:?}", answer.marks);
    let got = m.counts(answer.body);
    assert_eq!((got.faces, got.edges, got.vertices), (7, 15, 10));
    assert_eq!(check_body(&m, answer.body, &mut dec).unwrap(), Vec::new());
    // The operands are unchanged and the result holds the same material.
    assert_eq!(before, topology_snapshot(&m, &[target, tool]));
    query(&mut m, answer.body, &p("5", "5", "5"), Location::Inside, &mut dec);
    query(&mut m, answer.body, &p("3", "5", "10"), Location::On, &mut dec);
    query(&mut m, answer.body, &p("5", "5", "11"), Location::Outside, &mut dec);
}
