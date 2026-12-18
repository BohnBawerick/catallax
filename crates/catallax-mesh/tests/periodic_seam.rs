//! Display meshes of a face whose one loop crosses the seam of its periodic
//! surface, so that lattice cells inside the face straddle the seam.

use std::collections::BTreeMap;

use catallax_mesh::{Mesh, MeshOptions, mesh_body};
use catallax_numbers::{Decider, with_operation_budget};
use catallax_recipe::Recipe;

// A round bar of radius 5 along x, 40 long, split by the cylinder that an
// arc of radius 22 in the xz plane sweeps along y. The arc's top is at z = 2
// for a centre at z = -20. The lower side is a lens whose piece of the bar's
// cylinder crosses that cylinder's seam inside it, at y = 5 and z = 0, and
// whose only loop is the curve where the two cylinders meet.
const BAR_SPLIT: &str = r#"{
  "format": "catallax-recipe/6",
  "name": "bar-split",
  "result": "part",
  "steps": [
    {"id": "profile", "op": "sketch",
     "plane": {"rotation": ["-1", "-1", "-1", "-1"], "translation": ["0", "0", "0"]},
     "loops": [[{"id": "rim", "kind": "circle", "centre": ["0", "0"], "radius": "5"}]]},
    {"id": "bar", "op": "extrude", "profile": "profile", "direction": ["1", "0", "0"], "distance": "40"},
    {"id": "arc", "op": "path", "start": ["-2", "0", "CENTRE_Z"],
     "segments": [{"id": "a", "kind": "arc", "centre": ["20", "0", "CENTRE_Z"],
                   "to": ["42", "0", "CENTRE_Z"], "axis": ["0", "1", "0"]}]},
    {"id": "part", "op": "split", "target": "bar", "path": "arc", "direction": ["0", "1", "0"], "keep": "KEEP"}
  ]
}"#;

fn bar_split(centre_z: &str, keep: &str) -> Recipe {
    Recipe::parse(
        &BAR_SPLIT
            .replace("CENTRE_Z", centre_z)
            .replace("KEEP", keep),
    )
    .unwrap()
}

/// The volume and area a closed, consistently oriented triangle mesh
/// bounds. Panics unless every edge is used twice, once each way.
fn volume_and_area(mesh: &Mesh) -> (f64, f64) {
    let mut uses = BTreeMap::<(usize, usize), (usize, i32)>::new();
    let (mut volume, mut area) = (0.0, 0.0);
    for triangle in &mesh.triangles {
        for i in 0..3 {
            let (a, b) = (triangle.vertices[i], triangle.vertices[(i + 1) % 3]);
            let entry = uses.entry((a.min(b), a.max(b))).or_default();
            entry.0 += 1;
            entry.1 += if a < b { 1 } else { -1 };
        }
        let [p, q, r] = triangle.vertices.map(|v| mesh.positions[v]);
        let cross = |u: [f64; 3], v: [f64; 3]| {
            [
                u[1] * v[2] - u[2] * v[1],
                u[2] * v[0] - u[0] * v[2],
                u[0] * v[1] - u[1] * v[0],
            ]
        };
        let normal = cross(
            std::array::from_fn(|i| q[i] - p[i]),
            std::array::from_fn(|i| r[i] - p[i]),
        );
        area += normal.iter().map(|x| x * x).sum::<f64>().sqrt() / 2.0;
        volume += (0..3).map(|i| p[i] * cross(q, r)[i]).sum::<f64>() / 6.0;
    }
    let open: Vec<_> = uses
        .iter()
        .filter(|(_, (count, winding))| *count != 2 || *winding != 0)
        .collect();
    assert!(open.is_empty(), "edges not shared once each way: {open:?}");
    (volume, area)
}

#[test]
fn a_cylinder_face_whose_loop_crosses_the_seam_displays_closed() {
    let options = MeshOptions::default();
    let tolerance = options.chord_tolerance.to_f64_nearest();
    for centre_z in ["-20", "-21"] {
        let (mut volume, mut area) = (0.0, 0.0);
        for keep in ["below", "above"] {
            let recipe = bar_split(centre_z, keep);
            let built = catallax_features::evaluate(&recipe, &mut Decider::default()).unwrap();
            let (mesh, work) = with_operation_budget(100_000_000, || {
                mesh_body(
                    &built.model,
                    built.result,
                    &options,
                    &mut Decider::default(),
                )
            });
            assert!(!work.exhausted, "{centre_z} {keep}: display work exhausted");
            let mesh = mesh
                .unwrap_or_else(|refusal| panic!("{centre_z} {keep}: {refusal:?}"))
                .value;
            for face in built.model.faces_of_body(built.result) {
                assert!(
                    mesh.triangles.iter().any(|triangle| triangle.face == face),
                    "{centre_z} {keep}: face {} has no triangles",
                    face.index()
                );
            }
            let (side_volume, side_area) = volume_and_area(&mesh);
            assert!(side_volume > 0.0, "{centre_z} {keep}: volume {side_volume}");
            volume += side_volume;
            area += side_area;
        }
        // Each mesh lies within the chord tolerance of its body's surface,
        // and the two sides fill the bar.
        let bar = 1000.0 * std::f64::consts::PI;
        assert!(
            (volume - bar).abs() <= area * tolerance,
            "{centre_z}: sides sum to {volume}, the bar is {bar}"
        );
    }
}
