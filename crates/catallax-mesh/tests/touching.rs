//! Blocks with a dimple whose rim touches an edge or a corner of the face it is in,
//! drawn as they open. A face keeps all its triangles there, and the solid closes.
#[path = "../../catallax-import/tests/common/step_file.rs"]
mod step_file;

use catallax_import::sha256_hex;
use catallax_import::tolerant::admission::import_step;
use catallax_import::tolerant::opened::{BodyView, open_step};
use catallax_mesh::{
    PreviewMesh, PreviewOmission, PreviewOptions, preview_mesh_body, preview_step,
    preview_tolerant_body,
};
use catallax_numbers::{Decider, Rational, Refusal};
use catallax_recipe::StepId;
use std::collections::BTreeMap;
use std::f64::consts::PI;
use std::fmt::Debug;
use step_file::{File, P};

/// How the file has the corners at the place where the rim touches the edge.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Touch {
    /// One for the edge and one for the rim, as OpenCASCADE writes it.
    Each,
    /// One for the two.
    Shared,
    /// The rim has one, and the edge goes on past it.
    Rim,
    /// The rim starts on its other side, and neither has one.
    Neither,
}

const SIDE: f64 = 20.;
const TALL: f64 = 10.;
const RADIUS: f64 = 4.;
const DEEP: f64 = 5.;

/// Where the block stands, and to how many digits its directions are written.
#[derive(Clone, Copy, Debug)]
struct Pose {
    turned: bool,
    digits: Option<usize>,
}

impl Pose {
    fn along(self, d: P) -> P {
        if !self.turned {
            return d;
        }
        // A turn whose matrix is a fraction in every place.
        let rows = [[-2., -6., -9.], [6., 7., -6.], [9., -6., 2.]];
        let turned: P =
            std::array::from_fn(|i| (0..3).map(|k| rows[i][k] * d[k]).sum::<f64>() / 11.);
        turned
    }
    fn place(self, p: P) -> P {
        let turned = self.along(p);
        if self.turned {
            [turned[0] + 31.7, turned[1] - 12.3, turned[2] + 8.9]
        } else {
            turned
        }
    }
    fn written(self, d: P) -> P {
        self.along(d).map(|c| match self.digits {
            Some(digits) => format!("{c:.digits$}").parse().unwrap(),
            None => c,
        })
    }
    fn frame(self, origin: P, axis: P, across: P) -> [P; 3] {
        [self.place(origin), self.written(axis), self.written(across)]
    }
}

/// A block with a pointed dimple in its top, whose rim touches the edge over x = 0. It is
/// moved in by `off`, and past the edge where that is below nothing.
fn dimpled(touch: Touch, off: f64, pose: Pose) -> (Vec<u8>, f64) {
    let mut f = File::default();
    let mut corners = Vec::new();
    for z in [0., TALL] {
        for [x, y] in [[0., 0.], [SIDE, 0.], [SIDE, SIDE], [0., SIDE]] {
            let p = pose.place([x, y, z]);
            corners.push((f.vertex(p), p));
        }
    }
    let own = pose.place([0., SIDE / 2., TALL]);
    let split = matches!(touch, Touch::Each | Touch::Shared).then(|| (f.vertex(own), own));
    let start = if touch == Touch::Neither {
        [off + 2. * RADIUS, SIDE / 2., TALL]
    } else {
        [off, SIDE / 2., TALL]
    };
    let rim_corner = match split.filter(|_| touch == Touch::Shared) {
        Some((corner, _)) => corner,
        None => f.vertex(pose.place(start)),
    };
    let centre = [off + RADIUS, SIDE / 2., TALL];
    let across = if touch == Touch::Neither { 1. } else { -1. };
    let circle = pose.frame(centre, [0., 0., 1.], [across, 0., 0.]);
    let circle = f.on("CIRCLE", circle, &format!("{RADIUS:?}"));
    let rim = f.edge(rim_corner, rim_corner, circle);
    let lower: Vec<usize> = (0..4)
        .map(|i| f.segment(corners[i], corners[(i + 1) % 4]))
        .collect();
    let posts: Vec<usize> = (0..4)
        .map(|i| f.segment(corners[i], corners[i + 4]))
        .collect();
    // The last side of the top is the one touched, in one edge or two.
    let mut upper: Vec<Vec<usize>> = (0..3)
        .map(|i| vec![f.segment(corners[i + 4], corners[i + 5])])
        .collect();
    upper.push(match split {
        Some(split) => vec![f.segment(corners[7], split), f.segment(split, corners[4])],
        None => vec![f.segment(corners[7], corners[4])],
    });
    let outs = [[0., -1., 0.], [1., 0., 0.], [0., 1., 0.], [-1., 0., 0.]];
    let mut faces = Vec::new();
    for (i, out) in outs.into_iter().enumerate() {
        let from = [
            [0., 0., 0.],
            [SIDE, 0., 0.],
            [SIDE, SIDE, 0.],
            [0., SIDE, 0.],
        ][i];
        let plane = f.on("PLANE", pose.frame(from, out, [0., 0., 1.]), "");
        let mut bound = vec![(lower[i], true), (posts[(i + 1) % 4], true)];
        bound.extend(upper[i].iter().rev().map(|edge| (*edge, false)));
        bound.push((posts[i], false));
        faces.push(f.face(plane, &[bound], true));
    }
    let bottom = f.on(
        "PLANE",
        pose.frame([0.; 3], [0., 0., -1.], [1., 0., 0.]),
        "",
    );
    let bound = lower.iter().rev().map(|edge| (*edge, false)).collect();
    faces.push(f.face(bottom, &[bound], true));
    let top = pose.frame([0., 0., TALL], [0., 0., 1.], [1., 0., 0.]);
    let top = f.on("PLANE", top, "");
    let bound = upper.iter().flatten().map(|edge| (*edge, true)).collect();
    faces.push(f.face(top, &[bound, vec![(rim, false)]], true));
    // The wall of the dimple, which its point closes.
    let cone = pose.frame(centre, [0., 0., 1.], [across, 0., 0.]);
    let slope = (RADIUS / DEEP).atan();
    let cone = f.on("CONICAL_SURFACE", cone, &format!("{RADIUS:?},{slope:?}"));
    let point = pose.place([centre[0], centre[1], TALL - DEEP]);
    faces.push(f.face_closed(cone, &[vec![(rim, true)]], Some(point), false));
    let truth = SIDE * SIDE * TALL - PI * RADIUS * RADIUS * DEEP / 3.;
    (f.solid(&faces), truth)
}

/// What is wrong with a drawing: a side without its other hand, a face left out, or
/// another volume than the solid's.
fn fault<F: Debug, E: Debug>(mesh: &PreviewMesh<F, E>, truth: f64) -> Option<String> {
    let mut sides = BTreeMap::new();
    let mut volume = 0.;
    for triangle in &mesh.triangles {
        let [a, b, c] = triangle.vertices;
        for side in [(a, b), (b, c), (c, a)] {
            *sides.entry(side).or_insert(0) += 1;
        }
        let [a, b, c] = triangle.vertices.map(|at| mesh.positions[at]);
        volume += (0..3)
            .map(|k| {
                let (i, j) = ((k + 1) % 3, (k + 2) % 3);
                a[k] * (b[i] * c[j] - b[j] * c[i]) / 6.
            })
            .sum::<f64>();
    }
    let open = sides
        .iter()
        .filter(|((a, b), n)| sides.get(&(*b, *a)) != Some(n));
    let open = open.count();
    (open > 0 || !mesh.omitted.is_empty() || (volume / truth - 1.).abs() > 1e-3).then(|| {
        format!(
            "{volume} of {truth}, {open} open sides, left out {:?}",
            mesh.omitted
        )
    })
}

/// What leaves as an STL has no hole: a drawing that lacks a face says which.
#[test]
fn a_drawing_without_one_of_its_faces_is_not_closed() {
    let pose = Pose {
        turned: false,
        digits: None,
    };
    let (source, _) = dimpled(Touch::Each, 0., pose);
    let options = PreviewOptions::default();
    let mut mesh = preview_step(&source, &options, &mut Decider::default())
        .unwrap()
        .mesh;
    mesh.closed().unwrap();
    let gone = mesh.faces[4].face.clone();
    mesh.triangles.retain(|triangle| triangle.face != gone);
    let refusal = mesh.closed().unwrap_err();
    assert_eq!(refusal.code, "mesh.preview-not-closed");
    // The bottom has four sides around it.
    let beside: Vec<&String> = mesh.faces[..4].iter().map(|face| &face.face).collect();
    for face in beside {
        let named = refusal.detail.contains(&format!("{face:?} is open"));
        assert!(named, "{face} is not named: {}", refusal.detail);
    }
    mesh.omitted.push(PreviewOmission::Face {
        face: gone.clone(),
        reason: Refusal::new("test", "taken away"),
    });
    let refusal = mesh.closed().unwrap_err();
    assert!(
        refusal
            .detail
            .contains(&format!("{gone:?} is missing (taken away)"))
    );
}

#[test]
fn a_hole_that_touches_the_edge_of_its_face_is_drawn() {
    let options = PreviewOptions {
        chord_tolerance: Rational::parse("0.01").unwrap(),
        angular_deviation: None,
        max_vertices: 100_000,
    };
    let mut wrong = Vec::new();
    let mut poses = vec![Pose {
        turned: false,
        digits: None,
    }];
    poses.extend([None, Some(5)].map(|digits| Pose {
        turned: true,
        digits,
    }));
    for touch in [Touch::Each, Touch::Shared, Touch::Rim, Touch::Neither] {
        for off in [0., 1e-9, -1e-6] {
            for &pose in &poses {
                let (source, truth) = dimpled(touch, off, pose);
                let dec = &mut Decider::default();
                let hash = sha256_hex(&source);
                let mut check = |way: &str, fault: Option<String>| {
                    if let Some(fault) = fault {
                        wrong.push(format!("{touch:?} {off} {pose:?} {way}: {fault}"));
                    }
                };
                let step = StepId::new("block").unwrap();
                let opened = open_step(&source, &hash, &step, Default::default(), dec).unwrap();
                check(
                    "opened",
                    match opened.body(0) {
                        Some(BodyView::Certified { model, body }) => {
                            match preview_mesh_body(model, body, &options, dec) {
                                Ok(mesh) => fault(&mesh, truth),
                                Err(refusal) => Some(format!("{refusal:?}")),
                            }
                        }
                        Some(BodyView::Tolerant { import, body }) => {
                            match preview_tolerant_body(import, body, &options, dec) {
                                Ok(mesh) => fault(&mesh, truth),
                                Err(refusal) => Some(format!("{refusal:?}")),
                            }
                        }
                        _ => Some(format!("{:?}", opened.first_refusal())),
                    },
                );
                let import = import_step(&source, &hash, Default::default(), dec).unwrap();
                check(
                    "as admitted",
                    match preview_tolerant_body(&import, 0, &options, dec) {
                        Ok(mesh) => fault(&mesh, truth),
                        Err(refusal) => Some(format!("{refusal:?}")),
                    },
                );
                check(
                    "from the file",
                    match preview_step(&source, &options, dec) {
                        Ok(step) => fault(&step.mesh, truth),
                        Err(refusal) => Some(format!("{refusal:?}")),
                    },
                );
            }
        }
    }
    assert!(
        wrong.is_empty(),
        "{} wrong\n{}",
        wrong.len(),
        wrong.join("\n")
    );
}
