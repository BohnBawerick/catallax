use std::collections::BTreeMap;

use catallax_boolean::{BoolOp, boolean};
use catallax_numbers::{Decider, MarkLog, Rational};
use catallax_shapes::{Circle, Curve, Pose, RPoint3, RVector3, Rotation, Surface};
use catallax_topology::{
    self as topology, Body, BodyId, BodyKind, Coedge, Edge, Face, Loop, Lump, Model, Sense, Shell,
};

use crate::{Mesh, MeshOptions, mesh_body};

fn affine_patch(z: i64, lo: i64, hi: i64, dec: &mut Decider) -> Surface {
    use catallax_shapes::{BSplineSurface, RationalPatch, SplineSupport};

    let knots = vec![0.into(), 0.into(), 1.into(), 1.into()];
    let points = [[lo, lo], [lo, hi], [hi, lo], [hi, hi]]
        .map(|[x, y]| RPoint3::new(x.into(), y.into(), z.into()).to_real());
    let carrier = BSplineSurface::new(
        [1, 1],
        [knots.clone(), knots],
        [2, 2],
        points.to_vec(),
        vec![catallax_numbers::Real::one(); 4],
        dec,
    )
    .unwrap();
    Surface::BSpline(SplineSupport::RationalPatch(
        RationalPatch::new(carrier, dec).unwrap(),
    ))
}

/// A disk of one millimetre on a flat spline patch. Its rim starts in the direction `first`.
fn disk(patch: Surface, centre: RPoint3, first: RVector3, dec: &mut Decider) -> (Model, BodyId) {
    let mut model = Model::new();
    let surface = model.geom_mut().add_surface(patch);
    let curve = model.geom_mut().add_curve(Curve::Circle(
        Circle::new(
            centre.into(),
            RVector3::new(0.into(), 0.into(), 1.into()).into(),
            1.into(),
            first.into(),
            dec,
        )
        .unwrap(),
    ));
    let edge = model.add_edge(Edge {
        curve,
        sense: Sense::Same,
        start: None,
        end: None,
        tolerance: None,
    });
    let coedge = model.add_coedge(Coedge {
        edge,
        sense: Sense::Same,
    });
    let boundary = model.add_loop(Loop::Coedges(vec![coedge]));
    let face = model.add_face(Face {
        surface,
        sense: Sense::Same,
        loops: vec![boundary],
        tolerance: None,
    });
    let shell = model.add_shell(Shell { faces: vec![face] });
    let lump = model.add_lump(Lump {
        shells: vec![shell],
    });
    let body = model.add_body(Body {
        kind: BodyKind::Surface,
        lumps: vec![lump],
        wires: Vec::new(),
        marks: MarkLog::new(),
    });
    (model, body)
}

/// A rim that starts so near the border of its patch that the place in the chart is no zero,
/// and nearer to it than the triangulation takes a number.
#[test]
fn a_rim_a_hair_from_the_border_of_its_patch_is_meshed() {
    let dec = &mut Decider::default();
    let hair = Rational::parse("1e-60").unwrap();
    let centre = RPoint3::new(&hair + &Rational::from(1), 2.into(), 0.into());
    let first = RVector3::new((-1).into(), 0.into(), 0.into());
    let patch = affine_patch(0, 0, 4, dec);
    let (model, body) = disk(patch, centre, first, dec);
    let mesh = mesh_body(&model, body, &MeshOptions::default(), dec).unwrap();
    let mesh = mesh.value;
    let area: f64 = (mesh.triangles.iter())
        .map(|t| {
            let [a, b, c] = t.vertices.map(|i| mesh.positions[i]);
            0.5 * ((b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]))
        })
        .sum();
    assert!((area - std::f64::consts::PI).abs() < 0.07, "{area}");
}

#[test]
fn affine_spline_face_bound_covers_curved_trim() {
    let dec = &mut Decider::default();
    let patch = affine_patch(0, -2, 2, dec);
    let first = RVector3::new(1.into(), 0.into(), 0.into());
    let (model, body) = disk(patch, RPoint3::origin(), first, dec);
    let mesh = mesh_body(&model, body, &MeshOptions::default(), dec)
        .unwrap()
        .value;
    let bound = mesh.faces[0].max_chord_error.to_f64_nearest();
    for pair in mesh.edges[0].vertices.windows(2) {
        let [ax, ay, _] = mesh.positions[pair[0]];
        let [bx, by, _] = mesh.positions[pair[1]];
        let length = (bx - ax).hypot(by - ay);
        for i in 0..=1024 {
            let t = f64::from(i) * std::f64::consts::TAU / 1024.0;
            let (y, x) = t.sin_cos();
            // The triangles lie to the left of this trim chord.
            let distance = ((by - ay) * (x - ax) - (bx - ax) * (y - ay)) / length;
            assert!(
                distance <= bound + 1e-12,
                "trim sample {distance} mm, face bound {bound} mm"
            );
        }
    }
    // Use the authored disk to check facet-to-surface distance without
    // relying on the spline evaluator or on the correctness of the rim.
    for t in &mesh.triangles[mesh.faces[0].triangles.clone()] {
        let [a, b, c] = t.vertices.map(|i| mesh.positions[i]);
        for i in 0..=8 {
            for j in 0..=8 - i {
                let p: [f64; 3] = std::array::from_fn(|k| {
                    (f64::from(i) * a[k] + f64::from(j) * b[k] + f64::from(8 - i - j) * c[k]) / 8.0
                });
                let distance = (p[0].hypot(p[1]) - 1.0).max(0.0).hypot(p[2]);
                assert!(
                    distance <= bound + 1e-12,
                    "facet sample {p:?}: {distance} mm, face bound {bound} mm"
                );
            }
        }
    }
}

#[test]
fn affine_spline_grid_reuses_box_corners_under_vertex_cap() {
    let mut model = Model::new();
    let dec = &mut Decider::default();
    let box_body = topology::block(
        &mut model,
        [1.into(), 1.into(), 1.into()],
        &Pose::identity(),
    )
    .unwrap();
    let mut faces = model.faces_of_body(box_body);
    let top = faces.last_mut().unwrap();
    let mut face = model.face(*top).clone();
    face.surface = model.geom_mut().add_surface(affine_patch(1, 0, 1, dec));
    let Loop::Coedges(coedges) = model.loop_(face.loops[0]) else {
        panic!("box top must have a coedge loop");
    };
    let coedges: Vec<_> = coedges.iter().map(|&id| model.coedge(id).clone()).collect();
    let coedges = coedges.into_iter().map(|c| model.add_coedge(c)).collect();
    face.loops = vec![model.add_loop(Loop::Coedges(coedges))];
    *top = model.add_face(face);
    let shell = model.add_shell(Shell { faces });
    let lump = model.add_lump(Lump {
        shells: vec![shell],
    });
    let body = model.add_body(Body {
        kind: BodyKind::Solid,
        lumps: vec![lump],
        wires: Vec::new(),
        marks: MarkLog::new(),
    });
    let options = MeshOptions {
        max_vertices: 11,
        ..MeshOptions::default()
    };
    let mesh = mesh_body(&model, body, &options, dec).unwrap().value;
    assert_eq!(mesh.positions.len(), 8);
    assert_closed(&mesh);
}

fn options() -> MeshOptions {
    MeshOptions {
        chord_tolerance: Rational::parse("0.15").unwrap(),
        ..MeshOptions::default()
    }
}
fn pose(x: i64, y: i64, z: i64) -> Pose {
    Pose::new(
        Rotation::identity(),
        (RVector3::new(x.into(), y.into(), z.into())).into(),
        &mut catallax_numbers::Decider::default(),
    )
    .unwrap()
}
fn mesh(model: &Model, body: BodyId) -> Mesh {
    mesh_body(model, body, &options(), &mut Decider::default())
        .unwrap()
        .value
}

fn assert_closed(mesh: &Mesh) {
    let mut edges = BTreeMap::<(usize, usize), Vec<(usize, usize)>>::new();
    let mut volume = 0.0;
    for triangle in &mesh.triangles {
        let [a, b, c] = triangle.vertices.map(|v| mesh.positions[v]);
        let ab: [f64; 3] = std::array::from_fn(|i| b[i] - a[i]);
        let ac: [f64; 3] = std::array::from_fn(|i| c[i] - a[i]);
        let cross = [
            ab[1] * ac[2] - ab[2] * ac[1],
            ab[2] * ac[0] - ab[0] * ac[2],
            ab[0] * ac[1] - ab[1] * ac[0],
        ];
        assert!(
            cross.iter().any(|x| x.abs() > 1e-20),
            "zero-area triangle {triangle:?}"
        );
        volume += a[0] * (b[1] * c[2] - b[2] * c[1])
            + a[1] * (b[2] * c[0] - b[0] * c[2])
            + a[2] * (b[0] * c[1] - b[1] * c[0]);
        for i in 0..3 {
            let (a, b) = (triangle.vertices[i], triangle.vertices[(i + 1) % 3]);
            edges.entry((a.min(b), a.max(b))).or_default().push((a, b));
        }
    }
    for (edge, uses) in edges {
        assert_eq!(uses.len(), 2, "edge {edge:?}: {uses:?}");
        assert_eq!(uses[0], (uses[1].1, uses[1].0), "edge winding {edge:?}");
    }
    assert!(
        volume > 0.0,
        "outward winding must enclose positive material volume"
    );
    for edge in &mesh.edges {
        for pair in edge.vertices.windows(2) {
            let count = mesh
                .triangles
                .iter()
                .filter(|t| {
                    (0..3).any(|i| {
                        let (a, b) = (t.vertices[i], t.vertices[(i + 1) % 3]);
                        (a == pair[0] && b == pair[1]) || (b == pair[0] && a == pair[1])
                    })
                })
                .count();
            assert_eq!(count, 2, "shared boundary {:?} {pair:?}", edge.edge);
        }
    }
}

fn surface_distance(surface: &Surface, p: [f64; 3]) -> f64 {
    let (origin, axis) = match surface {
        Surface::Plane(s) => (&s.origin, &s.normal),
        Surface::Cylinder(s) => (&s.origin, &s.axis),
        Surface::Cone(s) => (&s.apex, &s.axis),
        Surface::Sphere(s) => (&s.center, &s.axis),
        Surface::Torus(s) => (&s.center, &s.axis),
        _ => unreachable!(),
    };
    let d: [f64; 3] = std::array::from_fn(|i| p[i] - [&origin.x, &origin.y, &origin.z][i].to_f64());
    let a = [&axis.x, &axis.y, &axis.z].map(|r| r.to_f64());
    let norm = libm::sqrt(a.iter().map(|x| x * x).sum());
    let z = (0..3).map(|i| d[i] * a[i] / norm).sum::<f64>();
    let radial = libm::sqrt((d.iter().map(|x| x * x).sum::<f64>() - z * z).max(0.0));
    match surface {
        Surface::Plane(_) => z.abs(),
        Surface::Cylinder(s) => (radial - s.radius().to_f64()).abs(),
        Surface::Cone(s) => {
            let k = s.slope.to_f64();
            (radial - k * z).abs() / libm::sqrt(1.0 + k * k)
        }
        Surface::Sphere(s) => (libm::sqrt(d.iter().map(|x| x * x).sum()) - s.radius.to_f64()).abs(),
        Surface::Torus(s) => {
            let x = radial - s.major.to_f64();
            (libm::sqrt(x * x + z * z) - s.minor.to_f64()).abs()
        }
        _ => unreachable!(),
    }
}
fn assert_accuracy(model: &Model, mesh: &Mesh) {
    for face in &mesh.faces {
        assert!(face.max_chord_error <= options().chord_tolerance);
        let surface = model.geom().surface(model.face(face.face).surface);
        for t in &mesh.triangles[face.triangles.clone()] {
            assert_eq!(t.face, face.face);
            for weights in [
                [0.5, 0.5, 0.0],
                [0.5, 0.0, 0.5],
                [0.0, 0.5, 0.5],
                [1.0 / 3.0; 3],
                [0.2, 0.3, 0.5],
            ] {
                let p = std::array::from_fn(|i| {
                    (0..3)
                        .map(|j| weights[j] * mesh.positions[t.vertices[j]][i])
                        .sum()
                });
                let measured = surface_distance(surface, p);
                assert!(
                    measured <= face.max_chord_error.to_f64_nearest() + 1e-12,
                    "face {:?}: measured {measured}, bound {}",
                    face.face,
                    face.max_chord_error
                );
            }
        }
    }
    for edge in &mesh.edges {
        assert!(edge.max_chord_error <= options().chord_tolerance);
    }
}

#[test]
fn primitives_close_at_seams_poles_and_apices_with_bounded_chords() {
    let mut model = Model::new();
    let identity = Pose::identity();
    let rotation = Rotation::from_quaternion(1.into(), 2.into(), 3.into(), 4.into()).unwrap();
    let transformed = Pose::new(
        rotation,
        (RVector3::new(7.into(), (-2).into(), 3.into())).into(),
        &mut catallax_numbers::Decider::default(),
    )
    .unwrap();
    let block = topology::block(&mut model, [2.into(), 3.into(), 5.into()], &transformed).unwrap();
    let cylinder = topology::cylinder(&mut model, 2.into(), 5.into(), &transformed).unwrap();
    let sphere = topology::sphere(&mut model, 2.into(), &identity).unwrap();
    let cone = topology::cone(&mut model, 3.into(), 0.into(), 4.into(), &identity).unwrap();
    let frustum = topology::cone(&mut model, 1.into(), 3.into(), 4.into(), &transformed).unwrap();
    let torus = topology::torus(&mut model, 3.into(), 1.into(), &identity).unwrap();
    for (name, body) in [
        ("block", block),
        ("cylinder", cylinder),
        ("sphere", sphere),
        ("cone", cone),
        ("frustum", frustum),
        ("torus", torus),
    ] {
        let result = mesh_body(&model, body, &options(), &mut Decider::default())
            .unwrap_or_else(|e| panic!("{name}: {e}"))
            .value;
        assert_eq!(result.faces.len(), model.faces_of_body(body).len());
        assert_closed(&result);
        assert_accuracy(&model, &result);
    }
}

#[test]
fn prepared_levels_match_emitted_counts_and_direct_proof() {
    use std::collections::BTreeSet;

    use crate::{FaceLevel, plan_face_levels};

    let mut model = Model::new();
    let body = topology::torus(&mut model, 3.into(), 1.into(), &Pose::identity()).unwrap();
    let options = options();
    let (direct, direct_work) = catallax_numbers::with_operation_budget(u64::MAX, || {
        mesh_body(&model, body, &options, &mut Decider::default())
    });
    let direct = direct.unwrap();
    let mut previous_points = BTreeMap::new();
    for level in FaceLevel::ALL {
        let (result, work) = catallax_numbers::with_operation_budget(u64::MAX, || {
            let plan = plan_face_levels(&model, body, &options, &mut Decider::default())?;
            let predicted = model
                .faces_of_body(body)
                .into_iter()
                .map(|face| (face, plan.point_count(face, level).unwrap()))
                .collect::<BTreeMap<_, _>>();
            let geometry = match level {
                FaceLevel::Preview => plan.emit_preview()?,
                FaceLevel::Bounded => plan.emit_bounded()?.geometry,
                FaceLevel::Proven => {
                    let emitted = plan.emit()?;
                    assert_eq!(emitted.value, direct.value);
                    assert_eq!(emitted.marks, direct.marks);
                    let obj = |mesh: &Mesh| {
                        let mut bytes = Vec::new();
                        mesh.write_obj(&mut bytes).unwrap();
                        bytes
                    };
                    assert_eq!(obj(&emitted.value), obj(&direct.value));
                    crate::PreviewMesh::from_mesh(emitted.value)
                }
            };
            Ok::<_, catallax_numbers::Refusal>((predicted, geometry))
        });
        assert!(!work.exhausted && work.used <= direct_work.used);
        let (predicted, geometry) = result.unwrap();
        for face in geometry.faces {
            let indices = geometry.triangles[face.triangles]
                .iter()
                .flat_map(|triangle| triangle.vertices)
                .collect::<BTreeSet<_>>();
            assert_eq!(predicted[&face.face], indices.len());
            let points = indices
                .into_iter()
                .map(|i| geometry.positions[i].map(f64::to_bits))
                .collect::<BTreeSet<_>>();
            if let Some(previous) = previous_points.insert(face.face, points.clone()) {
                assert!(
                    previous.is_subset(&points),
                    "{level:?} moved a retained point"
                );
            }
        }
    }
}

#[test]
fn reused_unchanged_mesh_equals_fresh_mesh_including_seams_and_controls() {
    let mut model = Model::new();
    let bodies = [
        topology::block(
            &mut model,
            [2.into(), 3.into(), 5.into()],
            &Pose::identity(),
        )
        .unwrap(),
        topology::cylinder(&mut model, 2.into(), 5.into(), &Pose::identity()).unwrap(),
        topology::sphere(&mut model, 2.into(), &Pose::identity()).unwrap(),
        topology::cone(&mut model, 3.into(), 0.into(), 4.into(), &Pose::identity()).unwrap(),
        topology::torus(&mut model, 3.into(), 1.into(), &Pose::identity()).unwrap(),
    ];
    for body in bodies {
        for options in [
            options(),
            MeshOptions {
                max_aspect_ratio: Some(2.into()),
                max_edge_length: Some(2.into()),
                ..options()
            },
        ] {
            let fresh = mesh_body(&model, body, &options, &mut Decider::default()).unwrap();
            let reused = crate::mesh_body_reusing(
                &model,
                body,
                &options,
                &model,
                &options,
                &fresh.value,
                &mut Decider::default(),
            )
            .unwrap();
            assert_eq!(reused.value, fresh.value);
            assert_eq!(reused.marks, fresh.marks);
            assert_closed(&reused.value);
        }
    }
}

#[test]
fn reused_depth_edit_is_watertight_with_fresh_face_and_edge_handles() {
    fn bored_block(height: i64, padding: bool) -> (Model, BodyId) {
        let mut model = Model::new();
        if padding {
            topology::sphere(&mut model, 1.into(), &Pose::identity()).unwrap();
        }
        let block = topology::block(
            &mut model,
            [8.into(), 6.into(), height.into()],
            &Pose::identity(),
        )
        .unwrap();
        let cutter = topology::cylinder(&mut model, 1.into(), 6.into(), &pose(4, 3, -1)).unwrap();
        let body = boolean(
            &mut model,
            block,
            cutter,
            BoolOp::Subtract,
            &mut Decider::default(),
        )
        .unwrap()
        .body;
        (model, body)
    }
    let (old_model, old_body) = bored_block(2, false);
    let before = mesh(&old_model, old_body);
    let (model, body) = bored_block(3, true);
    let options = options();
    let reused = crate::mesh_body_reusing(
        &model,
        body,
        &options,
        &old_model,
        &options,
        &before,
        &mut Decider::default(),
    )
    .unwrap()
    .value;
    assert_closed(&reused);
    assert_accuracy(&model, &reused);
    assert_eq!(reused, mesh(&model, body));
}

#[test]
fn neighbour_chart_edit_invalidates_unchanged_caps_when_shared_samples_change() {
    fn cap(
        model: &mut Model,
        bottom: topology::FaceId,
        side: topology::FaceId,
        z: &str,
        radius: &str,
    ) -> BodyId {
        let Loop::Coedges(cap_coedges) = model.loop_(model.face(bottom).loops[0]) else {
            unreachable!()
        };
        let ring = model.coedge(cap_coedges[0]).edge;
        let mut face = model.face(side).clone();
        face.loops.retain(|&boundary| {
            matches!(model.loop_(boundary), Loop::Coedges(cs) if model.coedge(cs[0]).edge == ring)
        });
        face.surface = model
            .geom_mut()
            .add_surface(Surface::Sphere(catallax_shapes::Sphere {
                center: RPoint3::new(0.into(), 0.into(), Rational::parse(z).unwrap()).into(),
                radius: Rational::parse(radius).unwrap().into(),
                axis: RVector3::new(0.into(), 0.into(), 1.into()).into(),
                ref_dir: RVector3::new(1.into(), 0.into(), 0.into()).into(),
            }));
        let side = model.add_face(face);
        let shell = model.add_shell(Shell {
            faces: vec![bottom, side],
        });
        let lump = model.add_lump(Lump {
            shells: vec![shell],
        });
        model.add_body(Body {
            kind: BodyKind::Solid,
            lumps: vec![lump],
            wires: vec![],
            marks: MarkLog::default(),
        })
    }
    let mut model = Model::new();
    let cylinder = topology::cylinder(&mut model, 2.into(), 5.into(), &Pose::identity()).unwrap();
    let faces = model.faces_of_body(cylinder);
    let bottom = *faces.iter().find(|&&id| {
        matches!(model.geom().surface(model.face(id).surface), Surface::Plane(plane) if plane.normal.z.to_f64() < 0.0)
    }).unwrap();
    let side = *faces
        .iter()
        .find(|&&id| {
            matches!(
                model.geom().surface(model.face(id).surface),
                Surface::Cylinder(_)
            )
        })
        .unwrap();
    let body = cap(&mut model, bottom, side, "0", "2");
    let options = options();
    let before = mesh(&model, body);
    let mut edited = model.clone();
    // Both spheres meet z=0 in the same radius-2 circle. The larger sphere's
    // chart needs finer edge samples even though the planar cap did not change.
    let new_body = cap(&mut edited, bottom, side, "63/8", "65/8");
    let fresh = mesh(&edited, new_body);
    assert_ne!(
        before.edges[0].vertices.len(),
        fresh.edges[0].vertices.len()
    );
    let reused = crate::mesh_body_reusing(
        &edited,
        new_body,
        &options,
        &model,
        &options,
        &before,
        &mut Decider::default(),
    )
    .unwrap()
    .value;
    assert_closed(&reused);
    assert_accuracy(&edited, &reused);
    assert_eq!(reused, fresh);
}

#[test]
fn changed_mesh_controls_cannot_reuse_a_coarser_face_proof() {
    let mut model = Model::new();
    let body = topology::sphere(&mut model, 2.into(), &Pose::identity()).unwrap();
    let before = mesh(&model, body);
    let finer = MeshOptions {
        chord_tolerance: Rational::parse("0.04").unwrap(),
        ..options()
    };
    let reused = crate::mesh_body_reusing(
        &model,
        body,
        &finer,
        &model,
        &options(),
        &before,
        &mut Decider::default(),
    )
    .unwrap();
    let fresh = mesh_body(&model, body, &finer, &mut Decider::default()).unwrap();
    assert_eq!(reused.value, fresh.value);
    assert_eq!(reused.marks, fresh.marks);
    assert_closed(&reused.value);
}

#[test]
fn reuse_nonmatching_faces_cannot_bypass_the_operation_allowance() {
    fn blocks(model: &mut Model, z: i64) -> BodyId {
        let mut lumps = Vec::new();
        for x in 0..8 {
            let block = topology::block(model, [2.into(), 3.into(), 4.into()], &pose(x * 10, 0, z))
                .unwrap();
            lumps.extend_from_slice(&model.body(block).lumps);
        }
        model.add_body(Body {
            kind: BodyKind::Solid,
            lumps,
            wires: vec![],
            marks: MarkLog::default(),
        })
    }
    let mut model = Model::new();
    let old_body = blocks(&mut model, 0);
    let previous = mesh(&model, old_body);
    let body = blocks(&mut model, 1);
    let options = options();
    let (fresh, full_work) = catallax_numbers::with_operation_budget(1_000_000, || {
        mesh_body(&model, body, &options, &mut Decider::default())
    });
    assert_closed(&fresh.unwrap().value);
    let (answer, work) = catallax_numbers::with_operation_budget(full_work.used, || {
        crate::mesh_body_reusing(
            &model,
            body,
            &options,
            &model,
            &options,
            &previous,
            &mut Decider::default(),
        )
    });
    assert_eq!(answer.unwrap_err().code, "numbers.operation-budget");
    assert!(work.exhausted);
}

#[test]
fn reused_mesh_charges_its_copied_triangle_corners() {
    let mut model = Model::new();
    let body = topology::sphere(&mut model, 2.into(), &Pose::identity()).unwrap();
    let previous = mesh(&model, body);
    let options = options();
    let triangle_copy_work = previous.triangles.len() as u64 * 3;
    let run = || {
        crate::mesh_body_reusing(
            &model,
            body,
            &options,
            &model,
            &options,
            &previous,
            &mut Decider::default(),
        )
    };
    let (answer, work) = catallax_numbers::with_operation_budget(1_000_000, run);
    assert_eq!(answer.unwrap().value, previous);
    assert!(work.used >= triangle_copy_work);
    let (answer, work) = catallax_numbers::with_operation_budget(triangle_copy_work - 1, run);
    assert_eq!(answer.unwrap_err().code, "numbers.operation-budget");
    assert!(work.exhausted);
}

fn lens(op: BoolOp) -> (Model, BodyId) {
    let mut model = Model::new();
    let a = topology::sphere(&mut model, 2.into(), &Pose::identity()).unwrap();
    let b = topology::sphere(&mut model, 2.into(), &pose(1, 0, 0)).unwrap();
    let body = boolean(&mut model, a, b, op, &mut Decider::default())
        .unwrap()
        .body;
    (model, body)
}
#[test]
fn spherical_caps_complements_and_reversed_faces_mesh_the_kept_side() {
    for op in [BoolOp::Intersect, BoolOp::Unite, BoolOp::Subtract] {
        let (model, body) = lens(op);
        let result = mesh(&model, body);
        assert_closed(&result);
        assert_accuracy(&model, &result);
        for t in &result.triangles {
            let p: [f64; 3] = std::array::from_fn(|i| {
                t.vertices
                    .iter()
                    .map(|&v| result.positions[v][i])
                    .sum::<f64>()
                    / 3.0
            });
            let a = p.iter().map(|x| x * x).sum::<f64>() <= 4.0 + 1e-12;
            let b = (p[0] - 1.0).powi(2) + p[1] * p[1] + p[2] * p[2] <= 4.0 + 1e-12;
            match op {
                BoolOp::Intersect => assert!(a && b),
                BoolOp::Unite => assert!(a || b),
                BoolOp::Subtract => {
                    assert!(a && (p[0] - 1.0).powi(2) + p[1] * p[1] + p[2] * p[2] >= 3.5)
                }
                _ => unreachable!(),
            }
        }
    }
}

#[test]
fn planar_holes_and_a_reversed_cylinder_share_every_boundary_segment() {
    let mut model = Model::new();
    let a = topology::block(
        &mut model,
        [6.into(), 6.into(), 4.into()],
        &Pose::identity(),
    )
    .unwrap();
    let b = topology::cylinder(&mut model, 1.into(), 6.into(), &pose(3, 3, -1)).unwrap();
    let body = boolean(&mut model, a, b, BoolOp::Subtract, &mut Decider::default())
        .unwrap()
        .body;
    let result = mesh(&model, body);
    assert_closed(&result);
    assert_accuracy(&model, &result);
    for t in &result.triangles {
        let p: [f64; 3] = std::array::from_fn(|i| {
            t.vertices
                .iter()
                .map(|&v| result.positions[v][i])
                .sum::<f64>()
                / 3.0
        });
        assert!(
            (p[0] - 3.0).powi(2) + (p[1] - 3.0).powi(2) > 0.9,
            "triangle fills drilled hole"
        );
    }
}

#[test]
fn a_bore_near_a_round_rim_refines_shared_chords() {
    let mut model = Model::new();
    let mut dec = Decider::default();
    let stock = topology::cylinder(&mut model, 10.into(), 2.into(), &Pose::identity()).unwrap();
    let radius = Rational::from_ratio(1, 20).unwrap();
    let station = Rational::from_ratio(994_999, 100_000).unwrap();
    let rotation = Pose::new(
        Rotation::identity(),
        RVector3::new(
            &station * &Rational::from_ratio(9_999, 10_001).unwrap(),
            &station * &Rational::from_ratio(200, 10_001).unwrap(),
            (-1).into(),
        )
        .into(),
        &mut dec,
    )
    .unwrap();
    let drill = topology::cylinder(&mut model, radius, 4.into(), &rotation).unwrap();
    let body = boolean(&mut model, stock, drill, BoolOp::Subtract, &mut dec)
        .unwrap()
        .body;
    let result = mesh(&model, body);
    assert_closed(&result);
    assert_accuracy(&model, &result);
}

#[test]
fn traced_sphere_cylinder_intersection_is_shared_and_within_tolerance() {
    let mut model = Model::new();
    let a = topology::cylinder(&mut model, 1.into(), 6.into(), &pose(0, 0, -3)).unwrap();
    let b = topology::sphere(&mut model, 2.into(), &pose(2, 0, 0)).unwrap();
    let body = boolean(&mut model, a, b, BoolOp::Intersect, &mut Decider::default())
        .unwrap()
        .body;
    assert!(model.edges_of_body(body).iter().any(|e| matches!(
        model.geom().curve(model.edge(*e).curve),
        Curve::Intersection(_)
    )));
    let result = mesh(&model, body);
    assert_closed(&result);
    assert_accuracy(&model, &result);
}

#[test]
fn split_torus_closes_both_periodic_dimensions_across_shared_rings() {
    let mut model = Model::new();
    let original = topology::torus(&mut model, 3.into(), 1.into(), &Pose::identity()).unwrap();
    let surface = model.face(model.faces_of_body(original)[0]).surface;
    let edges: Vec<_> = [4, 2]
        .into_iter()
        .map(|r| {
            let curve = model.geom_mut().add_curve(Curve::Circle(
                Circle::new(
                    (RPoint3::origin()).into(),
                    (RVector3::new(0.into(), 0.into(), 1.into())).into(),
                    (r * r).into(),
                    (RVector3::new(1.into(), 0.into(), 0.into())).into(),
                    &mut catallax_numbers::Decider::default(),
                )
                .unwrap(),
            ));
            model.add_edge(Edge {
                curve,
                sense: Sense::Same,
                start: None,
                end: None,
                tolerance: None,
            })
        })
        .collect();
    let mut faces = Vec::new();
    for senses in [
        [Sense::Same, Sense::Reversed],
        [Sense::Reversed, Sense::Same],
    ] {
        let loops = edges
            .iter()
            .zip(senses)
            .map(|(&edge, sense)| {
                let c = model.add_coedge(Coedge { edge, sense });
                model.add_loop(Loop::Coedges(vec![c]))
            })
            .collect();
        faces.push(model.add_face(Face {
            surface,
            sense: Sense::Same,
            loops,
            tolerance: None,
        }));
    }
    let shell = model.add_shell(Shell { faces });
    let lump = model.add_lump(Lump {
        shells: vec![shell],
    });
    let body = model.add_body(Body {
        kind: BodyKind::Solid,
        lumps: vec![lump],
        wires: Vec::new(),
        marks: MarkLog::new(),
    });
    let result = mesh(&model, body);
    assert_closed(&result);
    assert_accuracy(&model, &result);
    for face in &result.faces {
        for triangle in &result.triangles[face.triangles.clone()] {
            let z = triangle
                .vertices
                .iter()
                .map(|&v| result.positions[v][2])
                .sum::<f64>();
            if face.face == result.faces[0].face {
                assert!(z >= -1e-12);
            } else {
                assert!(z <= 1e-12);
            }
        }
    }
}

#[test]
fn obj_bytes_are_identical_with_one_two_and_four_concurrent_workers() {
    let (model, body) = lens(BoolOp::Subtract);
    let mut expected = Vec::new();
    mesh(&model, body).write_obj(&mut expected).unwrap();
    for threads in [1, 2, 4] {
        std::thread::scope(|scope| {
            let jobs: Vec<_> = (0..threads)
                .map(|_| {
                    scope.spawn(|| {
                        let mut bytes = Vec::new();
                        mesh(&model, body).write_obj(&mut bytes).unwrap();
                        bytes
                    })
                })
                .collect();
            for job in jobs {
                assert_eq!(job.join().unwrap(), expected);
            }
        });
    }
}

#[test]
fn empty_bodies_and_unattainable_tolerances_do_not_emit_false_proofs() {
    let mut model = Model::new();
    let empty = topology::empty(&mut model);
    assert_eq!(mesh(&model, empty), Mesh::default());
    let body = topology::sphere(&mut model, 1.into(), &Pose::identity()).unwrap();
    let limited = MeshOptions {
        max_vertices: 10,
        ..options()
    };
    assert!(mesh_body(&model, body, &limited, &mut Decider::default()).is_err());
    let invalid = MeshOptions {
        chord_tolerance: Rational::zero(),
        ..options()
    };
    assert_eq!(
        mesh_body(&model, body, &invalid, &mut Decider::default())
            .unwrap_err()
            .code,
        "mesh.invalid-options"
    );
}

#[test]
fn a_sphere_boundary_through_definition_poles_uses_a_regular_chart() {
    let mut model = Model::new();
    let original = topology::sphere(&mut model, 2.into(), &Pose::identity()).unwrap();
    let surface = model.face(model.faces_of_body(original)[0]).surface;
    let curve = model.geom_mut().add_curve(Curve::Circle(
        Circle::new(
            (RPoint3::origin()).into(),
            (RVector3::new(1.into(), 0.into(), 0.into())).into(),
            4.into(),
            (RVector3::new(0.into(), 1.into(), 0.into())).into(),
            &mut catallax_numbers::Decider::default(),
        )
        .unwrap(),
    ));
    let edge = model.add_edge(Edge {
        curve,
        sense: Sense::Same,
        start: None,
        end: None,
        tolerance: None,
    });
    let mut faces = Vec::new();
    for sense in [Sense::Same, Sense::Reversed] {
        let c = model.add_coedge(Coedge { edge, sense });
        let l = model.add_loop(Loop::Coedges(vec![c]));
        faces.push(model.add_face(Face {
            surface,
            sense: Sense::Same,
            loops: vec![l],
            tolerance: None,
        }));
    }
    let shell = model.add_shell(Shell { faces });
    let lump = model.add_lump(Lump {
        shells: vec![shell],
    });
    let body = model.add_body(Body {
        kind: BodyKind::Solid,
        lumps: vec![lump],
        wires: Vec::new(),
        marks: MarkLog::new(),
    });
    let result = mesh(&model, body);
    assert_closed(&result);
    assert_accuracy(&model, &result);
    for face in &result.faces {
        for triangle in &result.triangles[face.triangles.clone()] {
            let x = triangle
                .vertices
                .iter()
                .map(|&v| result.positions[v][0])
                .sum::<f64>();
            if face.face == result.faces[0].face {
                assert!(x >= -1e-12);
            } else {
                assert!(x <= 1e-12);
            }
        }
    }
}

#[test]
fn a_sub_ulp_gap_between_a_planar_hole_and_its_outer_boundary_stays_connected() {
    let mut model = Model::new();
    let plate = topology::block(
        &mut model,
        [2.into(), 3.into(), 1.into()],
        &Pose::identity(),
    )
    .unwrap();
    let epsilon = Rational::parse("1e-36").unwrap();
    let flange_pose = Pose::new(
        Rotation::identity(),
        RVector3::new(Rational::one() - epsilon, 1.into(), 0.into()).into(),
        &mut Decider::default(),
    )
    .unwrap();
    let flange = topology::block(&mut model, [1.into(), 1.into(), 2.into()], &flange_pose).unwrap();
    let body = boolean(
        &mut model,
        plate,
        flange,
        BoolOp::Unite,
        &mut Decider::default(),
    )
    .unwrap()
    .body;
    let options = MeshOptions::default();
    let mesh = mesh_body(&model, body, &options, &mut Decider::default())
        .unwrap()
        .value;
    assert_eq!(mesh.faces.len(), model.faces_of_body(body).len());
    assert!(
        mesh.faces
            .iter()
            .all(|f| f.max_chord_error <= options.chord_tolerance)
    );
    // Binary64 collapses the thin strip geometrically, but not its incidence.
    let mut incidence = BTreeMap::<(usize, usize), Vec<(usize, usize)>>::new();
    for triangle in &mesh.triangles {
        for i in 0..3 {
            let a = triangle.vertices[i];
            let b = triangle.vertices[(i + 1) % 3];
            incidence
                .entry((a.min(b), a.max(b)))
                .or_default()
                .push((a, b));
        }
    }
    for uses in incidence.values() {
        assert_eq!(uses.len(), 2);
        assert_eq!(uses[0], (uses[1].1, uses[1].0));
    }
    for edge in &mesh.edges {
        for pair in edge.vertices.windows(2) {
            assert!(incidence.contains_key(&(pair[0].min(pair[1]), pair[0].max(pair[1]))));
        }
    }
}

#[test]
fn planar_hole_bridges_preserve_multiple_bores() {
    let mut model = Model::new();
    let mut body = topology::block(
        &mut model,
        [8.into(), 4.into(), 2.into()],
        &Pose::identity(),
    )
    .unwrap();
    for x in [2, 6] {
        let bore = topology::cylinder(&mut model, 1.into(), 4.into(), &pose(x, 2, -1)).unwrap();
        body = boolean(
            &mut model,
            body,
            bore,
            BoolOp::Subtract,
            &mut Decider::default(),
        )
        .unwrap()
        .body;
    }
    let result = mesh(&model, body);
    assert_closed(&result);
    assert_accuracy(&model, &result);
    for face in &result.faces {
        if !matches!(
            model.geom().surface(model.face(face.face).surface),
            Surface::Plane(_)
        ) {
            continue;
        }
        for triangle in &result.triangles[face.triangles.clone()] {
            let center: [f64; 3] = std::array::from_fn(|i| {
                triangle
                    .vertices
                    .iter()
                    .map(|&v| result.positions[v][i])
                    .sum::<f64>()
                    / 3.0
            });
            for x in [2.0, 6.0] {
                assert!((center[0] - x).powi(2) + (center[1] - 2.0).powi(2) > 0.9);
            }
        }
    }
}

#[test]
fn requested_controls_bound_the_returned_triangles_and_polylines() {
    let mut model = Model::new();
    let pose = Pose::identity();
    let bodies = [
        topology::block(&mut model, [2.into(), 3.into(), 5.into()], &pose).unwrap(),
        topology::cylinder(&mut model, 2.into(), 3.into(), &pose).unwrap(),
        topology::cone(&mut model, 2.into(), 0.into(), 3.into(), &pose).unwrap(),
        topology::sphere(&mut model, 2.into(), &pose).unwrap(),
        topology::torus(&mut model, 3.into(), 1.into(), &pose).unwrap(),
    ];
    let options = MeshOptions {
        angular_deviation: Some(Rational::parse("0.8").unwrap()),
        max_edge_length: Some(Rational::parse("1.5").unwrap()),
        max_aspect_ratio: Some(Rational::one()),
        ..options()
    };
    for body in bodies {
        let result = mesh_body(&model, body, &options, &mut Decider::default()).unwrap();
        let mesh = result.value;
        assert_closed(&mesh);
        assert_accuracy(&model, &mesh);
        assert!(
            mesh.unavailable_controls
                .iter()
                .all(|c| c.control == crate::MeshControl::AspectRatio)
        );
        for edge in &mesh.edges {
            for pair in edge.vertices.windows(2) {
                let a = mesh.positions[pair[0]];
                let b = mesh.positions[pair[1]];
                let length = libm::sqrt((0..3).map(|i| (a[i] - b[i]).powi(2)).sum());
                assert!(length <= 1.5 + 1e-12);
            }
        }
        for face in &mesh.faces {
            assert!(
                face.max_angular_deviation.as_ref().unwrap()
                    <= options.angular_deviation.as_ref().unwrap()
            );
            assert!(
                mesh.unavailable_controls
                    .iter()
                    .any(|c| c.face == face.face)
            );
            let surface = model.geom().surface(model.face(face.face).surface);
            for triangle in &mesh.triangles[face.triangles.clone()] {
                let points = triangle.vertices.map(|v| mesh.positions[v]);
                let lengths: [f64; 3] = std::array::from_fn(|j| {
                    libm::sqrt(
                        (0..3)
                            .map(|i| (points[j][i] - points[(j + 1) % 3][i]).powi(2))
                            .sum(),
                    )
                });
                assert!(lengths.iter().all(|l| *l <= 1.5 + 1e-12));
                let ab: [f64; 3] = std::array::from_fn(|i| points[1][i] - points[0][i]);
                let ac: [f64; 3] = std::array::from_fn(|i| points[2][i] - points[0][i]);
                let normal = [
                    ab[1] * ac[2] - ab[2] * ac[1],
                    ab[2] * ac[0] - ab[0] * ac[2],
                    ab[0] * ac[1] - ab[1] * ac[0],
                ];
                let norm = libm::sqrt(normal.iter().map(|x| x * x).sum());
                let ratio = lengths.iter().copied().fold(0.0, f64::max).powi(2) / norm;
                assert!(ratio <= face.max_aspect_ratio.as_ref().unwrap().to_f64_nearest() + 1e-10);
                for p in points {
                    let exact = catallax_shapes::Point3::new(
                        crate::chart::q(p[0]).into(),
                        crate::chart::q(p[1]).into(),
                        crate::chart::q(p[2]).into(),
                    );
                    let gradient = surface.gradient(&exact).expect("analytic fixture gradient");
                    let mut analytic = [&gradient.x, &gradient.y, &gradient.z].map(|x| x.to_f64());
                    if model.face(face.face).sense == Sense::Reversed {
                        analytic = analytic.map(|x| -x);
                    }
                    let anorm = libm::sqrt(analytic.iter().map(|x| x * x).sum());
                    if anorm == 0.0 {
                        continue;
                    }
                    let cosine =
                        (0..3).map(|i| normal[i] * analytic[i]).sum::<f64>() / (norm * anorm);
                    let angle = libm::acos(cosine.clamp(-1.0, 1.0));
                    assert!(angle <= 0.8 + 1e-10, "face {:?}: angle {angle}", face.face);
                }
            }
        }
    }
}

#[test]
fn collapsed_planar_facets_preserve_incidence_and_report_unavailable_quality() {
    let mut model = Model::new();
    let body = topology::block(
        &mut model,
        [Rational::parse("1e-36").unwrap(), 2.into(), 2.into()],
        &pose(1, 0, 0),
    )
    .unwrap();
    let options = MeshOptions {
        angular_deviation: Some(Rational::parse("0.8").unwrap()),
        max_edge_length: Some(Rational::one()),
        max_aspect_ratio: Some(Rational::from_i64(10)),
        ..options()
    };
    let mesh = mesh_body(&model, body, &options, &mut Decider::default())
        .unwrap()
        .value;
    let mut incidence = BTreeMap::<(usize, usize), Vec<(usize, usize)>>::new();
    for triangle in &mesh.triangles {
        for i in 0..3 {
            let (a, b) = (triangle.vertices[i], triangle.vertices[(i + 1) % 3]);
            incidence
                .entry((a.min(b), a.max(b)))
                .or_default()
                .push((a, b));
        }
    }
    for uses in incidence.values() {
        assert_eq!(uses.len(), 2);
        assert_eq!(uses[0], (uses[1].1, uses[1].0));
    }
    for edge in &mesh.edges {
        for pair in edge.vertices.windows(2) {
            assert!(incidence.contains_key(&(pair[0].min(pair[1]), pair[0].max(pair[1]))));
        }
    }
    assert!(
        mesh.faces
            .iter()
            .any(|face| face.max_aspect_ratio.is_none())
    );
    for face in &mesh.faces {
        assert!(face.max_chord_error <= options.chord_tolerance);
        let mut collapsed = false;
        if face.max_aspect_ratio.is_none() {
            assert!(face.max_angular_deviation.is_none());
            for control in [
                crate::MeshControl::AspectRatio,
                crate::MeshControl::AngularDeviation,
            ] {
                assert!(
                    mesh.unavailable_controls
                        .iter()
                        .any(|c| c.face == face.face && c.control == control)
                );
            }
        }
        for triangle in &mesh.triangles[face.triangles.clone()] {
            let points = triangle.vertices.map(|i| mesh.positions[i]);
            let ab: [f64; 3] = std::array::from_fn(|i| points[1][i] - points[0][i]);
            let ac: [f64; 3] = std::array::from_fn(|i| points[2][i] - points[0][i]);
            collapsed |= (0..3).all(|i| {
                let cross = ab[(i + 1) % 3] * ac[(i + 2) % 3] - ab[(i + 2) % 3] * ac[(i + 1) % 3];
                cross.abs().to_bits() == 0
            });
            for i in 0..3 {
                let distance2: f64 = (0..3)
                    .map(|j| (points[i][j] - points[(i + 1) % 3][j]).powi(2))
                    .sum();
                assert!(distance2 <= 1.0);
            }
        }
        assert_eq!(face.max_aspect_ratio.is_none(), collapsed);
    }
}

fn elliptic_cylinder(placement: &Pose, oblique_caps: bool) -> (Model, BodyId) {
    use catallax_shapes::{Ellipse, EllipticCylinder, Plane, Point3, Vector3};
    let mut model = Model::new();
    let mut dec = Decider::default();
    let axis = if oblique_caps {
        Vector3::new(1.into(), 0.into(), 1.into())
    } else {
        Vector3::new(0.into(), 0.into(), 1.into())
    };
    let reference = if oblique_caps {
        Vector3::new(0.into(), 1.into(), 0.into())
    } else {
        Vector3::new(1.into(), 0.into(), 0.into())
    };
    let (major_sq, minor_sq) = if oblique_caps { (4, 2) } else { (9, 1) };
    let side = Surface::EllipticCylinder(
        EllipticCylinder::new(
            Point3::origin(),
            axis.clone(),
            reference.clone(),
            major_sq.into(),
            minor_sq.into(),
            &mut dec,
        )
        .unwrap(),
    );
    let surface = model.geom_mut().add_surface(side.transformed(placement));
    let mut side_loops = Vec::new();
    let mut faces = Vec::new();
    let height = if oblique_caps { 2 } else { 4 };
    let cap_axis = Vector3::new(0.into(), 0.into(), 1.into());
    let cap_reference = Vector3::new(1.into(), 0.into(), 0.into());
    for (height, sense) in [(0, Sense::Reversed), (height, Sense::Same)] {
        let x = if oblique_caps { height } else { 0 };
        let center = Point3::new(x.into(), 0.into(), height.into());
        let curve = if oblique_caps {
            Curve::Circle(
                Circle::new(
                    center.clone(),
                    cap_axis.clone(),
                    4.into(),
                    cap_reference.clone(),
                    &mut dec,
                )
                .unwrap(),
            )
        } else {
            Curve::Ellipse(
                Ellipse::new(
                    center.clone(),
                    cap_axis.clone(),
                    cap_reference.clone(),
                    major_sq.into(),
                    minor_sq.into(),
                    &mut dec,
                )
                .unwrap(),
            )
        };
        let curve = model
            .geom_mut()
            .add_curve(curve.transformed(placement).unwrap());
        let edge = model.add_edge(Edge {
            curve,
            sense: Sense::Same,
            start: None,
            end: None,
            tolerance: None,
        });
        let cap = Surface::Plane(
            Plane::new(center, cap_axis.clone(), cap_reference.clone(), &mut dec).unwrap(),
        );
        let cap = model.geom_mut().add_surface(cap.transformed(placement));
        let coedge = model.add_coedge(Coedge { edge, sense });
        let boundary = model.add_loop(Loop::Coedges(vec![coedge]));
        faces.push(model.add_face(Face {
            surface: cap,
            sense,
            loops: vec![boundary],
            tolerance: None,
        }));
        let coedge = model.add_coedge(Coedge {
            edge,
            sense: if sense == Sense::Same {
                Sense::Reversed
            } else {
                Sense::Same
            },
        });
        side_loops.push(model.add_loop(Loop::Coedges(vec![coedge])));
    }
    faces.push(model.add_face(Face {
        surface,
        sense: Sense::Same,
        loops: side_loops,
        tolerance: None,
    }));
    let shell = model.add_shell(Shell { faces });
    let lump = model.add_lump(Lump {
        shells: vec![shell],
    });
    let body = model.add_body(Body {
        kind: BodyKind::Solid,
        lumps: vec![lump],
        wires: Vec::new(),
        marks: MarkLog::new(),
    });
    (model, body)
}

#[test]
fn elliptic_cylinders_share_cap_edges_and_preserve_transformed_charts() {
    let transformed = Pose::new(
        Rotation::from_quaternion(1.into(), 2.into(), 3.into(), 4.into()).unwrap(),
        RVector3::new(7.into(), (-2).into(), 3.into()).into(),
        &mut Decider::default(),
    )
    .unwrap();
    for (placement, oblique_caps) in [
        (Pose::identity(), false),
        (transformed.clone(), false),
        (Pose::identity(), true),
        (transformed, true),
    ] {
        let (model, body) = elliptic_cylinder(&placement, oblique_caps);
        let options = MeshOptions::default();
        let result = mesh_body(&model, body, &options, &mut Decider::default())
            .unwrap()
            .value;
        assert_closed(&result);
        assert_eq!(result.faces.len(), 3);
        assert_eq!(result.edges.len(), 2);
        for face in &result.faces {
            assert!(!face.triangles.is_empty());
            assert!(face.max_chord_error <= options.chord_tolerance);
        }
        assert_eq!(
            result,
            mesh_body(&model, body, &options, &mut Decider::default())
                .unwrap()
                .value
        );
    }
}

#[test]
fn elliptic_normal_and_length_controls_bound_the_returned_facets() {
    use catallax_shapes::Point3;
    for oblique_caps in [false, true] {
        let (model, body) = elliptic_cylinder(&Pose::identity(), oblique_caps);
        let options = MeshOptions {
            angular_deviation: Some(Rational::parse("0.8").unwrap()),
            max_edge_length: Some(Rational::parse("1.5").unwrap()),
            ..MeshOptions::default()
        };
        let result = mesh_body(&model, body, &options, &mut Decider::default())
            .unwrap()
            .value;
        assert_closed(&result);
        assert!(result.unavailable_controls.is_empty());
        for face in &result.faces {
            assert!(face.max_chord_error <= options.chord_tolerance);
            assert_eq!(face.max_angular_deviation, options.angular_deviation);
            let definition = model.face(face.face);
            let surface = model.geom().surface(definition.surface);
            for triangle in &result.triangles[face.triangles.clone()] {
                let points = triangle.vertices.map(|i| result.positions[i]);
                let ab: [f64; 3] = std::array::from_fn(|i| points[1][i] - points[0][i]);
                let ac: [f64; 3] = std::array::from_fn(|i| points[2][i] - points[0][i]);
                let normal: [f64; 3] = std::array::from_fn(|i| {
                    ab[(i + 1) % 3] * ac[(i + 2) % 3] - ab[(i + 2) % 3] * ac[(i + 1) % 3]
                });
                let norm = libm::sqrt(normal.iter().map(|x| x * x).sum());
                for i in 0..3 {
                    assert!(
                        crate::controls::length_squared(points[i], points[(i + 1) % 3])
                            <= Rational::from_ratio(9, 4).unwrap()
                    );
                    let p = points[i].map(|x| catallax_numbers::Real::from(crate::chart::q(x)));
                    let gradient = surface
                        .gradient(&Point3::new(p[0].clone(), p[1].clone(), p[2].clone()))
                        .expect("analytic plane or elliptic cylinder support");
                    let mut analytic = [&gradient.x, &gradient.y, &gradient.z].map(|x| x.to_f64());
                    if definition.sense == Sense::Reversed {
                        analytic = analytic.map(|x| -x);
                    }
                    let anorm = libm::sqrt(analytic.iter().map(|x| x * x).sum());
                    let cosine =
                        (0..3).map(|j| normal[j] * analytic[j]).sum::<f64>() / (norm * anorm);
                    assert!(libm::acos(cosine.clamp(-1.0, 1.0)) <= 0.8 + 1e-10);
                }
            }
        }
        for edge in &result.edges {
            for pair in edge.vertices.windows(2) {
                assert!(
                    crate::controls::length_squared(
                        result.positions[pair[0]],
                        result.positions[pair[1]]
                    ) <= Rational::from_ratio(9, 4).unwrap()
                );
            }
        }
    }
}

fn conic_section(parabola: bool) -> (Model, BodyId) {
    use catallax_intersect::{Component, SurfacePair, intersect_surfaces};
    use catallax_shapes::{Cone, Line, Plane, Point3, PointDef, Vector3};
    use catallax_topology::Vertex;
    let mut model = Model::new();
    let mut dec = Decider::default();
    let vector = |x: i64, y: i64, z: i64| Vector3::new(x.into(), y.into(), z.into());
    let point = |x: i64, y: Rational, z: Rational| Point3::new(x.into(), y.into(), z.into());
    let cone = model.geom_mut().add_surface(Surface::Cone(
        Cone::new(
            Point3::origin(),
            vector(0, 0, 1),
            1.into(),
            vector(1, 0, 0),
            &mut dec,
        )
        .unwrap(),
    ));
    let (origin, normal, height, half_width) = if parabola {
        (
            Point3::new((-1).into(), 0.into(), 0.into()),
            vector(1, 0, -1),
            Rational::one(),
            Rational::one(),
        )
    } else {
        (
            Point3::new(1.into(), 0.into(), 0.into()),
            vector(1, 0, 0),
            Rational::from_ratio(5, 4).unwrap(),
            Rational::from_ratio(3, 4).unwrap(),
        )
    };
    let cut = model.geom_mut().add_surface(Surface::Plane(
        Plane::new(origin, normal, vector(0, 1, 0), &mut dec).unwrap(),
    ));
    let SurfacePair::Meets(components) = intersect_surfaces(model.geom_mut(), cut, cone, &mut dec)
        .unwrap()
        .value
    else {
        panic!("expected a conic section");
    };
    let [Component::Curve { curve: conic, .. }] = components.as_slice() else {
        panic!("expected one conic component");
    };
    let x = if parabola { 0 } else { 1 };
    let vertices = [-half_width.clone(), half_width].map(|y| {
        let point = model
            .geom_mut()
            .add_point(PointDef::Explicit(point(x, y, height.clone())));
        model.add_vertex(Vertex {
            point,
            tolerance: None,
        })
    });
    let line = model.geom_mut().add_curve(Curve::Line(
        Line::new(
            point(x, Rational::zero(), height.clone()),
            vector(0, 1, 0),
            &mut dec,
        )
        .unwrap(),
    ));
    let circle = model.geom_mut().add_curve(Curve::Circle(
        Circle::new(
            point(0, Rational::zero(), height.clone()),
            vector(0, 0, 1),
            catallax_numbers::Real::from(height.clone()).square(),
            vector(1, 0, 0),
            &mut dec,
        )
        .unwrap(),
    ));
    let edges = [*conic, line, circle].map(|curve| {
        let endpoints = if curve == circle && parabola {
            [vertices[1], vertices[0]]
        } else {
            vertices
        };
        model.add_edge(Edge {
            curve,
            sense: Sense::Same,
            start: Some(endpoints[0]),
            end: Some(endpoints[1]),
            tolerance: None,
        })
    });
    let cap = model.geom_mut().add_surface(Surface::Plane(
        Plane::new(
            point(0, Rational::zero(), height),
            vector(0, 0, 1),
            vector(1, 0, 0),
            &mut dec,
        )
        .unwrap(),
    ));
    let same = Sense::Same;
    let reversed = Sense::Reversed;
    let boundaries = if parabola {
        [
            [(0, same), (1, reversed)],
            [(1, same), (2, same)],
            [(2, reversed), (0, reversed)],
        ]
    } else {
        [
            [(0, reversed), (1, same)],
            [(1, reversed), (2, same)],
            [(2, reversed), (0, same)],
        ]
    };
    let faces = [cut, cap, cone]
        .into_iter()
        .enumerate()
        .map(|(i, surface)| {
            let coedges = boundaries[i].map(|(edge, sense)| {
                model.add_coedge(Coedge {
                    edge: edges[edge],
                    sense,
                })
            });
            let boundary = model.add_loop(Loop::Coedges(coedges.to_vec()));
            model.add_face(Face {
                surface,
                sense: if i == 0 && !parabola { reversed } else { same },
                loops: vec![boundary],
                tolerance: None,
            })
        })
        .collect();
    let shell = model.add_shell(Shell { faces });
    let lump = model.add_lump(Lump {
        shells: vec![shell],
    });
    let body = model.add_body(Body {
        kind: BodyKind::Solid,
        lumps: vec![lump],
        wires: Vec::new(),
        marks: MarkLog::new(),
    });
    (model, body)
}

#[test]
fn finite_parabola_and_hyperbola_edges_share_their_planar_and_conical_faces() {
    use catallax_intersect::{CurveForm, curve_form};
    for parabola in [false, true] {
        let (model, body) = conic_section(parabola);
        let conics: Vec<_> = model
            .edges_of_body(body)
            .into_iter()
            .filter(|&edge| {
                let form = curve_form(
                    model.geom(),
                    model.edge(edge).curve,
                    &mut Decider::default(),
                )
                .unwrap();
                if parabola {
                    matches!(form, CurveForm::Parabola { .. })
                } else {
                    matches!(form, CurveForm::Hyperbola { .. })
                }
            })
            .collect();
        assert!(!conics.is_empty(), "fixture must contain an open conic");
        let options = MeshOptions::default();
        let result = mesh_body(&model, body, &options, &mut Decider::default())
            .unwrap()
            .value;
        assert_closed(&result);
        assert_eq!(result.faces.len(), model.faces_of_body(body).len());
        for edge in conics {
            let polyline = result.edges.iter().find(|e| e.edge == edge).unwrap();
            assert_ne!(polyline.vertices.first(), polyline.vertices.last());
            assert!(polyline.max_chord_error <= options.chord_tolerance);
        }
        for face in &result.faces {
            assert!(!face.triangles.is_empty());
            assert!(face.max_chord_error <= options.chord_tolerance);
        }
    }
}

#[test]
fn elliptic_bores_and_partial_trims_keep_shared_boundaries_and_winding() {
    for bore in [true, false] {
        let (mut model, ellipse) = elliptic_cylinder(&Pose::identity(), false);
        let (placement, size, operation) = if bore {
            (
                pose(-5, -5, 1),
                [10.into(), 10.into(), 2.into()],
                BoolOp::Subtract,
            )
        } else {
            (
                pose(0, -5, -1),
                [5.into(), 10.into(), 6.into()],
                BoolOp::Intersect,
            )
        };
        let block = topology::block(&mut model, size, &placement).unwrap();
        let body = boolean(
            &mut model,
            block,
            ellipse,
            operation,
            &mut Decider::default(),
        )
        .unwrap()
        .body;
        let options = MeshOptions::default();
        let result = mesh_body(&model, body, &options, &mut Decider::default())
            .unwrap()
            .value;
        assert_closed(&result);
        assert_eq!(result.faces.len(), model.faces_of_body(body).len());
        let curved = result
            .faces
            .iter()
            .find(|face| {
                matches!(
                    model.geom().surface(model.face(face.face).surface),
                    Surface::EllipticCylinder(_)
                )
            })
            .unwrap();
        assert_eq!(
            model.face(curved.face).sense,
            if bore { Sense::Reversed } else { Sense::Same }
        );
        assert!(curved.max_chord_error <= options.chord_tolerance);
        if !bore {
            assert!(result.positions.iter().all(|p| p[0] >= -1e-12));
        }
    }
}

#[test]
fn oblique_elliptic_cylinder_shares_circular_cap_rails() {
    use catallax_shapes::{EllipticCylinder, Plane};
    let mut model = Model::new();
    let mut dec = Decider::default();
    let p = |[x, y, z]: [i64; 3]| RPoint3::new(x.into(), y.into(), z.into()).into();
    let v = |[x, y, z]: [i64; 3]| RVector3::new(x.into(), y.into(), z.into()).into();
    let side = model.geom_mut().add_surface(Surface::EllipticCylinder(
        EllipticCylinder::new(
            p([0, 0, 0]),
            v([1, 0, 1]),
            v([0, 1, 0]),
            4.into(),
            2.into(),
            &mut dec,
        )
        .unwrap(),
    ));
    let mut rings = Vec::new();
    let mut faces = Vec::new();
    for (center, normal) in [([0, 0, 0], [0, 0, -1]), ([2, 0, 2], [0, 0, 1])] {
        let surface = model.geom_mut().add_surface(Surface::Plane(
            Plane::new(p(center), v(normal), v([1, 0, 0]), &mut dec).unwrap(),
        ));
        let curve = model.geom_mut().add_curve(Curve::Circle(
            Circle::new(p(center), v([0, 0, 1]), 4.into(), v([1, 0, 0]), &mut dec).unwrap(),
        ));
        let edge = model.add_edge(Edge {
            curve,
            sense: Sense::Same,
            start: None,
            end: None,
            tolerance: None,
        });
        rings.push(edge);
        let coedge = model.add_coedge(Coedge {
            edge,
            sense: if normal[2] < 0 {
                Sense::Reversed
            } else {
                Sense::Same
            },
        });
        let ring = model.add_loop(Loop::Coedges(vec![coedge]));
        faces.push(model.add_face(Face {
            surface,
            sense: Sense::Same,
            loops: vec![ring],
            tolerance: None,
        }));
    }
    let loops = rings
        .into_iter()
        .zip([Sense::Same, Sense::Reversed])
        .map(|(edge, sense)| {
            let coedge = model.add_coedge(Coedge { edge, sense });
            model.add_loop(Loop::Coedges(vec![coedge]))
        })
        .collect();
    faces.push(model.add_face(Face {
        surface: side,
        sense: Sense::Same,
        loops,
        tolerance: None,
    }));
    let shell = model.add_shell(Shell { faces });
    let lump = model.add_lump(Lump {
        shells: vec![shell],
    });
    let body = model.add_body(Body {
        kind: BodyKind::Solid,
        lumps: vec![lump],
        wires: Vec::new(),
        marks: MarkLog::new(),
    });
    let options = MeshOptions::default();
    let mesh = mesh_body(&model, body, &options, &mut dec).unwrap().value;
    assert_closed(&mesh);
    for face in &mesh.faces {
        assert!(face.max_chord_error <= options.chord_tolerance);
        for triangle in &mesh.triangles[face.triangles.clone()] {
            for weights in [[1.0 / 3.0; 3], [0.2, 0.3, 0.5]] {
                let p: [f64; 3] = std::array::from_fn(|i| {
                    (0..3)
                        .map(|j| weights[j] * mesh.positions[triangle.vertices[j]][i])
                        .sum()
                });
                let error = if model.face(face.face).surface == side {
                    let major = p[1];
                    let minor = (p[2] - p[0]) / 2.0_f64.sqrt();
                    // Radial projection supplies an independent upper bound on
                    // distance to the ellipse, whose major semi-axis is two.
                    2.0 * ((major * major / 4.0 + minor * minor / 2.0).sqrt() - 1.0).abs()
                } else {
                    p[2].abs().min((p[2] - 2.0).abs())
                };
                assert!(error <= face.max_chord_error.to_f64_nearest() + 1e-12);
            }
        }
    }
}

#[test]
fn torus_trimmed_between_non_grid_latitudes_closes_across_both_seams() {
    let mut model = Model::new();
    let original = topology::torus(&mut model, 3.into(), 1.into(), &Pose::identity()).unwrap();
    let surface = model.face(model.faces_of_body(original)[0]).surface;
    let mut dec = Decider::default();
    let edges: Vec<_> = [18, 12]
        .into_iter()
        .map(|radius| {
            let radius = Rational::from_ratio(radius, 5).unwrap();
            let curve = model.geom_mut().add_curve(Curve::Circle(
                Circle::new(
                    RPoint3::new(0.into(), 0.into(), Rational::from_ratio(4, 5).unwrap()).into(),
                    RVector3::new(0.into(), 0.into(), 1.into()).into(),
                    (&radius * &radius).into(),
                    RVector3::new(3.into(), 4.into(), 0.into()).into(),
                    &mut dec,
                )
                .unwrap(),
            ));
            model.add_edge(Edge {
                curve,
                sense: Sense::Same,
                start: None,
                end: None,
                tolerance: None,
            })
        })
        .collect();
    let faces: Vec<_> = [
        [Sense::Same, Sense::Reversed],
        [Sense::Reversed, Sense::Same],
    ]
    .into_iter()
    .map(|senses| {
        let loops = edges
            .iter()
            .zip(senses)
            .map(|(&edge, sense)| {
                let coedge = model.add_coedge(Coedge { edge, sense });
                model.add_loop(Loop::Coedges(vec![coedge]))
            })
            .collect();
        model.add_face(Face {
            surface,
            sense: Sense::Same,
            loops,
            tolerance: None,
        })
    })
    .collect();
    let upper = faces[0];
    let shell = model.add_shell(Shell { faces });
    let lump = model.add_lump(Lump {
        shells: vec![shell],
    });
    let body = model.add_body(Body {
        kind: BodyKind::Solid,
        lumps: vec![lump],
        wires: Vec::new(),
        marks: MarkLog::new(),
    });
    let options = MeshOptions::default();
    let mesh = mesh_body(&model, body, &options, &mut dec).unwrap().value;
    assert_closed(&mesh);
    for face in &mesh.faces {
        assert!(face.max_chord_error <= options.chord_tolerance);
        for triangle in &mesh.triangles[face.triangles.clone()] {
            let z = triangle
                .vertices
                .iter()
                .map(|&i| mesh.positions[i][2])
                .sum::<f64>()
                / 3.0;
            if face.face == upper {
                assert!(z >= 0.8 - 1e-12);
            } else {
                assert!(z <= 0.8 + 1e-12);
            }
        }
    }
}

#[test]
fn strongly_curved_shared_rails_do_not_emit_boundary_only_ears() {
    let mut model = Model::new();
    let a = topology::cylinder(&mut model, 2.into(), 8.into(), &pose(0, 0, -4)).unwrap();
    let rotation = Rotation::from_quaternion(1.into(), 1.into(), 0.into(), 0.into()).unwrap();
    let placed = Pose::new(
        rotation,
        RVector3::new(0.into(), 4.into(), 0.into()).into(),
        &mut Decider::default(),
    )
    .unwrap();
    let b = topology::cylinder(&mut model, 2.into(), 8.into(), &placed).unwrap();
    let body = boolean(&mut model, a, b, BoolOp::Intersect, &mut Decider::default())
        .unwrap()
        .body;
    let options = MeshOptions::default();
    let mesh = mesh_body(&model, body, &options, &mut Decider::default())
        .unwrap()
        .value;
    assert_closed(&mesh);
    assert_accuracy(&model, &mesh);
    for face in &mesh.faces {
        assert!(face.max_chord_error <= options.chord_tolerance);
    }
    for edge in &mesh.edges {
        let rail: std::collections::BTreeSet<_> = edge.vertices.iter().copied().collect();
        for triangle in &mesh.triangles {
            assert!(
                !triangle.vertices.iter().all(|vertex| rail.contains(vertex)),
                "one rail must not become a zero-volume face ear"
            );
        }
    }
}

#[test]
fn cached_cone_edge_guards_keep_height_and_tolerance_distinct() {
    let mut model = Model::new();
    let body = topology::cone(
        &mut model,
        12.into(),
        0.into(),
        12.into(),
        &Pose::identity(),
    )
    .unwrap();
    let surface = model
        .faces_of_body(body)
        .into_iter()
        .find_map(|face| {
            let surface = model.geom().surface(model.face(face).surface);
            matches!(surface, Surface::Cone(_)).then_some(surface)
        })
        .unwrap();
    let dec = Decider::default();
    let chart = crate::chart::Chart::new(surface, &dec).unwrap();
    let short = [[0.0, 1.0], [0.125, 1.0], [0.0625, 1.0]];
    let tall = short.map(|[u, _]| [u, 10.0]);
    let loose = Rational::parse("1/10").unwrap();
    let tight = Rational::parse("1/100").unwrap();
    assert!(chart.edge_chord_within(&short, &loose, &dec).unwrap());
    assert!(!chart.edge_chord_within(&tall, &loose, &dec).unwrap());
    assert!(!chart.edge_chord_within(&short, &tight, &dec).unwrap());
    assert!(chart.edge_chord_within(&short, &loose, &dec).unwrap());
    // For slope one, height one and an eighth-turn span, the Taylor bound
    // is tau² / 512. Its equality and a smaller rational threshold both
    // overlap the binary64 filter and must keep distinct exact decisions.
    let tau = catallax_numbers::Ball::pi_checked(crate::chart::BITS, &dec)
        .unwrap()
        .hi()
        .mul_pow2(1);
    let equality = (&tau * &tau).mul_pow2(-9);
    let below = &equality - &equality.mul_pow2(-100);
    assert!(chart.edge_chord_within(&short, &equality, &dec).unwrap());
    assert!(!chart.edge_chord_within(&short, &below, &dec).unwrap());
    assert!(chart.edge_chord_within(&short, &equality, &dec).unwrap());
}

#[test]
fn uv_orientation_filters_preserve_strict_sides_at_binary64_limits() {
    use crate::chart::positive_turn;
    let a = [0.0, 0.0];
    let b = [1.0, 1.0];
    assert!(positive_turn(a, b, [1.0, 1.0_f64.next_up()]));
    assert!(!positive_turn(a, b, [1.0, 1.0_f64.next_down()]));
    assert!(!positive_turn(a, b, b));
    let tiny = f64::from_bits(1);
    assert!(positive_turn(a, [tiny, 0.0], [0.0, tiny]));
    assert!(!positive_turn(a, [0.0, tiny], [tiny, 0.0]));
    assert!(positive_turn([-f64::MAX, 0.0], [f64::MAX, 0.0], [0.0, 1.0]));
}

#[test]
fn rendering_answer_preserves_a_proved_mesh() {
    let mut model = Model::new();
    let body = topology::block(
        &mut model,
        [2.into(), 3.into(), 5.into()],
        &Pose::identity(),
    )
    .unwrap();
    let options = MeshOptions::default();
    let strict = mesh_body(&model, body, &options, &mut Decider::default()).unwrap();
    let result = crate::display_mesh_body(
        &model,
        body,
        &options,
        "unchanged-block-v1",
        &mut Decider::default(),
    );
    let catallax_numbers::OperationResult::Proven(answer) = result else {
        panic!("an existing proved block stays proved");
    };
    assert_eq!(answer.value.geometry.positions, strict.value.positions);
    assert_eq!(answer.value.geometry.triangles, strict.value.triangles);
    assert_eq!(
        answer
            .value
            .geometry
            .faces
            .iter()
            .map(|f| (f.face, f.triangles.clone()))
            .collect::<Vec<_>>(),
        strict
            .value
            .faces
            .iter()
            .map(|f| (f.face, f.triangles.clone()))
            .collect::<Vec<_>>()
    );
    assert_eq!(
        answer
            .value
            .geometry
            .edges
            .iter()
            .map(|e| (e.edge, e.vertices.clone()))
            .collect::<Vec<_>>(),
        strict
            .value
            .edges
            .iter()
            .map(|e| (e.edge, e.vertices.clone()))
            .collect::<Vec<_>>()
    );
    assert_eq!(answer.value.source_marks, strict.marks);
    assert_eq!(answer.marks, strict.marks);
}
#[test]
fn surface_boundary_validation_refuses_a_missing_display_facet() {
    let source = catallax_import::read_step(include_bytes!(
        "../../catallax-import/tests/fixtures/surface-square.step"
    ))
    .unwrap();
    let mut model = Model::new();
    let body = catallax_import::build_file(&mut model, &source, None).unwrap()[0];
    let mut mesh = crate::mesh_body(&model, body, &Default::default(), &mut Decider::default())
        .unwrap()
        .value;
    crate::triangulate::check_surface(&model, body, &mesh).unwrap();
    assert!(mesh.triangles.pop().is_some());
    assert_eq!(
        crate::triangulate::check_surface(&model, body, &mesh)
            .unwrap_err()
            .code,
        "mesh.precision-or-budget"
    );
}
