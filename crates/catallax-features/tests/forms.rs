//! Smooth forms from cages, against volumes worked by an independent program:
//! Peters' construction in numpy, with three refinements of every face and
//! six Gauss points a piece.

use catallax_features::BuildError;
use catallax_features::form::{form_cage, form_crossing, form_solid, form_surface};
use catallax_features::{EvaluationOutcome, ImportFiles, evaluate_incremental_outcome};
use catallax_import::{sha256_hex, tolerant::opened};
use catallax_measure::weigh::{WITHIN, weigh_body};
use catallax_mesh::preview_body;
use catallax_numbers::{Decider, Rational, with_operation_budget};
use catallax_recipe::{Cage, Role, StepId};
use catallax_shapes::form::FormLayout;
use catallax_topology::numerical::DEFAULT_WORK;
use serde_json::json;

mod form_cages;
use form_cages::{boxed, fixture, inches, sheet, shell, spikes, spindle, strip};

/// Every cage here with its volume from the independent program.
fn cages() -> Vec<(&'static str, Cage, f64)> {
    let mut all: Vec<_> = [
        ("palm-stone", 225057.1671),
        ("grip", 101007.4506),
        ("pod", 203157.4739),
        ("joint", 160259.7428),
        ("mouse", 329174.6538),
        ("bottle", 730304.5908),
    ]
    .map(|(name, volume)| (name, fixture(name), volume))
    .into();
    let joint = fixture("joint");
    all.extend([
        ("seven faces at a point", spindle(7, [1.0, 1.0]), 147151.35),
        (
            "eight faces at a point",
            spindle(8, [1.0, 1.0]),
            156814.5987,
        ),
        ("very flat", spindle(8, [1.0, 0.01]), 1568.145987),
        ("very long", spindle(7, [100.0, 1.0]), 14715135.0),
        ("inches", inches(&joint), 138490.3123),
        ("two thousand faces", boxed([10, 10, 45]), 4478628.143),
        ("no easy face", spikes([4, 8, 14]), 523935.6339),
    ]);
    all
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

#[test]
fn drawn_faces_hold_the_worked_volumes_and_join_smoothly() {
    for (name, cage, expected) in cages() {
        let surface = form_surface(&cage).unwrap();
        assert_eq!(surface.faces.len(), cage.faces.len(), "{name}");
        let found = surface.volume();
        assert!(
            (found / expected - 1.0).abs() < 1e-9,
            "{name}: {found} for {expected}"
        );
        // Along every edge the two faces have the same points and normals.
        let legal = form_cage(&cage).unwrap();
        let size = cage
            .points
            .iter()
            .flat_map(|p| p.0.iter().map(|x| x.value().to_f64_nearest().abs()))
            .fold(0.0, f64::max);
        let at = |face: usize, side: usize, t: f64| {
            let (u, v) = [(t, 0.0), (1.0, t), (1.0 - t, 1.0), (0.0, 1.0 - t)][side];
            surface.faces[face].at(u, v)
        };
        let mut worst = [0.0f64; 2];
        for edge in legal.edges() {
            for i in 0..=16 {
                let t = f64::from(i) / 16.0;
                let (p, n) = at(edge.faces[0], edge.sides[0], t);
                let (q, m) = at(edge.faces[1], edge.sides[1], 1.0 - t);
                for x in 0..3 {
                    worst[0] = worst[0].max((p[x] - q[x]).abs() / size);
                }
                worst[1] = worst[1].max(dot(cross(n, m), cross(n, m)).sqrt());
                assert!(dot(n, m) > 0.0, "{name}");
            }
        }
        assert!(
            worst[0] < 1e-14 && worst[1] < 1e-9,
            "{name}: gap and turn at the edges {worst:?}"
        );
    }
}

/// A box with one end pushed in and out through the other.
fn pushed_through() -> Cage {
    let mut through = boxed([2, 2, 6]);
    for p in &mut through.points {
        if p.0[2].value() == &60.into() {
            for (x, scale) in [(0, "0.3"), (1, "0.3")] {
                let middle = &(p.0[x].value() - &10.into()) * &scale.parse().unwrap();
                p.0[x] = (middle + 10.into()).into();
            }
            p.0[2] = (-30).into();
        }
    }
    through
}

#[test]
fn a_form_that_runs_through_itself_names_both_faces() {
    let crossing = |cage: &Cage| {
        let legal = form_cage(cage).unwrap();
        let surface = form_surface(cage).unwrap();
        form_crossing(&legal, &surface, &mut Decider::default()).unwrap()
    };
    for (name, cage, _) in cages() {
        assert_eq!(crossing(&cage), None, "{name}");
    }
    let through = pushed_through();
    let fault = crossing(&through).unwrap();
    assert_eq!(fault.code, "form.crosses-itself");
    let [a, b] = fault.faces[..] else {
        panic!("{fault:?}")
    };
    let Err(BuildError::Geometry { refusal, .. }) = form_solid(&through, &mut Decider::default())
    else {
        panic!("a form that runs through itself made a solid")
    };
    assert_eq!(refusal.code, "form.crosses-itself");
    assert!(
        refusal
            .detail
            .starts_with(&format!("faces {a} and {b} of the form"))
    );
    // The search counts, and an allowance that is too small stops it.
    for (cage, enough) in [
        (&through, false),
        (&fixture("pod"), false),
        (&through, true),
    ] {
        let limit = if enough { DEFAULT_WORK } else { 100 };
        let (answer, work) =
            with_operation_budget(limit, || form_solid(cage, &mut Decider::default()));
        let Err(BuildError::Geometry { refusal, .. }) = answer else {
            panic!("a solid from an allowance of {limit}")
        };
        if enough {
            assert_eq!(refusal.code, "form.crosses-itself");
            assert!(work.used > 100, "{work:?}");
        } else {
            assert_eq!(refusal.code, "numbers.operation-budget");
        }
    }
    // One of them is at the end that is pierced, the other on the way in.
    let place = |id: u64| through.face_ids.iter().position(|own| *own == id).unwrap();
    let heights = |id: u64| -> Vec<f64> {
        let height = |p: &usize| through.points[*p].0[2].value().to_f64_nearest();
        through.faces[place(id)].iter().map(height).collect()
    };
    assert!(
        [a, b]
            .iter()
            .any(|id| heights(*id).iter().all(|z| *z == 0.0))
    );
    assert!([a, b].iter().any(|id| heights(*id).contains(&-30.0)));
}

/// The cage after a linear map of its points, exactly.
fn mapped(cage: &Cage, map: [[&str; 3]; 3]) -> Cage {
    let map = map.map(|row| row.map(|x| Rational::parse(x).unwrap()));
    let mut cage = cage.clone();
    // What was one mirror image of the other need not be after the map.
    cage.mirror.clear();
    for p in &mut cage.points {
        let old = p.0.each_ref().map(|x| x.value().clone());
        p.0 = std::array::from_fn(|i| {
            let sum = (0..3).fold(Rational::zero(), |sum, j| &sum + &(&map[i][j] * &old[j]));
            sum.into()
        });
    }
    cage
}

/// Stretched along each axis, and turned after that or not.
fn stretched(cage: &Cage, [x, y, z]: [&str; 3], turned: bool) -> Cage {
    let long = mapped(cage, [[x, "0", "0"], ["0", y, "0"], ["0", "0", z]]);
    if !turned {
        return long;
    }
    // By the quaternion 1, 2, 2, 4.
    let turn = [
        ["-0.6", "0", "0.8"],
        ["0.64", "-0.6", "0.48"],
        ["0.48", "0.8", "0.36"],
    ];
    mapped(&long, turn)
}

const STRETCHES: [[&str; 3]; 6] = [
    ["100", "1", "1"],
    ["1000", "1", "1"],
    ["1", "0.001", "1"],
    ["100", "1", "0.1"],
    ["100", "1", "0.01"],
    ["10000", "10", "0.1"],
];

/// A linear map takes a form to the form of the mapped cage, and two walls
/// that meet to two that meet. So the answer may not change with it.
#[test]
fn a_stretched_or_turned_form_gets_the_answer_of_the_form_itself() {
    let crossing = |cage: &Cage| {
        let legal = form_cage(cage).unwrap();
        let surface = form_surface(cage).unwrap();
        let (found, work) = with_operation_budget(DEFAULT_WORK, || {
            form_crossing(&legal, &surface, &mut Decider::default()).unwrap()
        });
        (found.map(|fault| fault.faces), work.used)
    };
    let mut clear: Vec<(String, Cage)> = cages()
        .into_iter()
        .filter(|(_, cage, _)| cage.faces.len() < 100)
        .map(|(name, cage, _)| (name.to_string(), cage))
        .collect();
    clear.push(("a strip".into(), strip()));
    clear.push(("a cube".into(), boxed([1, 1, 1])));
    for (name, cage) in clear {
        let (found, plain) = crossing(&cage);
        assert_eq!(found, None, "{name}");
        for by in STRETCHES {
            for turned in [false, true] {
                let (found, work) = crossing(&stretched(&cage, by, turned));
                assert_eq!(found, None, "{name} {by:?} {turned}");
                assert!(
                    work <= 4 * plain + 1_000,
                    "{name} {by:?} {turned}: {work} and {plain} units"
                );
            }
        }
    }
    // Points rounded to ten decimals leave flat faces a little uneven.
    let mut rounded = stretched(&boxed([3, 3, 4]), ["100", "1", "0.01"], true);
    for p in &mut rounded.points {
        p.0 = p.0.each_ref().map(|x| {
            let near = format!("{:.10}", x.value().to_f64_nearest());
            Rational::parse(&near).unwrap().into()
        });
    }
    assert_eq!(crossing(&rounded).0, None);
    let through = pushed_through();
    for by in STRETCHES {
        for turned in [false, true] {
            let (found, _) = crossing(&stretched(&through, by, turned));
            assert_eq!(found.map(|faces| faces.len()), Some(2), "{by:?} {turned}");
        }
    }
}

/// The proof of each face has to hold after a stretch too.
#[test]
fn long_and_flat_forms_are_solids() {
    let mut all = vec![("a strip".to_string(), strip())];
    for n in [5, 7, 8] {
        all.push((format!("{n} at a point"), spindle(n, [1000.0, 1.0])));
    }
    all.push((
        "a bar".into(),
        stretched(&boxed([1, 1, 1]), ["10000", "1", "1"], false),
    ));
    for name in ["palm-stone", "joint"] {
        for by in [["1000", "1", "1"], ["100", "1", "0.01"]] {
            for turned in [false, true] {
                let cage = stretched(&fixture(name), by, turned);
                all.push((format!("{name} {by:?} {turned}"), cage));
            }
        }
    }
    for (name, cage) in all {
        let (solid, work) =
            with_operation_budget(DEFAULT_WORK, || form_solid(&cage, &mut Decider::default()));
        let solid = solid.unwrap_or_else(|error| panic!("{name}: {error} {work:?}"));
        assert_eq!(solid.counts().unwrap().faces, cage.faces.len(), "{name}");
    }
}

/// The point of a cubic spline at `t`, in rational numbers.
fn exactly(knots: &[Rational], row: &[[Rational; 3]], t: &Rational) -> [Rational; 3] {
    let last = (3..row.len()).rev().find(|k| &knots[*k] < t).unwrap_or(3);
    let mut d: Vec<[Rational; 3]> = row[last - 3..=last].to_vec();
    for round in 1..=3 {
        for i in 0..=3 - round {
            let low = &knots[last - 3 + i + round];
            let high = &knots[last + 1 + i];
            let up = (t - low).checked_div(&(high - low)).unwrap();
            d[i] = std::array::from_fn(|x| &d[i][x] + &(&up * &(&d[i + 1][x] - &d[i][x])));
        }
    }
    d.swap_remove(0)
}

#[test]
fn the_two_faces_of_an_edge_have_one_curve_exactly() {
    let mut unlike = 0;
    for (_, cage, _) in cages()
        .into_iter()
        .filter(|(_, cage, _)| cage.faces.len() < 100)
    {
        let legal = form_cage(&cage).unwrap();
        let faces = FormLayout::new(&legal).exact(&legal);
        let row = |face: usize, side: usize| -> Vec<[Rational; 3]> {
            let (n, all) = (faces[face].count, &faces[face].controls);
            (0..n)
                .map(|i| match side {
                    0 => i * n,
                    1 => (n - 1) * n + i,
                    2 => (n - 1 - i) * n + n - 1,
                    _ => n - 1 - i,
                })
                .map(|i| all[i].clone())
                .collect()
        };
        for edge in legal.edges() {
            let [a, b] = [0, 1].map(|k| row(edge.faces[k], edge.sides[k]));
            let [ka, kb] = edge.faces.map(|f| &faces[f].knots);
            unlike += usize::from(a.len() != b.len());
            // Four points settle each of the eight cubic pieces.
            for i in 0..=24 {
                let t = Rational::from_ratio(i, 24).unwrap();
                let back = &Rational::one() - &t;
                assert_eq!(exactly(ka, &a, &t), exactly(kb, &b, &back));
            }
        }
    }
    assert!(unlike > 0);
}

#[test]
fn the_solid_has_the_faces_that_were_drawn() {
    for (name, cage, _) in cages() {
        let legal = form_cage(&cage).unwrap();
        let drawn = form_surface(&cage).unwrap();
        let exact = FormLayout::new(&legal).exact(&legal);
        for (a, b) in drawn.faces.iter().zip(&exact) {
            assert_eq!((a.id, a.count), (b.id, b.count), "{name}");
            for (p, q) in a.controls.iter().zip(&b.controls) {
                for x in 0..3 {
                    let q = q[x].to_f64_nearest();
                    assert!((p[x] - q).abs() <= 1e-13 * q.abs().max(5000.0), "{name}");
                }
            }
        }
    }
}

#[test]
fn forms_are_checked_solids_that_can_be_written_and_opened_again() {
    let some: Vec<_> = cages()
        .into_iter()
        .filter(|(_, cage, _)| cage.faces.len() < 100)
        .collect();
    for (name, cage, _) in some {
        let within = |what: &str, work: catallax_numbers::OperationWork| {
            assert!(!work.exhausted, "{name}: {what} {work:?}");
        };
        let (solid, work) =
            with_operation_budget(DEFAULT_WORK, || form_solid(&cage, &mut Decider::default()));
        within("build", work);
        let solid = solid.unwrap();
        // One closed ball: a vertex, an edge and a face for each of the cage's.
        let legal = form_cage(&cage).unwrap();
        let counts = solid.counts().unwrap();
        assert_eq!(
            (
                counts.lumps,
                counts.shells,
                counts.vertices,
                counts.edges,
                counts.faces
            ),
            (
                1,
                1,
                cage.points.len(),
                legal.edges().len(),
                cage.faces.len()
            ),
            "{name}"
        );
        let model = solid.model().unwrap();
        let mut named: Vec<u64> = model
            .faces_of_body(solid.body().unwrap())
            .into_iter()
            .map(|face| match model.face_origins(face) {
                [origin] => match origin.role {
                    Role::Form { face } => face,
                    _ => panic!("{name}: {origin:?}"),
                },
                origins => panic!("{name}: {origins:?}"),
            })
            .collect();
        named.sort_unstable();
        assert_eq!(named, cage.face_ids, "{name}");

        if cage.faces.len() < 20 {
            let dec = &mut Decider::default();
            let (weight, weigh_work) = with_operation_budget(DEFAULT_WORK, || {
                weigh_body(solid.model().unwrap(), solid.body().unwrap(), WITHIN, dec)
            });
            within("weigh", weigh_work);
            let weight = weight.unwrap();
            let known = cages()
                .into_iter()
                .find(|(found, _, _)| *found == name)
                .map(|(_, _, volume)| volume);
            if let Some(known) = known {
                let found = weight.volume.value;
                assert!(
                    (found - known).abs() <= weight.volume.error,
                    "{name}: {found} give or take {} for {known}",
                    weight.volume.error
                );
            }
            let (drawn, draw_work) = with_operation_budget(DEFAULT_WORK, || {
                preview_body(
                    solid.model().unwrap(),
                    solid.body().unwrap(),
                    &Default::default(),
                    &mut Decider::default(),
                )
            });
            within("draw", draw_work);
            let drawn = drawn.unwrap();
            assert!(!drawn.triangles.is_empty(), "{name}");
            let (file, work) =
                with_operation_budget(DEFAULT_WORK, || solid.publish(&mut Decider::default()));
            within("write", work);
            opens_as_a_solid(name, &file.unwrap().bytes, DEFAULT_WORK);
        }
    }
}

fn opens_as_a_solid(name: &str, file: &[u8], allowance: u64) {
    let (opened, work) = with_operation_budget(allowance, || {
        opened::open_step(
            file,
            &sha256_hex(file),
            &StepId::new("again").unwrap(),
            Default::default(),
            &mut Decider::default(),
        )
        .unwrap()
    });
    assert!(!work.exhausted, "{name}: {work:?}");
    let [body] = opened.bodies() else {
        panic!("{name}: {} bodies", opened.bodies().len())
    };
    assert_ne!(
        body.tier(),
        opened::Tier::SurfaceBody,
        "{name}: {:?}",
        body.refusal()
    );
}

/// The work a face of a form may take to be written.
const WRITE_WORK_PER_FACE: u64 = 17_000;

/// 2,000 faces with a hard point each are the most a form may have. Writing a
/// form costs work that grows with its faces: about 12,700 a face with hard
/// points, as the file is read back and its curves checked. A third more is
/// allowed, 17,000 a face, which for 2,000 faces is 34 million of the
/// application's 100 million, and opening the file takes less.
#[test]
fn a_form_of_many_hard_points_is_written_and_opened_within_its_share() {
    let cage = spikes([4, 4, 4]);
    let share = WRITE_WORK_PER_FACE * cage.faces.len() as u64;
    let solid = form_solid(&cage, &mut Decider::default()).unwrap();
    let (file, work) = with_operation_budget(share, || solid.publish(&mut Decider::default()));
    assert!(!work.exhausted, "write {work:?}");
    opens_as_a_solid("many hard points", &file.unwrap().bytes, share);
}

#[test]
fn thin_walls_and_many_hard_points_build_within_the_default_allowance() {
    let mut all: Vec<(String, Cage)> = Vec::new();
    for thick in [1.0, 0.1, 0.01, 0.001] {
        all.push((format!("flat sheet {thick}"), sheet(thick, 0.0)));
        all.push((format!("bent sheet {thick}"), sheet(thick, 12.0)));
        all.push((format!("curved shell {thick}"), shell([4, 4], thick)));
    }
    all.push(("every face pulled out".into(), spikes([2, 2, 1])));
    for (name, cage) in all {
        let (solid, work) =
            with_operation_budget(DEFAULT_WORK, || form_solid(&cage, &mut Decider::default()));
        assert!(!work.exhausted, "{name}: {work:?}");
        let solid = solid.unwrap_or_else(|error| panic!("{name}: {error}"));
        assert_eq!(solid.counts().unwrap().faces, cage.faces.len(), "{name}");
    }
}

#[test]
fn a_grid_for_drawing_has_the_points_and_normals_of_the_face() {
    let surface = form_surface(&fixture("joint")).unwrap();
    for face in &surface.faces {
        let grid = face.grid(5);
        assert_eq!(grid.len(), 36);
        for (k, (point, normal)) in grid.into_iter().enumerate() {
            let (p, n) = face.at((k / 6) as f64 / 5.0, (k % 6) as f64 / 5.0);
            for x in 0..3 {
                assert!((point[x] - p[x]).abs() < 1e-12 && (normal[x] - n[x]).abs() < 1e-12);
            }
        }
    }
}

#[test]
fn a_cage_that_is_not_legal_names_what_is_wrong() {
    let base = || fixture("joint");
    let refused = |cage: &Cage| {
        let fault = form_cage(cage).unwrap_err();
        (fault.code, fault.points, fault.faces)
    };
    let mut open = base();
    let lost = open.faces.pop().unwrap();
    let lost_id = open.face_ids.pop().unwrap();
    let (code, points, faces) = refused(&open);
    let mut corners: Vec<u64> = lost.iter().map(|p| open.point_ids[*p]).collect();
    corners.sort_unstable();
    assert_eq!((code, points), ("form.not-closed", corners));
    assert!(faces.len() == 4 && !faces.contains(&lost_id));

    let mut pinched = base();
    pinched.faces[0][1] = pinched.faces[0][0];
    assert_eq!(
        refused(&pinched),
        ("form.face-sides", vec![], vec![pinched.face_ids[0]])
    );

    // A face with too few or too many points is read and then refused.
    for wrong in [vec![0, 1, 2], vec![0, 1, 2, 3, 4]] {
        let mut uneven = base();
        uneven.faces[2] = wrong;
        let text = serde_json::to_string(&uneven).unwrap();
        assert_eq!(
            refused(&serde_json::from_str(&text).unwrap()),
            ("form.face-sides", vec![], vec![uneven.face_ids[2]])
        );
    }

    let mut inside_out = base();
    inside_out.faces.iter_mut().for_each(|face| face.reverse());
    assert_eq!(
        refused(&inside_out),
        ("form.face-sides", vec![], inside_out.face_ids.clone())
    );

    // Nine faces at each end, and a point no face uses.
    assert_eq!(
        refused(&spindle(9, [1.0, 1.0])),
        ("form.point-faces", vec![1, 2], vec![])
    );
    let mut spare = base();
    spare.points.push(spare.points[0].clone());
    spare.point_ids.push(spare.next_id);
    spare.next_id += 1;
    assert_eq!(
        refused(&spare),
        ("form.point-faces", vec![spare.next_id - 1], vec![])
    );

    let mut uneven = fixture("palm-stone");
    uneven.points[0].0[0] = "-60".parse::<i64>().unwrap().into();
    let (code, points, _) = refused(&uneven);
    assert_eq!(code, "form.mirror");
    assert!(points.contains(&uneven.point_ids[0]));

    // Two bodies in one cage.
    let mut two = base();
    let one = base();
    let count = one.points.len();
    for p in &one.points {
        let mut p = p.clone();
        p.0[0] = (p.0[0].value() + &1000.into()).into();
        two.points.push(p);
    }
    two.faces.extend(
        one.faces
            .iter()
            .map(|face| face.iter().map(|p| p + count).collect()),
    );
    two.point_ids = (1..=2 * count as u64).collect();
    two.face_ids = (1000..1000 + two.faces.len() as u64).collect();
    two.next_id = 2000;
    assert_eq!(refused(&two).0, "form.not-closed");

    // What the format itself does not allow.
    let mut later = base();
    later.form = 2;
    assert_eq!(refused(&later).0, "form.cage");
    let mut reused = base();
    reused.next_id = reused.face_ids[0];
    let late: Vec<u64> = reused.face_ids.clone();
    assert_eq!(refused(&reused), ("form.cage", vec![], late));
    let mut stray = fixture("palm-stone");
    stray.mirror[0].points[0][1] = 99;
    let own = stray.point_ids[stray.mirror[0].points[0][0]];
    assert_eq!(refused(&stray), ("form.mirror", vec![own], vec![]));
    stray.mirror[0].points[0] = [99, 100];
    assert_eq!(refused(&stray), ("form.mirror", vec![], vec![]));
    let said = form_cage(&stray).unwrap_err().detail;
    assert!(
        said.contains("places 99 and 100 of the cage's list"),
        "{said}"
    );
    let mut lost = base();
    lost.faces[1][0] = 99;
    assert_eq!(
        refused(&lost),
        ("form.cage", vec![], vec![lost.face_ids[1]])
    );
    let mut twice = base();
    twice.face_ids[1] = twice.face_ids[0];
    assert_eq!(
        refused(&twice),
        ("form.cage", vec![], vec![twice.face_ids[0]])
    );
    let text = serde_json::to_string(&base()).unwrap();
    assert_eq!(serde_json::from_str::<Cage>(&text).unwrap(), base());
    let creased = text.replacen('{', "{\"creases\":[],", 1);
    assert!(serde_json::from_str::<Cage>(&creased).is_err());
}

/// A bend and a twist read the form from the model and still build.
#[test]
fn a_bend_and_a_twist_of_a_form_build() {
    let cage = serde_json::to_value(boxed([1, 1, 1])).unwrap();
    let form = json!({"id": "form", "op": "form", "cage": cage});
    let bend = json!({"id": "bent", "op": "bend", "body": "form", "radius": "400",
        "axis": {"point": ["0", "-500", "0"], "direction": ["0", "0", "1"]},
        "toward": ["0", "1", "0"]});
    let twist = json!({"id": "turned", "op": "twist", "body": "form",
        "axis": {"point": ["5", "5", "0"], "direction": ["0", "0", "1"]},
        "angle": "5", "length": "20"});
    for (name, step) in [("bend", bend), ("twist", twist)] {
        let recipe = json!({"format": catallax_recipe::FORMAT_V6, "name": name,
            "steps": [form.clone(), step.clone()], "result": step["id"]});
        let recipe = catallax_recipe::Recipe::parse(&recipe.to_string()).unwrap();
        let (built, work) = with_operation_budget(DEFAULT_WORK, || {
            evaluate_incremental_outcome(
                &recipe,
                None,
                &ImportFiles::new(),
                &mut Decider::default(),
            )
        });
        assert!(!work.exhausted, "{name}: {work:?}");
        let built = built.unwrap_or_else(|error| panic!("{name}: {error}"));
        let EvaluationOutcome::Model(built) = built;
        assert!(
            built.checkpoint().is_none() && built.opened().is_none(),
            "a fitted body"
        );
        assert!(built.deform_bounds().is_some(), "{name}");
        assert_eq!(built.counts().unwrap().faces, 6, "{name}");
    }
}

/// Two walls nearer to each other than the tolerances of what joins them are
/// refused, as in every fitted body, near the origin and far from it.
#[test]
fn a_plate_thinner_than_its_tolerances_is_refused() {
    let plate = stretched(&boxed([3, 3, 1]), ["10/3", "10/3", "0.00000001"], false);
    let mut far = plate.clone();
    for point in &mut far.points {
        let x = point.0[0].value() + &Rational::from_i64(100_000);
        point.0[0] = x.into();
    }
    for cage in [plate, far] {
        let (built, work) =
            with_operation_budget(DEFAULT_WORK, || form_solid(&cage, &mut Decider::default()));
        let BuildError::Geometry { refusal, .. } = built.unwrap_err() else {
            panic!("a geometric refusal: {work:?}");
        };
        assert_eq!(refusal.code, "numerical.tolerance-pair", "{refusal:?}");
    }
}

/// A form is refused where its own file could not be opened again: here a
/// plate of 100 by 100 mm and 0.000001 mm, which is farther apart than its
/// tolerances and nearer than the file can say.
#[test]
fn a_wall_too_thin_for_its_file_is_refused_when_built() {
    let plate = stretched(&boxed([3, 3, 1]), ["10/3", "10/3", "0.0000001"], false);
    let (built, work) =
        with_operation_budget(DEFAULT_WORK, || form_solid(&plate, &mut Decider::default()));
    let BuildError::Geometry { refusal, .. } = built.unwrap_err() else {
        panic!("a geometric refusal: {work:?}");
    };
    assert_eq!(refusal.code, "tolerant.trace", "{refusal:?}");
}
