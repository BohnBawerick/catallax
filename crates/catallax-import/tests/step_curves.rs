//! Exact import of the curves and surfaces the kernel builds itself: hyperbolas,
//! ellipses, rings that touch themselves, revolved arcs, trimmed curves and
//! hollow solids.
//!
//! The files are generated here from binary64 numbers, the way public parts
//! are written. No published file is copied.

#[path = "common/step_file.rs"]
mod step_file;

use std::f64::consts::PI;

use catallax_import::tolerant::admission::{self, NativeWarning};
use catallax_import::tolerant::edit::weigh_opened;
use catallax_import::tolerant::opened::{self, BodyView, Tier};
use catallax_import::{ImportRefusal, Imported, apply, sha256_hex};
use catallax_measure::{Accuracy, volume};
use catallax_numbers::{Decider, with_operation_budget};
use catallax_recipe::StepId;
use catallax_step::{Seams, StepOptions, write_step};
use catallax_topology::Model;
use step_file::{DOWN, File, P, X, Z, flag};

/// Imports under the ordinary 20M allowance.
fn import(source: &[u8]) -> (Model, Result<Imported, ImportRefusal>) {
    let mut model = Model::new();
    let (result, work) =
        with_operation_budget(20_000_000, || apply(&mut model, source, "part.step", None));
    assert!(
        !work.exhausted,
        "the import must fit the ordinary allowance"
    );
    (model, result)
}

/// The one exact body's volume, with everything the import records as moved.
fn exact_volume(source: &[u8]) -> f64 {
    let (model, imported) = import(source);
    let imported = imported.unwrap_or_else(|refusal| panic!("{refusal:?}"));
    let [(_, body)] = imported.bodies[..] else {
        panic!("one body")
    };
    for tolerance in &imported.record.face_tolerances {
        assert!(tolerance.deviation_upper_mm.parse::<f64>().unwrap() < 1e-9);
    }
    let measured = volume(&model, body, &Accuracy::default(), &mut Decider::default()).unwrap();
    measured.value.lo.to_f64_nearest()
}

fn close(measured: f64, expected: f64) {
    assert!(
        (measured / expected - 1.0).abs() < 1e-9,
        "{measured} is not {expected}"
    );
}

/// Whether the file's solid is exact, once asked for where opening left the proof.
fn opens_certified(source: &[u8]) -> bool {
    let mut opened = opened::open_step(
        source,
        &sha256_hex(source),
        &StepId::new("import").unwrap(),
        Default::default(),
        &mut Decider::default(),
    )
    .unwrap();
    if opened.bodies()[0].proof_left() {
        opened.prove(0, &mut Decider::default()).unwrap();
    }
    matches!(opened.body(0), Some(BodyView::Certified { .. }))
}

const NUT_FLAT: f64 = 2.75;
const NUT_HEIGHT: f64 = 2.4;
const NUT_BORE: f64 = 1.55;
/// Radius where each chamfer meets its end, and its drop per unit radius.
const NUT_CHAMFER: (f64, f64) = (2.6125, 0.53);

/// A hex nut whose two chamfer cones cut its six flats in hyperbolas.
fn hex_nut() -> Vec<u8> {
    let (inner, slope) = NUT_CHAMFER;
    let corner = NUT_FLAT / (PI / 6.).cos();
    let drop = slope * (corner - inner);
    let mut f = File::default();
    let corners: Vec<[(usize, P); 2]> = (0..6)
        .map(|i| {
            let (s, c) = (PI / 3. * i as f64).sin_cos();
            [drop, NUT_HEIGHT - drop].map(|z| {
                let p = [corner * c, corner * s, z];
                (f.vertex(p), p)
            })
        })
        .collect();
    let posts: Vec<usize> = corners.iter().map(|[a, b]| f.segment(*a, *b)).collect();
    let apex = slope * inner;
    let arches: Vec<[usize; 2]> = (0..6)
        .map(|i| {
            let (s, c) = (PI / 3. * i as f64 + PI / 6.).sin_cos();
            let next = (i + 1) % 6;
            let sizes = format!("{:?},{NUT_FLAT:?}", slope * NUT_FLAT);
            // Each branch runs forwards about its flat's normal from its opening.
            let low = f.on(
                "HYPERBOLA",
                [[NUT_FLAT * c, NUT_FLAT * s, -apex], [-c, -s, 0.], Z],
                &sizes,
            );
            let high = f.on(
                "HYPERBOLA",
                [
                    [NUT_FLAT * c, NUT_FLAT * s, NUT_HEIGHT + apex],
                    [c, s, 0.],
                    DOWN,
                ],
                &sizes,
            );
            [
                f.edge(corners[i][0].0, corners[next][0].0, low),
                f.edge(corners[i][1].0, corners[next][1].0, high),
            ]
        })
        .collect();
    let mut faces = Vec::new();
    for i in 0..6 {
        let (s, c) = (PI / 3. * i as f64 + PI / 6.).sin_cos();
        let plane = f.on("PLANE", [corners[i][0].1, [c, s, 0.], Z], "");
        let around = vec![
            (arches[i][0], true),
            (posts[(i + 1) % 6], true),
            (arches[i][1], false),
            (posts[i], false),
        ];
        faces.push(f.face(plane, &[around], true));
    }
    let rims = [0., NUT_HEIGHT].map(|z| [f.rim(z, inner), f.rim(z, NUT_BORE)]);
    let angle = format!("{inner:?},{:?}", (1. / slope).atan());
    for (end, z, axis) in [(0, 0., Z), (1, NUT_HEIGHT, DOWN)] {
        let up = end == 1;
        let plane = f.on("PLANE", [[0., 0., z], if up { Z } else { DOWN }, X], "");
        let [outer, bore] = rims[end];
        faces.push(f.face(plane, &[vec![(outer, up)], vec![(bore, !up)]], true));
        let cone = f.on("CONICAL_SURFACE", [[0., 0., z], axis, X], &angle);
        let teeth = (0..6)
            .map(|i| if up { i } else { 5 - i })
            .map(|i| (arches[i][end], up))
            .collect();
        faces.push(f.face(cone, &[teeth, vec![(outer, !up)]], true));
    }
    let bore = f.on(
        "CYLINDRICAL_SURFACE",
        [[0., 0., 0.], Z, X],
        &format!("{NUT_BORE:?}"),
    );
    let [low, high] = [rims[0][1], rims[1][1]];
    faces.push(f.face(bore, &[vec![(high, true)], vec![(low, false)]], false));
    f.solid(&faces)
}

#[test]
fn a_chamfered_hex_nut_imports_exactly() {
    let source = hex_nut();
    // The chamfers take slope * (r - inner) off both ends beyond the inner
    // radius. Integrate over one twelfth of the hexagon.
    let (inner, slope) = NUT_CHAMFER;
    let cut = |angle: f64| {
        let r = NUT_FLAT / angle.cos();
        slope * ((r.powi(3) - inner.powi(3)) / 3. - inner * (r * r - inner * inner) / 2.)
    };
    let steps = 2000;
    let h = PI / 6. / steps as f64;
    let sum: f64 = (0..=steps)
        .map(|i| {
            let weight = match i {
                0 => 1.,
                i if i == steps => 1.,
                i if i % 2 == 1 => 4.,
                _ => 2.,
            };
            weight * cut(h * i as f64)
        })
        .sum::<f64>()
        * h
        / 3.;
    let hexagon = 2. * 3f64.sqrt() * NUT_FLAT * NUT_FLAT;
    let expected = (hexagon - PI * NUT_BORE * NUT_BORE) * NUT_HEIGHT - 24. * sum;
    close(exact_volume(&source), expected);
    assert!(opens_certified(&source));

    // Our own writer's nut reads back exactly too.
    let (model, imported) = import(&source);
    let mut written = Vec::new();
    catallax_step::write_step(
        &model,
        &[imported.unwrap().bodies[0].1],
        &Default::default(),
        &mut Decider::default(),
        &mut written,
    )
    .unwrap();
    assert!(String::from_utf8_lossy(&written).contains("=HYPERBOLA("));
    close(exact_volume(&written), expected);

    // A hyperbola that is not where its cone and flat meet is refused.
    let text = String::from_utf8(source).unwrap();
    let written = format!("{:?}", slope * NUT_FLAT);
    let moved = text.replacen(&format!("{written},"), "1.4577,", 1);
    assert_ne!(moved, text);
    assert!(import(moved.as_bytes()).1.is_err());
}

/// The nut's exact proofs take 10 million units. With a hundredth of that it
/// still opens as a solid, because its tolerant one comes first.
#[test]
fn a_nut_opens_as_a_solid_when_its_proofs_run_out() {
    let nut = hex_nut();
    let open = |source: &[u8]| {
        let (opened, work) = with_operation_budget(100_000, || {
            opened::open_step(
                source,
                &sha256_hex(source),
                &StepId::new("nut").unwrap(),
                Default::default(),
                &mut Decider::default(),
            )
            .unwrap()
        });
        assert!(!work.exhausted && work.used <= 100_000);
        opened
    };
    let opened = open(&nut);
    assert_eq!(opened.bodies()[0].tier(), Tier::TolerantSolid);
    let Some(BodyView::Tolerant { import, body }) = opened.body(0) else {
        panic!("a tolerant nut");
    };
    let plain = |warning: &NativeWarning| warning.code == "binary64-pass";
    assert!(import.evidence().warnings.iter().any(plain));
    let solid = &import.bodies()[body];
    let counts = solid.counts();
    assert_eq!((counts.faces, counts.edges, counts.vertices), (11, 22, 16));
    assert!(solid.definition().maximum_tolerance_mm().to_f64_nearest() < 1e-6);
    assert_eq!(import.evidence().native_trims.len(), 44);
    // The body writes and reads back as the same nut.
    let written = import.export_body(body, &mut Decider::default()).unwrap();
    assert_eq!(
        open(written.bytes()).bodies()[0].tier(),
        Tier::TolerantSolid
    );

    // With a chamfer edge moved off its faces, the nut says how far.
    let text = String::from_utf8(nut).unwrap();
    let size = format!("{:?},{NUT_FLAT:?}", NUT_CHAMFER.1 * NUT_FLAT);
    let moved = text.replacen(&size, &format!("{:?},{NUT_FLAT:?}", 2.), 1);
    assert_ne!(moved, text);
    let opened = open(moved.as_bytes());
    let Some(BodyView::Tolerant { import, body }) = opened.body(0) else {
        panic!("a tolerant nut");
    };
    let stated = import.bodies()[body].definition().maximum_tolerance_mm();
    assert!(stated.to_f64_nearest() > 0.1, "{stated}");
}

fn open(source: &[u8]) -> opened::OpenedStep {
    let (opened, work) = with_operation_budget(20_000_000, || {
        opened::open_step(
            source,
            &sha256_hex(source),
            &StepId::new("part").unwrap(),
            Default::default(),
            &mut Decider::default(),
        )
        .unwrap()
    });
    assert!(!work.exhausted);
    opened
}

/// A cone cut by a plane along one of its sides, as a drafted wall cuts a
/// drafted round: the cut's edge is a parabola.
#[test]
fn a_cone_cut_along_its_side_opens_as_a_solid() {
    let s = 0.5f64.sqrt();
    let y = 84f64.sqrt();
    let (a, b) = ([4., -y, 0.], [4., y, 0.]);
    let mut f = File::default();
    let ends = [f.vertex(a), f.vertex(b)];
    let parabola = f.on(
        "PARABOLA",
        [[-3., 0., 7.], [s, 0., s], [s, 0., -s]],
        &format!("{:?}", 3. * s),
    );
    let rim = f.on("CIRCLE", [[0., 0., 0.], Z, X], "10.");
    let cut = f.edge(ends[0], ends[1], parabola);
    let arc = f.edge(ends[1], ends[0], rim);
    let chord = f.segment((ends[0], a), (ends[1], b));
    let wall = f.on(
        "CONICAL_SURFACE",
        [[0., 0., 0.], DOWN, X],
        &format!("10.,{:?}", PI / 4.),
    );
    let bottom = f.on("PLANE", [[0., 0., 0.], DOWN, X], "");
    let flat = f.on("PLANE", [[4., 0., 0.], [s, 0., s], [s, 0., -s]], "");
    let faces = [
        f.face(wall, &[vec![(arc, true), (cut, true)]], true),
        f.face(bottom, &[vec![(arc, false), (chord, false)]], true),
        f.face(flat, &[vec![(chord, true), (cut, false)]], true),
    ];
    let source = f.solid(&faces);
    let opened = open(&source);
    let Some(BodyView::Tolerant { import, body }) = opened.body(0) else {
        panic!("a tolerant solid: {:?}", opened.first_refusal());
    };
    let solid = &import.bodies()[body];
    let counts = solid.counts();
    assert_eq!((counts.faces, counts.edges, counts.vertices), (3, 3, 2));
    assert!(solid.definition().maximum_tolerance_mm().to_f64_nearest() < 1e-6);
    let written = import.export_body(body, &mut Decider::default()).unwrap();
    assert!(String::from_utf8_lossy(written.bytes()).contains("PARABOLA("));
    assert_ne!(open(written.bytes()).bodies()[0].tier(), Tier::SurfaceBody);
}

/// A 10 mm cube with one edge written as a spline of 160 pieces. One of its
/// controls is `off` mm out of the front face, so the edge leaves that face
/// by two thirds of it, between two of the 17 stations.
fn cube_with_a_bump(off: f64) -> Vec<u8> {
    let mut f = File::default();
    let corner = |i: usize| -> P { [0, 1, 2].map(|axis| 10. * ((i >> axis) & 1) as f64) };
    let at: Vec<usize> = (0..8).map(|i| f.vertex(corner(i))).collect();
    let mut edges = std::collections::BTreeMap::new();
    for i in 0..8usize {
        for axis in 0..3 {
            let j = i | (1 << axis);
            if j != i && (i, j) != (4, 5) {
                edges.insert((i, j), f.segment((at[i], corner(i)), (at[j], corner(j))));
            }
        }
    }
    const PIECES: i32 = 160;
    let knot = |i: i32| f64::from(i.clamp(0, PIECES)) / f64::from(PIECES);
    let controls: Vec<String> = (0..PIECES + 3)
        .map(|i| {
            let x = 10. * (knot(i - 2) + knot(i - 1) + knot(i)) / 3.;
            // The knot at 85 of 160 is midway between two stations.
            let y = if i == 86 { -off } else { 0. };
            format!("#{}", f.point([x, y, 10.]))
        })
        .collect();
    let repeats: Vec<&str> = (0..=PIECES)
        .map(|i| if i == 0 || i == PIECES { "4" } else { "1" })
        .collect();
    let knots: Vec<String> = (0..=PIECES).map(|i| format!("{:?}", knot(i))).collect();
    let spline = f.add(format!(
        "B_SPLINE_CURVE_WITH_KNOTS('',3,({}),.UNSPECIFIED.,.F.,.F.,({}),({}),.UNSPECIFIED.)",
        controls.join(","),
        repeats.join(","),
        knots.join(",")
    ));
    edges.insert((4, 5), f.edge(at[4], at[5], spline));
    let sides: [([usize; 4], P, P); 6] = [
        ([0, 2, 3, 1], DOWN, X),
        ([4, 5, 7, 6], Z, X),
        ([0, 1, 5, 4], [0., -1., 0.], X),
        ([2, 6, 7, 3], [0., 1., 0.], X),
        ([0, 4, 6, 2], [-1., 0., 0.], Z),
        ([1, 3, 7, 5], X, Z),
    ];
    let faces: Vec<usize> = sides
        .iter()
        .map(|(ring, normal, reference)| {
            let plane = f.on("PLANE", [corner(ring[0]), *normal, *reference], "");
            let uses: Vec<(usize, bool)> = (0..4)
                .map(|n| {
                    let (a, b) = (ring[n], ring[(n + 1) % 4]);
                    (edges[&(a.min(b), a.max(b))], a < b)
                })
                .collect();
            f.face(plane, &[uses], true)
        })
        .collect();
    f.solid(&faces)
}

/// A unit factor with its type left out, and a name in Latin-1.
#[test]
fn a_file_in_untyped_inches_with_a_latin_name_imports() {
    let text = String::from_utf8(cube_with_a_bump(0.)).unwrap();
    let metric = "(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));";
    let inches = format!(
        "(CONVERSION_BASED_UNIT('INCH',#9001)LENGTH_UNIT()NAMED_UNIT(#9003));\n\
         #9001=LENGTH_MEASURE_WITH_UNIT(25.4,#9002);\n#9002={metric}\n\
         #9003=DIMENSIONAL_EXPONENTS(1.,0.,0.,0.,0.,0.,0.);"
    );
    let named = text
        .replace(metric, &inches)
        .replace("MANIFOLD_SOLID_BREP('',", "MANIFOLD_SOLID_BREP('W?rfel',");
    assert!(named.contains(&inches) && named.contains("W?rfel"));
    let mut source = named.into_bytes();
    let at = source.windows(2).position(|pair| pair == b"W?").unwrap() + 1;
    source[at] = 0xfc;
    close(exact_volume(&source), 254f64.powi(3));
}

/// The tolerance a solid states is the widest gap along its whole edges, in
/// an opening and in the measured import.
#[test]
fn an_edge_that_leaves_its_face_between_the_stations_says_by_how_much() {
    for off in [0.09, 0.3] {
        let source = cube_with_a_bump(off);
        let opened = open(&source);
        let Some(BodyView::Tolerant { import, body }) = opened.body(0) else {
            panic!("a tolerant solid: {:?}", opened.first_refusal());
        };
        let measured = admission::import_step(
            &source,
            &sha256_hex(&source),
            Default::default(),
            &mut Decider::default(),
        )
        .unwrap();
        for solid in [&import.bodies()[body], &measured.bodies()[0]] {
            let stated = solid.definition().maximum_tolerance_mm().to_f64_nearest();
            let gap = off * 2. / 3.;
            assert!((gap - 1e-6..1.003 * gap).contains(&stated), "{stated}");
        }
    }
}

/// A round bar cut square at the bottom and on the slant at the top, so its
/// top edge is one closed ellipse. The top edge's curve comes trimmed.
#[test]
fn a_bar_cut_on_the_slant_imports_exactly() {
    let (radius, height, lean) = (4., 10., 0.3f64);
    let slope = lean.tan();
    let mut f = File::default();
    let low = f.rim(0., radius);
    let end = f.vertex([radius, 0., height + slope * radius]);
    let (s, c) = lean.sin_cos();
    let ellipse = f.on(
        "ELLIPSE",
        [[0., 0., height], [-s, 0., c], [c, 0., s]],
        &format!("{:?},{radius:?}", radius / c),
    );
    let trimmed = f.add(format!(
        "TRIMMED_CURVE('',#{ellipse},(PARAMETER_VALUE(0.)),(PARAMETER_VALUE({:?})),.T.,.PARAMETER.)",
        2. * PI
    ));
    let high = f.edge(end, end, trimmed);
    let wall = f.on(
        "CYLINDRICAL_SURFACE",
        [[0., 0., 0.], Z, X],
        &format!("{radius:?}"),
    );
    let bottom = f.on("PLANE", [[0., 0., 0.], DOWN, X], "");
    let top = f.on("PLANE", [[0., 0., height], [-s, 0., c], [c, 0., s]], "");
    let faces = [
        f.face(wall, &[vec![(low, true)], vec![(high, false)]], true),
        f.face(bottom, &[vec![(low, false)]], true),
        f.face(top, &[vec![(high, true)]], true),
    ];
    let source = f.solid(&faces);
    close(exact_volume(&source), PI * radius * radius * height);
    assert!(opens_certified(&source));
}

/// The volume a flat region turns through, by Pappus: a quarter disc of radius
/// `tube` centred at radius `major`, and the core inside it.
fn rounded_disc(major: f64, tube: f64) -> f64 {
    let quarter = PI * tube * tube / 4.;
    PI * major * major * tube + 2. * PI * (major + 4. * tube / (3. * PI)) * quarter
}

/// A disc whose edge round is wider than its flat, so the round is the outer
/// part of a ring that crosses itself. `surface` adds the round's surface.
fn wide_round(major: f64, tube: f64, surface: impl FnOnce(&mut File) -> (usize, bool)) -> Vec<u8> {
    let mut f = File::default();
    let low = f.rim(0., major + tube);
    let high = f.rim(tube, major);
    let round = surface(&mut f);
    let bottom = f.on("PLANE", [[0., 0., 0.], DOWN, X], "");
    let top = f.on("PLANE", [[0., 0., tube], Z, X], "");
    let faces = [
        f.face(round.0, &[vec![(low, true)], vec![(high, false)]], round.1),
        f.face(bottom, &[vec![(low, false)]], true),
        f.face(top, &[vec![(high, true)]], true),
    ];
    f.solid(&faces)
}

#[test]
fn a_ring_that_touches_itself_imports_exactly() {
    let base = [[0., 0., 0.], Z, X];
    let crossing = wide_round(1., 3., |f| {
        (f.on("DEGENERATE_TOROIDAL_SURFACE", base, "1.,3.,.T."), true)
    });
    close(exact_volume(&crossing), rounded_disc(1., 3.));
    assert!(opens_certified(&crossing));
    let touching = wide_round(3., 3., |f| (f.on("TOROIDAL_SURFACE", base, "3.,3."), true));
    close(exact_volume(&touching), rounded_disc(3., 3.));
    // Radii that were equal before the writer rounded them.
    let nearly = wide_round(2.999999999999999, 3., |f| {
        (f.on("TOROIDAL_SURFACE", base, "2.999999999999999,3."), true)
    });
    close(exact_volume(&nearly), rounded_disc(3., 3.));
    // The inner part of the same ring is another surface.
    let inner = wide_round(1., 3., |f| {
        (f.on("DEGENERATE_TOROIDAL_SURFACE", base, "1.,3.,.F."), true)
    });
    assert!(matches!(
        import(&inner).1,
        Err(ImportRefusal::Unsupported { .. })
    ));
}

/// A disc of height `top - low` whose wall is the outside of a ring about the z
/// axis, each rim in `arcs` arcs.
fn ring_walled(major: f64, tube: f64, [low, top]: [f64; 2], arcs: usize) -> Vec<u8> {
    let mut f = File::default();
    let mut rim = |z: f64| -> Vec<usize> {
        let radius = major + (tube * tube - z * z).sqrt();
        if arcs == 1 {
            return vec![f.rim(z, radius)];
        }
        let ends = [radius, -radius].map(|x| f.vertex([x, 0., z]));
        let circle = [[0., 0., z], Z, X];
        [(0, 1), (1, 0)]
            .map(|(from, to)| {
                let circle = f.on("CIRCLE", circle, &format!("{radius:?}"));
                f.edge(ends[from], ends[to], circle)
            })
            .to_vec()
    };
    let (below, above) = (rim(low), rim(top));
    let along = |rim: &[usize]| rim.iter().map(|edge| (*edge, true)).collect::<Vec<_>>();
    let against = |rim: &[usize]| rim.iter().rev().map(|edge| (*edge, false)).collect();
    let base = [[0., 0., 0.], Z, X];
    let wall = if major < tube {
        let sizes = format!("{major:?},{tube:?},.T.");
        f.on("DEGENERATE_TOROIDAL_SURFACE", base, &sizes)
    } else {
        f.on("TOROIDAL_SURFACE", base, &format!("{major:?},{tube:?}"))
    };
    let bottom = f.on("PLANE", [[0., 0., low], DOWN, X], "");
    let lid = f.on("PLANE", [[0., 0., top], Z, X], "");
    let faces = [
        f.face(wall, &[along(&below), against(&above)], true),
        f.face(bottom, &[against(&below)], true),
        f.face(lid, &[along(&above)], true),
    ];
    f.solid(&faces)
}

/// The volume of a file's one body as it opens.
fn opened_volume(source: &[u8]) -> f64 {
    let dec = &mut Decider::default();
    let step = StepId::new("import").unwrap();
    let opened =
        opened::open_step(source, &sha256_hex(source), &step, Default::default(), dec).unwrap();
    let (weight, _) = weigh_opened(&opened, 0, 1e-9, dec).unwrap();
    weight.volume.value
}

/// A wall above, below and across the widest circle of its ring, whole and in
/// arcs, on a ring and on one that crosses itself, is written with and without
/// seams and holds what it held. The volume is the integral of the disc's area.
#[test]
fn the_outside_of_any_ring_is_written_and_reads_back() {
    let tube = 5_f64;
    let area = |z: f64| (z * (tube * tube - z * z).sqrt() + tube * tube * (z / tube).asin()) / 2.;
    for major in [1., 7.] {
        for [low, top] in [[0., 5.], [-5., 0.], [0., 4.], [-4., 0.], [-3., 4.]] {
            let expected = PI
                * ((major * major + tube * tube) * (top - low)
                    + 2. * major * (area(top) - area(low))
                    - (top * top * top - low * low * low) / 3.);
            for arcs in [1, 2] {
                let name = format!("ring {major}, {low} to {top}, {arcs} arcs");
                let source = ring_walled(major, tube, [low, top], arcs);
                close(opened_volume(&source), expected);
                let (model, imported) = import(&source);
                let body = imported.unwrap().bodies[0].1;
                for seams in [Seams::Legacy, Seams::Required] {
                    let options = StepOptions {
                        seams,
                        ..Default::default()
                    };
                    let mut written = Vec::new();
                    write_step(
                        &model,
                        &[body],
                        &options,
                        &mut Decider::default(),
                        &mut written,
                    )
                    .unwrap_or_else(|refusal| panic!("{name}, {seams:?}: {refusal:?}"));
                    // Cut at its widest circle, a wall is two faces on one ring, and exact
                    // import does not decide whether those overlap.
                    if low >= 0. || top <= 0. {
                        import(&written).1.unwrap();
                    }
                    close(opened_volume(&written), expected);
                }
            }
        }
    }
}

/// The dimpled top of a ring of radii 3 and 5 that crosses itself: from a rim
/// over the ring and down to its axis, where its outer part has no smooth
/// surface. Read as exact it measured 923.55 for 211.98, so it is refused,
/// whether written as the degenerate ring with one rim or as a revolved arc
/// with a seam to the axis.
#[test]
fn a_ring_face_that_reaches_its_axis_is_refused() {
    for revolved in [false, true] {
        let mut f = File::default();
        let rim = f.rim(3., 7.);
        let mut bound = vec![(rim, true)];
        let dome = if revolved {
            let (from, to) = (f.vertex([7., 0., 3.]), f.vertex([0., 0., 4.]));
            let circle = f.on("CIRCLE", [[3., 0., 0.], [0., -1., 0.], X], "5.");
            let seam = f.edge(from, to, circle);
            bound.extend([(seam, true), (seam, false)]);
            let trim = [0.75f64.atan(), (-0.6f64).acos()];
            swept(&mut f, (0., 3.), 5., trim, true)
        } else {
            f.on(
                "DEGENERATE_TOROIDAL_SURFACE",
                [[0., 0., 0.], Z, X],
                "3.,5.,.T.",
            )
        };
        let floor = f.on("PLANE", [[0., 0., 3.], DOWN, X], "");
        let faces = [
            f.face(dome, &[bound], true),
            f.face(floor, &[vec![(rim, false)]], true),
        ];
        let source = f.solid(&faces);
        let refusal = import(&source).1.map(|imported| imported.bodies.len());
        assert!(
            matches!(&refusal, Err(ImportRefusal::Unsupported { type_name, .. })
                if type_name.contains("reaches its axis")),
            "{refusal:?}"
        );
        assert!(!opens_certified(&source));
    }
}

/// The surface an arc of a circle sweeps about the z axis. The circle is in the
/// plane through the axis at `turn` radians from the xz plane, its centre `out`
/// from the axis.
fn swept(
    f: &mut File,
    (turn, out): (f64, f64),
    radius: f64,
    trim: [f64; 2],
    forward: bool,
) -> usize {
    let (sin, cos) = turn.sin_cos();
    let place = [[out * cos, out * sin, 0.], [sin, -cos, 0.], [cos, sin, 0.]];
    let circle = f.on("CIRCLE", place, &format!("{radius:?}"));
    let arc = f.add(format!(
        "TRIMMED_CURVE('',#{circle},(PARAMETER_VALUE({:?})),(PARAMETER_VALUE({:?})),{},.PARAMETER.)",
        trim[0],
        trim[1],
        flag(forward)
    ));
    let (at, up) = (f.point([0., 0., 0.]), f.direction(Z));
    let axis = f.add(format!("AXIS1_PLACEMENT('',#{at},#{up})"));
    f.add(format!("SURFACE_OF_REVOLUTION('',#{arc},#{axis})"))
}

/// The file with every point moved, each number as binary64 adds it.
fn moved(source: &[u8], by: P) -> Vec<u8> {
    let head = "CARTESIAN_POINT('',(";
    let text = std::str::from_utf8(source).unwrap();
    let mut parts = text.split(head);
    let mut out = parts.next().unwrap().to_owned();
    for part in parts {
        let (numbers, rest) = part.split_once(')').unwrap();
        let p: Vec<String> = (numbers.split(',').zip(by))
            .map(|(n, by)| format!("{:?}", n.trim().parse::<f64>().unwrap() + by))
            .collect();
        out += &format!("{head}{}){rest}", p.join(","));
    }
    out.into_bytes()
}

#[test]
fn a_revolved_arc_imports_as_its_sphere_or_ring() {
    // Far from the origin the same arcs are off by more, as their numbers are.
    let places = [[0.; 3], [1000.3, -517.7, 23.1], [10000., 5000., 0.]];
    // An arc turned from the xz plane misses the axis by its last digits, and a
    // ball's centre may be written a trace off it.
    for (turn, trace) in [(0., 0.), (0.7, 0.), (2.1, 3e-17)] {
        // Upwards along the arc the sweep looks outwards; downwards it looks in.
        for (trim, forward) in [([0., PI / 2.], true), ([PI / 2., 0.], false)] {
            let ring = wide_round(1., 3., |f| {
                (swept(f, (turn, 1.), 3., trim, forward), forward)
            });
            for by in places {
                close(exact_volume(&moved(&ring, by)), rounded_disc(1., 3.));
            }
        }
        // A dome of radius 5 over a rim of radius 4, whose cap is 2 high.
        let mut f = File::default();
        let rim = f.rim(3., 4.);
        let dome = swept(&mut f, (turn, trace), 5., [0.6435, PI / 2.], true);
        let floor = f.on("PLANE", [[0., 0., 3.], DOWN, X], "");
        let faces = [
            f.face(dome, &[vec![(rim, true)]], true),
            f.face(floor, &[vec![(rim, false)]], true),
        ];
        let source = f.solid(&faces);
        for by in places {
            close(exact_volume(&moved(&source, by)), PI * 4. * (15. - 2.) / 3.);
        }
    }
}

fn hollow(holes: &[[P; 2]]) -> Vec<u8> {
    let mut f = File::default();
    let outer = f.block([[0.; 3], [10.; 3]], &|p| p, true);
    let voids: Vec<_> = (holes.iter())
        .map(|&hole| f.block(hole, &|p| p, true))
        .collect();
    f.hollowed(&outer, &voids)
}

#[test]
fn a_hollow_solid_imports_with_its_voids() {
    let small = [[1., 1., 1.], [3., 4., 5.]];
    let other = [[5., 5., 5.], [9., 9., 9.]];
    close(exact_volume(&hollow(&[small, other])), 1000. - 24. - 64.);
    // Outside the solid, inside another hollow, or through the wall.
    for bad in [
        [[11., 1., 1.], [12., 2., 2.]],
        [[6., 6., 6.], [7., 7., 7.]],
        [[5., 0.5, 0.5], [12., 2., 2.]],
    ] {
        assert!(import(&hollow(&[other, bad])).1.is_err(), "{bad:?}");
    }
}

/// A block turned to no particular angle with a bore through it. No binary64
/// corner lies on its flats, and the flats are held by a curved face too.
#[test]
fn a_turned_block_with_a_bore_imports_exactly() {
    let turn = |p: P| -> P {
        let (s, c) = 0.7f64.sin_cos();
        let p = [c * p[0] - s * p[1], s * p[0] + c * p[1], p[2]];
        let (s, c) = 0.4f64.sin_cos();
        [p[0], c * p[1] - s * p[2], s * p[1] + c * p[2]]
    };
    let mut f = File::default();
    let corners: Vec<(usize, P)> = [0., 6.]
        .iter()
        .flat_map(|&z| [[0., 0., z], [12., 0., z], [12., 9., z], [0., 9., z]])
        .map(|p| {
            let p = turn(p);
            (f.vertex(p), p)
        })
        .collect();
    let mut sides = Vec::new();
    for i in 0..4 {
        let next = (i + 1) % 4;
        sides.push([
            f.segment(corners[i], corners[next]),
            f.segment(corners[i + 4], corners[next + 4]),
            f.segment(corners[i], corners[i + 4]),
        ]);
    }
    let bore: Vec<usize> = [0., 6.]
        .iter()
        .map(|&z| {
            let at = f.vertex(turn([7., 4., z]));
            let circle = f.on("CIRCLE", [turn([5., 4., z]), turn(Z), turn(X)], "2.");
            f.edge(at, at, circle)
        })
        .collect();
    let mut faces = Vec::new();
    for (i, normal) in [[0., -1., 0.], X, [0., 1., 0.], [-1., 0., 0.]]
        .into_iter()
        .enumerate()
    {
        let plane = f.on("PLANE", [corners[i].1, turn(normal), turn(Z)], "");
        let around = vec![
            (sides[i][0], true),
            (sides[(i + 1) % 4][2], true),
            (sides[i][1], false),
            (sides[i][2], false),
        ];
        faces.push(f.face(plane, &[around], true));
    }
    for (end, normal) in [(0, DOWN), (1, Z)] {
        let plane = f.on("PLANE", [corners[4 * end].1, turn(normal), turn(X)], "");
        let up = end == 1;
        let around = (0..4)
            .map(|i| if up { i } else { 3 - i })
            .map(|i| (sides[i][end], up))
            .collect();
        faces.push(f.face(plane, &[around, vec![(bore[end], !up)]], true));
    }
    let wall = f.on(
        "CYLINDRICAL_SURFACE",
        [turn([5., 4., 0.]), turn(Z), turn(X)],
        "2.",
    );
    faces.push(f.face(
        wall,
        &[vec![(bore[1], true)], vec![(bore[0], false)]],
        false,
    ));
    let source = f.solid(&faces);
    close(exact_volume(&source), 12. * 9. * 6. - PI * 4. * 6.);
}

/// A half-round bar at no particular angle. Its ends are flats with two edges,
/// whose rounded lines and arcs meet a hair off both common corners. The
/// approximate reading must not take the second corner for a crossing.
#[test]
fn a_loop_of_two_edges_is_not_a_crossing() {
    for turn in [0.3f64, 1.1, 2.7] {
        let (radius, height) = (2.7, 5.);
        let (s, c) = turn.sin_cos();
        let mut f = File::default();
        let ends: Vec<[(usize, P); 2]> = [0., height]
            .iter()
            .map(|&z| {
                [1., -1.].map(|side| {
                    let p = [side * radius * c, side * radius * s, z];
                    (f.vertex(p), p)
                })
            })
            .collect();
        let rims: Vec<[usize; 2]> = ends
            .iter()
            .map(|[a, b]| {
                let circle = f.on("CIRCLE", [[0., 0., a.1[2]], Z, X], &format!("{radius:?}"));
                [f.edge(a.0, b.0, circle), f.segment(*b, *a)]
            })
            .collect();
        let posts = [0, 1].map(|i| f.segment(ends[0][i], ends[1][i]));
        let round = f.on(
            "CYLINDRICAL_SURFACE",
            [[0., 0., 0.], Z, X],
            &format!("{radius:?}"),
        );
        let flat = f.on("PLANE", [ends[0][0].1, [s, -c, 0.], Z], "");
        let bottom = f.on("PLANE", [[0., 0., 0.], DOWN, X], "");
        let top = f.on("PLANE", [[0., 0., height], Z, X], "");
        let [low, high] = [rims[0], rims[1]];
        let faces = [
            f.face(
                round,
                &[vec![
                    (low[0], true),
                    (posts[1], true),
                    (high[0], false),
                    (posts[0], false),
                ]],
                true,
            ),
            f.face(
                flat,
                &[vec![
                    (low[1], true),
                    (posts[0], true),
                    (high[1], false),
                    (posts[1], false),
                ]],
                true,
            ),
            f.face(bottom, &[vec![(low[1], false), (low[0], false)]], true),
            f.face(top, &[vec![(high[0], true), (high[1], true)]], true),
        ];
        let source = f.solid(&faces);
        let read = catallax_import::tolerant::admission::import_step(
            &source,
            &sha256_hex(&source),
            Default::default(),
            &mut Decider::default(),
        );
        assert_eq!(read.unwrap().bodies().len(), 1, "turned by {turn}");
    }
}
