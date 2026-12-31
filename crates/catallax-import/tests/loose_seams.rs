//! A half ball and a pointed cone whose surfaces lean from their own seams by what a
//! direction of a few digits leaves out, so that the seam ends beside the pole or the
//! tip. Volumes by formula.
#[path = "common/step_file.rs"]
mod step_file;

use catallax_import::sha256_hex;
use catallax_import::tolerant::edit::{weigh_opened, write_opened};
use catallax_import::tolerant::opened::{OpenedStep, open_step};
use catallax_measure::weigh::WITHIN;
use catallax_numbers::{Decider, with_operation_budget};
use catallax_recipe::StepId;
use std::collections::BTreeMap;
use std::f64::consts::PI;
use step_file::{DOWN, File, P, X, Z};

const RADIUS: f64 = 9.0;
const HEIGHT: f64 = 14.0;

/// Turned to no particular angle: a part that stands straight opens as an exact solid.
fn turned(p: P) -> P {
    let (s, c) = 0.7f64.sin_cos();
    let p = [c * p[0] - s * p[1], s * p[0] + c * p[1], p[2]];
    let (s, c) = 0.4f64.sin_cos();
    [p[0], c * p[1] - s * p[2], s * p[1] + c * p[2]]
}

/// A round top on a flat, cut open along a seam in the plane of x and z.
fn topped(lean: f64, cone: bool) -> Vec<u8> {
    let mut f = File::default();
    let up = [lean, 0.7 * lean, 1.0];
    let (rim, top) = (
        [RADIUS, 0.0, 0.0],
        [0.0, 0.0, if cone { HEIGHT } else { RADIUS }],
    );
    let [low, high] = [rim, top].map(|p: P| f.vertex(turned(p)));
    let circle = f.on("CIRCLE", [[0.0; 3], Z, X].map(turned), "9.0");
    let round = f.edge(low, low, circle);
    let (surface, seam) = if cone {
        // It narrows upwards, so it is written from its tip down.
        let down = up.map(|c| -c);
        let angle = (RADIUS / HEIGHT).atan();
        let surface = f.on(
            "CONICAL_SURFACE",
            [top, down, X].map(turned),
            &format!("0.0,{angle:?}"),
        );
        (surface, f.segment((low, turned(rim)), (high, turned(top))))
    } else {
        let surface = f.on("SPHERICAL_SURFACE", [[0.0; 3], up, X].map(turned), "9.0");
        let circle = f.on("CIRCLE", [[0.0; 3], [0.0, -1.0, 0.0], X].map(turned), "9.0");
        (surface, f.edge(low, high, circle))
    };
    let flat = f.on("PLANE", [[0.0; 3], DOWN, X].map(turned), "");
    let faces = [
        f.face(
            surface,
            &[vec![(round, true), (seam, true), (seam, false)]],
            true,
        ),
        f.face(flat, &[vec![(round, false)]], true),
    ];
    f.solid(&faces)
}

/// A quarter of a ball between two flats through its axis, which leans from the ball's own.
/// Both edges of the round face run from pole to pole, or beside them where the flats are
/// `aside` of the axis. Its corners are `loose` by so much.
fn quarter(lean: f64, aside: f64, loose: f64) -> Vec<u8> {
    let mut f = File::default();
    let up = [lean, 0.7 * lean, 1.0];
    let high = (RADIUS * RADIUS - 2.0 * aside * aside).sqrt();
    let [top, bottom] = [high, -high].map(|z| [aside, aside, z]);
    let own = format!("{:?}", (RADIUS * RADIUS - aside * aside).sqrt());
    let [high, low] = [(top, 0.8), (bottom, -0.6)]
        .map(|([x, y, z], by): (P, f64)| f.vertex(turned([x + by * loose, y - 0.5 * loose, z])));
    let y = [0.0, 1.0, 0.0];
    // Each counts from the bottom, out by its own side, and passes the corners by a little
    // as the digits of its own directions have it.
    let halves = [(X, 0.6), (y, -0.8)].map(|(out, by): (P, f64)| {
        let across = [-out[1], out[0], by * lean];
        let centre = [aside * out[1], aside * out[0], 0.0];
        let ways = [across.map(|c| -c), DOWN].map(turned);
        let circle = f.on("CIRCLE", [turned(centre), ways[0], ways[1]], &own);
        f.edge(low, high, circle)
    });
    let middle = f.segment((low, turned(bottom)), (high, turned(top)));
    let ball = f.on("SPHERICAL_SURFACE", [[0.0; 3], up, X].map(turned), "9.0");
    let flats = [
        f.on("PLANE", [bottom, y.map(|c| -c), X].map(turned), ""),
        f.on("PLANE", [bottom, X.map(|c| -c), y].map(turned), ""),
    ];
    let faces = [
        f.face(ball, &[vec![(halves[1], true), (halves[0], false)]], true),
        f.face(flats[0], &[vec![(halves[0], true), (middle, false)]], true),
        f.face(flats[1], &[vec![(middle, true), (halves[1], false)]], true),
    ];
    f.solid(&faces)
}

/// How far the flat is from the middle of the ball.
const FLAT: f64 = 8.5;

/// A half ball with a flat across its seam, half way up: the seam is in two pieces. The
/// lower one runs beside its corners, at an angle of `aside` round the axis.
fn flattened(lean: f64, aside: f64) -> Vec<u8> {
    let mut f = File::default();
    let up = [lean, 0.7 * lean, 1.0];
    let half = 0.5_f64.sqrt();
    let wide = (RADIUS * RADIUS - FLAT * FLAT).sqrt();
    let on = |out: f64, down: f64| [half * (out + down), 0.0, half * (out - down)];
    let ends = [
        [RADIUS, 0.0, 0.0],
        on(FLAT, wide),
        on(FLAT, -wide),
        [0.0, 0.0, RADIUS],
    ];
    let [rim, below, above, top] = ends.map(|p: P| f.vertex(turned(p)));
    let circle = f.on("CIRCLE", [[0.0; 3], Z, X].map(turned), "9.0");
    let round = f.edge(rim, rim, circle);
    let circles = [aside, 0.0].map(|angle: f64| {
        let (s, c) = angle.sin_cos();
        f.on(
            "CIRCLE",
            [[0.0; 3], [s, -c, 0.0], [c, s, 0.0]].map(turned),
            "9.0",
        )
    });
    let seams = [
        f.edge(rim, below, circles[0]),
        f.edge(above, top, circles[1]),
    ];
    let frame = [on(FLAT, 0.0), on(1.0, 0.0), on(0.0, 1.0)];
    let circle = f.on("CIRCLE", frame.map(turned), &format!("{wide:?}"));
    let arcs = [f.edge(below, above, circle), f.edge(above, below, circle)];
    let ball = f.on("SPHERICAL_SURFACE", [[0.0; 3], up, X].map(turned), "9.0");
    let across = f.on("PLANE", frame.map(turned), "");
    let flat = f.on("PLANE", [[0.0; 3], DOWN, X].map(turned), "");
    let outline = vec![
        (round, true),
        (seams[0], true),
        (arcs[1], false),
        (seams[1], true),
        (seams[1], false),
        (arcs[0], false),
        (seams[0], false),
    ];
    let faces = [
        f.face(ball, &[outline], true),
        f.face(across, &[vec![(arcs[0], true), (arcs[1], true)]], true),
        f.face(flat, &[vec![(round, false)]], true),
    ];
    f.solid(&faces)
}

/// The entities of a file by their numbers.
fn entities(file: &str) -> BTreeMap<&str, &str> {
    (file.split(";\n"))
        .filter_map(|line| line.trim().strip_prefix('#')?.split_once('='))
        .map(|(id, body)| (id.trim(), body.trim()))
        .collect()
}

/// The entities that one names, in order.
fn refs<'a>(entities: &BTreeMap<&str, &'a str>, id: &str) -> Vec<&'a str> {
    let ends = |c: char| !c.is_ascii_digit();
    let parts = entities[id].split('#').skip(1);
    parts.filter_map(|part| part.split(ends).next()).collect()
}

/// The coordinates of a point or a direction.
fn numbers(entities: &BTreeMap<&str, &str>, id: &str) -> P {
    let (_, inside) = entities[id].rsplit_once('(').unwrap();
    let found: Vec<f64> = (inside.trim_end_matches(')').split(','))
        .map(|x| x.trim().parse().unwrap())
        .collect();
    found.try_into().unwrap()
}

fn less(a: P, b: P) -> P {
    [0, 1, 2].map(|i| a[i] - b[i])
}

fn long(a: P) -> f64 {
    a.iter().map(|x| x * x).sum::<f64>().sqrt()
}

/// How far a point is along a unit direction, and how far out of the line of it.
fn along(p: P, way: P) -> [f64; 2] {
    let far = (0..3).map(|i| p[i] * way[i]).sum::<f64>();
    [far, long(less(p, way.map(|x| far * x)))]
}

/// The first point that a shape names, its first direction at length one, and its sizes.
fn placed(entities: &BTreeMap<&str, &str>, id: &str) -> (P, P, Vec<f64>) {
    let own = refs(entities, id);
    let at = if entities[own[0]].starts_with("AXIS2") {
        refs(entities, own[0])
    } else {
        // A line has a point and a vector.
        vec![own[0], refs(entities, own[1])[0]]
    };
    let (o, z) = (numbers(entities, at[0]), numbers(entities, at[1]));
    let (_, inside) = entities[id].trim_end_matches(')').split_once('#').unwrap();
    let sizes = inside.split(',').filter_map(|x| x.trim().parse().ok());
    (o, z.map(|x| x / long(z)), sizes.collect())
}

/// How near a corner of a file comes to where its own ball or cone closes.
fn to_the_pole(file: &str) -> f64 {
    let entities = entities(file);
    let mut poles: Vec<P> = Vec::new();
    for (id, body) in &entities {
        let ball = body.starts_with("SPHERICAL_SURFACE");
        if ball || body.starts_with("CONICAL_SURFACE") {
            let (o, z, sizes) = placed(&entities, id);
            let ends = match sizes[..] {
                [.., r] if ball => vec![r, -r],
                [.., r, angle] => vec![-r / angle.tan()],
                _ => panic!("{body}"),
            };
            poles.extend(ends.iter().map(|far| [0, 1, 2].map(|i| o[i] + far * z[i])));
        }
    }
    assert!(!poles.is_empty(), "no ball and no cone");
    (entities.iter())
        .filter(|(_, body)| body.starts_with("VERTEX_POINT"))
        .map(|(id, _)| numbers(&entities, refs(&entities, id)[0]))
        .flat_map(|p| poles.iter().map(move |pole| long(less(p, *pole))))
        .fold(f64::INFINITY, f64::min)
}

/// How far a corner of a file is from the circles and lines of its own edges, at most.
fn off_its_edges(file: &str) -> f64 {
    let entities = entities(file);
    let mut most = 0.0_f64;
    for (id, _) in (entities.iter()).filter(|(_, body)| body.starts_with("EDGE_CURVE")) {
        let own = refs(&entities, id);
        let mut curve = own[2];
        if entities[curve].contains("_CURVE") {
            curve = refs(&entities, curve)[0];
        }
        let round = entities[curve].starts_with("CIRCLE");
        assert!(round || entities[curve].starts_with("LINE"), "{curve}");
        let (o, z, sizes) = placed(&entities, curve);
        for corner in &own[..2] {
            let p = numbers(&entities, refs(&entities, corner)[0]);
            let [far, out] = along(less(p, o), z);
            let off = if round {
                far.hypot(out - sizes.last().unwrap())
            } else {
                out
            };
            most = most.max(off);
        }
    }
    most
}

fn opened(bytes: &[u8]) -> OpenedStep {
    let step = StepId::new("part").unwrap();
    let dec = &mut Decider::default();
    with_operation_budget(20_000_000, || {
        open_step(bytes, &sha256_hex(bytes), &step, Default::default(), dec)
    })
    .0
    .unwrap()
}

fn weight(opened: &OpenedStep) -> [f64; 2] {
    let dec = &mut Decider::default();
    let (weight, _) = weigh_opened(opened, 0, WITHIN, dec).unwrap();
    [weight.volume.value, weight.volume.error]
}

/// The edges on curved faces of a file that have no curve of their own in the
/// parameters of the face, and the seams that have one curve twice.
fn unplaced(file: &str) -> Vec<String> {
    let entities = entities(file);
    let refs = |id: &str| refs(&entities, id);
    let is = |id: &str, kind: &str| entities[id].starts_with(kind);
    let mut wrong = Vec::new();
    for (face, _) in entities
        .iter()
        .filter(|(_, body)| body.starts_with("ADVANCED_FACE"))
    {
        let own = refs(face);
        let (surface, bounds) = own.split_last().unwrap();
        if is(surface, "PLANE") {
            continue;
        }
        for ring in bounds
            .iter()
            .map(|bound| refs(bound)[0])
            .filter(|ring| is(ring, "EDGE_LOOP"))
        {
            for edge in refs(ring)
                .iter()
                .map(|oriented| *refs(oriented).last().unwrap())
            {
                let curve = *refs(edge).last().unwrap();
                let copies: Vec<&str> = (refs(curve).into_iter().skip(1))
                    .filter(|copy| is(copy, "PCURVE") && refs(copy)[0] == *surface)
                    .collect();
                // Where each starts: the first point that its curve names.
                let start = |copy: &str| {
                    let place = refs(refs(copy)[1])[0].to_owned();
                    let first = refs(&place)[0].to_owned();
                    entities[first.as_str()].to_owned()
                };
                let twice = matches!(copies[..], [a, b] if start(a) == start(b));
                if copies.is_empty() || twice {
                    wrong.push(format!("edge #{edge} on #{surface}: {copies:?}"));
                }
            }
        }
    }
    wrong
}

#[test]
fn a_seam_that_ends_beside_its_pole_goes_to_it() {
    let cap = RADIUS - FLAT;
    let half = 2.0 * PI * RADIUS.powi(3) / 3.0;
    let kinds = [
        ("half ball", half),
        ("quarter", 0.5 * half),
        ("cone", PI * RADIUS * RADIUS * HEIGHT / 3.0),
        (
            "flattened",
            half - PI * cap * cap * (3.0 * RADIUS - cap) / 3.0,
        ),
    ];
    for (kind, truth) in kinds {
        let mut loose = 0;
        for lean in [0.0, 1e-7, 3e-6, 4e-5, 5e-4] {
            let name = format!("{kind}, lean {lean}");
            let cone = kind == "cone";
            let first = opened(&match kind {
                "flattened" => flattened(lean, 0.0),
                "quarter" => quarter(lean, 0.0, 0.0),
                _ => topped(lean, cone),
            });
            let [volume, error] = weight(&first);
            let own = &first.bodies()[0];
            eprintln!(
                "LOOK {name} {:?} {:?} {:?} {:?} {:?} {volume} {error} {truth}",
                own.tier(),
                own.approximate(),
                own.changes(),
                own.moved(),
                own.checked_refusal()
            );
            assert!(
                (volume - truth).abs() <= error + truth * lean,
                "{name}: {volume}, not {truth}"
            );
            if first.exact(0).is_some() {
                continue;
            }
            loose += 1;
            let saved = write_opened(&first, 0, &mut Decider::default()).unwrap();
            let bytes = saved.bytes;
            let text = std::str::from_utf8(&bytes).unwrap();
            let wrong = unplaced(text);
            assert!(wrong.is_empty(), "{name}: {wrong:?}");
            let off = off_its_edges(text);
            assert!(off <= 1e-6, "{name}: a corner is {off} mm off its edges");
            // A ball may be written about another axis than it was read with, and then has
            // no corner at a pole.
            if matches!(kind, "half ball" | "cone") {
                let off = to_the_pole(text);
                assert!(
                    off <= 1e-6,
                    "{name}: the face is not open at its pole, {off} mm off"
                );
            }
            let again = weight(&opened(&bytes))[0];
            assert!(
                (again - volume).abs() <= 1e-6 * truth,
                "{name}: {again} once saved, was {volume}"
            );
        }
        // An exact solid is written another way.
        assert!(loose >= 3, "{kind}: {loose} opened within a tolerance");
    }
}

/// Edges of a loose file miss each other at their corners. Away from a pole that is no
/// reason to leave a face without the curves of its edges.
#[test]
fn a_seam_that_runs_beside_its_corners_keeps_its_curves() {
    let first = opened(&flattened(0.0, 2e-3));
    assert!(first.exact(0).is_none(), "an exact solid");
    let saved = write_opened(&first, 0, &mut Decider::default()).unwrap();
    let bytes = saved.bytes;
    let wrong = unplaced(std::str::from_utf8(&bytes).unwrap());
    assert!(wrong.is_empty(), "{wrong:?}");
}

/// A quarter of the ball, less a slab along each flat. They overlap along the axis.
fn less_two_slabs(aside: f64) -> f64 {
    let half = PI * RADIUS * RADIUS / 2.0;
    PI * RADIUS.powi(3) / 3.0 - 2.0 * half * aside + 2.0 * RADIUS * aside * aside
}

/// A corner that is cut 0.03 mm beside the pole and written 0.003 mm off is no corner meant
/// for the pole: it stays, and the part has its weight.
#[test]
fn a_loose_corner_that_was_cut_beside_the_pole_stays_there() {
    let aside = 0.021;
    let truth = less_two_slabs(aside);
    let [volume, error] = weight(&opened(&quarter(0.0, aside, 0.003)));
    assert!(
        (volume - truth).abs() <= error + 1e-4 * truth,
        "{volume}, not {truth}"
    );
}

/// Two edges that both go through the pole and a corner 0.003 mm beside it: the corner is off,
/// and goes to them.
#[test]
fn a_loose_corner_of_edges_through_the_pole_goes_to_it() {
    let first = opened(&quarter(0.0, 0.0, 0.003));
    assert!(first.exact(0).is_none(), "an exact solid");
    let [volume, error] = weight(&first);
    let truth = PI * RADIUS.powi(3) / 3.0;
    assert!(
        (volume - truth).abs() <= error + 1e-6 * truth,
        "{volume}, not {truth}"
    );
    let saved = write_opened(&first, 0, &mut Decider::default()).unwrap();
    let bytes = saved.bytes;
    let off = off_its_edges(std::str::from_utf8(&bytes).unwrap());
    assert!(off <= 1e-6, "the corner is {off} mm off its edges");
}

/// How far the axis of the one ball in a file goes along the axis that it was made with.
fn along_the_axis(text: &str) -> f64 {
    let entity = |id: &str| {
        let start = format!("#{id}=");
        let line = text
            .split(";\n")
            .map(str::trim)
            .find_map(|line| line.strip_prefix(&start));
        line.unwrap().to_owned()
    };
    let refs = |body: &str| -> Vec<String> {
        let ends = |c: char| !c.is_ascii_digit();
        let parts = body.split('#').skip(1);
        parts
            .filter_map(|part| part.split(ends).next().map(str::to_owned))
            .collect()
    };
    let faces = text
        .split(";\n")
        .filter(|line| line.contains("=ADVANCED_FACE("));
    let balls: Vec<String> = faces
        .map(|face| entity(refs(face).last().unwrap()))
        .filter(|surface| surface.starts_with("SPHERICAL_SURFACE"))
        .collect();
    let [ball] = &balls[..] else {
        panic!("{balls:?}")
    };
    let way = entity(&refs(&entity(&refs(ball)[0]))[1]);
    let way: Vec<f64> = (way
        .split(['(', ')'])
        .find(|part| part.matches(',').count() == 2))
    .unwrap()
    .split(',')
    .map(|x| x.trim().parse().unwrap())
    .collect();
    way.iter().zip(turned(Z)).map(|(a, b)| a * b).sum()
}

/// Half a ball, cut through its axis. The rim goes through both poles between its corners.
fn halved() -> Vec<u8> {
    let mut f = File::default();
    let [left, right] = [-RADIUS, RADIUS].map(|x| f.vertex(turned([x, 0.0, 0.0])));
    let y = [0.0, 1.0, 0.0];
    let circle = f.on("CIRCLE", [[0.0; 3], y, X].map(turned), "9.0");
    let arcs = [f.edge(right, left, circle), f.edge(left, right, circle)];
    let ball = f.on("SPHERICAL_SURFACE", [[0.0; 3], Z, X].map(turned), "9.0");
    let flat = f.on("PLANE", [[0.0; 3], y.map(|c| -c), X].map(turned), "");
    let faces = [
        f.face(ball, &[vec![(arcs[0], true), (arcs[1], true)]], true),
        f.face(flat, &[vec![(arcs[1], false), (arcs[0], false)]], true),
    ];
    f.solid(&faces)
}

/// An edge that goes through a pole has no curve in the parameters there. The ball is written
/// so that its edges miss the poles or end at them.
#[test]
fn a_ball_cut_through_its_poles_keeps_its_volume_once_saved() {
    let first = opened(&halved());
    assert!(first.exact(0).is_none(), "an exact solid");
    let [volume, error] = weight(&first);
    let truth = 2.0 * PI * RADIUS.powi(3) / 3.0;
    assert!(
        (volume - truth).abs() <= error + 1e-9 * truth,
        "{volume}, not {truth}"
    );
    let saved = write_opened(&first, 0, &mut Decider::default()).unwrap();
    let bytes = saved.bytes;
    let wrong = unplaced(std::str::from_utf8(&bytes).unwrap());
    assert!(wrong.is_empty(), "{wrong:?}");
    let again = weight(&opened(&bytes))[0];
    assert!(
        (again - volume).abs() <= 1e-6 * truth,
        "{again} once saved, was {volume}"
    );
}

/// Two flats that miss the axis of a ball by 0.02 mm meet beside its pole. The edges go most
/// of the way round there, and a reader has them cross. The ball is written about another
/// axis, and has no curves in the parameters of its own.
#[test]
fn a_ball_with_a_corner_beside_its_pole_is_written_about_another_axis() {
    let aside = 0.02;
    let truth = less_two_slabs(aside);
    let first = opened(&quarter(1e-6, aside, 0.0));
    let [volume, error] = weight(&first);
    assert!(
        (volume - truth).abs() <= error + 1e-4 * truth,
        "{volume}, not {truth}"
    );
    assert!(first.exact(0).is_none(), "an exact solid");
    let saved = write_opened(&first, 0, &mut Decider::default()).unwrap();
    let bytes = saved.bytes;
    let text = std::str::from_utf8(&bytes).unwrap();
    let along = along_the_axis(text);
    assert!(along.abs() < 0.9, "the axis is as it was, {along}");
    let again = weight(&opened(&bytes))[0];
    assert!(
        (again - volume).abs() <= 1e-6 * truth,
        "{again} once saved, was {volume}"
    );
}
