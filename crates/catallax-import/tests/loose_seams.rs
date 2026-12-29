//! A half ball and a pointed cone whose surfaces lean from their own seams by what a
//! direction of a few digits leaves out, so that the seam ends beside the pole or the
//! tip. Volumes by formula.
#[path = "common/step_file.rs"]
mod step_file;

use catallax_import::sha256_hex;
use catallax_import::tolerant::edit::weigh_opened;
use catallax_import::tolerant::opened::{BodyView, OpenedStep, open_step};
use catallax_measure::weigh::WITHIN;
use catallax_numbers::{Decider, with_operation_budget};
use catallax_recipe::StepId;
use std::collections::BTreeMap;
use std::f64::consts::PI;
use step_file::{DOWN, File, P, X, Z};

const RADIUS: f64 = 9.0;
const HEIGHT: f64 = 14.0;

/// A round top on a flat, cut open along a seam in the plane of x and z.
fn topped(lean: f64, cone: bool) -> Vec<u8> {
    let mut f = File::default();
    let up = [lean, 0.7 * lean, 1.0];
    let (rim, top) = (
        [RADIUS, 0.0, 0.0],
        [0.0, 0.0, if cone { HEIGHT } else { RADIUS }],
    );
    let [low, high] = [rim, top].map(|p: P| f.vertex(p));
    let circle = f.on("CIRCLE", [[0.0; 3], Z, X], "9.0");
    let round = f.edge(low, low, circle);
    let (surface, seam) = if cone {
        // It narrows upwards, so it is written from its tip down.
        let down = up.map(|c| -c);
        let angle = (RADIUS / HEIGHT).atan();
        let surface = f.on("CONICAL_SURFACE", [top, down, X], &format!("0.0,{angle:?}"));
        (surface, f.segment((low, rim), (high, top)))
    } else {
        let surface = f.on("SPHERICAL_SURFACE", [[0.0; 3], up, X], "9.0");
        let circle = f.on("CIRCLE", [[0.0; 3], [0.0, -1.0, 0.0], X], "9.0");
        (surface, f.edge(low, high, circle))
    };
    let flat = f.on("PLANE", [[0.0; 3], DOWN, X], "");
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
    let entities: BTreeMap<&str, &str> = (file.split(";\n"))
        .filter_map(|line| line.trim().strip_prefix('#')?.split_once('='))
        .map(|(id, body)| (id.trim(), body.trim()))
        .collect();
    let refs = |id: &str| -> Vec<&str> {
        let ends = |c: char| !c.is_ascii_digit();
        let parts = entities[id].split('#').skip(1);
        parts.filter_map(|part| part.split(ends).next()).collect()
    };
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
fn a_seam_that_ends_beside_its_pole_is_no_edge_of_the_part() {
    for cone in [false, true] {
        let truth = if cone {
            PI * RADIUS * RADIUS * HEIGHT / 3.0
        } else {
            2.0 * PI * RADIUS.powi(3) / 3.0
        };
        for lean in [0.0, 1e-7, 3e-6, 4e-5, 5e-4] {
            let name = format!("cone {cone}, lean {lean}");
            let first = opened(&topped(lean, cone));
            let [volume, error] = weight(&first);
            assert!(
                (volume - truth).abs() <= error + truth * lean,
                "{name}: {volume}, not {truth}"
            );
            let Some(BodyView::Tolerant { import, body }) = first.body(0) else {
                continue;
            };
            let saved = import.export_body(body, &mut Decider::default()).unwrap();
            let bytes = saved.into_bytes();
            let wrong = unplaced(std::str::from_utf8(&bytes).unwrap());
            assert!(wrong.is_empty(), "{name}: {wrong:?}");
            let again = weight(&opened(&bytes))[0];
            assert!(
                (again - volume).abs() <= 1e-6 * truth,
                "{name}: {again} once saved, was {volume}"
            );
        }
    }
}
