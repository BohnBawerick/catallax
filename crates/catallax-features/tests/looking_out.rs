//! What a file is opened as looks out of its material: drawn, edited and saved. Where
//! nothing tells which of two solids it is, it is none.

#[path = "../../catallax-mesh/tests/common/drawing.rs"]
mod drawing;

use catallax_import::direct::{DirectSolid, Edit};
use catallax_import::tolerant::edit::EditSolid;
use catallax_import::tolerant::opened::{BodyView, OpenedStep, Tier, open_step};
use catallax_mesh::preview::PreviewOptions;
use catallax_numbers::{Decider, Rational};
use catallax_recipe::StepId;
use catallax_shapes::Surface;
use catallax_topology::Sense;
use std::collections::BTreeMap;
use std::f64::consts::PI;
use std::sync::Arc;

macro_rules! file {
    ($name:literal) => {
        include_str!(concat!(
            "../../catallax-import/tests/fixtures/sides/",
            $name,
            ".step"
        ))
    };
}

const CHORD: f64 = 0.01;

fn step() -> StepId {
    StepId::new("part").unwrap()
}

fn open(text: &str) -> OpenedStep {
    let sha = catallax_import::sha256_hex(text.as_bytes());
    let dec = &mut Decider::default();
    open_step(text.as_bytes(), &sha, &step(), Default::default(), dec).unwrap()
}

/// The drawing leaves nothing out, and holds this volume as far as its chords can tell.
/// Gives which way each face looks, times its area.
fn draws(what: &str, view: BodyView<'_>, volume: f64) -> BTreeMap<String, [f64; 3]> {
    let BodyView::Tolerant { import, body } = view else {
        panic!("{what}: a body within a tolerance");
    };
    let options = PreviewOptions {
        chord_tolerance: Rational::parse("0.01").unwrap(),
        ..PreviewOptions::default()
    };
    let dec = &mut Decider::default();
    let mesh = drawing::of_opened(import, body, &options, dec).unwrap();
    assert!(mesh.omitted.is_empty(), "{what}: {:?}", mesh.omitted);
    let mut faces = BTreeMap::<String, [f64; 3]>::new();
    let (mut found, mut area) = (0.0, 0.0);
    for triangle in &mesh.triangles {
        let [a, b, c] = triangle.vertices.map(|at| mesh.positions[at]);
        let [p, q] = [b, c].map(|at| [0, 1, 2].map(|i| at[i] - a[i]));
        let normal = [0, 1, 2].map(|i| {
            let (j, k) = ((i + 1) % 3, (i + 2) % 3);
            0.5 * (p[j] * q[k] - p[k] * q[j])
        });
        found += (0..3).map(|i| a[i] * normal[i]).sum::<f64>() / 3.0;
        area += normal.iter().map(|x| x * x).sum::<f64>().sqrt();
        let face = faces.entry(triangle.face.clone()).or_default();
        *face = [0, 1, 2].map(|i| face[i] + normal[i]);
    }
    assert!(
        (found - volume).abs() <= CHORD * area,
        "{what}: {found} for {volume}"
    );
    faces
}

/// A straight line turned about an axis that it crosses covers its plane twice, with the
/// normal up on one half of the line and down on the other. The surface is that of the
/// half the line starts on, so the marks of this disc are right.
#[test]
fn an_end_written_as_a_turned_line_looks_out() {
    let text = file!("disc-with-turned-line-ends");
    let from_axis = ["#30=VECTOR('',#2,1.);", "#38=VECTOR('',#2,1.);"];
    let mut other_way = text.replace("#30=", "#70=DIRECTION('',(-1.,0.,0.));\n#30=");
    for line in from_axis {
        other_way = other_way.replace(line, &line.replace("#2,", "#70,"));
    }
    // From outside towards the axis the line has the other side of the plane up.
    let inwards = text
        .replace(
            "#29=CARTESIAN_POINT('',(0.000000",
            "#29=CARTESIAN_POINT('',(-15.",
        )
        .replace(
            "#37=CARTESIAN_POINT('',(0.000000",
            "#37=CARTESIAN_POINT('',(-15.",
        )
        .replace("(#35),#32,.T.)", "(#35),#32,.F.)")
        .replace("(#43),#40,.F.)", "(#43),#40,.T.)");
    assert!(other_way != text && inwards != text);
    let dec = &mut Decider::default();
    for (way, text) in [
        ("as written", text),
        ("back", &other_way),
        ("inwards", &inwards),
    ] {
        let opened = open(text);
        assert_eq!(opened.turned_faces(0), [], "{way}");
        // An end at height zero adds nothing to the volume, so each is asked for itself.
        let faces = draws(way, opened.body(0).unwrap(), 600.0 * PI);
        let Some(BodyView::Tolerant { import, body }) = opened.body(0) else {
            panic!("{way}: a body within a tolerance");
        };
        let solid = import.filled(body, dec).unwrap();
        for (name, up) in [("#36", -1.0), ("#44", 1.0)] {
            let [x, y, z] = faces[name];
            assert!(x.abs() < 1e-9 && y.abs() < 1e-9, "{way} {name}: {x} {y}");
            assert!((z * up - 100.0 * PI).abs() < 0.2, "{way} {name}: {z}");
            let face = solid.faces.iter().find(|(own, _)| own == name).unwrap().1;
            let face = solid.model.face(face);
            let Surface::Plane(plane) = solid.model.geom().surface(face.surface) else {
                panic!("{way} {name}: a plane");
            };
            let own = if face.sense == Sense::Same { up } else { -up };
            assert!(plane.normal.z.to_f64() * own > 0.0, "{way} {name}");
        }
    }
}

/// A ring cut flat above its middle. Its hole is a real edge 0.00001 mm wide, and no point
/// that rounding has left open. Moving the flat face writes that edge in two arcs.
#[test]
fn a_ring_with_a_neck_narrower_than_any_chord_is_drawn_whole() {
    // The tube summed over its height (Pappus).
    let up_to = |h: f64| {
        let half = |z: f64| 0.5 * z * (16.0 - z * z).sqrt() + 8.0 * (z / 4.0).asin();
        4.0 * PI * 4.00001 * (half(h) - half(-4.0))
    };
    let opened = Arc::new(open(file!("ring-with-a-narrow-neck")));
    draws("as opened", opened.body(0).unwrap(), up_to(2.0));
    let dec = &mut Decider::default();
    let solid = DirectSolid::from_opened(Arc::clone(&opened), 0, dec).unwrap();
    let edit = Edit::OffsetFace {
        face: "#106".into(),
        distance_mm: Rational::parse("0.45").unwrap(),
    };
    let moved = solid
        .apply(edit, Default::default(), Default::default(), dec)
        .unwrap();
    draws("moved", moved.body(), up_to(2.45));
}

/// A cone cut along its slant has a parabola for an edge. What an edit gives out is drawn
/// from what the writer knows of its own file, which counts along a parabola otherwise.
#[test]
fn an_edited_part_with_a_parabola_is_drawn_whole() {
    let opened = open(file!("cone-cut-along-its-slant"));
    // OpenCASCADE's volume of the part.
    let volume = 602.965_07;
    draws("as opened", opened.body(0).unwrap(), volume);
    let dec = &mut Decider::default();
    let mirror = [[-1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    let solid = EditSolid::of_opened(&opened, &step(), None, dec).unwrap();
    let mirrored = solid.placed(mirror, [2.0, 0.0, 0.0], &Clone::clone);
    let mirrored = mirrored.publish(dec).unwrap();
    draws("mirrored", mirrored.opened.body(0).unwrap(), volume);
}

/// An ellipse turned about its own axis gives every point twice, once with each side out,
/// and this file means the half that its reader does not take. No mark
/// is wrong: all of them agree with the other half, so it is one solid, and takes edits.
#[test]
fn an_egg_written_with_the_other_half_of_its_ellipse_is_a_solid() {
    let text = file!("wedge-of-an-egg");
    let own = text.replace("(#18),#33,.F.)", "(#18),#33,.T.)");
    assert_ne!(own, text);
    // Half axes of 7, 3 and 3 mm, and a wedge of 1.3 radians between its two flats.
    let volume = 2.0 / 3.0 * 7.0 * 3.0 * 3.0 * 1.3;
    let dec = &mut Decider::default();
    for text in [text, &own] {
        let opened = open(text);
        assert!(opened.unsure_side(0).is_none());
        draws("as opened", opened.body(0).unwrap(), volume);
        let solid = EditSolid::of_opened(&opened, &step(), None, dec).unwrap();
        let weight = solid.weigh(1e-6, dec).unwrap();
        assert!((weight.volume.value - volume).abs() < 1e-3, "{weight:?}");
        let mirror = [[-1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        let mirrored = solid.placed(mirror, [2.0, 0.0, 0.0], &Clone::clone);
        let mirrored = mirrored.publish(dec).unwrap();
        draws("mirrored", mirrored.opened.body(0).unwrap(), volume);
    }
}

/// A cap has the same edge as the rest of its ball. With a mark of the file wrong, it could
/// be either, and an edit would write marks that agree and so hide it.
#[test]
fn a_body_that_could_be_either_of_two_solids_is_none_and_takes_no_edit() {
    let text = file!("ball-cap-without-a-seam");
    let end = text.find("ADVANCED_FACE").unwrap();
    let end = end + text[end..].find(';').unwrap() - 4;
    let other = [".T.", ".F."][usize::from(&text[end..end + 3] == ".T.")];
    let wrong = format!("{}{other}{}", &text[..end], &text[end + 3..]);
    let dec = &mut Decider::default();
    assert_ne!(open(text).bodies()[0].tier(), Tier::SurfaceBody);
    let opened = open(&wrong);
    assert!(opened.unsure_side(0).is_some());
    assert_eq!(opened.bodies()[0].tier(), Tier::SurfaceBody);
    assert!(opened.bodies()[0].refusal().is_some());
    let Err(refusal) = EditSolid::of_opened(&opened, &step(), None, dec) else {
        panic!("an edit of a body that could be another");
    };
    assert_eq!(refusal.code, "tolerant.side-not-sure");
}
