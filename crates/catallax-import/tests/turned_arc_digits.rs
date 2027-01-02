//! A spindle whose file writes its directions to a few digits.
//!
//! A spindle is an arc turned about its own chord. With directions of five digits the
//! circle passes the axis by without meeting it. The face still has its corners there, so
//! it is the short arc that is turned, and not the whole circle.

use catallax_import::sha256_hex;
use catallax_import::tolerant::edit::{weigh_opened, write_opened};
use catallax_import::tolerant::opened::open_step;
use catallax_numbers::Decider;
use catallax_recipe::StepId;
use std::f64::consts::PI;

const RADIUS: f64 = 15.0;
/// Half the length of the spindle.
const HALF: f64 = 12.0;

fn spindle(digits: usize) -> String {
    let axis = [2.0 / 7.0, 3.0 / 7.0, 6.0 / 7.0];
    let long = 13.0_f64.sqrt();
    let side = [3.0 / long, -2.0 / long, 0.0];
    let across: [f64; 3] = std::array::from_fn(|i| {
        let (j, k) = ((i + 1) % 3, (i + 2) % 3);
        side[j] * axis[k] - side[k] * axis[j]
    });
    let middle = [80.0, -45.0, 12.0];
    let at = |r: f64, z: f64| {
        let p: [f64; 3] = std::array::from_fn(|i| middle[i] + r * side[i] + z * axis[i]);
        format!("({:.12},{:.12},{:.12})", p[0], p[1], p[2])
    };
    let way = |d: [f64; 3]| format!("({:.digits$},{:.digits$},{:.digits$})", d[0], d[1], d[2]);
    let inside = (RADIUS * RADIUS - HALF * HALF).sqrt();
    let (low, high, center, on) = (
        at(0.0, -HALF),
        at(0.0, HALF),
        at(-inside, 0.0),
        at(0.0, 0.0),
    );
    let (axis, side, across) = (way(axis), way(side), way(across));
    format!(
        "ISO-10303-21;
HEADER;
FILE_DESCRIPTION((''),'2;1');
FILE_NAME('','',(''),(''),'','','');
FILE_SCHEMA(('AUTOMOTIVE_DESIGN {{ 1 0 10303 214 1 1 1 1 }}'));
ENDSEC;
DATA;
#1=CARTESIAN_POINT('',{low});
#2=CARTESIAN_POINT('',{high});
#3=CARTESIAN_POINT('',{center});
#4=AXIS2_PLACEMENT_3D('',#3,#35,#34);
#5=CIRCLE('',#4,{RADIUS:?});
#6=CARTESIAN_POINT('',{on});
#7=DIRECTION('',{axis});
#8=AXIS1_PLACEMENT('',#6,#7);
#9=SURFACE_OF_REVOLUTION('',#5,#8);
#10=VERTEX_POINT('',#1);
#11=VERTEX_POINT('',#2);
#12=EDGE_CURVE('',#10,#11,#5,.T.);
#13=ORIENTED_EDGE('',*,*,#12,.T.);
#14=ORIENTED_EDGE('',*,*,#12,.F.);
#15=EDGE_LOOP('',(#13,#14));
#16=FACE_BOUND('',#15,.T.);
#17=ADVANCED_FACE('',(#16),#9,.T.);
#18=CLOSED_SHELL('',(#17));
#19=MANIFOLD_SOLID_BREP('',#18);
#20=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));
#21=(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.));
#22=(NAMED_UNIT(*)SI_UNIT($,.STERADIAN.)SOLID_ANGLE_UNIT());
#23=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(2.E-06),#20,'distance_accuracy_value','');
#24=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#23))GLOBAL_UNIT_ASSIGNED_CONTEXT((#20,#21,#22))REPRESENTATION_CONTEXT('',''));
#25=ADVANCED_BREP_SHAPE_REPRESENTATION('',(#19),#24);
#26=APPLICATION_CONTEXT('');
#27=PRODUCT_CONTEXT('',#26,'mechanical');
#28=PRODUCT('part','part','',(#27));
#29=PRODUCT_DEFINITION_FORMATION('','',#28);
#30=PRODUCT_DEFINITION_CONTEXT('part definition',#26,'design');
#31=PRODUCT_DEFINITION('','',#29,#30);
#32=PRODUCT_DEFINITION_SHAPE('','',#31);
#33=SHAPE_DEFINITION_REPRESENTATION(#32,#25);
#34=DIRECTION('',{side});
#35=DIRECTION('',{across});
ENDSEC;
END-ISO-10303-21;
"
    )
}

#[test]
fn a_spindle_with_short_directions_weighs_what_its_formula_says() {
    let square = RADIUS * RADIUS;
    let inside = (square - HALF * HALF).sqrt();
    let expected = PI
        * (2.0 * HALF * square
            - 2.0 / 3.0 * HALF.powi(3)
            - 2.0 * inside * square * (HALF / RADIUS).asin());
    for digits in [4, 5, 6, 12] {
        let file = spindle(digits).into_bytes();
        let dec = &mut Decider::default();
        let step = StepId::new("part").unwrap();
        let opened = open_step(&file, &sha256_hex(&file), &step, Default::default(), dec).unwrap();
        let volume = weigh_opened(&opened, 0, 1e-9, dec).unwrap().0.volume;
        assert!(
            (volume.value - expected).abs() <= volume.error + 1e-6 && volume.error < 5.0,
            "{digits} digits: {volume:?} for {expected}"
        );
    }
}

/// The two slotted spindles that were still false once the axis was allowed to pass
/// the profile by up to a corner: one of six digits, opened and mirrored, and one of
/// five digits whose mirrored file was false. The volumes are those of the clean
/// bodies, from a quadrature over their profile and slot, not from the kernel.
#[test]
fn slotted_spindles_with_a_few_digits_weigh_right() {
    for (name, bytes, expected) in [
        (
            "8n3, 5 digits",
            &include_bytes!("fixtures/slotted-spindle-8n3-5-digits.step")[..],
            1481.8502,
        ),
        (
            "113n10, 6 digits",
            &include_bytes!("fixtures/slotted-spindle-113n10-6-digits.step")[..],
            10944.3898,
        ),
    ] {
        let dec = &mut Decider::default();
        let step = StepId::new("part").unwrap();
        let opened = open_step(bytes, &sha256_hex(bytes), &step, Default::default(), dec).unwrap();
        let volume = weigh_opened(&opened, 0, 1e-9, dec).unwrap().0.volume;
        assert!(
            (volume.value - expected).abs() < 0.01 && volume.error < 1.0,
            "{name}: {volume:?} for {expected}"
        );
    }
}

/// The five-digit one was not saved. An edge of its slot runs through the pole of the
/// turned face and ends 0.00001 mm past it, and the face's boundary was traced there
/// with no corner at the pole: a reader took the face for another part of the surface,
/// as OpenCASCADE does with the file it came from, which it reads as 19,614.8 mm3. The
/// saved file has a corner at the pole and the boundaries in their order round it. It
/// reads back as the body, and OpenCASCADE reads it as a valid solid of 1,481.8506 mm3.
#[test]
fn a_slotted_spindle_whose_edge_passes_a_pole_is_saved_and_read_back() {
    let bytes = &include_bytes!("fixtures/slotted-spindle-8n3-5-digits.step")[..];
    let dec = &mut Decider::default();
    let step = StepId::new("part").unwrap();
    let opened = open_step(bytes, &sha256_hex(bytes), &step, Default::default(), dec).unwrap();
    let saved = write_opened(&opened, 0, dec).unwrap().bytes;
    let again = open_step(&saved, &sha256_hex(&saved), &step, Default::default(), dec).unwrap();
    assert_eq!(again.bodies().len(), 1);
    let volume = weigh_opened(&again, 0, 1e-9, dec).unwrap().0.volume;
    assert!(
        (volume.value - 1481.8502).abs() < 0.01 && volume.error < 1.0,
        "{volume:?}"
    );
}
