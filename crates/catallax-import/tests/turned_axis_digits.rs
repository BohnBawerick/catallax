//! A turned part whose file writes the axis to five digits.
//!
//! The profile then ends some millionths beside the axis, and the surface closes in a
//! ring as small, with no edge round it. It has to be read as the point it was meant
//! for: without one, the face is taken for what it leaves of its surface.

use catallax_import::sha256_hex;
use catallax_import::tolerant::edit::weigh_opened;
use catallax_import::tolerant::opened::open_step;
use catallax_numbers::Decider;
use catallax_recipe::StepId;
use std::f64::consts::PI;

/// The largest radius of the drop is three quarters of this.
const WIDE: f64 = 6.0;
const LONG: f64 = 30.0;

/// A drop: `r = 3 WIDE t (1 - t)` at the height `LONG t`, turned about a slanted axis
/// that is written to so many digits.
fn drop(digits: usize) -> String {
    let axis = [2.0 / 7.0, 3.0 / 7.0, 6.0 / 7.0];
    let side = [3.0 / 13.0_f64.sqrt(), -2.0 / 13.0_f64.sqrt(), 0.0];
    let foot = [80.0, -45.0, 12.0];
    let at = |r: f64, z: f64| {
        let p: [f64; 3] = std::array::from_fn(|i| foot[i] + r * side[i] + z * axis[i]);
        format!("({:.12},{:.12},{:.12})", p[0], p[1], p[2])
    };
    let [a, b, c] = axis;
    let controls = [
        at(0.0, 0.0),
        at(WIDE, LONG / 3.0),
        at(WIDE, 2.0 * LONG / 3.0),
        at(0.0, LONG),
    ];
    let middle = at(0.0, 0.5 * LONG);
    format!(
        "ISO-10303-21;
HEADER;
FILE_DESCRIPTION((''),'2;1');
FILE_NAME('','',(''),(''),'','','');
FILE_SCHEMA(('AUTOMOTIVE_DESIGN {{ 1 0 10303 214 1 1 1 1 }}'));
ENDSEC;
DATA;
#1=CARTESIAN_POINT('',{});
#2=CARTESIAN_POINT('',{});
#3=CARTESIAN_POINT('',{});
#4=CARTESIAN_POINT('',{});
#5=B_SPLINE_CURVE_WITH_KNOTS('',3,(#1,#2,#3,#4),.UNSPECIFIED.,.F.,.F.,(4,4),(0.,1.),.UNSPECIFIED.);
#6=CARTESIAN_POINT('',{middle});
#7=DIRECTION('',({a:.digits$},{b:.digits$},{c:.digits$}));
#8=AXIS1_PLACEMENT('',#6,#7);
#9=SURFACE_OF_REVOLUTION('',#5,#8);
#10=VERTEX_POINT('',#1);
#11=VERTEX_POINT('',#4);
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
ENDSEC;
END-ISO-10303-21;
",
        controls[0], controls[1], controls[2], controls[3],
    )
}

#[test]
fn a_drop_with_a_short_axis_weighs_what_its_formula_says() {
    let expected = 0.3 * PI * WIDE * WIDE * LONG;
    for digits in [5, 6, 12] {
        let file = drop(digits).into_bytes();
        let dec = &mut Decider::default();
        let step = StepId::new("part").unwrap();
        let opened = open_step(&file, &sha256_hex(&file), &step, Default::default(), dec).unwrap();
        let volume = weigh_opened(&opened, 0, 1e-9, dec).unwrap().0.volume;
        assert!(
            (volume.value - expected).abs() <= volume.error + 1e-6 && volume.error < 0.5,
            "{digits} digits: {volume:?} for {expected}"
        );
    }
}
