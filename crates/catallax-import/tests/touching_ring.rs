//! A funnel whose wall is a ring with a tube as wide as the ring, so that it only touches
//! its axis.
//!
//! The tube is on the axis for a way, and a file's last digits end the wall anywhere on it.
//! A wall that ends a little past the axis had its profile written longer than a whole
//! turn, which reads as the little that it is longer by.

use catallax_import::sha256_hex;
use catallax_import::tolerant::edit::{weigh_opened, write_opened};
use catallax_import::tolerant::opened::{OpenedStep, open_step};
use catallax_numbers::Decider;
use catallax_recipe::StepId;
use std::f64::consts::{FRAC_PI_2, PI};

/// A rod of radius 2 from -1 to 2, with the funnel in its upper end down to `tip`.
fn funnel(tip: &str) -> String {
    format!(
        "ISO-10303-21;
HEADER;
FILE_DESCRIPTION((''),'2;1');
FILE_NAME('','',(''),(''),'','','');
FILE_SCHEMA(('AUTOMOTIVE_DESIGN {{ 1 0 10303 214 1 1 1 1 }}'));
ENDSEC;
DATA;
#1=CARTESIAN_POINT('',(0.,0.,{tip}));
#2=CARTESIAN_POINT('',(2.,0.,2.));
#3=CARTESIAN_POINT('',(2.,0.,-1.));
#4=VERTEX_POINT('',#1);
#5=VERTEX_POINT('',#2);
#6=VERTEX_POINT('',#3);
#7=CARTESIAN_POINT('',(0.,0.,0.));
#8=CARTESIAN_POINT('',(0.,0.,2.));
#9=CARTESIAN_POINT('',(0.,0.,-1.));
#10=CARTESIAN_POINT('',(2.,0.,0.));
#11=DIRECTION('',(0.,0.,1.));
#12=DIRECTION('',(0.,0.,-1.));
#13=DIRECTION('',(1.,0.,0.));
#14=DIRECTION('',(0.,-1.,0.));
#15=AXIS2_PLACEMENT_3D('',#7,#11,#13);
#16=AXIS2_PLACEMENT_3D('',#8,#11,#13);
#17=AXIS2_PLACEMENT_3D('',#9,#11,#13);
#18=AXIS2_PLACEMENT_3D('',#9,#12,#13);
#19=AXIS2_PLACEMENT_3D('',#10,#14,#13);
#20=TOROIDAL_SURFACE('',#15,2.,2.);
#21=CYLINDRICAL_SURFACE('',#15,2.);
#22=PLANE('',#18);
#23=CIRCLE('',#19,2.);
#24=CIRCLE('',#16,2.);
#25=CIRCLE('',#17,2.);
#26=VECTOR('',#11,1.);
#27=LINE('',#3,#26);
#28=EDGE_CURVE('',#5,#4,#23,.T.);
#29=EDGE_CURVE('',#5,#5,#24,.T.);
#30=EDGE_CURVE('',#6,#6,#25,.T.);
#31=EDGE_CURVE('',#6,#5,#27,.T.);
#32=ORIENTED_EDGE('',*,*,#29,.T.);
#33=ORIENTED_EDGE('',*,*,#28,.T.);
#34=ORIENTED_EDGE('',*,*,#28,.F.);
#35=ORIENTED_EDGE('',*,*,#30,.T.);
#36=ORIENTED_EDGE('',*,*,#31,.T.);
#37=ORIENTED_EDGE('',*,*,#29,.F.);
#38=ORIENTED_EDGE('',*,*,#31,.F.);
#39=ORIENTED_EDGE('',*,*,#30,.F.);
#40=EDGE_LOOP('',(#32,#33,#34));
#41=EDGE_LOOP('',(#35,#36,#37,#38));
#42=EDGE_LOOP('',(#39));
#43=FACE_OUTER_BOUND('',#40,.T.);
#44=FACE_OUTER_BOUND('',#41,.T.);
#45=FACE_OUTER_BOUND('',#42,.T.);
#46=ADVANCED_FACE('',(#43),#20,.T.);
#47=ADVANCED_FACE('',(#44),#21,.T.);
#48=ADVANCED_FACE('',(#45),#22,.T.);
#49=CLOSED_SHELL('',(#46,#47,#48));
#50=MANIFOLD_SOLID_BREP('',#49);
#51=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));
#52=(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.));
#53=(NAMED_UNIT(*)SI_UNIT($,.STERADIAN.)SOLID_ANGLE_UNIT());
#54=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-05),#51,'distance_accuracy_value','');
#55=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#54))GLOBAL_UNIT_ASSIGNED_CONTEXT((#51,#52,#53))REPRESENTATION_CONTEXT('',''));
#56=ADVANCED_BREP_SHAPE_REPRESENTATION('',(#50),#55);
#57=APPLICATION_CONTEXT('');
#58=PRODUCT_CONTEXT('',#57,'mechanical');
#59=PRODUCT('part','part','',(#58));
#60=PRODUCT_DEFINITION_FORMATION('','',#59);
#61=PRODUCT_DEFINITION_CONTEXT('part definition',#57,'design');
#62=PRODUCT_DEFINITION('','',#60,#61);
#63=PRODUCT_DEFINITION_SHAPE('','',#62);
#64=SHAPE_DEFINITION_REPRESENTATION(#63,#56);
ENDSEC;
END-ISO-10303-21;
"
    )
}

fn open(file: &[u8], dec: &mut Decider) -> OpenedStep {
    let step = StepId::new("part").unwrap();
    open_step(file, &sha256_hex(file), &step, Default::default(), dec).unwrap()
}

#[test]
fn a_wall_that_ends_past_its_axis_is_written_on_one_turn() {
    let expected = 12.0 * PI - 8.0 * PI * (5.0 / 3.0 - FRAC_PI_2);
    for tip in ["-3.6E-08", "0.", "3.6E-08"] {
        let dec = &mut Decider::default();
        let opened = open(funnel(tip).as_bytes(), dec);
        let written = write_opened(&opened, 0, dec).unwrap_or_else(|r| panic!("{tip}: {r:?}"));
        for (name, opened) in [("source", opened), ("written", open(&written.bytes, dec))] {
            let volume = weigh_opened(&opened, 0, 1e-9, dec).unwrap().0.volume;
            assert!(
                (volume.value - expected).abs() <= volume.error + 1e-6 && volume.error < 0.1,
                "{name}, {tip}: {volume:?} for {expected}"
            );
        }
    }
}
