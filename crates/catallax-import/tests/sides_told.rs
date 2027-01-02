//! What a person is told of a body whose sides are in doubt, and what is no doubt at all.

mod common;

use catallax_import::sha256_hex;
use catallax_import::tolerant::edit::weigh_opened;
use catallax_import::tolerant::opened::{OpenedStep, Tier, open_step};
use catallax_numbers::Decider;
use catallax_recipe::StepId;
use catallax_topology::BodyKind;
use common::{BoxFixture, box_step};

fn open(text: &str) -> OpenedStep {
    let step = StepId::new("part").unwrap();
    let dec = &mut Decider::default();
    open_step(
        text.as_bytes(),
        &sha256_hex(text.as_bytes()),
        &step,
        Default::default(),
        dec,
    )
    .unwrap()
}

/// Two flat triangles on the same three edges, a few thousandths of a millimetre apart.
fn skin() -> String {
    let box_text = box_step(BoxFixture::new(["2", "3", "4"]));
    let (head, _) = box_text.split_once("DATA;").unwrap();
    let units: String = box_text
        .lines()
        .filter(|line| line.contains("_UNIT") || line.contains("CONTEXT"))
        .map(|line| format!("{line}\n"))
        .collect();
    let context = box_text
        .lines()
        .find(|line| line.contains("GEOMETRIC_REPRESENTATION_CONTEXT"))
        .and_then(|line| line.split_once('='))
        .unwrap()
        .0
        .to_owned();
    let corners = [[0, 0], [40, 0], [10, 30]];
    let mut data = String::new();
    let mut add = |id: usize, what: String| data.push_str(&format!("#{id}={what};\n"));
    for (k, [x, y]) in corners.into_iter().enumerate() {
        let [p, q] = corners[(k + 1) % 3];
        add(9000 + k, format!("CARTESIAN_POINT('',({x}.,{y}.,0.))"));
        add(9010 + k, format!("VERTEX_POINT('',#{})", 9000 + k));
        add(
            9020 + k,
            format!("DIRECTION('',({}.,{}.,0.))", p - x, q - y),
        );
        add(9030 + k, format!("VECTOR('',#{},1.)", 9020 + k));
        add(9040 + k, format!("LINE('',#{},#{})", 9000 + k, 9030 + k));
        let next = 9010 + (k + 1) % 3;
        add(
            9050 + k,
            format!("EDGE_CURVE('',#{},#{next},#{},.T.)", 9010 + k, 9040 + k),
        );
        add(9060 + k, format!("ORIENTED_EDGE('',*,*,#{},.T.)", 9050 + k));
        add(9070 + k, format!("ORIENTED_EDGE('',*,*,#{},.F.)", 9050 + k));
    }
    for (k, (z, up, uses)) in [
        ("0.", "1.", "#9060,#9061,#9062"),
        ("-0.0024", "-1.", "#9072,#9071,#9070"),
    ]
    .into_iter()
    .enumerate()
    {
        let id = 9100 + 10 * k;
        add(id, format!("CARTESIAN_POINT('',(0.,0.,{z}))"));
        add(id + 1, format!("DIRECTION('',(0.,0.,{up}))"));
        add(id + 2, "DIRECTION('',(1.,0.,0.))".into());
        add(
            id + 3,
            format!("AXIS2_PLACEMENT_3D('',#{id},#{},#{})", id + 1, id + 2),
        );
        add(id + 4, format!("PLANE('',#{})", id + 3));
        add(id + 5, format!("EDGE_LOOP('',({uses}))"));
        add(id + 6, format!("FACE_OUTER_BOUND('',#{},.T.)", id + 5));
        add(
            id + 7,
            format!("ADVANCED_FACE('',(#{}),#{},.T.)", id + 6, id + 4),
        );
    }
    add(9200, "CLOSED_SHELL('',(#9107,#9117))".into());
    add(9201, "MANIFOLD_SOLID_BREP('',#9200)".into());
    add(
        9202,
        format!("ADVANCED_BREP_SHAPE_REPRESENTATION('',(#9201),{context})"),
    );
    format!("{head}DATA;\n{units}{data}ENDSEC;\nEND-ISO-10303-21;\n")
}

/// No line tells its sides, and none could: there is nothing between its faces.
#[test]
fn a_skin_of_no_thickness_is_told_as_one_with_what_can_be_done() {
    let opened = open(&skin());
    let side = opened.unsure_side(0);
    let own = &opened.bodies()[0];
    let side = side.unwrap_or_else(|| {
        panic!(
            "{:?} {:?} {:?}",
            own.tier(),
            own.refusal(),
            opened.turned_faces(0)
        )
    });
    assert!(
        side.reason
            .contains("lies on the faces beside it, 2.4e-3 mm off"),
        "{side:?}"
    );
    assert!(
        side.advice.contains("draw it again with a thickness"),
        "{side:?}"
    );
    assert_eq!(opened.bodies()[0].tier(), Tier::SurfaceBody);
    let refused = weigh_opened(&opened, 0, 1e-6, &mut Decider::default()).unwrap_err();
    assert_eq!(refused.code, "measure.side-not-sure");
    assert!(refused.detail.contains(&side.advice), "{}", refused.detail);
}

/// A file may call a closed skin a surface. It bounds a solid all the same, and is one
/// wherever it is asked what it is.
#[test]
fn a_closed_surface_model_is_a_solid_everywhere() {
    let solid = box_step(BoxFixture::new(["2", "3", "4"]));
    let start = solid.find("MANIFOLD_SOLID_BREP(").expect("a solid");
    let end = start + solid[start..].find(';').unwrap();
    let shell = solid[start..end]
        .rsplit_once(',')
        .unwrap()
        .1
        .trim_end_matches(')')
        .trim();
    let surface = format!(
        "{}SHELL_BASED_SURFACE_MODEL('',({shell})){}",
        &solid[..start],
        &solid[end..]
    );
    let opened = open(&surface);
    let dec = &mut Decider::default();
    assert!(!opened.source().bodies()[0].declared_solid());
    assert_ne!(opened.bodies()[0].tier(), Tier::SurfaceBody);
    let drawn = opened.solid(0, dec).unwrap();
    assert_eq!(drawn.model.body(drawn.body).kind, BodyKind::Solid);
    let (weight, _) = weigh_opened(&opened, 0, 1e-9, dec).unwrap();
    assert!(
        (weight.volume.value - 24.0).abs() < 1e-6,
        "{}",
        weight.volume.value
    );
}

/// A top face with a hole between two edges that lie on each other, half way along its own
/// border. The hole takes nothing away, so what is known of the box stays known: here that
/// the face has one mark wrong.
#[test]
fn a_hole_of_no_width_on_the_border_puts_no_side_in_doubt() {
    let text = box_step(BoxFixture::new(["2", "3", "4"]));
    let top = text
        .lines()
        .rfind(|line| line.contains("ADVANCED_FACE("))
        .unwrap();
    let (id, rest) = top.split_once("=ADVANCED_FACE('',(").unwrap();
    let (bound, rest) = rest.split_once("),").unwrap();
    let plane = rest.trim_end_matches(",.T.);");
    assert_ne!(plane, rest, "{top}");
    let mut more = String::from(
        "#9000=CARTESIAN_POINT('',(0.5,0.,4.));\n#9001=CARTESIAN_POINT('',(1.,0.,4.));\n\
         #9002=VERTEX_POINT('',#9000);\n#9003=VERTEX_POINT('',#9001);\n\
         #9004=DIRECTION('',(1.,0.,0.));\n#9005=VECTOR('',#9004,1.);\n",
    );
    for k in [0, 10] {
        more.push_str(&format!(
            "#{}=LINE('',#9000,#9005);\n#{}=EDGE_CURVE('',#9002,#9003,#{},.T.);\n\
             #{}=ORIENTED_EDGE('',*,*,#{},.T.);\n#{}=ORIENTED_EDGE('',*,*,#{},.F.);\n",
            9010 + k,
            9011 + k,
            9010 + k,
            9012 + k,
            9011 + k,
            9013 + k,
            9011 + k,
        ));
    }
    more.push_str(&format!(
        "#9030=EDGE_LOOP('',(#9012,#9023));\n#9031=FACE_BOUND('',#9030,.T.);\n\
         #9032=EDGE_LOOP('',(#9022,#9013));\n#9033=FACE_OUTER_BOUND('',#9032,.T.);\n\
         #9034=ADVANCED_FACE('',(#9033),{plane},.T.);\n"
    ));
    let (before, shell) = text.split_once("CLOSED_SHELL('',(").unwrap();
    for mark in [".T.", ".F."] {
        let own = format!("{more}{id}=ADVANCED_FACE('',({bound},#9031),{plane},{mark});");
        let before = before.replace(top, &own);
        let opened = open(&format!("{before}CLOSED_SHELL('',(#9034,{shell}"));
        assert_eq!(opened.unsure_side(0), None);
        // The face that fills the hole has no area, and goes with the top.
        let turned = opened.turned_faces(0);
        let top = turned.iter().any(|turned| turned.face == id);
        assert_eq!(top, mark == ".F.", "{turned:?}");
        assert!(
            turned
                .iter()
                .all(|own| own.face == id || own.face == "#9034")
        );
        let dec = &mut Decider::default();
        let (weight, _) = weigh_opened(&opened, 0, 1e-6, dec).unwrap();
        assert!((weight.volume.value - 24.0).abs() < 1e-6, "{weight:?}");
    }
}
