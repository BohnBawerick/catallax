//! Missing cylinder seams are explicit topology repairs, retaining source rims.
mod common;
#[path = "../../catallax-topology/tests/common/periodic.rs"]
mod fixture;
#[path = "../../catallax-topology/tests/common/unit_circle.rs"]
mod unit_circle;
#[path = "../../catallax-topology/tests/common/winding_bore.rs"]
mod winding_bore;
use catallax_import::{
    numerical::{self, StepImport},
    sha256_hex,
};
use catallax_numbers::Decider;
use catallax_recipe::StepId;
use catallax_step::numerical::{self as output, NumericalStepOptions};
use catallax_topology::numerical as n;

#[test]
fn p22_opened_winding_bore_requires_an_exact_authored_seam() {
    use catallax_import::tolerant::opened::{self, BodyView};

    let mut dec = Decider::default();
    let body = winding_bore::body(0, false, &mut dec);
    let step = output::build(&body, &Default::default(), &mut dec).unwrap();
    let written = std::str::from_utf8(step.bytes()).unwrap();
    let mut source = written.to_owned();
    for wrapper in written
        .lines()
        .filter(|line| line.contains("=SURFACE_CURVE(") || line.contains("=SEAM_CURVE("))
    {
        let id = wrapper.split_once('=').unwrap().0;
        let curve = refs(wrapper)[0];
        let edge = written
            .lines()
            .find(|line| line.contains("=EDGE_CURVE(") && line.contains(&format!(",{id},")))
            .unwrap();
        source = source.replace(
            edge,
            &edge.replace(&format!(",{id},"), &format!(",#{curve},")),
        );
    }
    let open = |source: &str| {
        catallax_numbers::with_operation_budget(u64::MAX, || {
            opened::open_step(
                source.as_bytes(),
                &sha256_hex(source.as_bytes()),
                &StepId::new("authored-seam").unwrap(),
                Default::default(),
                &mut Decider::default(),
            )
        })
        .0
        .unwrap()
    };
    let aligned = open(&source);
    assert!(
        matches!(aligned.body(0), Some(BodyView::Numerical(_))),
        "{:?}",
        aligned.bodies()[0]
    );

    let (prefix, rest) = source.split_once("RATIONAL_B_SPLINE_SURFACE(((").unwrap();
    let (weights, suffix) = rest.split_once(")))REPRESENTATION_ITEM").unwrap();
    let (_, interior) = weights.split_once("),").unwrap();
    let (interior, _) = interior.rsplit_once(",(").unwrap();
    let mismatched = format!(
        "{prefix}RATIONAL_B_SPLINE_SURFACE(((1.,1.00000000000000001),{interior},(1.00000000000000001,1.00000000000000003)))REPRESENTATION_ITEM{suffix}"
    );
    assert!(matches!(
        open(&mismatched).body(0),
        Some(BodyView::Tolerant { .. } | BodyView::Surfaces { .. })
    ));
}

fn refs(line: &str) -> Vec<u64> {
    line.split_once('=')
        .unwrap()
        .1
        .split('\'')
        .step_by(2)
        .flat_map(|fields| fields.split('#').skip(1))
        .map(|s| {
            s.chars()
                .take_while(char::is_ascii_digit)
                .collect::<String>()
                .parse()
                .unwrap()
        })
        .collect()
}
fn source(delta: &str) -> Vec<u8> {
    source_definition(delta, fixture::bore())
}
fn source_definition(delta: &str, definition: n::NumericalDefinition) -> Vec<u8> {
    let body = n::build(
        definition,
        n::NumericalOptions::default(),
        &mut Decider::default(),
    )
    .unwrap();
    let file = output::build(
        &body,
        &NumericalStepOptions::default(),
        &mut Decider::default(),
    )
    .unwrap();
    let mut text = std::str::from_utf8(file.bytes()).unwrap().to_owned();
    let line = |id| {
        text.lines()
            .find(|s| s.starts_with(&format!("#{id}=")))
            .unwrap()
            .to_owned()
    };
    let face = text
        .lines()
        .find(|s| s.contains("=ADVANCED_FACE('bore-wall',"))
        .unwrap()
        .to_owned();
    let ids = refs(&face);
    let bound = line(ids[0]);
    let edge_loop = line(refs(&bound)[0]);
    let coedges = refs(&edge_loop);
    let max = text
        .lines()
        .filter_map(|s| s.strip_prefix('#'))
        .map(|s| s.split_once('=').unwrap().0.parse::<u64>().unwrap())
        .max()
        .unwrap();
    let replaced_loop = format!(
        "{}=EDGE_LOOP('',(#{}));",
        edge_loop.split_once('=').unwrap().0,
        coedges[0]
    );
    let replaced_face = face.replace(
        &format!("(#{})", ids[0]),
        &format!("(#{},#{})", ids[0], max + 2),
    );
    let extra = format!(
        "#{}=EDGE_LOOP('',(#{}));\n#{}=FACE_OUTER_BOUND('',#{},.T.);\n",
        max + 1,
        coedges[2],
        max + 2,
        max + 1
    );
    let plane = text.lines().find(|s| s.contains("=PLANE('f2',")).unwrap();
    let placement = line(refs(plane)[0]);
    let origin = line(refs(&placement)[0]);
    text = text
        .replace(&edge_loop, &replaced_loop)
        .replace(&face, &replaced_face)
        .replace(
            &origin,
            &format!(
                "{}=CARTESIAN_POINT('',(0.,{delta},0.));",
                origin.split_once('=').unwrap().0
            ),
        );
    let end = text.rfind("ENDSEC;").unwrap();
    text.insert_str(end, &extra);
    text.into_bytes()
}
fn import(bytes: &[u8]) -> Result<StepImport, numerical::ImportError> {
    numerical::import_step(
        bytes,
        &sha256_hex(bytes),
        &StepId::new("periodic-source").unwrap(),
        &n::NumericalOptions::default(),
        &mut Decider::default(),
    )
}
#[test]
fn sampled_bore_exports_both_sides_of_one_shared_cut() {
    use catallax_import::tolerant::admission;
    let original = String::from_utf8(source("-1.99999999")).unwrap();
    let mut input = original.clone();
    for wrapper in original.lines().filter(|s| s.contains("=SURFACE_CURVE(")) {
        let id = wrapper.split_once('=').unwrap().0;
        let basis = refs(wrapper)[0];
        input = input.replace(&format!(",{id},"), &format!(",#{basis},"));
    }
    let mut dec = Decider::default();
    let native = admission::import_step(
        input.as_bytes(),
        &sha256_hex(input.as_bytes()),
        Default::default(),
        &mut dec,
    )
    .unwrap();
    let file = native.export_body(0, &mut dec).unwrap();
    let output = std::str::from_utf8(file.bytes()).unwrap();
    let line = |id| {
        output
            .lines()
            .find(|s| s.starts_with(&format!("#{id}=")))
            .unwrap()
    };
    let wall = output
        .lines()
        .find(|s| s.contains("=ADVANCED_FACE('bore-wall',"))
        .unwrap();
    let [bound, surface] = refs(wall)[..] else {
        panic!("expected one bound")
    };
    let uses = refs(line(refs(line(bound))[0]));
    let [a, b, c, d] = uses[..] else {
        panic!("expected two rims and a repeated cut")
    };
    let edges = [a, b, c, d].map(|id| refs(line(id))[0]);
    let (first, second) = if edges[0] == edges[2] { (a, c) } else { (b, d) };
    assert_eq!(refs(line(first)), refs(line(second)));
    assert_ne!(
        line(first).ends_with(".T.);"),
        line(second).ends_with(".T.);")
    );
    let seam = line(refs(line(refs(line(first))[0]))[2]);
    let [_, left, right] = refs(seam)[..] else {
        panic!("expected two traces")
    };
    assert_ne!(left, right);
    for trace in [left, right] {
        assert_eq!(refs(line(trace))[0], surface);
    }
}

#[test]
fn missing_seam_joins_retained_rims_and_records_the_derived_edge() {
    let bytes = source("-1.99999999");
    let before = bytes.clone();
    let recognized = catallax_import::read_step(&bytes).unwrap();
    let source_vertices = recognized.solids[0]
        .faces
        .iter()
        .flat_map(|f| &f.loops)
        .flat_map(|b| &b.edges)
        .flat_map(|e| [&e.start, &e.end])
        .map(|v| (v.name.clone(), v.point.clone()))
        .collect::<std::collections::BTreeMap<_, _>>();
    let StepImport::Numerical(result) = import(&bytes).unwrap() else {
        panic!("expected numerical admission")
    };
    let record = result.source_admission().unwrap();
    assert_eq!(record.topology_repairs.len(), 1);
    assert_eq!(record.pair_count(), 21);
    let repair = &record.topology_repairs[0];
    assert_eq!(repair.method, "paired_cylinder_generatrix/1");
    let body = &result.bodies()[0].1;
    assert_eq!(
        (
            body.counts().faces,
            body.counts().edges,
            body.counts().vertices
        ),
        (7, 15, 10)
    );
    assert_eq!(
        body.definition()
            .vertices
            .iter()
            .map(|v| (v.key.clone(), v.position.clone()))
            .collect::<std::collections::BTreeMap<_, _>>(),
        source_vertices
    );
    assert!(
        body.definition()
            .edges
            .iter()
            .any(|e| e.key == repair.derived_seam_edge)
    );
    assert_eq!(bytes, before);
    output::build(
        body,
        &NumericalStepOptions::default(),
        &mut Decider::default(),
    )
    .unwrap();
}

// Replace the single cylindrical bore and its two rims. Leave a second hole
// with different radii, including conical walls, exactly as authored.
fn elliptic_bore(original: String) -> String {
    let max = original
        .lines()
        .filter_map(|line| {
            line.strip_prefix('#')?
                .split_once('=')?
                .0
                .parse::<u64>()
                .ok()
        })
        .max()
        .unwrap();
    let wall = original
        .lines()
        .find(|line| line.contains("=CYLINDRICAL_SURFACE("))
        .unwrap();
    let placement = refs(wall)[0];
    let axes = original
        .lines()
        .find(|line| line.starts_with(&format!("#{placement}=")))
        .unwrap();
    let direction = refs(axes)[1];
    // Each fixture writes the same radius token on the wall and its rims.
    fn radius(line: &str) -> &str {
        line.strip_suffix(");").unwrap().rsplit_once(',').unwrap().1
    }
    let major = radius(wall);
    let mut input = original.clone();
    for rim in original
        .lines()
        .filter(|line| line.contains("=CIRCLE(") && radius(line) == major)
    {
        let ellipse = rim
            .strip_suffix(");")
            .unwrap()
            .replace("=CIRCLE(", "=ELLIPSE(");
        input = input.replace(rim, &format!("{ellipse},0.5);"));
    }
    let wall_id = wall.split_once('=').unwrap().0;
    let profile = max + 1;
    let sweep = max + 2;
    input = input.replace(
        wall,
        &format!(
            "{wall_id}=SURFACE_OF_LINEAR_EXTRUSION('',#{profile},#{sweep});\n\
         #{profile}=ELLIPSE('',#{placement},{major},0.5);\n\
         #{sweep}=VECTOR('',#{direction},1.);"
        ),
    );
    input
}

#[test]
fn axial_ellipse_extrusion_admits_with_retained_rims_and_exports() {
    use catallax_import::tolerant::opened::{self, BodyView};
    use catallax_numbers::NumericalCheck;
    use catallax_shapes::Surface;

    let input = elliptic_bore(String::from_utf8(source("-1.99999999")).unwrap());
    let mut dec = Decider::default();
    let opened = opened::open_step(
        input.as_bytes(),
        &sha256_hex(input.as_bytes()),
        &StepId::new("ellipse-source").unwrap(),
        Default::default(),
        &mut dec,
    )
    .unwrap();
    let Some(BodyView::Numerical(body)) = opened.body(0) else {
        let outcome = &opened.bodies()[0];
        panic!(
            "elliptic extrusion was not admitted: {:?}: {:?}, {:?}, {:?}",
            outcome.tier(),
            outcome.refusal(),
            outcome.checked_refusal(),
            outcome.upgrade_refusal()
        );
    };
    assert!(body.definition().faces.iter().any(|face| {
        matches!(&face.surface, Surface::EllipticCylinder(ellipse)
            if ellipse.major_sq.as_rational() == Some(1.into())
                && ellipse.minor_sq.as_rational() == Some(fixture::q("1/4")))
    }));
    let caps: Vec<_> = body
        .definition()
        .faces
        .iter()
        .filter(|face| face.loops.len() == 2)
        .collect();
    assert_eq!(caps.len(), 2);
    for cap in caps {
        for expected in [
            "trim.sampled-boundaries-with-continuous-conic-clearance",
            "trim.continuous-ellipse-hole-clearance",
        ] {
            assert!(body.evidence().checks().iter().any(|check| {
                matches!(check, NumericalCheck::Passed { name, scope }
                    if name == expected && scope == &cap.key)
            }));
        }
    }
    let file = output::build(body, &NumericalStepOptions::default(), &mut dec).unwrap();
    let text = std::str::from_utf8(file.bytes()).unwrap();
    let entity = |id| {
        text.lines()
            .find(|line| line.starts_with(&format!("#{id}=")))
            .unwrap()
    };
    let wall = text
        .lines()
        .filter(|line| line.contains("=ADVANCED_FACE("))
        .map(|face| entity(*refs(face).last().unwrap()))
        .find(|surface| surface.contains("=SURFACE_OF_LINEAR_EXTRUSION("))
        .unwrap();
    assert!(entity(refs(wall)[0]).contains("=ELLIPSE("));

    // The exported model uses elementary trims on both uses of each ellipse.
    // A native binding must not turn it into an admitted, unwritable body.
    for on_wall in [false, true] {
        let definition = body.definition();
        let (face, row, slot, trim) = definition
            .faces
            .iter()
            .filter(|f| matches!(f.surface, Surface::EllipticCylinder(_)) == on_wall)
            .find_map(|face| {
                face.loops.iter().enumerate().find_map(|(row, b)| {
                    b.iter()
                        .enumerate()
                        .find(|(_, t)| {
                            matches!(
                                definition.edges[t.edge].curve,
                                catallax_shapes::Curve::Ellipse(_)
                            )
                        })
                        .map(|(slot, trim)| (face, row, slot, trim))
                })
            })
            .unwrap();
        let edge = &definition.edges[trim.edge];
        let mut ts = edge.parameters.clone();
        ts.sort();
        let [a, b] = ts;
        let curve = catallax_shapes::BSplineCurve::new(
            1,
            vec![a.clone(), a.clone(), b.clone(), b.clone()],
            vec![
                catallax_shapes::Point3::new(a.into(), 0.into(), 0.into()),
                catallax_shapes::Point3::new(b.into(), 0.into(), 0.into()),
            ],
            vec![catallax_numbers::Real::one(); 2],
            &mut dec,
        )
        .unwrap();
        let binding = n::NumericalNativeTrim {
            face: face.key.clone(),
            boundary: row,
            use_index: slot,
            edge: edge.key.clone(),
            curve,
            tag: n::CopyTag::Independent,
        };
        let error = n::build_with_native_trims(
            definition.clone(),
            vec![binding],
            Default::default(),
            &mut dec,
        )
        .unwrap_err();
        assert_eq!(error.code, "numerical.invalid-trim");
        assert!(error.detail.contains("elementary trim"), "{error:?}");
    }
}

fn stock_with_conical_bore() -> String {
    use common::r;

    let mut holes = std::collections::BTreeMap::new();
    for (face, z, cone_radius, forward) in [(4, "0", "3", true), (5, "2", "4", false)] {
        holes.insert(
            face,
            vec![
                (["10", "10", z].map(r), 2, 0, r("1"), forward),
                (["25", "10", z].map(r), 2, 0, r(cone_radius), forward),
            ],
        );
    }
    let mut stock = common::Soup::new();
    stock.box_with_holes(["0", "0", "0"], ["40", "20", "2"], &holes);
    stock.hole_wall(["10", "10", "0"], 2, "2", "1");
    stock.hole_cone(
        ["25", "10", "0"],
        2,
        "2",
        ["3", "4"],
        "0.4636476090008061",
        true,
    );
    stock.finish_product()
}

#[test]
fn cone_beside_elliptic_bore_keeps_its_native_body() {
    use catallax_import::tolerant::opened::{self, BodyView};
    let input = elliptic_bore(stock_with_conical_bore());
    let mut dec = Decider::default();
    let file = opened::open_step(
        input.as_bytes(),
        &sha256_hex(input.as_bytes()),
        &StepId::new("mixed-bores").unwrap(),
        Default::default(),
        &mut dec,
    )
    .unwrap();
    assert!(
        matches!(file.body(0), Some(BodyView::Tolerant { .. })),
        "{:?}",
        file.bodies()[0]
    );
    let selected = file.export_step_document(&mut dec).unwrap();
    let [body] = selected.bodies() else {
        panic!("expected the stock as one exported prototype");
    };
    assert_eq!(body.tier, opened::Tier::TolerantSolid);
    assert_eq!(body.counts[0], 8, "six box faces and both bore walls");
    assert_eq!(body.roots.len(), 1);
}

#[test]
fn conical_bore_beside_an_adaptive_spline_offset_keeps_its_numerical_body() {
    use catallax_import::tolerant::opened::{self, BodyView};
    use catallax_numbers::{Rational, with_operation_budget};

    // Offset the x=0 face. Its trims stay on the flat part; the double
    // interior knot and rising tail still require a whole-carrier certificate.
    let stock = stock_with_conical_bore();
    let plane = stock.lines().find(|l| l.contains("=PLANE(")).unwrap();
    let mut points = String::new();
    let rows: Vec<_> = [-6, 6, 18, 42, 54, 66]
        .into_iter()
        .zip([0., 0., 0., 0., 3., 9.])
        .enumerate()
        .map(|(i, (y, rise))| {
            let first = 3000 + 2 * i;
            for (j, z) in [-1, 3].into_iter().enumerate() {
                points.push_str(&format!(
                    "#{}=CARTESIAN_POINT('',({:.1},{y}.,{z}.));\n",
                    first + j,
                    rise - 4.5
                ));
            }
            format!("(#{first},#{})", first + 1)
        })
        .collect();
    let face = plane.split_once('=').unwrap().0;
    let input = stock.replace(plane, &format!("{points}#3020=B_SPLINE_SURFACE_WITH_KNOTS('',3,1,({}),.UNSPECIFIED.,.F.,.F.,.F.,(4,2,4),(2,2),(0.,0.5,1.),(0.,1.),.UNSPECIFIED.);\n{face}=OFFSET_SURFACE('',#3020,4.5,.F.);",rows.join(",")));
    let (opened, _) = with_operation_budget(u64::MAX, || {
        opened::open_step(
            input.as_bytes(),
            &sha256_hex(input.as_bytes()),
            &StepId::new("offset-and-cone").unwrap(),
            Default::default(),
            &mut Decider::default(),
        )
    });
    let opened = opened.unwrap();
    let Some(BodyView::Numerical(body)) = opened.body(0) else {
        panic!("{:?}", opened.bodies()[0]);
    };
    assert_eq!(body.counts().faces, 8);
    let Some(StepImport::Numerical(product)) = opened.admission(0) else {
        unreachable!()
    };
    let offset_face = stock
        .lines()
        .find(|l| l.contains("=ADVANCED_FACE("))
        .unwrap()
        .split_once('=')
        .unwrap()
        .0;
    assert!(
        product
            .record()
            .face_tolerances
            .iter()
            .any(|t| t.face == offset_face
                && Rational::parse(&t.deviation_upper_mm).unwrap() > Rational::zero())
    );
}

#[test]
fn oblique_ellipse_wall_with_open_rims_is_refused() {
    use catallax_numbers::{Ball, Rational};
    use catallax_shapes::{
        Curve, Ellipse, EllipticCylinder, Line, Plane, Point3, Surface, Vector3,
    };
    use catallax_topology::{BodyKind, Sense};
    use fixture::q;

    let point = |z: i64| Point3::new(0.into(), 0.into(), z.into());
    let direction = |x: i64, z: i64| Vector3::new(x.into(), 0.into(), z.into());
    let phases = [-1, 1, 3].map(|i| Ball::pi(128).mid() * q(&format!("{i}/2")));
    let mut definition = n::NumericalDefinition {
        name: "oblique ellipse cut".into(),
        vertices: Vec::new(),
        edges: Vec::new(),
        faces: Vec::new(),
    };
    let trim = |edge, sense, uv| n::NumericalTrim {
        tag: n::CopyTag::Independent,
        edge,
        sense,
        uv,
    };
    for (level, (normal, major, major_sq, sense)) in [
        (direction(0, 1), direction(1, 0), q("1"), Sense::Reversed),
        (direction(-3, 4), direction(4, 3), q("25/16"), Sense::Same),
    ]
    .into_iter()
    .enumerate()
    {
        let z = level as i64;
        let y = [q("-1/2"), q("1/2")];
        for (side, y) in y.iter().enumerate() {
            definition.vertices.push(n::NumericalVertex {
                key: format!("v{level}-{side}"),
                position: [0.into(), y.clone(), z.into()],
            });
        }
        let mut boundary = Vec::new();
        for side in 0..2 {
            let vertices = [2 * level + side, 2 * level + (1 - side)];
            let edge = definition.edges.len();
            definition.edges.push(n::NumericalEdge {
                key: format!("rim{level}-{side}"),
                curve: Curve::Ellipse(Ellipse {
                    center: point(z),
                    normal: normal.clone(),
                    major_dir: major.clone(),
                    major_sq: major_sq.clone().into(),
                    minor_sq: q("1/4").into(),
                }),
                parameters: [phases[side].clone(), phases[side + 1].clone()],
                vertices,
            });
            let mut uv = [[0.into(), y[side].clone()], [0.into(), y[1 - side].clone()]];
            if sense == Sense::Reversed {
                uv.reverse();
            }
            boundary.push(trim(edge, sense, uv));
        }
        definition.faces.push(n::NumericalFace {
            key: format!("cap{level}"),
            surface: Surface::Plane(Plane {
                origin: point(z),
                normal,
                ref_dir: major,
            }),
            sense,
            loops: vec![boundary],
        });
    }
    for side in 0..2 {
        definition.edges.push(n::NumericalEdge {
            key: format!("generator{side}"),
            curve: Curve::Line(Line {
                origin: Point3::new(
                    0.into(),
                    q(if side == 0 { "-1/2" } else { "1/2" }).into(),
                    0.into(),
                ),
                dir: direction(0, 1),
            }),
            vertices: [side, side + 2],
            parameters: [0.into(), 1.into()],
        });
        let uv = |u: usize, z: i64| [phases[u].clone(), Rational::from_i64(z)];
        definition.faces.push(n::NumericalFace {
            key: format!("wall{side}"),
            surface: Surface::EllipticCylinder(EllipticCylinder {
                origin: point(0),
                axis: direction(0, 1),
                major_dir: direction(1, 0),
                major_sq: 1.into(),
                minor_sq: q("1/4").into(),
            }),
            sense: Sense::Same,
            loops: vec![vec![
                trim(side, Sense::Same, [uv(side, 0), uv(side + 1, 0)]),
                trim(
                    4 + (1 - side),
                    Sense::Same,
                    [uv(side + 1, 0), uv(side + 1, 1)],
                ),
                trim(2 + side, Sense::Reversed, [uv(side + 1, 1), uv(side, 1)]),
                trim(4 + side, Sense::Reversed, [uv(side, 1), uv(side, 0)]),
            ]],
        });
    }
    let mut dec = Decider::default();
    let refusal = n::admit_recorded(
        BodyKind::Solid,
        definition,
        Vec::new(),
        Default::default(),
        &q("1/1000"),
        &mut dec,
    )
    .unwrap_err();
    assert_eq!(refusal.code, "numerical.invalid-trim");
    assert!(refusal.detail.contains("complete rim"), "{refusal:?}");
}

#[test]
fn over_cap_source_incidence_and_exhausted_requests_return_no_body() {
    assert!(import(&source("-1.98")).is_err());
    let bytes = source("-1.99999999");
    let (result, work) = catallax_numbers::with_operation_budget(0, || import(&bytes));
    assert!(result.is_err() && work.exhausted);
}

#[test]
fn separated_rim_anchors_do_not_trigger_nearest_seam_guessing() {
    let bytes = source("-1.99999999");
    let text = std::str::from_utf8(&bytes).unwrap();
    let vertex = text
        .lines()
        .find(|s| s.contains("=VERTEX_POINT('v9',"))
        .unwrap();
    let point = refs(vertex)[0];
    let old = text
        .lines()
        .find(|s| s.starts_with(&format!("#{point}=")))
        .unwrap();
    let changed = text.replace(old, &format!("#{point}=CARTESIAN_POINT('',(0.,1.,1.));"));
    assert!(import(changed.as_bytes()).is_err());
}

#[test]
fn a_circular_wall_crossing_stock_between_samples_is_refused() {
    let bytes = source("-1.99999999");
    let original = std::str::from_utf8(&bytes).unwrap();
    let line = |id| {
        original
            .lines()
            .find(|s| s.starts_with(&format!("#{id}=")))
            .unwrap()
    };
    let mut changed = original.to_owned();
    for carrier in original
        .lines()
        .filter(|s| s.contains("=CIRCLE(") || s.contains("=CYLINDRICAL_SURFACE("))
    {
        let placement = line(refs(carrier)[0]);
        let reference = refs(placement)[2];
        changed = changed.replace(
            line(reference),
            &format!("#{reference}=DIRECTION('',(0.9230769230769231,0.3846153846153846,0.));"),
        );
        let prefix = carrier.rsplit_once(',').unwrap().0;
        changed = changed.replace(carrier, &format!("{prefix},2.1);"));
    }
    for (name, height) in [("v8", "0."), ("v9", "1.")] {
        let vertex = original
            .lines()
            .find(|s| s.contains(&format!("=VERTEX_POINT('{name}',")))
            .unwrap();
        let point = refs(vertex)[0];
        changed = changed.replace(
            line(point),
            &format!(
                "#{point}=CARTESIAN_POINT('',(1.9384615384615385,0.8076923076923077,{height}));"
            ),
        );
    }
    // All eight sampled rim points lie inside the square, but the real circle
    // has radius 2.1 and crosses its sides at unsampled angular extrema.
    match import(changed.as_bytes()) {
        Err(numerical::ImportError::Numerical(error)) => {
            assert_eq!(error.code, "numerical.invalid-trim", "{error:?}");
            assert!(error.detail.contains("continuous clearance"), "{error:?}");
        }
        Err(error) => panic!("unexpected source refusal: {error:?}"),
        Ok(_) => panic!("crossing circle was admitted"),
    }
}

#[test]
fn a_sphere_band_cut_meets_its_rims_on_their_latitudes() {
    use catallax_import::tolerant::admission;
    // A closed rim's sampled trace can end about 1e-8 off its latitude. A
    // reader projects the rim's circle again onto the latitude itself, so the
    // cut must end there too, or the band's wire crosses itself at the vertex.
    // The flats at heights 3 and -4 leave rims on latitudes atan(3/4) and
    // -atan(4/3) of the sphere of radius 5.
    let mut soup = common::Soup::new();
    soup.sphere_with_flats(
        ["0", "0", "0"],
        "5",
        [
            (["0", "0", "1"], "3", "4", ["1", "0", "0"]),
            (["0", "0", "-1"], "4", "3", ["1", "0", "0"]),
        ],
    );
    let input = soup.finish_product();
    let mut dec = Decider::default();
    let native = admission::import_step(
        input.as_bytes(),
        &sha256_hex(input.as_bytes()),
        Default::default(),
        &mut dec,
    )
    .unwrap();
    let file = native.export_body(0, &mut dec).unwrap();
    let output = std::str::from_utf8(file.bytes()).unwrap();
    let line = |id: u64| {
        output
            .lines()
            .find(|s| s.starts_with(&format!("#{id}=")))
            .unwrap()
    };
    let wall = output
        .lines()
        .find(|s| {
            s.contains("=ADVANCED_FACE(")
                && line(*refs(s).last().unwrap()).contains("=SPHERICAL_SURFACE(")
        })
        .unwrap();
    let [bound, surface] = refs(wall)[..] else {
        panic!("expected one bound")
    };
    let uses = refs(line(refs(line(bound))[0]));
    let [a, b, c, d] = uses[..] else {
        panic!("expected two rims and a repeated cut")
    };
    let edges = [a, b, c, d].map(|id| refs(line(id))[0]);
    let cut = if edges[0] == edges[2] {
        edges[0]
    } else {
        edges[1]
    };
    let ends = |pcurve: u64| -> [[f64; 2]; 2] {
        let spline = refs(line(refs(line(pcurve))[1]))[0];
        let controls: Vec<[f64; 2]> = refs(line(spline))
            .into_iter()
            .filter(|&id| line(id).contains("=CARTESIAN_POINT("))
            .map(|id| {
                let (_, list) = line(id).split_once("',(").unwrap();
                let (list, _) = list.split_once(')').unwrap();
                let values: Vec<f64> = list.split(',').map(|v| v.parse().unwrap()).collect();
                [values[0], values[1]]
            })
            .collect();
        [controls[0], *controls.last().unwrap()]
    };
    let traces = |edge: u64| -> Vec<u64> {
        refs(line(refs(line(edge))[2]))[1..]
            .iter()
            .copied()
            .filter(|&pcurve| line(pcurve).contains("=PCURVE(") && refs(line(pcurve))[0] == surface)
            .collect()
    };
    let mut seam: Vec<[f64; 2]> = traces(cut).into_iter().flat_map(ends).collect();
    let mut rims = Vec::new();
    for edge in edges.into_iter().filter(|&edge| edge != cut) {
        let [trace] = traces(edge)[..] else {
            panic!("expected one trace of rim #{edge} on the wall")
        };
        let [start, end] = ends(trace);
        let latitude = if start[1] > 0. {
            3_f64.atan2(4.)
        } else {
            -4_f64.atan2(3.)
        };
        assert!(
            (start[1] - latitude).abs() <= 1e-14 && start[1].to_bits() == end[1].to_bits(),
            "rim #{edge} runs from {start:?} to {end:?}, off latitude {latitude}"
        );
        rims.extend([start, end]);
    }
    assert_eq!(seam.len(), 4);
    let key = |p: &[f64; 2]| p.map(f64::to_bits);
    seam.sort_by_key(key);
    rims.sort_by_key(key);
    assert_eq!(seam, rims);
}
