//! Exact import of parts whose file rounds coordinates to binary floating
//! point: noise found before the face-pair proofs, bands of one cylinder either
//! side of a groove, and flats and a cylinder refitted through their vertices.
//!
//! The files are generated here, in the shapes of public parts that stayed
//! approximate: a rounded rubber strip, a heat-set insert and a hex standoff.
//! No published file is copied.

use catallax_import::tolerant::opened::{self, BodyView};
use catallax_import::{ImportRefusal, Imported, apply, rebuild, sha256_hex};
use catallax_measure::{Accuracy, volume};
use catallax_numbers::{Decider, Rational, with_operation_budget};
use catallax_recipe::StepId;
use catallax_shapes::{Pose, RVector3, Rotation, Surface};
use catallax_step::{StepOptions, write_step};
use catallax_topology::{Model, block, cylinder};

/// A corner of an outline and, where the side after it is an arc, the arc's
/// centre and radius.
type Corner = ([f64; 2], Option<([f64; 2], f64)>);

/// A STEP file with one solid, its numbers written as binary64 prints them.
#[derive(Default)]
struct Part {
    lines: Vec<String>,
    faces: Vec<usize>,
}

impl Part {
    fn add(&mut self, entity: String) -> usize {
        self.lines.push(entity);
        self.lines.len()
    }

    fn triple(&mut self, kind: &str, p: [f64; 3]) -> usize {
        self.add(format!("{kind}('',({:?},{:?},{:?}))", p[0], p[1], p[2]))
    }

    fn vertex(&mut self, p: [f64; 3]) -> usize {
        let at = self.triple("CARTESIAN_POINT", p);
        self.add(format!("VERTEX_POINT('',#{at})"))
    }

    fn frame(&mut self, origin: [f64; 3], axis: [f64; 3], reference: [f64; 3]) -> usize {
        let origin = self.triple("CARTESIAN_POINT", origin);
        let axis = self.triple("DIRECTION", axis);
        let reference = self.triple("DIRECTION", reference);
        self.add(format!(
            "AXIS2_PLACEMENT_3D('',#{origin},#{axis},#{reference})"
        ))
    }

    /// The frame of an upright circle, cylinder or level plane.
    fn level(&mut self, x: f64, y: f64, z: f64) -> usize {
        self.frame([x, y, z], [0., 0., 1.], [1., 0., 0.])
    }

    fn line(&mut self, from: (usize, [f64; 3]), to: (usize, [f64; 3])) -> usize {
        let d: [f64; 3] = std::array::from_fn(|i| to.1[i] - from.1[i]);
        let length = d.iter().map(|c| c * c).sum::<f64>().sqrt();
        let origin = self.triple("CARTESIAN_POINT", from.1);
        let direction = self.triple("DIRECTION", d.map(|c| c / length));
        let vector = self.add(format!("VECTOR('',#{direction},1.)"));
        let line = self.add(format!("LINE('',#{origin},#{vector})"));
        self.add(format!("EDGE_CURVE('',#{},#{},#{line},.T.)", from.0, to.0))
    }

    fn arc(&mut self, from: usize, to: usize, centre: [f64; 3], radius: f64) -> usize {
        let frame = self.level(centre[0], centre[1], centre[2]);
        let circle = self.add(format!("CIRCLE('',#{frame},{radius:?})"));
        self.add(format!("EDGE_CURVE('',#{from},#{to},#{circle},.T.)"))
    }

    fn face(&mut self, surface: usize, bounds: &[Vec<(usize, bool)>], same: bool) {
        let flag = |yes: bool| if yes { "T" } else { "F" };
        let mut list = Vec::new();
        for (i, bound) in bounds.iter().enumerate() {
            let uses: Vec<String> = bound
                .iter()
                .map(|(edge, forward)| {
                    let entity = format!("ORIENTED_EDGE('',*,*,#{edge},.{}.)", flag(*forward));
                    format!("#{}", self.add(entity))
                })
                .collect();
            let ring = self.add(format!("EDGE_LOOP('',({}))", uses.join(",")));
            let kind = if i == 0 {
                "FACE_OUTER_BOUND"
            } else {
                "FACE_BOUND"
            };
            list.push(format!("#{}", self.add(format!("{kind}('',#{ring},.T.)"))));
        }
        let face = self.add(format!(
            "ADVANCED_FACE('',({}),#{surface},.{}.)",
            list.join(","),
            flag(same)
        ));
        self.faces.push(face);
    }

    /// A full upright cylinder wall between two rims, each a vertex, its place
    /// and its circle.
    fn wall(&mut self, low: Rim, high: Rim, radius: f64, outward: bool) {
        let seam = self.line((low.0, low.1), (high.0, high.1));
        let frame = self.level(low.1[0] - radius, low.1[1], low.1[2]);
        let surface = self.add(format!("CYLINDRICAL_SURFACE('',#{frame},{radius:?})"));
        let ring = [(low.2, true), (seam, true), (high.2, false), (seam, false)];
        let ring = ring.map(|(edge, forward)| (edge, forward == outward));
        self.face(surface, &[ring.to_vec()], outward);
    }

    fn rim(&mut self, x: f64, y: f64, z: f64, radius: f64) -> Rim {
        let at = [x + radius, y, z];
        let vertex = self.vertex(at);
        (vertex, at, self.arc(vertex, vertex, [x, y, z], radius))
    }

    /// The file, stating a length uncertainty of 1e-7 mm.
    fn finish(mut self) -> Vec<u8> {
        let faces: Vec<String> = self.faces.iter().map(|f| format!("#{f}")).collect();
        let shell = self.add(format!("CLOSED_SHELL('',({}))", faces.join(",")));
        self.add(format!("MANIFOLD_SOLID_BREP('',#{shell})"));
        let unit = self.add("(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.))".into());
        let stated = self.add(format!(
            "UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-07),#{unit},'distance_accuracy_value','')"
        ));
        self.add(format!(
            "(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#{stated}))GLOBAL_UNIT_ASSIGNED_CONTEXT((#{unit}))REPRESENTATION_CONTEXT('',''))"
        ));
        let mut text = String::from(
            "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\nFILE_NAME('','',(''),(''),'','','');\nFILE_SCHEMA(('AUTOMOTIVE_DESIGN'));\nENDSEC;\nDATA;\n",
        );
        for (i, line) in self.lines.iter().enumerate() {
            text.push_str(&format!("#{}={line};\n", i + 1));
        }
        text.push_str("ENDSEC;\nEND-ISO-10303-21;\n");
        text.into_bytes()
    }
}

type Rim = (usize, [f64; 3], usize);

/// An upright prism over a counterclockwise outline, with an optional round
/// hole through it at the origin.
fn prism(outline: &[Corner], height: f64, hole: Option<f64>) -> Vec<u8> {
    let mut part = Part::default();
    let n = outline.len();
    let mut rings = Vec::new();
    for z in [0., height] {
        let corners: Vec<_> = outline
            .iter()
            .map(|(p, _)| {
                let at = [p[0], p[1], z];
                (part.vertex(at), at)
            })
            .collect();
        let sides: Vec<usize> = (0..n)
            .map(|i| match outline[i].1 {
                None => part.line(corners[i], corners[(i + 1) % n]),
                Some((c, r)) => part.arc(corners[i].0, corners[(i + 1) % n].0, [c[0], c[1], z], r),
            })
            .collect();
        rings.push((corners, sides));
    }
    let posts: Vec<usize> = (0..n)
        .map(|i| part.line(rings[0].0[i], rings[1].0[i]))
        .collect();
    for i in 0..n {
        let j = (i + 1) % n;
        let surface = match outline[i].1 {
            None => {
                let (a, b) = (outline[i].0, outline[j].0);
                let (dx, dy) = (b[0] - a[0], b[1] - a[1]);
                let length = dx.hypot(dy);
                let frame = part.frame(
                    [(a[0] + b[0]) / 2., (a[1] + b[1]) / 2., 0.],
                    [dy / length, -dx / length, 0.],
                    [0., 0., 1.],
                );
                part.add(format!("PLANE('',#{frame})"))
            }
            Some((c, r)) => {
                let frame = part.level(c[0], c[1], 0.);
                part.add(format!("CYLINDRICAL_SURFACE('',#{frame},{r:?})"))
            }
        };
        let ring = vec![
            (rings[0].1[i], true),
            (posts[j], true),
            (rings[1].1[i], false),
            (posts[i], false),
        ];
        part.face(surface, &[ring], true);
    }
    let rims = hole.map(|r| [part.rim(0., 0., 0., r), part.rim(0., 0., height, r)]);
    for (level, z) in [(0, 0.), (1, height)] {
        let top = level == 1;
        let mut ring: Vec<_> = rings[level].1.iter().map(|&e| (e, top)).collect();
        if !top {
            ring.reverse();
        }
        let mut bounds = vec![ring];
        bounds.extend(rims.map(|rims| vec![(rims[level].2, !top)]));
        let frame = part.level(0., 0., z);
        let plane = part.add(format!("PLANE('',#{frame})"));
        part.face(plane, &bounds, top);
    }
    if let (Some([low, high]), Some(r)) = (rims, hole) {
        part.wall(low, high, r, false);
    }
    part.finish()
}

/// A 40 x 19.6 x 10 mm block whose upright corners have 3 mm rounds. The
/// rounds touch the short sides and meet the long ones 0.2 mm before they
/// would touch them, at points no decimal holds. Two of them are written a few
/// binary64 steps off, in their centres or radii.
fn rounded_block() -> Vec<u8> {
    let reach = (9f64 - 2.8 * 2.8).sqrt();
    let round = |x: f64, y: f64, r: f64| Some(([x, y], r));
    prism(
        &[
            ([3. - reach, 0.2], None),
            ([37. + reach, 0.2], round(37., 3., 3.)),
            ([40., 3.], None),
            ([40., 17.], round(37.00000000000001, 17., 2.999999999999999)),
            ([37. + reach, 19.8], None),
            ([3. - reach, 19.8], round(3., 17., 2.9999999999999996)),
            ([0., 17.], None),
            (
                [0., 3.],
                round(3.000000000000001, 3.000000000000001, 2.999999999999999),
            ),
        ],
        10.,
        None,
    )
}

/// A hex standoff 5.5 mm across its flats with a 3 mm hole, turned by an angle
/// no decimal holds. One side bulges in an arc of radius 4 mm.
fn standoff() -> Vec<u8> {
    let radius = 5.5 / 3f64.sqrt();
    let corner = |k: usize| {
        let turn = (0.3 + k as f64) * std::f64::consts::FRAC_PI_3;
        [radius * turn.cos(), radius * turn.sin()]
    };
    let outline: Vec<Corner> = (0..6)
        .map(|k| {
            let (a, b) = (corner(k), corner((k + 1) % 6));
            let arc = (k == 0).then(|| {
                let middle = [(a[0] + b[0]) / 2., (a[1] + b[1]) / 2.];
                let back = (16. - radius * radius / 4.).sqrt();
                let out = middle[0].hypot(middle[1]);
                (middle.map(|c| c - c / out * back), 4.)
            });
            (a, arc)
        })
        .collect();
    prism(&outline, 12., Some(1.5))
}

/// An upright round bar of 2 mm radius with a groove 0.5 mm deep. The bands
/// either side of the groove are pieces of one cylinder, 1 mm apart.
fn grooved_bar() -> Vec<u8> {
    let mut part = Part::default();
    let rims: Vec<Rim> = [(0., 2.), (1., 2.), (1., 1.5), (2., 1.5), (2., 2.), (3., 2.)]
        .into_iter()
        .map(|(z, r)| part.rim(0., 0., z, r))
        .collect();
    for (low, radius) in [(0, 2.), (2, 1.5), (4, 2.)] {
        part.wall(rims[low], rims[low + 1], radius, true);
    }
    for (outer, inner, z, up) in [
        (0, None, 0., false),
        (1, Some(2), 1., true),
        (4, Some(3), 2., false),
        (5, None, 3., true),
    ] {
        let mut bounds = vec![vec![(rims[outer].2, up)]];
        bounds.extend(inner.map(|k: usize| vec![(rims[k].2, !up)]));
        let frame = part.level(0., 0., z);
        let plane = part.add(format!("PLANE('',#{frame})"));
        part.face(plane, &bounds, up);
    }
    part.finish()
}

/// Imports inside the default allowance.
fn import(source: &[u8]) -> Result<(Model, Imported), ImportRefusal> {
    let mut model = Model::new();
    let (result, work) = with_operation_budget(20_000_000, || {
        apply(
            &mut model,
            source,
            "part.step",
            &Default::default(),
            &[],
            None,
        )
    });
    assert!(!work.exhausted, "the import spent its allowance");
    result.map(|imported| (model, imported))
}

/// Imports one exact solid of the given volume, whose record replays.
fn solid(source: &[u8], expected: f64) -> Imported {
    let (model, imported) = import(source).unwrap();
    let [(_, body)] = imported.bodies[..] else {
        panic!("one solid: {:?}", imported.bodies)
    };
    assert!(model.check(body).is_empty());
    let measured = volume(&model, body, &Accuracy::default(), &mut Decider::default())
        .unwrap()
        .value;
    for end in [measured.lo, measured.hi] {
        assert!((end.to_f64_nearest() / expected - 1.).abs() < 1e-9, "{end}");
    }
    let replayed = rebuild(
        &mut Model::new(),
        source,
        &Default::default(),
        &imported.record,
        None,
    )
    .unwrap();
    assert_eq!(replayed.record, imported.record);
    imported
}

/// Opens the swept dome inside the default allowance as an approximate solid,
/// and gives its tolerance in millimetres.
fn open_dome(source: &[u8]) -> Rational {
    let (opened, work) = with_operation_budget(20_000_000, || {
        opened::open_step(
            source,
            &sha256_hex(source),
            &StepId::new("dome").unwrap(),
            Default::default(),
            &mut Decider::default(),
        )
    });
    assert!(!work.exhausted);
    let opened = opened.unwrap();
    let Some(BodyView::Tolerant { import, body }) = opened.body(0) else {
        panic!("an approximate solid: {:?}", opened.first_refusal())
    };
    let mut warnings = import.evidence().warnings.iter();
    assert!(warnings.all(|warning| warning.code != "native-fit-unproved"));
    let tolerance = import.bodies()[body].definition().maximum_tolerance_mm();
    tolerance.clone()
}

const DOME: &str = include_str!("fixtures/rounded/swept-dome-off-its-axis.step");

#[test]
fn a_failed_nearest_point_search_is_not_a_tolerance() {
    // The dome's rims lie on it to within rounding. A search that settles on
    // the far pass of the surface reads a gap of 0.02 mm instead.
    let tolerance = open_dome(DOME.as_bytes());
    assert!(
        tolerance < Rational::parse("0.00001").unwrap(),
        "{tolerance}"
    );
}

#[test]
fn a_real_gap_opens_inside_the_allowance_as_its_own_width() {
    // The dome's arc: its radius and its centre's distance from the axis. The
    // upper rim is written at the height the arc has at radius 1.
    let (arc, off) = (3.35f64, 0.034);
    let height = (arc * arc - (1. + off) * (1. + off)).sqrt();
    for radius in [1.002, 1.01, 1.02, 1.2, 0.98, 0.8] {
        let source = DOME
            .replace(
                "#9=CARTESIAN_POINT('',(1.0,",
                &format!("#9=CARTESIAN_POINT('',({radius:?},"),
            )
            .replace(
                "#15=CIRCLE('',#14,1.0)",
                &format!("#15=CIRCLE('',#14,{radius:?})"),
            );
        assert_eq!(source.matches(&format!("{radius:?}")).count(), 2);
        // The arc passes the rim once on each side of its centre.
        let gap = [radius + off, radius - off]
            .map(|out| (out.hypot(height) - arc).abs())
            .into_iter()
            .fold(f64::INFINITY, f64::min);
        let tolerance = open_dome(source.as_bytes()).to_f64_nearest();
        assert!(
            tolerance >= gap - 1e-9 && tolerance <= gap + 1e-5,
            "rim {radius}: {tolerance} for a gap of {gap}"
        );
    }
}

#[test]
fn a_refit_of_a_refused_attempt_is_not_left_out_of_the_record() {
    // Two cylinders whose seam vertices are written 0.00015 mm sideways, and
    // between them a box with noise on one corner. The written file cannot be
    // refitted, because of the box; the cleaned one can.
    let at = |x: i64| {
        let offset = RVector3::new(Rational::from_i64(x), Rational::zero(), Rational::zero());
        Pose::from_rational(Rotation::identity(), offset)
    };
    let [two, three, four, five] = [2, 3, 4, 5].map(Rational::from_i64);
    let mut model = Model::new();
    let bodies = [
        cylinder(&mut model, two.clone(), five.clone(), &at(0)).unwrap(),
        block(&mut model, [three, four, five.clone()], &at(20)).unwrap(),
        cylinder(&mut model, two, five, &at(10)).unwrap(),
    ];
    let mut bytes = Vec::new();
    write_step(
        &model,
        &bodies,
        &StepOptions::default(),
        &mut Decider::default(),
        &mut bytes,
    )
    .unwrap();
    let mut text = String::from_utf8(bytes).unwrap();
    for (from, to) in [
        ("(2.,0.,0.)", "(2.,0.0001500000000000,0.)"),
        ("(2.,0.,5.)", "(2.,0.0001500000000000,5.)"),
        ("(12.,0.,0.)", "(12.,0.0001500000000000,0.)"),
        ("(12.,0.,5.)", "(12.,0.0001500000000000,5.)"),
        ("(23.,4.,5.)", "(23.,4.,5.000000000000001)"),
    ] {
        assert!(text.contains(from), "{from}");
        text = text.replace(from, to);
    }
    let (model, imported) = import(text.as_bytes()).unwrap();
    assert_eq!(imported.bodies.len(), 3);
    let moved = Rational::parse("0.00015").unwrap();
    let wall = &Rational::from_i64(4) + &(&moved * &moved);
    // Both walls moved by 5.6e-9 mm, and the record of each says at least so.
    let change = Rational::parse("0.0000000056").unwrap();
    for (name, body) in [&imported.bodies[0], &imported.bodies[2]] {
        let mut walls = model.faces_of_body(*body).into_iter().filter_map(|face| {
            match model.geom().surface(model.face(face).surface) {
                Surface::Cylinder(cylinder) => cylinder.radius_sq.as_rational(),
                _ => None,
            }
        });
        assert_eq!(walls.next().as_ref(), Some(&wall), "{name}");
        let records: Vec<_> = imported
            .record
            .face_tolerances
            .iter()
            .filter(|t| t.solid == *name)
            .collect();
        assert_eq!(records.len(), 3, "{name}");
        for record in records {
            assert_eq!(record.approved_tolerance_mm, "0.0000001", "{name}");
            assert!(
                Rational::parse(&record.deviation_upper_mm).unwrap() >= change,
                "{name}: {record:?}"
            );
        }
    }
}

#[test]
fn noise_on_a_rounded_block_is_cleaned_before_the_pair_proofs() {
    let round = (2.8 * (9f64 - 2.8 * 2.8).sqrt() + 9. * (2.8f64 / 3.).asin()) / 2.;
    let imported = solid(&rounded_block(), (784. - 4. * (8.4 - round)) * 10.);
    assert!(imported.derivative.is_some());
    assert_eq!(imported.record.face_tolerances.len(), 10);
}

#[test]
fn bands_of_one_cylinder_either_side_of_a_groove_are_apart() {
    let imported = solid(&grooved_bar(), std::f64::consts::PI * (4. + 2.25 + 4.));
    assert!(imported.record.face_tolerances.is_empty());
    assert!(imported.derivative.is_none());
}

#[test]
fn a_standoff_is_refitted_through_its_vertices_within_its_stated_tolerance() {
    let side = 5.5 / 3f64.sqrt();
    let half = (side / 8.).asin();
    let bulge = 16. * (half - half.sin() * half.cos());
    let hexagon = 5.5 * 5.5 * 3f64.sqrt() / 2.;
    let hole = std::f64::consts::PI * 2.25;
    let source = standoff();
    let imported = solid(&source, (hexagon + bulge - hole) * 12.);
    // The written file is the source of truth, so no corrected copy is made.
    assert!(imported.derivative.is_none());
    let stated = Rational::parse("0.0000001").unwrap();
    assert!(!imported.record.face_tolerances.is_empty());
    for face in &imported.record.face_tolerances {
        assert!(Rational::parse(&face.deviation_upper_mm).unwrap() <= stated);
        assert_eq!(face.approved_tolerance_mm, "0.0000001");
    }

    // The same miss is refused where the file states a finer tolerance or none.
    let text = String::from_utf8(source).unwrap();
    for replacement in ["LENGTH_MEASURE(1.E-17)", "PLANE_ANGLE_MEASURE(1.E-07)"] {
        let strict = text.replace("LENGTH_MEASURE(1.E-07)", replacement);
        assert_ne!(strict, text);
        let error = import(strict.as_bytes()).unwrap_err();
        assert!(
            matches!(
                error,
                ImportRefusal::PlanarRepairNotVerified { .. } | ImportRefusal::NotSolid { .. }
            ),
            "{error:?}"
        );
    }
}
