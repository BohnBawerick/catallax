//! IGES surfaces of revolution (type 120): strict reading by exact identity
//! and swept range, and the repair route's reconciliation of rounded
//! constraints, recorded against the written source.

use catallax_import::iges_repair::{IGES_REPAIR_MARK, IgesEntityKind, IgesOutcome};
use catallax_import::{
    IgesRepairOperation, IgesRepairPolicy, ImportRefusal, OpenedIges, Surface, build_file,
    import_iges_repaired, open_iges, read_iges, reopen_iges, sha256_hex,
};
use catallax_measure::{Accuracy, volume};
use catallax_numbers::{Decider, Rational};
use catallax_topology::{BodyId, BodyKind, Model};

const DOME: &str = "3806-iges-revolved-arc-spherical-cap-dome";

fn case(name: &str) -> Vec<u8> {
    std::fs::read(format!("tests/fixtures/iges/exchange/{name}.igs")).unwrap()
}

fn open(bytes: &[u8], policy: &IgesRepairPolicy) -> OpenedIges {
    open_iges(
        bytes,
        &sha256_hex(bytes),
        "case",
        policy,
        &Decider::default(),
    )
    .unwrap_or_else(|e| panic!("{e:?}"))
}

fn reconcile(limit: &str) -> IgesRepairPolicy {
    IgesRepairPolicy::new(&[IgesRepairOperation::ReconcileConstraints], limit, "test")
}

/// Asserts that a volume enclosure meets a value known to about 1e-12
/// relative.
fn assert_volume(model: &Model, body: BodyId, expected: f64) {
    let v = volume(model, body, &Accuracy::default(), &mut Decider::default())
        .unwrap()
        .value;
    let (lo, hi) = (v.lo.to_f64_nearest(), v.hi.to_f64_nearest());
    assert!(
        lo <= expected * (1.0 + 1e-9) && hi >= expected * (1.0 - 1e-9),
        "volume {lo} to {hi}, expected {expected}"
    );
}

/// A hand-made IGES file, written as the exchange tests write theirs.
struct Fixture {
    entities: Vec<(u32, u32, usize, String)>,
}

impl Fixture {
    fn new() -> Self {
        Self {
            entities: Vec::new(),
        }
    }

    fn add(&mut self, kind: u32, form: u32, transform: usize, params: &str) -> usize {
        self.entities.push((kind, form, transform, params.into()));
        2 * self.entities.len() - 1
    }

    fn bytes(&self) -> Vec<u8> {
        let record = |out: &mut String, text: &str, section: char, n: usize| {
            out.push_str(&format!("{text:<72}{section}{n:>7}\n"));
        };
        let global = "1H,,1H;,4Htest,7Hfixture,4Htest,4Htest,32,38,6,308,15,4Htest,1.0,2,2HMM,1,1.0,15H19700101.000000,1.0E-9,1.0E3,0H,0H,11,0,15H19700101.000000;";
        let mut out = String::new();
        record(&mut out, "hand-made fixture", 'S', 1);
        let global: Vec<char> = global.chars().collect();
        let g = global.chunks(72).count();
        for (i, chunk) in global.chunks(72).enumerate() {
            record(&mut out, &chunk.iter().collect::<String>(), 'G', i + 1);
        }
        let mut directory = String::new();
        let mut parameters = String::new();
        let mut line = 1;
        for (i, (kind, form, transform, params)) in self.entities.iter().enumerate() {
            let sequence = 2 * i + 1;
            let text: Vec<char> = format!("{kind},{params};").chars().collect();
            let lines = text.chunks(64).count();
            directory.push_str(&format!(
                "{kind:>8}{line:>8}{:>8}{:>8}{:>8}{:>8}{transform:>8}{:>8}{:>8}D{sequence:>7}\n",
                0, 0, 0, 0, 0, "00000000"
            ));
            directory.push_str(&format!(
                "{kind:>8}{:>8}{:>8}{lines:>8}{form:>8}{:>8}{:>8}{:>8}{:>8}D{:>7}\n",
                0,
                0,
                "",
                "",
                "",
                0,
                sequence + 1
            ));
            for chunk in text.chunks(64) {
                let chunk: String = chunk.iter().collect();
                parameters.push_str(&format!("{chunk:<64} {sequence:>7}P{line:>7}\n"));
                line += 1;
            }
        }
        out.push_str(&directory);
        out.push_str(&parameters);
        let d = 2 * self.entities.len();
        record(
            &mut out,
            &format!("S{:>7}G{g:>7}D{d:>7}P{:>7}", 1, line - 1),
            'T',
            1,
        );
        out.into_bytes()
    }

    /// A trimmed surface on `support` bounded by `pieces` in order.
    fn face(&mut self, support: usize, pieces: &[usize]) -> usize {
        let items: Vec<String> = pieces.iter().map(usize::to_string).collect();
        let composite = self.add(102, 0, 0, &format!("{},{}", pieces.len(), items.join(",")));
        let boundary = self.add(142, 0, 0, &format!("0,{support},0,{composite},2"));
        self.add(144, 0, 0, &format!("{support},1,0,{boundary}"))
    }

    /// A trimmed surface on `support` bounded by an outer loop and holes, each
    /// a list of pieces in order.
    fn faces(&mut self, support: usize, loops: &[&[usize]]) -> usize {
        let mut boundaries = Vec::new();
        for pieces in loops {
            let items: Vec<String> = pieces.iter().map(usize::to_string).collect();
            let composite = self.add(102, 0, 0, &format!("{},{}", pieces.len(), items.join(",")));
            let boundary = self.add(142, 0, 0, &format!("0,{support},0,{composite},2"));
            boundaries.push(boundary.to_string());
        }
        self.add(
            144,
            0,
            0,
            &format!("{support},1,{},{}", loops.len() - 1, boundaries.join(",")),
        )
    }

    /// A whole bilinear patch through four corners, first parameter fastest.
    fn patch(&mut self, corners: [[i64; 3]; 4]) -> usize {
        let controls: Vec<String> = corners
            .iter()
            .flat_map(|p| p.map(|c| format!("{c}.")))
            .collect();
        self.add(
            128,
            0,
            0,
            &format!(
                "1,1,1,1,0,0,1,0,0,0.,0.,1.,1.,0.,0.,1.,1.,1.,1.,1.,1.,{},0.,1.,0.,1.",
                controls.join(",")
            ),
        )
    }
}

/// The first octant of a ball of radius 10: a quarter meridian turned
/// through `terminate` radians about `axis`, closed by three quarter discs.
fn octant(terminate: &str, axis: &str) -> Vec<u8> {
    octant_written(terminate, axis, false)
}

/// The octant, with the curved face's loop written either way round.
fn octant_written(terminate: &str, axis: &str, backwards: bool) -> Vec<u8> {
    let mut f = Fixture::new();
    // Arcs written in their local xy-plane, placed in the xz- and yz-planes.
    let xz = f.add(124, 0, 0, "1.,0.,0.,0.,0.,0.,-1.,0.,0.,1.,0.,0.");
    let yz = f.add(124, 0, 0, "0.,0.,1.,0.,1.,0.,0.,0.,0.,1.,0.,0.");
    let quarter = "0.,0.,0.,10.,0.,0.,10.";
    let axis = f.add(110, 0, 0, axis);
    let generatrix = f.add(100, 0, xz, quarter);
    let revolution = f.add(120, 0, 0, &format!("{axis},{generatrix},0.,{terminate}"));
    let line = |f: &mut Fixture, a: &str, b: &str| f.add(110, 0, 0, &format!("{a},{b}"));
    let (o, x, y, z) = ("0.,0.,0.", "10.,0.,0.", "0.,10.,0.", "0.,0.,10.");
    let m0 = f.add(100, 0, xz, quarter);
    let m1 = f.add(100, 0, yz, quarter);
    let e0 = f.add(100, 0, 0, quarter);
    if backwards {
        f.face(revolution, &[e0, m1, m0]);
    } else {
        f.face(revolution, &[m0, m1, e0]);
    }
    let floor = f.patch([[0, 0, 0], [10, 0, 0], [0, 10, 0], [10, 10, 0]]);
    let (a, e1, b) = (
        line(&mut f, o, x),
        f.add(100, 0, 0, quarter),
        line(&mut f, y, o),
    );
    f.face(floor, &[a, e1, b]);
    let wall = f.patch([[0, 0, 0], [10, 0, 0], [0, 0, 10], [10, 0, 10]]);
    let (a, m2, b) = (
        line(&mut f, o, x),
        f.add(100, 0, xz, quarter),
        line(&mut f, z, o),
    );
    f.face(wall, &[a, m2, b]);
    let side = f.patch([[0, 0, 0], [0, 10, 0], [0, 0, 10], [0, 10, 10]]);
    let (a, m3, b) = (
        line(&mut f, o, y),
        f.add(100, 0, yz, quarter),
        line(&mut f, z, o),
    );
    f.face(side, &[a, m3, b]);
    f.bytes()
}

const Z: &str = "0.,0.,0.,0.,0.,1.";
/// Just above 2 pi: a full turn.
const FULL: &str = "6.2831853071795865";
/// Frames placing a local xy-plane arc in the xz-plane, local y up or down.
const XZ_UP: &str = "1.,0.,0.,0.,0.,0.,-1.,0.,0.,1.,0.,0.";
const XZ_DOWN: &str = "1.,0.,0.,0.,0.,0.,1.,0.,0.,-1.,0.,0.";

/// A full turn about the z-axis of an arc of a sphere of radius 10 centred
/// at the origin, written in its local xy-plane as `arc` and placed by
/// `frame`. Its face is bounded by the parallels at the given heights and
/// radii, written counter-clockwise about z, and each is closed by a disc.
fn turned_ball(frame: &str, arc: &str, parallels: &[(i64, i64)]) -> Vec<u8> {
    let mut f = Fixture::new();
    let frame = f.add(124, 0, 0, frame);
    let axis = f.add(110, 0, 0, Z);
    let generatrix = f.add(100, 0, frame, arc);
    let revolution = f.add(120, 0, 0, &format!("{axis},{generatrix},0.,{FULL}"));
    let circle =
        |f: &mut Fixture, h: i64, r: i64| f.add(100, 0, 0, &format!("{h}.,0.,0.,{r}.,0.,{r}.,0."));
    let mut rims = Vec::new();
    for &(h, r) in parallels {
        rims.push(circle(&mut f, h, r));
    }
    let loops: Vec<&[usize]> = rims.iter().map(std::slice::from_ref).collect();
    f.faces(revolution, &loops);
    for &(h, r) in parallels {
        let rim = circle(&mut f, h, r);
        let disc = f.patch([[-r, -r, h], [r, -r, h], [-r, r, h], [r, r, h]]);
        f.faces(disc, &[&[rim]]);
    }
    f.bytes()
}

fn strict_volume(bytes: &[u8], expected: f64) {
    let file = read_iges(bytes).unwrap_or_else(|e| panic!("{e:?}"));
    let mut model = Model::new();
    let bodies = build_file(&mut model, &file, None).unwrap_or_else(|e| panic!("{e:?}"));
    let [body] = bodies.as_slice() else {
        panic!("{bodies:?}");
    };
    assert_eq!(model.body(*body).kind, BodyKind::Solid);
    assert_volume(&model, *body, expected);
}
const EIGHTH_BALL: f64 = 1000.0 * std::f64::consts::PI / 6.0;

#[test]
fn an_exact_partial_turn_reads_strictly_when_its_trims_lie_inside_it() {
    // Pi/2 rounded up: the quarter meridian and quarter equator lie inside.
    let bytes = octant("1.5707963267948967", Z);
    let file = read_iges(&bytes).unwrap_or_else(|e| panic!("{e:?}"));
    assert_eq!(file.solids.len(), 1);
    let spheres = file
        .named_faces()
        .filter(
            |(_, f)| matches!(&f.surface, Surface::Sphere(_, r) if *r == Rational::from_i64(10)),
        )
        .count();
    assert_eq!(spheres, 1);
    let mut model = Model::new();
    let bodies = build_file(&mut model, &file, None).unwrap_or_else(|e| panic!("{e:?}"));
    assert_eq!(model.body(bodies[0]).kind, BodyKind::Solid);
    assert_volume(&model, bodies[0], EIGHTH_BALL);
    // An exact file is never repaired, under any policy.
    let opened = open(&bytes, &reconcile("0.001"));
    assert!(opened.record().components.is_empty());
}

#[test]
fn a_sweep_short_of_its_trims_is_refused_strictly_and_extended_by_a_repair() {
    // Pi/2 rounded down: both quarter trims reach 1.92e-17 rad past the sweep.
    let bytes = octant("1.5707963267948966", Z);
    let refusal = read_iges(&bytes).unwrap_err();
    assert!(
        matches!(&refusal, ImportRefusal::Unsupported { type_name, .. }
            if type_name.contains("120") && type_name.contains("outside the sweep")),
        "{refusal:?}"
    );
    let opened = open(&bytes, &reconcile("0.001"));
    let [component] = opened.record().components.as_slice() else {
        panic!("{:?}", opened.record());
    };
    assert_eq!(component.outcome, IgesOutcome::Repaired, "{component:?}");
    let [movement] = component.movements.as_slice() else {
        panic!("{component:?}");
    };
    // Only the 120's sweep moved, by its reach times the added angle.
    assert_eq!(movement.before, ["D9"]);
    assert_eq!(movement.entity_kind, IgesEntityKind::Face);
    let upper = Rational::parse(&movement.displacement_upper_mm).unwrap();
    // The added angle is rounded up to two digits, 2.0e-17 rad.
    assert!(
        upper > Rational::parse("1.92E-16").unwrap() && upper <= Rational::parse("2E-16").unwrap(),
        "{upper}"
    );
    assert!(!movement.beyond_resolution);
    let mut model = Model::new();
    let (bodies, _) = import_iges_repaired(
        &mut model,
        &bytes,
        &sha256_hex(&bytes),
        "case",
        &reconcile("0.001"),
        None,
    )
    .unwrap_or_else(|e| panic!("{e:?}"));
    assert_volume(&model, bodies[0], EIGHTH_BALL);
    assert!(
        model
            .body(bodies[0])
            .marks
            .iter()
            .any(|m| m.code == IGES_REPAIR_MARK)
    );
}

#[test]
fn a_generatrix_off_its_axis_plane_is_refused_with_its_reason() {
    // The quarter meridian lies in the xz-plane, which holds no line along y.
    let bytes = octant("1.5707963267948967", "0.,0.,0.,0.,1.,0.");
    assert!(matches!(
        read_iges(&bytes).unwrap_err(),
        ImportRefusal::Unsupported { type_name, .. }
            if type_name.contains("not in one half-plane bounded by its axis")
    ));
    let opened = open(&bytes, &reconcile("0.001"));
    assert_eq!(opened.record().components[0].outcome, IgesOutcome::Refused);
}

#[test]
fn the_dome_refuses_strictly_with_its_measured_disagreement() {
    let refusal = read_iges(&case(DOME)).unwrap_err();
    assert!(
        matches!(&refusal, ImportRefusal::Unsupported { entity, type_name }
            if entity == "D7" && type_name.contains("generatrix D5")
                && type_name.contains("not equidistant")),
        "{refusal:?}"
    );
}

#[test]
fn the_dome_is_repaired_into_a_spherical_cap_with_one_shared_rim() {
    let bytes = case(DOME);
    let opened = open(&bytes, &reconcile("0.001"));
    let [component] = opened.record().components.as_slice() else {
        panic!("{:?}", opened.record());
    };
    assert_eq!(component.outcome, IgesOutcome::Repaired, "{component:?}");
    assert_eq!(component.faces, ["D13", "D21"]);
    // The generating arc and the surface moved, each far below a picometre,
    // within the file's resolution.
    let moved: Vec<_> = component
        .movements
        .iter()
        .map(|m| (m.before[0].as_str(), m.entity_kind))
        .collect();
    assert_eq!(
        moved,
        [("D5", IgesEntityKind::Edge), ("D7", IgesEntityKind::Face)]
    );
    for movement in &component.movements {
        let upper = Rational::parse(&movement.displacement_upper_mm).unwrap();
        assert!(upper < Rational::parse("1E-12").unwrap(), "{movement:?}");
        assert!(!movement.beyond_resolution);
    }
    // The pole stays where the file writes it, on the axis at 50.
    let [solid] = opened.file().solids.as_slice() else {
        panic!("one solid");
    };
    let (place, radius) = solid
        .faces
        .iter()
        .find_map(|f| match &f.surface {
            Surface::Sphere(place, radius) => Some((place, radius)),
            _ => None,
        })
        .expect("a sphere face");
    assert!(place.origin[0].is_zero() && place.origin[1].is_zero());
    assert_eq!(&place.origin[2] + radius, Rational::from_i64(50));
    assert!(place.origin[2] < Rational::zero());
    // Two faces sharing one rim edge, outward, with a cap's volume.
    let mut model = Model::new();
    let (bodies, record) = import_iges_repaired(
        &mut model,
        &bytes,
        &sha256_hex(&bytes),
        "case",
        &reconcile("0.001"),
        None,
    )
    .unwrap_or_else(|e| panic!("{e:?}"));
    let body = bodies[0];
    assert_eq!(model.body(body).kind, BodyKind::Solid);
    assert_eq!(model.faces_of_body(body).len(), 2);
    assert_eq!(model.edges_of_body(body).len(), 1);
    let h = 50.0 - 43.30127018922194;
    let cap = std::f64::consts::PI * h * h * (150.0 - h) / 3.0;
    assert_volume(&model, body, cap);
    assert!(
        model
            .body(body)
            .marks
            .iter()
            .any(|m| m.code == IGES_REPAIR_MARK)
    );
    assert_eq!(&record, opened.record());
    // Reopening gives the same record, measured afresh.
    reopen_iges(&bytes, &record, &Decider::default()).unwrap_or_else(|e| panic!("{e:?}"));
}

#[test]
fn a_repair_beyond_the_approved_movement_is_refused() {
    let opened = open(&case(DOME), &reconcile("0.00000000000001"));
    let component = &opened.record().components[0];
    assert_eq!(component.outcome, IgesOutcome::Refused);
    assert!(matches!(
        &component.repair_refusal,
        Some(ImportRefusal::ValidationFailed { detail, .. })
            if detail.contains("over the approved source displacement")
    ));
    assert!(opened.file().solids.is_empty());
}

#[test]
fn a_real_wedge_is_not_closed_within_the_files_resolution() {
    // The same dome with a sweep 0.001 rad short of a full turn: closing it
    // would move the surface by 0.05 mm, far beyond the 1e-6 mm resolution.
    let text = String::from_utf8(case(DOME)).unwrap();
    let wedge = text.replacen("6.283185307179586", "6.282185307179586", 1);
    assert_ne!(wedge, text);
    let opened = open(wedge.as_bytes(), &reconcile("0.1"));
    let component = &opened.record().components[0];
    assert_eq!(component.outcome, IgesOutcome::Refused);
    assert!(
        matches!(&component.repair_refusal, Some(ImportRefusal::ValidationFailed { detail, .. })
            if detail.contains("beyond the file's resolution")),
        "{component:?}"
    );
}

#[test]
fn an_inch_dome_is_repaired_at_its_own_scale() {
    let text = String::from_utf8(case(DOME)).unwrap();
    let inches = text.replacen(",1.,2,2HMM,", ",1.,1,2HIN,", 1);
    assert_ne!(inches, text);
    let mut model = Model::new();
    let (bodies, record) = import_iges_repaired(
        &mut model,
        inches.as_bytes(),
        &sha256_hex(inches.as_bytes()),
        "case",
        &reconcile("0.001"),
        None,
    )
    .unwrap_or_else(|e| panic!("{e:?}"));
    assert_eq!(record.mm_per_unit, "25.4");
    assert_eq!(record.resolution_mm.as_deref(), Some("0.0000254"));
    let h = 25.4 * (50.0 - 43.30127018922194);
    let r = 25.4 * 50.0;
    let cap = std::f64::consts::PI * h * h * (3.0 * r - h) / 3.0;
    assert_volume(&model, bodies[0], cap);
}

#[test]
fn a_loops_written_direction_does_not_choose_its_side() {
    // IGES bounds a trimmed surface by the interior of its loops in the
    // parameter domain, whichever way they run.
    for backwards in [false, true] {
        strict_volume(
            &octant_written("1.5707963267948967", Z, backwards),
            EIGHTH_BALL,
        );
    }
}

#[test]
fn a_full_turn_takes_the_side_of_its_parallel_towards_the_pole() {
    let hemisphere = 2000.0 * std::f64::consts::PI / 3.0;
    // Generatrix from the equator up to the pole: its IGES normal points in.
    strict_volume(
        &turned_ball(XZ_UP, "0.,0.,0.,10.,0.,0.,10.", &[(0, 10)]),
        hemisphere,
    );
    // From the pole down to the equator: its IGES normal points out.
    strict_volume(
        &turned_ball(XZ_DOWN, "0.,0.,0.,0.,-10.,10.,0.", &[(0, 10)]),
        hemisphere,
    );
}

#[test]
fn a_full_turn_without_poles_takes_the_band_between_its_parallels() {
    // The zone of the ball between heights 0 and 8: pi (800 - 512 / 3).
    let zone = std::f64::consts::PI * 1888.0 / 3.0;
    strict_volume(
        &turned_ball(XZ_UP, "0.,0.,0.,10.,0.,6.,8.", &[(0, 10), (8, 6)]),
        zone,
    );
}

#[test]
fn a_full_turn_whose_parallels_leave_a_band_open_is_refused() {
    // One parallel at the generatrix's start, and no pole at its end: the
    // face would reach the end without a trim.
    let refusal = read_iges(&turned_ball(XZ_UP, "0.,0.,0.,10.,0.,6.,8.", &[(0, 10)])).unwrap_err();
    assert!(
        matches!(&refusal, ImportRefusal::Unsupported { type_name, .. }
            if type_name.contains("do not decide which bands")),
        "{refusal:?}"
    );
}
