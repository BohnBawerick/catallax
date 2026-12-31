//! A file may count the turns of a circle, an ellipse or a spline that closes
//! from anywhere. A trim and the copies of its edges in the surface's own
//! parameters then name the same points by different numbers.
#[path = "common/step_file.rs"]
mod step_file;

use std::f64::consts::{PI, TAU};

use catallax_import::sha256_hex;
use catallax_import::tolerant::admission::import_step;
use catallax_import::tolerant::edit::write_opened;
use catallax_import::tolerant::opened::{BodyView, Tier, open_step};
use catallax_numbers::{Decider, with_operation_budget};
use catallax_recipe::StepId;
use step_file::{File, P, X, Y, Z, flag};

const BACK: P = [0., -1., 0.];
const RADII: [f64; 2] = [6., 4.];
const AWAY: f64 = 12.;

#[derive(Clone, Copy, Debug)]
enum Kind {
    Circle,
    Ellipse,
    Spline,
}

impl Kind {
    fn radii(self) -> [f64; 2] {
        [RADII[0], RADII[usize::from(!matches!(self, Self::Circle))]]
    }
    fn turn(self) -> f64 {
        if matches!(self, Self::Spline) {
            4.
        } else {
            TAU
        }
    }
    /// The point at a parameter, in the plane of x and z. A spline's quarters
    /// are asked for at their ends alone, where its parameter is a circle's.
    fn at(self, t: f64, y: f64) -> P {
        let ([a, b], angle) = (self.radii(), t / self.turn() * TAU);
        [AWAY + a * angle.cos(), y, b * angle.sin()]
    }
    fn write(self, f: &mut File, y: f64) -> usize {
        let ([a, b], frame) = (self.radii(), [[AWAY, y, 0.], BACK, X]);
        match self {
            Self::Circle => f.on("CIRCLE", frame, &format!("{a:?}")),
            Self::Ellipse => f.on("ELLIPSE", frame, &format!("{a:?},{b:?}")),
            Self::Spline => {
                let round = [
                    (1., 0.),
                    (1., 1.),
                    (0., 1.),
                    (-1., 1.),
                    (-1., 0.),
                    (-1., -1.),
                    (0., -1.),
                    (1., -1.),
                    (1., 0.),
                ];
                let points = round.map(|(x, z)| format!("#{}", f.point([AWAY + a * x, y, b * z])));
                let corner = format!("{:?}", 0.5f64.sqrt());
                f.add(format!(
                    "(BOUNDED_CURVE()B_SPLINE_CURVE(2,({}),.UNSPECIFIED.,.T.,.F.)\
                     B_SPLINE_CURVE_WITH_KNOTS((3,2,2,2,3),(0.,1.,2.,3.,4.),.UNSPECIFIED.)CURVE()\
                     GEOMETRIC_REPRESENTATION_ITEM()\
                     RATIONAL_B_SPLINE_CURVE((1.,{corner},1.,{corner},1.,{corner},1.,{corner},1.))\
                     REPRESENTATION_ITEM(''))",
                    points.join(",")
                ))
            }
        }
    }
}

fn trimmed(f: &mut File, curve: usize, [from, to]: [f64; 2], same: bool) -> usize {
    f.add(format!(
        "TRIMMED_CURVE('',#{curve},(PARAMETER_VALUE({from:?})),(PARAMETER_VALUE({to:?})),{},.PARAMETER.)",
        flag(same)
    ))
}

/// The solid between an arc and its chord, swept along y or turned about z.
/// `trim` is how the arc is written, and `copies` how many turns each of
/// the four copies on the arc's sweep is written from where the arc's own ends
/// are read: the two arcs or rims, then the two sides. With `patch` the
/// swept wall is a patch cut from the arc's sweep, so many turns away.
fn part(
    kind: Kind,
    turned: bool,
    [a, b]: [f64; 2],
    (trim, same): ([f64; 2], bool),
    copies: [f64; 4],
    patch: Option<f64>,
) -> Vec<u8> {
    let f = &mut File::default();
    let curve = kind.write(f, 0.);
    let profile = trimmed(f, curve, trim, same);
    let low = a.rem_euclid(kind.turn());
    let high = low + b - a;
    let shift = copies.map(|turns| turns * kind.turn());
    let ([from, to], height) = ([kind.at(a, 0.), kind.at(b, 0.)], 7.);
    let faces = if turned {
        let (at, up) = (f.point([0.; 3]), f.direction(Z));
        let axis = f.add(format!("AXIS1_PLACEMENT('',#{at},#{up})"));
        let round = f.add(format!("SURFACE_OF_REVOLUTION('',#{profile},#{axis})"));
        assert!((from[0] - to[0]).abs() < 1e-12, "the chord is upright");
        let radius = format!("{:?}", from[0]);
        let inner = f.on("CYLINDRICAL_SURFACE", [[0.; 3], Z, X], &radius);
        let [start, end] = [from, to].map(|p| f.vertex(p));
        let mut rim = |vertex: usize, p: P, v: f64, turns: f64| {
            let circle = f.on("CIRCLE", [[0., 0., p[2]], Z, X], &radius);
            let copies = [
                (round, [turns * TAU, v], [1., 0.]),
                (inner, [0., p[2]], [1., 0.]),
            ];
            let circle = f.with_copies(circle, &copies);
            f.edge(vertex, vertex, circle)
        };
        let rims = [
            rim(start, from, low + shift[0], copies[0]),
            rim(end, to, high + shift[1], copies[1]),
        ];
        let side = |u: f64, i: usize| (round, [u + copies[i] * TAU, shift[i]], [0., 1.]);
        let arc = kind.write(f, 0.);
        let arc = f.with_copies(arc, &[side(TAU, 2), side(0., 3)]);
        let arc = f.edge(start, end, arc);
        let line = {
            let (at, down) = (f.point(to), f.direction([0., 0., -1.]));
            let along = f.add(format!("VECTOR('',#{down},1.)"));
            let line = f.add(format!("LINE('',#{at},#{along})"));
            let side = |u: f64| (inner, [u, to[2]], [0., -1.]);
            f.with_copies(line, &[side(0.), side(TAU)])
        };
        let line = f.edge(end, start, line);
        let around = [(rims[0], true), (arc, true), (rims[1], false), (arc, false)];
        let within = [
            (rims[1], true),
            (line, true),
            (rims[0], false),
            (line, false),
        ];
        // The cylinder's own normal looks away from the axis, into the solid.
        vec![
            f.face(round, &[around.to_vec()], same),
            f.face(inner, &[within.to_vec()], false),
        ]
    } else {
        let along = f.direction(Y);
        let along = f.add(format!("VECTOR('',#{along},1.)"));
        let mut wall = f.add(format!(
            "SURFACE_OF_LINEAR_EXTRUSION('',#{profile},#{along})"
        ));
        let patched = patch.is_some();
        if let Some(turns) = patch {
            let [from, to] = [a, b].map(|t| t + turns * kind.turn());
            let cut = f.add(format!(
                "RECTANGULAR_TRIMMED_SURFACE('',#{wall},{from:?},{to:?},0.,{height:?},.T.,.T.)"
            ));
            let cut = f.add(format!(
                "SURFACE_PATCH(#{cut},.CONTINUOUS.,.CONTINUOUS.,.T.,.T.)"
            ));
            wall = f.add(format!("RECTANGULAR_COMPOSITE_SURFACE('',((#{cut})))"));
        }
        // A patch has parameters of its own, and its edges no copies here.
        let on_wall = |f: &mut File, curve: usize, at: [f64; 2], way: [f64; 2]| {
            if patched {
                curve
            } else {
                f.with_copies(curve, &[(wall, at, way)])
            }
        };
        let ends = [0., height];
        let starts = ends.map(|y| (f.vertex(kind.at(a, y)), kind.at(a, y)));
        let stops = ends.map(|y| (f.vertex(kind.at(b, y)), kind.at(b, y)));
        let arcs = [0, 1].map(|i| {
            let curve = kind.write(f, ends[i]);
            let curve = on_wall(f, curve, [shift[i], ends[i]], [1., 0.]);
            f.edge(starts[i].0, stops[i].0, curve)
        });
        let sides = [(starts, low + shift[2]), (stops, high + shift[3])].map(|([from, to], u)| {
            let (at, along) = (f.point(from.1), f.direction(Y));
            let along = f.add(format!("VECTOR('',#{along},1.)"));
            let line = f.add(format!("LINE('',#{at},#{along})"));
            let line = on_wall(f, line, [u, 0.], [0., 1.]);
            f.edge(from.0, to.0, line)
        });
        let chords = [0, 1].map(|i| f.segment(stops[i], starts[i]));
        let chord: P = std::array::from_fn(|k| from[k] - to[k]);
        let flat = f.on("PLANE", [to, [chord[2], 0., -chord[0]], chord], "");
        let ends = [([0.; 3], BACK), ([0., height, 0.], Y)];
        let [near, far] = ends.map(|(at, out)| f.on("PLANE", [at, out, X], ""));
        let around = [
            (sides[0], true),
            (arcs[1], true),
            (sides[1], false),
            (arcs[0], false),
        ];
        let across = [
            (sides[1], true),
            (chords[1], true),
            (sides[0], false),
            (chords[0], false),
        ];
        vec![
            f.face(wall, &[around.to_vec()], !same),
            f.face(flat, &[across.to_vec()], true),
            f.face(near, &[vec![(arcs[0], true), (chords[0], true)]], true),
            f.face(far, &[vec![(chords[1], false), (arcs[1], false)]], true),
        ]
    };
    let file = String::from_utf8(std::mem::take(f).solid(&faces)).unwrap();
    // The tolerance a saved part records: its copies are then read as written.
    let record = "FILE_DESCRIPTION(('catallax numerical approximate','catallax recorded \
                  tolerance;rounding_error_mm=0.0000001;recorded_tolerance_mm=0.000001'),'2;1');";
    file.replace("FILE_DESCRIPTION((''),'2;1');", record).into()
}

#[test]
fn an_arc_and_its_copies_are_read_on_any_turn() {
    let mut cases = Vec::new();
    for kind in [Kind::Circle, Kind::Ellipse] {
        for middle in [0., PI] {
            cases.push((kind, true, [middle - 1.1, middle + 1.1]));
        }
        for arc in [[-1.1, 1.1], [0., 1.3], [TAU - 1.3, TAU], [1., 2.5]] {
            cases.push((kind, false, arc));
        }
    }
    cases.push((Kind::Spline, true, [1., 3.]));
    cases.extend([[0., 1.], [3., 4.], [1., 2.]].map(|arc| (Kind::Spline, false, arc)));
    for (kind, turned, arc) in cases {
        let turn = kind.turn();
        // A spline has no parameters past its ends for a trim to name.
        let trims: &[[f64; 2]] = if matches!(kind, Kind::Spline) {
            &[[0., 0.]]
        } else {
            &[[0., 0.], [-1., -1.], [3., 2.]]
        };
        for turns in trims {
            for same in [true, false] {
                let mut trim = [arc[0] + turns[0] * turn, arc[1] + turns[1] * turn];
                if !same {
                    trim.reverse();
                }
                for copies in [0., -1., 2.] {
                    let what = format!("{kind:?} turned {turned} {arc:?} {trim:?} {same} {copies}");
                    let source = part(kind, turned, arc, (trim, same), [copies; 4], None);
                    let sha = sha256_hex(&source);
                    let dec = &mut Decider::default();
                    let (read, _) = with_operation_budget(20_000_000, || {
                        import_step(&source, &sha, Default::default(), dec)
                    });
                    let read = read.unwrap_or_else(|refusal| panic!("{what}: {refusal:?}"));
                    assert!(
                        read.bodies()[0].recorded_tolerance_mm().is_some(),
                        "{what}: {:?}",
                        read.evidence().warnings
                    );
                    let step = StepId::new("part").unwrap();
                    let opened = open_step(&source, &sha, &step, Default::default(), dec).unwrap();
                    assert_ne!(opened.bodies()[0].tier(), Tier::SurfaceBody, "{what}");
                }
            }
        }
    }
}

/// A patch is cut from a swept arc by parameters of the arc, on whatever turn.
/// The part opens and is written again from the patch's own parameters.
#[test]
fn a_patch_is_cut_from_an_arc_on_any_turn() {
    for kind in [Kind::Circle, Kind::Ellipse] {
        for arc in [[-1.1, 1.1], [0., 1.3], [TAU - 1.3, TAU]] {
            for turns in [-1., 0., 2.] {
                let what = format!("{kind:?} {arc:?} {turns}");
                let source = part(kind, false, arc, (arc, true), [0.; 4], Some(turns));
                let dec = &mut Decider::default();
                let sha = sha256_hex(&source);
                let step = StepId::new("part").unwrap();
                let opened = open_step(&source, &sha, &step, Default::default(), dec).unwrap();
                let Some(BodyView::Tolerant { .. }) = opened.body(0) else {
                    panic!("{what}: {:?}", opened.first_refusal());
                };
                let saved = write_opened(&opened, 0, dec);
                assert!(saved.is_ok(), "{what}: {saved:?}");
            }
        }
    }
}

/// Where the arc's own parameter runs along each copy of its sweep, in a file
/// whose copies are read as written.
fn arc_traces(source: &[u8], turned: bool, what: &str) -> Vec<f64> {
    let sha = sha256_hex(source);
    let read = import_step(source, &sha, Default::default(), &mut Decider::default());
    let read = read.unwrap_or_else(|refusal| panic!("{what}: {refusal:?}"));
    assert!(
        read.bodies()[0].recorded_tolerance_mm().is_some(),
        "{what}: {:?}",
        read.evidence().warnings
    );
    let trims = &read.evidence().native_trims;
    let swept = &trims[0].face;
    let trims = trims.iter().filter(|trim| trim.face == *swept);
    trims
        .flat_map(|trim| &trim.samples)
        .map(|sample| sample.surface.parameters[usize::from(turned)])
        .collect()
}

/// Each copy says for itself where it lies, whichever edge its loop starts
/// with. A spline starts and ends in one place, and a copy there keeps to the
/// side its face is on, whatever number the file gives it.
#[test]
fn a_copy_on_a_turn_of_its_own_is_read_by_itself() {
    let mut cases = vec![
        (Kind::Spline, true, [1., 3.]),
        (Kind::Circle, true, [-1.1, 1.1]),
    ];
    cases.extend([[1., 2.], [0., 1.], [3., 4.]].map(|arc| (Kind::Spline, false, arc)));
    cases.extend([[1., 2.5], [0., 1.3], [TAU - 1.3, TAU]].map(|arc| (Kind::Circle, false, arc)));
    for (kind, turned, arc) in cases {
        for same in [true, false] {
            let trim = if same { arc } else { [arc[1], arc[0]] };
            let read = |copies: [f64; 4]| {
                let what = format!("{kind:?} turned {turned} {arc:?} {same} {copies:?}");
                let source = part(kind, turned, arc, (trim, same), copies, None);
                (arc_traces(&source, turned, &what), what)
            };
            let (own, _) = read([0.; 4]);
            for moved in 0..4 {
                for (rest, turns) in [(0., 1.), (0., -1.), (1., 0.), (-1., 0.)] {
                    let mut copies = [rest; 4];
                    copies[moved] = turns;
                    let (found, what) = read(copies);
                    let near = |(a, b): (&f64, &f64)| (a - b).abs() < 1e-9;
                    assert!(
                        own.len() == found.len() && std::iter::zip(&own, &found).all(near),
                        "{what}: {found:?}, not {own:?}"
                    );
                }
            }
        }
    }
}
