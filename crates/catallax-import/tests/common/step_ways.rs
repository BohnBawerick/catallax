//! The legal ways ISO 10303-42 has of writing one shape, each as a small solid
//! whose edges and volume are known without reading it.
#![allow(dead_code)]

use std::f64::consts::{FRAC_1_SQRT_2, PI, TAU};

use crate::step_file::{DOWN, File, P, X, Y, Z, flag};
use crate::step_parts::{block_with, drum_with, plate_along, plate_with};

/// One way of writing a solid, and what it is.
pub struct Way {
    pub name: String,
    pub source: Vec<u8>,
    pub faces: usize,
    /// How far a point is from the nearest edge the solid truly has.
    pub off: Box<dyn Fn(P) -> f64>,
    /// The length of those edges, each once.
    pub length: f64,
    pub volume: f64,
}

/// Half the angle of the plate's arc, seen from its centre: its chord is 4 and
/// its radius 2.5.
const HALF: f64 = 0.927_295_218_001_612_2;
const DOWNWARDS: P = [0., -1., 0.];

/// The front of a plate from (0, 0) to (4, 0): how far a point of the plan is
/// from it, its length and the area it adds.
#[derive(Clone, Copy)]
struct Front(fn(f64, f64) -> f64, f64, f64);

fn segment([x, y]: [f64; 2], a: [f64; 2], b: [f64; 2]) -> f64 {
    let (dx, dy) = (b[0] - a[0], b[1] - a[1]);
    let t = (((x - a[0]) * dx + (y - a[1]) * dy) / (dx * dx + dy * dy)).clamp(0., 1.);
    (x - a[0] - t * dx).hypot(y - a[1] - t * dy)
}
const ARC: Front = Front(
    |x, y| ((x - 2.).hypot(y - 1.5) - 2.5).abs() + y.max(0.),
    5. * HALF,
    6.25 * HALF - 3.,
);
const VEE: Front = Front(
    |x, y| segment([x, y], [0., 0.], [2., -1.]).min(segment([x, y], [2., -1.], [4., 0.])),
    4.472_135_954_999_579,
    2.,
);
const BOWL: Front = Front(
    |x, y| (y + 1. - (x - 2.) * (x - 2.) / 4.).abs() + y.max(0.),
    4.591_174_298_785_276,
    8. / 3.,
);
const FLAT: Front = Front(|x, y| segment([x, y], [0., 0.], [4., 0.]), 4., 0.);

/// How far a point is from the nearest of a plate's edges.
fn off_plate(front: Front) -> impl Fn(P) -> f64 {
    move |[x, y, z]| {
        let sides = [[4., 0.], [4., 3.], [0., 3.], [0., 0.]];
        let level = z.abs().min((z - 1.).abs());
        let ring = (0..3)
            .map(|i| segment([x, y], sides[i], sides[i + 1]))
            .fold(front.0(x, y), f64::min);
        let post = sides
            .map(|[a, b]| (x - a).hypot(y - b))
            .into_iter()
            .fold(f64::INFINITY, f64::min);
        ring.hypot(level).min(post)
    }
}
fn plate_way(name: String, front: Front, source: Vec<u8>) -> Way {
    Way {
        name,
        source,
        faces: 6,
        off: Box::new(off_plate(front)),
        length: 2. * (front.1 + 10.) + 4.,
        volume: 12. + front.2,
    }
}

/// A trim's end, by its parameter, its point or both.
#[derive(Clone, Copy, Debug, PartialEq)]
enum End {
    Parameter,
    Point,
    Both,
    /// Both, the point first and preferred, with a parameter that is only near.
    PointFirst,
}
const ENDS: [End; 4] = [End::Parameter, End::Point, End::Both, End::PointFirst];

fn trimmed(f: &mut File, curve: usize, ends: [(f64, P); 2], same: bool, by: End) -> usize {
    let written = ends.map(|(t, point)| match by {
        End::Parameter => format!("(PARAMETER_VALUE({t:?}))"),
        End::Point => format!("(#{})", f.point(point)),
        End::Both => format!("(PARAMETER_VALUE({t:?}),#{})", f.point(point)),
        End::PointFirst => format!("(#{},PARAMETER_VALUE({:?}))", f.point(point), t + 0.01),
    });
    let master = match by {
        End::Parameter => "PARAMETER",
        End::Point | End::PointFirst => "CARTESIAN",
        End::Both => "UNSPECIFIED",
    };
    f.add(format!(
        "TRIMMED_CURVE('',#{curve},{},{},{},.{master}.)",
        written[0],
        written[1],
        flag(same)
    ))
}

/// The plate's circle with its zero to the side of the arc, or in its middle.
fn circle(f: &mut File, z: f64, middle: bool, radius: f64) -> usize {
    let reference = if middle { DOWNWARDS } else { X };
    f.on(
        "CIRCLE",
        [[2., 1.5, z], Z, reference],
        &format!("{radius:?}"),
    )
}
/// The ends of the plate's arc on [`circle`], from (0, 0) to (4, 0).
fn arc_ends(z: f64, middle: bool) -> [(f64, P); 2] {
    let [a, b] = if middle {
        [TAU - HALF, HALF]
    } else {
        [1.5 * PI - HALF, 1.5 * PI + HALF]
    };
    [(a, [0., 0., z]), (b, [4., 0., z])]
}
/// The arc as a trimmed circle that runs from (0, 0) or to it.
fn arc(f: &mut File, z: f64, middle: bool, same: bool, by: End) -> usize {
    let whole = circle(f, z, middle, 2.5);
    let mut ends = arc_ends(z, middle);
    if !same {
        ends.reverse();
    }
    trimmed(f, whole, ends, same, by)
}
fn composite(f: &mut File, segments: &[(usize, bool)]) -> usize {
    let ids: Vec<String> = segments
        .iter()
        .map(|&(curve, same)| {
            let id = f.add(format!(
                "COMPOSITE_CURVE_SEGMENT(.CONTINUOUS.,{},#{curve})",
                flag(same)
            ));
            format!("#{id}")
        })
        .collect();
    f.add(format!("COMPOSITE_CURVE('',({}),.F.)", ids.join(",")))
}
/// The circle as a rational spline of four quarters that starts at the angle
/// given from x. One of its parameter is a quarter.
fn round_spline(f: &mut File, centre: P, radius: f64, start: f64) -> usize {
    let points: Vec<String> = (0..9)
        .map(|i| {
            let reach = if i % 2 == 0 {
                radius
            } else {
                radius / FRAC_1_SQRT_2
            };
            let (sin, cos) = (start + f64::from(i % 8) * PI / 4.).sin_cos();
            let at = [centre[0] + reach * cos, centre[1] + reach * sin, centre[2]];
            format!("#{}", f.point(at))
        })
        .collect();
    let weights: Vec<String> = (0..9)
        .map(|i| format!("{:?}", if i % 2 == 0 { 1. } else { FRAC_1_SQRT_2 }))
        .collect();
    f.add(format!(
        "(BOUNDED_CURVE()B_SPLINE_CURVE(2,({}),.UNSPECIFIED.,.T.,.F.)\
         B_SPLINE_CURVE_WITH_KNOTS((3,2,2,2,3),(0.,1.,2.,3.,4.),.UNSPECIFIED.)CURVE()\
         GEOMETRIC_REPRESENTATION_ITEM()RATIONAL_B_SPLINE_CURVE(({}))REPRESENTATION_ITEM(''))",
        points.join(","),
        weights.join(",")
    ))
}
/// The parameter of [`round_spline`] at an angle of less than a quarter from its
/// start.
fn round_parameter(angle: f64) -> f64 {
    let (mut low, mut high) = (0., 1.);
    for _ in 0..80 {
        let t: f64 = 0.5 * (low + high);
        let middle = 2. * t * (1. - t) * FRAC_1_SQRT_2;
        let turned = (middle + t * t).atan2((1. - t) * (1. - t) + middle);
        if turned < angle {
            low = t;
        } else {
            high = t;
        }
    }
    low
}

type Curve = Box<dyn Fn(&mut File, f64) -> (usize, bool)>;

fn curve_ways() -> Vec<(String, Front, Curve)> {
    let mut all: Vec<(String, Front, Curve)> = Vec::new();
    let mut add = |name: String, front: Front, curve: Curve| all.push((name, front, curve));
    for middle in [false, true] {
        let place = if middle {
            "over the start"
        } else {
            "clear of the start"
        };
        for same in [true, false] {
            for by in ENDS {
                add(
                    format!("TRIMMED_CURVE {place}, sense {same}, by {by:?}"),
                    ARC,
                    Box::new(move |f, z| (arc(f, z, middle, same, by), same)),
                );
            }
            // The same arc, its ends a whole turn away.
            add(
                format!("TRIMMED_CURVE {place}, sense {same}, past a turn"),
                ARC,
                Box::new(move |f, z| {
                    let whole = circle(f, z, middle, 2.5);
                    let mut ends = arc_ends(z, middle);
                    ends[0].0 -= TAU;
                    if !same {
                        ends.reverse();
                    }
                    (trimmed(f, whole, ends, same, End::Parameter), same)
                }),
            );
            add(
                format!("TRIMMED_CURVE of a TRIMMED_CURVE {place}, senses {same} and not"),
                ARC,
                Box::new(move |f, z| {
                    let inner = arc(f, z, middle, same, End::Parameter);
                    let mut ends = arc_ends(z, middle);
                    if same {
                        ends.reverse();
                    }
                    (trimmed(f, inner, ends, false, End::Point), !same)
                }),
            );
            add(
                format!("SURFACE_CURVE of a trimmed arc {place}, sense {same}"),
                ARC,
                Box::new(move |f, z| {
                    let arc = arc(f, z, middle, same, End::Parameter);
                    let plane = f.on("PLANE", [[0., 0., z], Z, X], "");
                    (
                        f.add(format!("SURFACE_CURVE('',#{arc},(#{plane}),.CURVE_3D.)")),
                        same,
                    )
                }),
            );
            add(
                format!("CURVE_REPLICA of a trimmed arc {place}, sense {same}"),
                ARC,
                Box::new(move |f, z| {
                    let arc = arc(f, z - 5., middle, same, End::Parameter);
                    let (x, y, origin) = (f.direction(X), f.direction(Y), f.point([0., 0., 5.]));
                    let moved = f.add(format!(
                        "CARTESIAN_TRANSFORMATION_OPERATOR_3D('',#{x},#{y},#{origin},1.,$)"
                    ));
                    (f.add(format!("CURVE_REPLICA('',#{arc},#{moved})")), same)
                }),
            );
            // Outwards is against the reference across the way it runs, so the
            // sign turns with the sense.
            for (radius, distance) in [(2., 0.5), (3., -0.5), (2.5, 0.)] {
                add(
                    format!("OFFSET_CURVE_3D by {distance} of a trimmed arc {place}, sense {same}"),
                    ARC,
                    Box::new(move |f, z| {
                        let whole = circle(f, z, middle, radius);
                        let mut ends = arc_ends(z, middle);
                        if !same {
                            ends.reverse();
                        }
                        let arc = trimmed(f, whole, ends, same, End::Parameter);
                        let up = f.direction(Z);
                        let signed: f64 = if same { -distance } else { distance };
                        (
                            f.add(format!("OFFSET_CURVE_3D('',#{arc},{signed:?},.F.,#{up})")),
                            same,
                        )
                    }),
                );
            }
            for segment in [true, false] {
                add(
                    format!("COMPOSITE_CURVE of an arc {place}, senses {same} and {segment}"),
                    ARC,
                    Box::new(move |f, z| {
                        let arc = arc(f, z, middle, same, End::Parameter);
                        (composite(f, &[(arc, segment)]), same == segment)
                    }),
                );
                add(
                    format!(
                        "COMPOSITE_CURVE of an offset arc {place}, senses {same} and {segment}"
                    ),
                    ARC,
                    Box::new(move |f, z| {
                        let whole = circle(f, z, middle, 2.);
                        let mut ends = arc_ends(z, middle);
                        if !same {
                            ends.reverse();
                        }
                        let arc = trimmed(f, whole, ends, same, End::Parameter);
                        let up = f.direction(Z);
                        let signed = if same { "-0.5" } else { "0.5" };
                        let arc = f.add(format!("OFFSET_CURVE_3D('',#{arc},{signed},.F.,#{up})"));
                        (composite(f, &[(arc, segment)]), same == segment)
                    }),
                );
            }
        }
    }
    for size in [2., 0.5] {
        add(
            format!("CURVE_REPLICA of an arc, scale {size}"),
            ARC,
            Box::new(move |f, z| {
                let frame = [[2. / size, 1.5 / size, z / size], Z, X];
                let arc = f.on("CIRCLE", frame, &format!("{:?}", 2.5 / size));
                let origin = f.point([0.; 3]);
                let moved = f.add(format!(
                    "CARTESIAN_TRANSFORMATION_OPERATOR_3D('',$,$,#{origin},{size:?},$)"
                ));
                (f.add(format!("CURVE_REPLICA('',#{arc},#{moved})")), true)
            }),
        );
    }
    add(
        "CURVE_REPLICA of an arc that mirrors it".into(),
        ARC,
        Box::new(|f, z| {
            let arc = f.on("CIRCLE", [[2., -1.5, z], DOWN, X], "2.5");
            let (down, origin) = (f.direction(DOWNWARDS), f.point([0.; 3]));
            let moved = f.add(format!(
                "CARTESIAN_TRANSFORMATION_OPERATOR_3D('',$,#{down},#{origin},$,$)"
            ));
            (f.add(format!("CURVE_REPLICA('',#{arc},#{moved})")), true)
        }),
    );
    add(
        "a CIRCLE that runs the other way".into(),
        ARC,
        Box::new(|f, z| (f.on("CIRCLE", [[2., 1.5, z], DOWN, X], "2.5"), false)),
    );
    add(
        "OFFSET_CURVE_3D of an OFFSET_CURVE_3D".into(),
        ARC,
        Box::new(|f, z| {
            let whole = circle(f, z, true, 1.5);
            let up = f.direction(Z);
            let once = f.add(format!("OFFSET_CURVE_3D('',#{whole},-0.5,.F.,#{up})"));
            (
                f.add(format!("OFFSET_CURVE_3D('',#{once},-0.5,.F.,#{up})")),
                true,
            )
        }),
    );
    add(
        "COMPOSITE_CURVE of two arcs, one written backwards, in another written backwards".into(),
        ARC,
        Box::new(|f, z| {
            let bottom = (0., [2., -1., z]);
            let [from, to] = arc_ends(z, true);
            let whole = circle(f, z, true, 2.5);
            let first = trimmed(f, whole, [bottom, from], false, End::Both);
            let second = trimmed(f, whole, [bottom, to], true, End::Parameter);
            // Runs from (4, 0) to (0, 0).
            let inner = composite(f, &[(second, false), (first, true)]);
            (composite(f, &[(inner, false)]), true)
        }),
    );
    for same in [true, false] {
        add(
            format!("an edge over the start of a closed COMPOSITE_CURVE, sense {same}"),
            ARC,
            Box::new(move |f, z| {
                let whole = circle(f, z, true, 2.5);
                let (bottom, top) = ((0., [2., -1., z]), (PI, [2., 4., z]));
                let up = trimmed(f, whole, [bottom, top], true, End::Parameter);
                let down = trimmed(f, whole, [top, bottom], true, End::Parameter);
                let halves = if same {
                    [(up, true), (down, true)]
                } else {
                    [(down, false), (up, false)]
                };
                (composite(f, &halves), same)
            }),
        );
        add(
            format!("an edge over the start of a closed spline, sense {same}"),
            ARC,
            Box::new(move |f, z| {
                let round = round_spline(f, [2., 1.5, z], 2.5, -PI / 2.);
                if same {
                    return (round, true);
                }
                let ends = [(4., [2., -1., z]), (0., [2., -1., z])];
                (trimmed(f, round, ends, false, End::Parameter), false)
            }),
        );
        for by in ENDS {
            // One end of a spline is as near as its parameter says, and no
            // nearer.
            if by == End::PointFirst {
                continue;
            }
            add(
                format!("a closed spline trimmed over its start, sense {same}, by {by:?}"),
                ARC,
                Box::new(move |f, z| {
                    let round = round_spline(f, [2., 1.5, z], 2.5, -PI / 2.);
                    let t = round_parameter(HALF);
                    let mut ends = [(4. - t, [0., 0., z]), (t, [4., 0., z])];
                    if !same {
                        ends.reverse();
                    }
                    (trimmed(f, round, ends, same, by), same)
                }),
            );
            add(
                format!(
                    "COMPOSITE_CURVE of a closed spline over its start, sense {same}, by {by:?}"
                ),
                ARC,
                Box::new(move |f, z| {
                    let round = round_spline(f, [2., 1.5, z], 2.5, -PI / 2.);
                    let t = round_parameter(HALF);
                    let mut ends = [(4. - t, [0., 0., z]), (t, [4., 0., z])];
                    if !same {
                        ends.reverse();
                    }
                    let part = trimmed(f, round, ends, same, by);
                    (composite(f, &[(part, same)]), true)
                }),
            );
        }
        add(
            format!("an edge over the start of a closed POLYLINE, sense {same}"),
            VEE,
            Box::new(move |f, z| {
                let mut plan = [[2., -1.], [4., 0.], [4., 3.], [0., 3.], [0., 0.], [2., -1.]];
                if !same {
                    plan.reverse();
                }
                let ids = plan.map(|[x, y]| format!("#{}", f.point([x, y, z])));
                (f.add(format!("POLYLINE('',({}))", ids.join(","))), same)
            }),
        );
        for focal in [1., -1.] {
            // Its axis turned round with the sign is the same bowl, and it
            // runs the way the sign times its second axis says.
            let frame = move |z: f64| {
                let axis = if same { DOWN } else { Z };
                [[2., -1., z], axis, [0., focal, 0.]]
            };
            add(
                format!("PARABOLA of focal distance {focal}, sense {same}"),
                BOWL,
                Box::new(move |f, z| (f.on("PARABOLA", frame(z), &format!("{focal:?}")), same)),
            );
            add(
                format!("COMPOSITE_CURVE of a PARABOLA of focal distance {focal}, sense {same}"),
                BOWL,
                Box::new(move |f, z| {
                    let bowl = f.on("PARABOLA", frame(z), &format!("{focal:?}"));
                    // Twice the focal distance is one of the parameter.
                    let ends = [(-1., [0.; 3]), (1., [0.; 3])];
                    let part = trimmed(f, bowl, ends, true, End::Parameter);
                    (composite(f, &[(part, true)]), same)
                }),
            );
        }
        for length in [0., 1., 3.] {
            add(
                format!("LINE with a VECTOR of length {length}, sense {same}"),
                FLAT,
                Box::new(move |f, z| {
                    let way = f.direction(if same { X } else { [-1., 0., 0.] });
                    let vector = f.add(format!("VECTOR('',#{way},{length:?})"));
                    let origin = f.point([1., 0., z]);
                    (f.add(format!("LINE('',#{origin},#{vector})")), same)
                }),
            );
        }
    }
    all
}

/// The block's flat top at z = 1.
type Surface = Box<dyn Fn(&mut File) -> (usize, bool)>;

fn rectangle(f: &mut File, basis: usize, mut ends: [f64; 4], senses: [bool; 2]) -> usize {
    if !senses[0] {
        ends.swap(0, 1);
    }
    if !senses[1] {
        ends.swap(2, 3);
    }
    let [a, b, c, d] = ends;
    f.add(format!(
        "RECTANGULAR_TRIMMED_SURFACE('',#{basis},{a:?},{b:?},{c:?},{d:?},{},{})",
        flag(senses[0]),
        flag(senses[1])
    ))
}
fn patches(f: &mut File, rows: &[&[(usize, [bool; 2])]]) -> usize {
    let rows: Vec<String> = rows
        .iter()
        .map(|row| {
            let ids: Vec<String> = row
                .iter()
                .map(|(surface, senses)| {
                    let id = f.add(format!(
                        "SURFACE_PATCH(#{surface},.CONTINUOUS.,.CONTINUOUS.,{},{})",
                        flag(senses[0]),
                        flag(senses[1])
                    ));
                    format!("#{id}")
                })
                .collect();
            format!("({})", ids.join(","))
        })
        .collect();
    f.add(format!(
        "RECTANGULAR_COMPOSITE_SURFACE('',({}))",
        rows.join(",")
    ))
}

fn top_ways() -> Vec<(String, Surface)> {
    let mut all: Vec<(String, Surface)> = Vec::new();
    const SENSES: [bool; 2] = [true, false];
    for (u, v) in SENSES.iter().flat_map(|u| SENSES.map(|v| (*u, v))) {
        let up = u == v;
        all.push((
            format!("RECTANGULAR_TRIMMED_SURFACE, senses {u} and {v}"),
            Box::new(move |f| {
                let plane = f.on("PLANE", [Z, Z, X], "");
                (rectangle(f, plane, [0., 4., 0., 3.], [u, v]), up)
            }),
        ));
        for distance in [1., -1.] {
            all.push((
                format!("OFFSET_SURFACE by {distance} of a trimmed one, senses {u} and {v}"),
                Box::new(move |f| {
                    let away = if up { distance } else { -distance };
                    let plane = f.on("PLANE", [[0., 0., 1. - away], Z, X], "");
                    let part = rectangle(f, plane, [0., 4., 0., 3.], [u, v]);
                    (
                        f.add(format!("OFFSET_SURFACE('',#{part},{distance:?},.F.)")),
                        up,
                    )
                }),
            ));
        }
        all.push((
            format!("RECTANGULAR_COMPOSITE_SURFACE of patches with senses {u} and {v}"),
            Box::new(move |f| {
                let plane = f.on("PLANE", [Z, Z, X], "");
                let near = rectangle(f, plane, [0., 1., 0., 3.], [u, v]);
                let far = rectangle(f, plane, [1., 4., 0., 3.], [u, v]);
                // A patch's senses put back what the trims turned.
                let whole = patches(f, &[&[(near, [u, v])], &[(far, [u, v])]]);
                (whole, true)
            }),
        ));
    }
    all.push((
        "RECTANGULAR_COMPOSITE_SURFACE in another".into(),
        Box::new(|f| {
            let plane = f.on("PLANE", [Z, Z, X], "");
            let near = rectangle(f, plane, [0., 2., 0., 3.], [true, true]);
            let far = rectangle(f, plane, [2., 4., 0., 3.], [true, true]);
            let inner = patches(f, &[&[(near, [true, true])], &[(far, [true, true])]]);
            (patches(f, &[&[(inner, [true, true])]]), true)
        }),
    ));
    for (size, mirror) in [(2., false), (0.5, true)] {
        all.push((
            format!("SURFACE_REPLICA, scale {size}, mirrored {mirror}"),
            Box::new(move |f| {
                let plane = f.on("PLANE", [[0., 0., 1. / size], Z, X], "");
                let origin = f.point([0.; 3]);
                let second = if mirror {
                    format!("#{}", f.direction(DOWNWARDS))
                } else {
                    "$".into()
                };
                let moved = f.add(format!(
                    "CARTESIAN_TRANSFORMATION_OPERATOR_3D('',$,{second},#{origin},{size:?},$)"
                ));
                // Two of its directions turned leave the normal as it was.
                (
                    f.add(format!("SURFACE_REPLICA('',#{plane},#{moved})")),
                    !mirror,
                )
            }),
        ));
    }
    all.push((
        "OFFSET_SURFACE by 0".into(),
        Box::new(|f| {
            let plane = f.on("PLANE", [Z, Z, X], "");
            (f.add(format!("OFFSET_SURFACE('',#{plane},0.,.F.)")), true)
        }),
    ));
    all.push((
        "OFFSET_SURFACE four deep".into(),
        Box::new(|f| {
            let mut surface = f.on("PLANE", [[0.; 3], Z, X], "");
            for _ in 0..4 {
                surface = f.add(format!("OFFSET_SURFACE('',#{surface},0.25,.F.)"));
            }
            (surface, true)
        }),
    ));
    all
}

/// The plate's front on a cylinder, and the ways of writing that.
fn front_ways() -> Vec<(String, Surface)> {
    let cylinder = |f: &mut File| f.on("CYLINDRICAL_SURFACE", [[2., 1.5, 0.], Z, DOWNWARDS], "2.5");
    let mut all: Vec<(String, Surface)> = Vec::new();
    for same in [true, false] {
        all.push((
            format!("CYLINDRICAL_SURFACE trimmed over its start, sense {same}"),
            Box::new(move |f| {
                let whole = cylinder(f);
                (
                    rectangle(f, whole, [TAU - HALF, HALF, 0., 1.], [same, true]),
                    same,
                )
            }),
        ));
        all.push((
            format!("RECTANGULAR_COMPOSITE_SURFACE of a cylinder over its start, sense {same}"),
            Box::new(move |f| {
                let whole = cylinder(f);
                let part = rectangle(f, whole, [TAU - HALF, HALF, 0., 1.], [same, true]);
                (patches(f, &[&[(part, [same, true])]]), true)
            }),
        ));
        for length in [0., 7.] {
            all.push((
                format!(
                    "SURFACE_OF_LINEAR_EXTRUSION of a trimmed arc, sense {same}, VECTOR of {length}"
                ),
                Box::new(move |f| {
                    let arc = arc(f, 0., true, same, End::Parameter);
                    let up = f.direction(Z);
                    let up = f.add(format!("VECTOR('',#{up},{length:?})"));
                    (
                        f.add(format!("SURFACE_OF_LINEAR_EXTRUSION('',#{arc},#{up})")),
                        same,
                    )
                }),
            ));
        }
        for distance in [0.5, -0.5] {
            all.push((
                format!("OFFSET_SURFACE by {distance} of a swept trimmed arc, sense {same}"),
                Box::new(move |f| {
                    let away = if same { distance } else { -distance };
                    let whole = circle(f, 0., true, 2.5 - away);
                    let mut ends = arc_ends(0., true);
                    if !same {
                        ends.reverse();
                    }
                    let arc = trimmed(f, whole, ends, same, End::Parameter);
                    let up = f.direction(Z);
                    let up = f.add(format!("VECTOR('',#{up},1.)"));
                    let swept = f.add(format!("SURFACE_OF_LINEAR_EXTRUSION('',#{arc},#{up})"));
                    (
                        f.add(format!("OFFSET_SURFACE('',#{swept},{distance:?},.F.)")),
                        same,
                    )
                }),
            ));
        }
    }
    all
}

/// How far a point is from the rims of a drum.
fn off_drum(z: f64, radii: [f64; 2]) -> impl Fn(P) -> f64 {
    move |[x, y, height]| {
        let rim = |z: f64, radius: f64| (x.hypot(y) - radius).hypot(height - z);
        rim(-z, radii[0]).min(rim(z, radii[1]))
    }
}
fn drum_way(name: String, z: f64, radii: [f64; 2], volume: f64, source: Vec<u8>) -> Way {
    Way {
        name,
        source,
        faces: 3,
        off: Box::new(off_drum(z, radii)),
        length: TAU * (radii[0] + radii[1]),
        volume,
    }
}

fn rim_ways() -> Vec<Way> {
    type Rim = Box<dyn Fn(&mut File, f64, f64) -> (usize, bool)>;
    let mut rims: Vec<(String, Rim)> = vec![(
        "a CIRCLE that runs the other way".into(),
        Box::new(|f, z, r| {
            (
                f.on("CIRCLE", [[0., 0., z], DOWN, X], &format!("{r:?}")),
                false,
            )
        }),
    )];
    for same in [true, false] {
        for (place, reference, from) in [("", X, 0.), (", away from its start", DOWNWARDS, PI / 2.)]
        {
            for by in [End::Parameter, End::Point, End::Both] {
                rims.push((
                    format!("TRIMMED_CURVE all round{place}, sense {same}, by {by:?}"),
                    Box::new(move |f, z, r| {
                        let whole = f.on("CIRCLE", [[0., 0., z], Z, reference], &format!("{r:?}"));
                        let mut ends = [(from, [r, 0., z]), (from + TAU, [r, 0., z])];
                        if !same {
                            ends.reverse();
                        }
                        (trimmed(f, whole, ends, same, by), same)
                    }),
                ));
            }
            // As a file with fewer digits has it.
            rims.push((
                format!("TRIMMED_CURVE all round{place}, sense {same}, a digit short"),
                Box::new(move |f, z, r| {
                    let whole = f.on("CIRCLE", [[0., 0., z], Z, reference], &format!("{r:?}"));
                    let mut ends = [(from, [0.; 3]), (from + TAU - 1e-10, [0.; 3])];
                    if !same {
                        ends.reverse();
                    }
                    (trimmed(f, whole, ends, same, End::Parameter), same)
                }),
            ));
        }
        for start in [0., -PI / 2.] {
            rims.push((
                format!("a closed spline from {start:.1}, sense {same}"),
                Box::new(move |f, z, r| {
                    let round = round_spline(f, [0., 0., z], r, start);
                    if same {
                        return (round, true);
                    }
                    let (sin, cos) = start.sin_cos();
                    let at = [r * cos, r * sin, z];
                    let back = trimmed(f, round, [(4., at), (0., at)], false, End::Parameter);
                    (back, false)
                }),
            ));
        }
    }
    rims.into_iter()
        .map(|(name, rim)| {
            let source = drum_with(
                1.5,
                [2.; 2],
                |f, z, r| {
                    let at = f.vertex([r, 0., z]);
                    let (curve, same) = rim(f, z, r);
                    f.edge_along(at, at, curve, same)
                },
                |f| (f.on("CYLINDRICAL_SURFACE", [[0.; 3], Z, X], "2."), true),
            );
            drum_way(format!("rim: {name}"), 1.5, [2.; 2], 12. * PI, source)
        })
        .collect()
}

fn wall_ways() -> Vec<Way> {
    const BASE: [P; 3] = [[0.; 3], Z, X];
    let axis = |f: &mut File, way: P| {
        let (origin, way) = (f.point([0.; 3]), f.direction(way));
        f.add(format!("AXIS1_PLACEMENT('',#{origin},#{way})"))
    };
    let mut all = Vec::new();
    let mut add = |name: &str, z: f64, radii: [f64; 2], volume: f64, wall: Surface| {
        let source = drum_with(z, radii, File::rim, wall);
        all.push(drum_way(format!("side: {name}"), z, radii, volume, source));
    };
    let cone = |z: f64, [a, b]: [f64; 2]| PI * 2. * z * (a * a + a * b + b * b) / 3.;
    add(
        "CONICAL_SURFACE that does not open",
        1.5,
        [2.; 2],
        12. * PI,
        Box::new(|f| (f.on("CONICAL_SURFACE", BASE, "2.,0."), true)),
    );
    add(
        "CONICAL_SURFACE that closes",
        1.,
        [4., 2.],
        cone(1., [4., 2.]),
        Box::new(move |f| {
            (
                f.on("CONICAL_SURFACE", BASE, &format!("3.,{:?}", -PI / 4.)),
                true,
            )
        }),
    );
    add(
        "CONICAL_SURFACE from its apex",
        1.,
        [2., 4.],
        cone(1., [2., 4.]),
        Box::new(move |f| {
            let frame = [[0., 0., -3.], Z, X];
            (
                f.on("CONICAL_SURFACE", frame, &format!("0.,{:?}", PI / 4.)),
                true,
            )
        }),
    );
    add(
        "CONICAL_SURFACE hanging down",
        1.,
        [2., 4.],
        cone(1., [2., 4.]),
        Box::new(move |f| {
            let frame = [[0.; 3], DOWN, X];
            (
                f.on("CONICAL_SURFACE", frame, &format!("3.,{:?}", -PI / 4.)),
                true,
            )
        }),
    );
    for same in [true, false] {
        for (name, by) in [("parameters", End::Parameter), ("points", End::Point)] {
            for way in [Z, DOWN] {
                // The round of a ring from z = -0.6 to 0.6, over the start of
                // its circle.
                let slice = |z: f64| {
                    let half = 0.5 * (z * (1. - z * z).sqrt() + z.asin());
                    2. * PI * (9. * z + 6. * half + z - z * z * z / 3.)
                };
                add(
                    &format!(
                        "SURFACE_OF_REVOLUTION about {way:?} of a trimmed arc, sense {same}, by {name}"
                    ),
                    0.6,
                    [3.8; 2],
                    slice(0.6),
                    Box::new(move |f| {
                        let round = f.on("CIRCLE", [[3., 0., 0.], DOWNWARDS, X], "1.");
                        let half = 0.6_f64.asin();
                        let mut ends = [(TAU - half, [3.8, 0., -0.6]), (half, [3.8, 0., 0.6])];
                        if !same {
                            ends.reverse();
                        }
                        let arc = trimmed(f, round, ends, same, by);
                        let axis = axis(f, way);
                        (
                            f.add(format!("SURFACE_OF_REVOLUTION('',#{arc},#{axis})")),
                            same == (way == Z),
                        )
                    }),
                );
            }
        }
        add(
            &format!("SURFACE_OF_LINEAR_EXTRUSION of a whole trimmed circle, sense {same}"),
            1.5,
            [2.; 2],
            12. * PI,
            Box::new(move |f| {
                let round = f.on("CIRCLE", BASE, "2.");
                let ends = [(0., [2., 0., 0.]); 2];
                let round = trimmed(f, round, ends, same, End::Point);
                let up = f.direction(Z);
                let up = f.add(format!("VECTOR('',#{up},1.)"));
                (
                    f.add(format!("SURFACE_OF_LINEAR_EXTRUSION('',#{round},#{up})")),
                    same,
                )
            }),
        );
    }
    all
}

/// The two parts of a ring of radii 1 and 2, each a face without edges.
fn ring_ways() -> Vec<Way> {
    let root = 3_f64.sqrt();
    let inner = PI * (6. * root - 8. * PI / 3.);
    // The inner part is across the axis from its tube, where u runs the other
    // way round, so its face's sense is that of the part.
    [
        (".F.", "inner", inner),
        (".T.", "outer", 8. * PI * PI + inner),
    ]
    .into_iter()
    .map(|(flag, part, volume)| {
        let mut f = File::default();
        let ring = f.on(
            "DEGENERATE_TOROIDAL_SURFACE",
            [[0.; 3], Z, X],
            &format!("1.,2.,{flag}"),
        );
        let apex = f.vertex([0., 0., root]);
        let bound = f.add(format!("VERTEX_LOOP('',#{apex})"));
        let bound = f.add(format!("FACE_BOUND('',#{bound},.T.)"));
        let face = f.add(format!("ADVANCED_FACE('',(#{bound}),#{ring},{flag})"));
        Way {
            name: format!("the {part} part of a ring, without edges"),
            source: f.solid(&[face]),
            faces: 1,
            off: Box::new(|_| 0.),
            length: 0.,
            volume,
        }
    })
    .collect()
}

pub fn ways() -> Vec<Way> {
    let mut all: Vec<Way> = curve_ways()
        .into_iter()
        .map(|(name, front, curve)| plate_way(name, front, plate_along(curve)))
        .collect();
    let bare = |f: &mut File, z: f64| (circle(f, z, true, 2.5), true);
    all.extend(front_ways().into_iter().map(|(name, front)| {
        plate_way(
            format!("front: {name}"),
            ARC,
            plate_with(bare, |f, _| front(f)),
        )
    }));
    all.extend(
        top_ways()
            .into_iter()
            .map(|(name, top)| plate_way(format!("top: {name}"), FLAT, block_with([1.; 4], top))),
    );
    all.extend(rim_ways());
    all.extend(wall_ways());
    all.extend(ring_ways());
    all
}

/// Solids with a form that holds itself, which has no shape.
pub fn endless() -> Vec<(&'static str, Vec<u8>)> {
    // The number an entity will have, two after the last.
    let next = |f: &mut File| f.add("CARTESIAN_POINT('',(0.,0.,0.))".into()) + 1;
    type Endless = Box<dyn Fn(&mut File) -> usize>;
    let curves: Vec<(&str, Endless)> = vec![
        (
            "TRIMMED_CURVE",
            Box::new(move |f| {
                let own = next(f);
                f.add(format!("TRIMMED_CURVE('',#{own},(PARAMETER_VALUE(0.)),(PARAMETER_VALUE(1.)),.T.,.PARAMETER.)"))
            }),
        ),
        (
            "CURVE_REPLICA",
            Box::new(move |f| {
                let own = next(f);
                f.add(format!("CURVE_REPLICA('',#{own},#{own})"))
            }),
        ),
        (
            "OFFSET_CURVE_3D",
            Box::new(move |f| {
                let up = f.direction(Z);
                let own = next(f);
                f.add(format!("OFFSET_CURVE_3D('',#{own},1.,.F.,#{up})"))
            }),
        ),
        (
            "SURFACE_CURVE",
            Box::new(move |f| {
                let own = next(f);
                f.add(format!("SURFACE_CURVE('',#{own},(#{own}),.CURVE_3D.)"))
            }),
        ),
        (
            "COMPOSITE_CURVE",
            Box::new(move |f| {
                let own = next(f);
                f.add(format!(
                    "COMPOSITE_CURVE_SEGMENT(.CONTINUOUS.,.T.,#{})",
                    own + 1
                ));
                f.add(format!("COMPOSITE_CURVE('',(#{own},#{own}),.F.)"))
            }),
        ),
    ];
    let surfaces: Vec<(&str, Endless)> = vec![
        (
            "RECTANGULAR_TRIMMED_SURFACE",
            Box::new(move |f| {
                let own = next(f);
                rectangle(f, own, [0., 1., 0., 1.], [true, true])
            }),
        ),
        (
            "CURVE_BOUNDED_SURFACE",
            Box::new(move |f| {
                let own = next(f);
                f.add(format!("CURVE_BOUNDED_SURFACE('',#{own},(#{own}),.F.)"))
            }),
        ),
        (
            "SURFACE_REPLICA",
            Box::new(move |f| {
                let own = next(f);
                f.add(format!("SURFACE_REPLICA('',#{own},#{own})"))
            }),
        ),
        (
            "OFFSET_SURFACE",
            Box::new(move |f| {
                let own = next(f);
                f.add(format!("OFFSET_SURFACE('',#{own},1.,.F.)"))
            }),
        ),
        (
            "RECTANGULAR_COMPOSITE_SURFACE",
            Box::new(move |f| {
                // The patch's surface is a part of the whole.
                let own = next(f);
                let part = rectangle(f, own + 2, [0., 1., 0., 1.], [true, true]);
                patches(f, &[&[(part, [true, true])]])
            }),
        ),
        (
            "RECTANGULAR_COMPOSITE_SURFACE of itself",
            Box::new(move |f| {
                let own = next(f);
                patches(f, &[&[(own + 1, [true, true])]])
            }),
        ),
    ];
    let mut all: Vec<_> = curves
        .into_iter()
        .map(|(name, curve)| (name, plate_along(|f, _| (curve(f), true))))
        .collect();
    all.extend(
        surfaces
            .into_iter()
            .map(|(name, top)| (name, block_with([1.; 4], |f| (top(f), true)))),
    );
    all
}
