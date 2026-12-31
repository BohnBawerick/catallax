//! Solids with a face on one surface that has corners in it: a profile of pieces
//! that meet at an angle, turned about an axis or swept along a line, and a spline
//! patch folded at its knots. Each is drawn whole, in work that its size explains.
//! And walls whose level edges bend in the parameters of their surface, and a wall whose
//! two ends nearly meet.
#[path = "common/drawing.rs"]
mod drawing;
#[path = "../../catallax-import/tests/common/step_file.rs"]
mod step_file;

use catallax_import::sha256_hex;
use catallax_import::tolerant::opened::{self, BodyView};
use catallax_mesh::{PreviewMesh, PreviewOptions, preview_body};
use catallax_numbers::{Decider, OperationWork, Rational, Refusal, with_operation_budget};
use catallax_recipe::StepId;
use std::f64::consts::PI;
use step_file::{DOWN, File, P, X, Y, Z, flag};

type Drawn = Result<PreviewMesh<String, String>, Refusal>;

/// A solid, its volume, and no less than the area of its faces.
struct Part {
    name: String,
    source: Vec<u8>,
    volume: f64,
    area: f64,
    /// Of a part turned from straight pieces: how far, the largest radius and how many
    /// pieces.
    straight: Option<(f64, f64, usize)>,
}

impl Part {
    /// The most triangles it may take. A chord that misses a circle by the target goes
    /// through a known angle, and between two chords there are two triangles on each
    /// piece and one on either end. Halving can take twice the chords needed, along
    /// each axis.
    fn most(&self, chord: f64) -> usize {
        self.straight.map_or(usize::MAX, |(turn, radius, pieces)| {
            let chords = (turn / (2. * (1. - chord / radius).acos())).ceil() as usize;
            4 * 2 * chords * (pieces + 1)
        })
    }
}

/// The knots of a spline whose pieces hold no more than their ends together, each as
/// long as the way over its controls, as other programs write a profile.
fn knots(degree: usize, controls: &[P]) -> String {
    let pieces = (controls.len() - 1) / degree;
    let times: Vec<String> = (0..=pieces)
        .map(|i| (degree + usize::from(i == 0 || i == pieces)).to_string())
        .collect();
    let mut at = vec![0.];
    for piece in 0..pieces {
        let part = &controls[piece * degree..=(piece + 1) * degree];
        let long = part.windows(2).map(|p| {
            let step = [0, 1, 2].map(|k| p[1][k] - p[0][k]);
            step.iter().map(|d| d * d).sum::<f64>().sqrt()
        });
        at.push(at[piece] + long.sum::<f64>());
    }
    let at: Vec<String> = at.iter().map(|at| format!("{at:?}")).collect();
    format!("({}),({})", times.join(","), at.join(","))
}

fn curve(f: &mut File, degree: usize, controls: &[P]) -> usize {
    let points: Vec<String> = controls
        .iter()
        .map(|p| format!("#{}", f.point(*p)))
        .collect();
    f.add(format!(
        "B_SPLINE_CURVE_WITH_KNOTS('',{degree},({}),.UNSPECIFIED.,.F.,.F.,{},.UNSPECIFIED.)",
        points.join(","),
        knots(degree, controls)
    ))
}

fn back(edges: &[(usize, bool)]) -> Vec<(usize, bool)> {
    edges
        .iter()
        .rev()
        .map(|(edge, way)| (*edge, !way))
        .collect()
}

/// The integral over the pieces of a plane spline of a polynomial, of degree five
/// at most, in its place and its slope: by Gauss's three points, which is exact.
fn over(degree: usize, controls: &[[f64; 2]], value: impl Fn([f64; 2], [f64; 2]) -> f64) -> f64 {
    let root = 0.15f64.sqrt();
    let points = [
        (0.5 - root, 5. / 18.),
        (0.5, 4. / 9.),
        (0.5 + root, 5. / 18.),
    ];
    let pieces = (0..controls.len() - 1).step_by(degree);
    pieces
        .flat_map(|first| points.map(|(t, weight)| (first, t, weight)))
        .map(|(first, t, weight)| {
            let mut row = controls[first..=first + degree].to_vec();
            while row.len() > 2 {
                row = row
                    .windows(2)
                    .map(|p| [0, 1].map(|k| p[0][k] + t * (p[1][k] - p[0][k])))
                    .collect();
            }
            let slope = [0, 1].map(|k| degree as f64 * (row[1][k] - row[0][k]));
            let place = [0, 1].map(|k| row[0][k] + t * (row[1][k] - row[0][k]));
            weight * value(place, slope)
        })
        .sum()
}

/// A profile of radius and height turned about the axis, all the way or half.
fn turned(name: &str, degree: usize, profile: &[[f64; 2]], half: bool, one: bool) -> Part {
    let mut f = File::default();
    let across = profile.iter().map(|[r, z]| [*r, 0., *z]);
    let across: Vec<P> = across.collect();
    let line = curve(&mut f, degree, &across);
    let (at, up) = (f.point([0.; 3]), f.direction(Z));
    let axis = f.add(format!("AXIS1_PLACEMENT('',#{at},#{up})"));
    let round = f.add(format!("SURFACE_OF_REVOLUTION('',#{line},#{axis})"));
    let ends = [profile[0], profile[profile.len() - 1]];
    let [low, high] = [(ends[0], DOWN), (ends[1], Z)]
        .map(|([_, z], way)| f.on("PLANE", [[0., 0., z], way, X], ""));
    let faces = if half {
        let far: Vec<P> = across.iter().map(|[x, _, z]| [-x, 0., *z]).collect();
        let mut corners = Corners::default();
        let right = corners.edges(&mut f, degree, &across, one);
        let left = corners.edges(&mut f, degree, &far, one);
        let mut arc = |[r, z]: [f64; 2]| {
            let [from, to] = [r, -r].map(|x| corners.at(&mut f, [x, 0., z]));
            let circle = f.on("CIRCLE", [[0., 0., z], Z, X], &format!("{r:?}"));
            (f.edge(from, to, circle), true)
        };
        let arcs = ends.map(&mut arc);
        let chords = ends.map(|[r, z]| {
            let ends = [[-r, 0., z], [r, 0., z]].map(|p| (corners.at(&mut f, p), p));
            (f.segment(ends[0], ends[1]), true)
        });
        let flat = f.on("PLANE", [[0.; 3], [0., -1., 0.], X], "");
        let ring = |parts: &[&[(usize, bool)]]| vec![parts.concat()];
        [
            f.face(low, &ring(&[&back(&arcs[..1]), &back(&chords[..1])]), true),
            f.face(high, &ring(&[&arcs[1..], &chords[1..]]), true),
            f.face(
                round,
                &ring(&[&arcs[..1], &left, &back(&arcs[1..]), &back(&right)]),
                true,
            ),
            f.face(
                flat,
                &ring(&[&chords[..1], &right, &back(&chords[1..]), &back(&left)]),
                true,
            ),
        ]
        .to_vec()
    } else {
        let rims = ends.map(|[r, z]| f.rim(z, r));
        vec![
            f.face(low, &[vec![(rims[0], false)]], true),
            f.face(high, &[vec![(rims[1], true)]], true),
            f.face(
                round,
                &[vec![(rims[0], true)], vec![(rims[1], false)]],
                true,
            ),
        ]
    };
    let widest = profile.iter().fold(0f64, |widest, [r, _]| widest.max(*r));
    let long: f64 = profile
        .windows(2)
        .map(|p| (p[1][0] - p[0][0]).hypot(p[1][1] - p[0][1]))
        .sum();
    Part {
        name: format!("{name}, {}", if half { "half" } else { "whole" }),
        source: f.solid(&faces),
        volume: over(degree, profile, |[r, _], [_, dz]| PI * r * r * dz)
            * if half { 0.5 } else { 1. },
        area: 2. * PI * widest * (long + widest) + 2. * widest * long,
        straight: (degree == 1).then_some((
            if half { PI } else { 2. * PI },
            widest,
            profile.len() - 1,
        )),
    }
}

/// Vertices by their places.
#[derive(Default)]
struct Corners(Vec<(P, usize)>);

impl Corners {
    fn at(&mut self, f: &mut File, p: P) -> usize {
        let known = self
            .0
            .iter()
            .find(|(at, _)| at.map(f64::to_bits) == p.map(f64::to_bits));
        if let Some((_, vertex)) = known {
            return *vertex;
        }
        let vertex = f.vertex(p);
        self.0.push((p, vertex));
        vertex
    }

    /// An edge for each piece of a spline, or one along all of them.
    fn edges(
        &mut self,
        f: &mut File,
        degree: usize,
        controls: &[P],
        one: bool,
    ) -> Vec<(usize, bool)> {
        let step = if one { controls.len() - 1 } else { degree };
        (0..controls.len() - 1)
            .step_by(step)
            .map(|first| {
                let part = &controls[first..=first + step];
                let ends = [part[0], part[step]].map(|p| self.at(f, p));
                let along = curve(f, degree, part);
                (f.edge(ends[0], ends[1], along), true)
            })
            .collect()
    }
}

const DEEP: f64 = 20.;
/// How far the back wall runs back for each millimetre along the front.
const SLANT: f64 = 0.3;
/// The control above the middle of a bulged roof, which is flat across its ends.
const BULGE: f64 = 4.;

#[derive(Clone, Copy, Debug)]
enum Roof {
    /// The profile swept along a line, its back wall aslant.
    Swept,
    /// A patch that bulges the other way too, its creases across its first
    /// parameter or its second.
    Patch { turned: bool },
}

/// A block under a roof with a profile of place and height.
fn roofed(name: &str, degree: usize, profile: &[[f64; 2]], roof: Roof, one: bool) -> Part {
    let mut f = File::default();
    let slant = if matches!(roof, Roof::Swept) {
        SLANT
    } else {
        0.
    };
    let deep = |x: f64| DEEP + slant * x;
    let row = |y: &dyn Fn(f64) -> f64, up: f64| -> Vec<P> {
        profile.iter().map(|[x, z]| [*x, y(*x), z + up]).collect()
    };
    let (near, far) = (row(&|_| 0., 0.), row(&deep, 0.));
    let last = near.len() - 1;
    let surface = match roof {
        Roof::Swept => {
            let line = curve(&mut f, degree, &near);
            let way = f.direction(Y);
            let way = f.add(format!("VECTOR('',#{way},1.)"));
            f.add(format!("SURFACE_OF_LINEAR_EXTRUSION('',#{line},#{way})"))
        }
        Roof::Patch { turned } => {
            let rows = [near.clone(), row(&|_| DEEP / 2., BULGE), far.clone()];
            let ids = rows.map(|row| row.iter().map(|p| f.point(*p)).collect::<Vec<_>>());
            let listed = |ids: Vec<usize>| {
                let ids: Vec<String> = ids.iter().map(|id| format!("#{id}")).collect();
                format!("({})", ids.join(","))
            };
            let along = |i: usize| ids.iter().map(|row| row[i]).collect();
            let net: Vec<String> = if turned {
                ids.iter().map(|row| listed(row.clone())).collect()
            } else {
                (0..=last).map(|i| listed(along(i))).collect()
            };
            let split = |knots: String| {
                let (times, at) = knots.split_once("),").unwrap();
                (format!("{times})"), at.to_string())
            };
            let bow = [near[0][0], DEEP / 2., near[0][2] + BULGE];
            let mut ways = [
                (degree, split(knots(degree, &near))),
                (2, split(knots(2, &[near[0], bow, far[0]]))),
            ];
            if turned {
                ways.reverse();
            }
            let [(du, (tu, ku)), (dv, (tv, kv))] = ways;
            f.add(format!(
                "B_SPLINE_SURFACE_WITH_KNOTS('',{du},{dv},({}),.UNSPECIFIED.,.F.,.F.,.F.,\
                 {tu},{tv},{ku},{kv},.UNSPECIFIED.)",
                net.join(",")
            ))
        }
    };
    let mut corners = Corners::default();
    let front = corners.edges(&mut f, degree, &near, one);
    let behind = corners.edges(&mut f, degree, &far, one);
    let mut sides = [0, last].map(|i| match roof {
        Roof::Swept => {
            let ends = [near[i], far[i]].map(|p| (corners.at(&mut f, p), p));
            (f.segment(ends[0], ends[1]), true)
        }
        Roof::Patch { .. } => {
            let [x, y, z] = near[i];
            let bow = [near[i], [x, y + DEEP / 2., z + BULGE], far[i]];
            corners.edges(&mut f, 2, &bow, true)[0]
        }
    });
    let floor = [near[0], near[last], far[last], far[0]].map(|[x, y, _]| [x, y, 0.]);
    let mut line = |[from, to]: [P; 2]| {
        let ends = [from, to].map(|p| (corners.at(&mut f, p), p));
        (f.segment(ends[0], ends[1]), true)
    };
    let base: Vec<_> = (0..4)
        .map(|i| line([floor[i], floor[(i + 1) % 4]]))
        .collect();
    let tops = [near[0], near[last], far[last], far[0]];
    let posts: Vec<_> = (0..4).map(|i| line([floor[i], tops[i]])).collect();
    let [left, right] = &mut sides;
    let (left, right) = (*left, *right);
    let walls = [front.clone(), vec![right], back(&behind), back(&[left])];
    let mut faces = Vec::new();
    for (i, wall) in walls.iter().enumerate() {
        let next = (i + 1) % 4;
        let along: P = std::array::from_fn(|k| floor[next][k] - floor[i][k]);
        let length = along[0].hypot(along[1]);
        let along = along.map(|c| c / length);
        let plane = f.on("PLANE", [floor[i], [along[1], -along[0], 0.], along], "");
        let ring = [vec![base[i], posts[next]], back(wall), back(&[posts[i]])].concat();
        faces.push(f.face(plane, &[ring], true));
    }
    let plane = f.on("PLANE", [[0.; 3], DOWN, X], "");
    faces.push(f.face(plane, &[back(&base)], true));
    let up = !matches!(roof, Roof::Patch { turned: true });
    faces.push(f.face(surface, &[walls.concat()], up));
    let bulge = if matches!(roof, Roof::Swept) {
        0.
    } else {
        BULGE / 3.
    };
    let wide = profile[last][0] - profile[0][0];
    let high = profile.iter().fold(0f64, |high, [_, z]| high.max(*z)) + BULGE;
    let long: f64 = profile
        .windows(2)
        .map(|p| (p[1][0] - p[0][0]).hypot(p[1][1] - p[0][1]))
        .sum();
    let furthest = deep(profile[last][0]) + BULGE;
    Part {
        name: format!("{name}, {roof:?}, up {}", flag(up)),
        source: f.solid(&faces),
        volume: over(degree, profile, |[x, z], [dx, _]| {
            (z + bulge) * deep(x) * dx
        }),
        area: (wide + long) * furthest + 2. * high * (2. * wide + furthest),
        straight: None,
    }
}

/// Profiles by name, degree and controls. The last has knots where it could turn a
/// corner and none where it does.
fn profiles() -> [(&'static str, usize, Vec<[f64; 2]>); 5] {
    [
        // A groove cut in a long bar, whose side is one surface with it.
        (
            "long groove",
            1,
            vec![
                [20., 0.],
                [20., 51.],
                [19.8, 51.2],
                [19.8, 51.4],
                [20., 51.6],
                [20., 100.],
            ],
        ),
        (
            "groove",
            1,
            vec![
                [20., 0.],
                [20., 9.],
                [19.8, 9.2],
                [19.8, 9.4],
                [20., 9.6],
                [20., 16.],
            ],
        ),
        (
            "steps",
            1,
            vec![[14., 0.], [20., 3.], [15., 7.], [19., 8.], [12., 13.]],
        ),
        (
            "bows",
            2,
            vec![
                [14., 0.],
                [19., 2.],
                [15., 5.],
                [20., 8.],
                [16., 10.],
                [17., 12.],
                [13., 15.],
            ],
        ),
        (
            "smooth",
            2,
            vec![[14., 0.], [19., 2.], [20., 5.], [21., 8.], [15., 12.]],
        ),
    ]
}

fn parts() -> Vec<Part> {
    let mut parts = Vec::new();
    for (name, degree, profile) in profiles() {
        parts.push(turned(name, degree, &profile, false, false));
        for one in [false, true] {
            let name = format!("{name}, one edge {one}");
            parts.push(turned(&name, degree, &profile, true, one));
            // The same profile laid down: its heights are the places along it.
            let laid: Vec<[f64; 2]> = profile.iter().map(|[r, z]| [*z, *r]).collect();
            for roof in [
                Roof::Swept,
                Roof::Patch { turned: false },
                Roof::Patch { turned: true },
            ] {
                parts.push(roofed(&name, degree, &laid, roof, one));
            }
        }
    }
    parts
}

fn drawn(part: &Part, chord: &str, allowance: u64) -> (Drawn, OperationWork) {
    let dec = &mut Decider::default();
    let step = StepId::new("creased").unwrap();
    let digest = sha256_hex(&part.source);
    let opened = with_operation_budget(20_000_000, || {
        opened::open_step(&part.source, &digest, &step, Default::default(), dec)
    });
    let opened = opened.0.unwrap();
    let options = PreviewOptions {
        chord_tolerance: Rational::parse(chord).unwrap(),
        angular_deviation: None,
        max_vertices: 1_000_000,
    };
    // An exact solid is drawn another way.
    with_operation_budget(allowance, || match opened.body(0) {
        Some(BodyView::Tolerant { import, body }) => {
            drawing::of_opened(import, body, &options, dec)
        }
        Some(BodyView::Numerical(body)) => {
            let (model, body) = body.solid();
            drawing::of_model(model, body, &options, dec)
        }
        _ => Err(Refusal::new(
            "test.opening",
            "neither approximate nor numerical",
        )),
    })
}

fn cross(a: P, b: P) -> P {
    std::array::from_fn(|k| {
        let (i, j) = ((k + 1) % 3, (k + 2) % 3);
        a[i] * b[j] - a[j] * b[i]
    })
}

fn volume<F, E>(drawn: &PreviewMesh<F, E>) -> f64 {
    let triangles = drawn.triangles.iter();
    triangles
        .map(|triangle| {
            let [a, b, c] = triangle.vertices.map(|index| drawn.positions[index]);
            (0..3).map(|k| a[k] * cross(b, c)[k]).sum::<f64>() / 6.
        })
        .sum()
}

/// Whether every side of the drawn solid has one triangle on either hand.
fn whole<F, E>(drawn: &PreviewMesh<F, E>) -> bool {
    let mut sides = std::collections::BTreeMap::new();
    for triangle in &drawn.triangles {
        let [a, b, c] = triangle.vertices;
        for side in [(a, b), (b, c), (c, a)] {
            *sides.entry(side).or_insert(0) += 1;
        }
    }
    drawn.omitted.is_empty()
        && !sides.is_empty()
        && sides
            .iter()
            .all(|(&(a, b), &count)| count == 1 && sides.get(&(b, a)) == Some(&1))
}

/// A triangle within the target of its face takes away or adds no more than the
/// target over its area.
#[test]
fn a_surface_with_corners_in_it_is_drawn_whole_in_little_work() {
    let mut wrong = Vec::new();
    for part in parts() {
        for chord in ["0.1", "0.01"] {
            let (found, work) = drawn(&part, chord, 20_000_000);
            let target: f64 = chord.parse().unwrap();
            let room = target * part.area;
            let most = part.most(target);
            let said = match &found {
                Ok(mesh) => format!(
                    "{} triangles of {most}, {} of {}, whole {}, left out {:?}",
                    mesh.triangles.len(),
                    volume(mesh),
                    part.volume,
                    whole(mesh),
                    mesh.omitted
                ),
                Err(refusal) => format!("{refusal:?}"),
            };
            let line = format!("{} at {chord}: {said}, {work:?}", part.name);
            println!("{line}");
            let right = found.is_ok_and(|mesh| {
                whole(&mesh)
                    && (volume(&mesh) - part.volume).abs() < room
                    && mesh.triangles.len() <= most
            });
            if !right || work.exhausted {
                wrong.push(line);
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// A drawing stops at its allowance and gives no shape. It tries four targets, each
/// with the whole allowance, and all of these solids need more for the coarsest.
#[test]
fn an_allowance_stops_the_drawing() {
    const ALLOWANCE: u64 = 200;
    let mut wrong = Vec::new();
    for part in parts() {
        let (found, work) = drawn(&part, "0.001", ALLOWANCE);
        let spent = work.used + work.refunded;
        if spent == 0 || found.is_ok() || spent > 4 * ALLOWANCE {
            let triangles = found.map(|mesh| mesh.triangles.len());
            wrong.push(format!("{}: {triangles:?}, {work:?}", part.name));
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// A block 15 by 20 by 10 whose front is one spline surface. Its second parameter runs
/// straight up, from a height that goes up and down along the first by `rise`. So the
/// level edges at the top and the bottom are bent in its parameters. The front bows out
/// by `bow` at each control. All pieces of its profile have as much of the first
/// parameter, however long they are.
fn walled(name: &str, degree: usize, [x, rise, bow]: [&[f64]; 3]) -> Part {
    const HIGH: f64 = 10.;
    let mut f = File::default();
    let count = x.len();
    let last = count - 1;
    let ids: Vec<String> = (0..count)
        .map(|i| {
            let [low, high] = [-20., 30.].map(|z| f.point([x[i], 0. - bow[i], rise[i] + z]));
            format!("(#{low},#{high})")
        })
        .collect();
    let profile: Vec<P> = (0..count).map(|i| [x[i], 0. - bow[i], 0.]).collect();
    let along = knots(degree, &profile);
    let (times, _) = along.split_once("),").unwrap();
    let at: Vec<String> = (0..=last / degree).map(|at| format!("{at}.")).collect();
    let at = at.join(",");
    let front = f.add(format!(
        "B_SPLINE_SURFACE_WITH_KNOTS('',{degree},1,({}),.UNSPECIFIED.,.F.,.F.,.F.,\
         {times}),(2,2),({at}),(0.,1.),.UNSPECIFIED.)",
        ids.join(",")
    ));
    let floor = [
        [x[0], 0., 0.],
        [x[last], 0., 0.],
        [x[last], DEEP, 0.],
        [x[0], DEEP, 0.],
    ];
    let up = |[x, y, _]: P| [x, y, HIGH];
    let mut corners = Corners::default();
    let mut line = |f: &mut File, [from, to]: [P; 2]| {
        let ends = [from, to].map(|p| (corners.at(f, p), p));
        (f.segment(ends[0], ends[1]), true)
    };
    let posts = floor.map(|p| line(&mut f, [p, up(p)]));
    let [mut low, mut high]: [Vec<_>; 2] = [0., HIGH].map(|z| {
        let place = |i: usize| [floor[i][0], floor[i][1], z];
        (0..4)
            .map(|i| line(&mut f, [place(i), place((i + 1) % 4)]))
            .collect()
    });
    if bow.iter().any(|bow| *bow > 0.) {
        for (row, z) in [(&mut low, 0.), (&mut high, HIGH)] {
            let part: Vec<P> = profile.iter().map(|[x, y, _]| [*x, *y, z]).collect();
            row[0] = corners.edges(&mut f, degree, &part, true)[0];
        }
    }
    let mut faces = Vec::new();
    for i in 0..4 {
        let next = (i + 1) % 4;
        let ring = [
            vec![low[i], posts[next]],
            back(&high[i..=i]),
            back(&posts[i..=i]),
        ]
        .concat();
        let surface = if i == 0 {
            front
        } else {
            let way = [[1., 0., 0.], [0., 1., 0.], [-1., 0., 0.], [0., -1., 0.]][i];
            f.on("PLANE", [floor[i], [way[1], -way[0], 0.], way], "")
        };
        faces.push(f.face(surface, &[ring], true));
    }
    let [floor, roof] =
        [(0., DOWN), (HIGH, Z)].map(|(z, way)| f.on("PLANE", [[0., 0., z], way, X], ""));
    faces.push(f.face(floor, &[back(&low)], true));
    faces.push(f.face(roof, &[high], true));
    let across: Vec<[f64; 2]> = x.iter().zip(bow).map(|(x, bow)| [*x, *bow]).collect();
    let deep = DEEP + bow.iter().fold(0f64, |most, bow| most.max(*bow));
    Part {
        name: name.into(),
        source: f.solid(&faces),
        volume: HIGH * over(degree, &across, |[_, bow], [dx, _]| (DEEP + bow) * dx),
        area: 2. * (x[last] * deep + x[last] * HIGH + deep * HIGH) * 1.5,
        straight: None,
    }
}

/// What is wrong of a part as it opens, drawn at some targets: a face that is missing, a
/// side that is open, or a volume further off than the target over the faces.
fn wrong(part: &Part, opened_at: &[&str]) -> Vec<String> {
    type Found = Result<(bool, f64, usize, String), Refusal>;
    fn seen<F, E>(mesh: Result<PreviewMesh<F, E>, Refusal>) -> Found {
        mesh.map(|m| {
            let left_out = m.omitted.iter().map(|part| part.reason().detail.as_str());
            let left_out = left_out.collect::<Vec<_>>().join(", ");
            (whole(&m), volume(&m), m.triangles.len(), left_out)
        })
    }
    let dec = &mut Decider::default();
    let digest = sha256_hex(&part.source);
    let step = StepId::new("bent").unwrap();
    let opened = with_operation_budget(20_000_000, || {
        opened::open_step(&part.source, &digest, &step, Default::default(), dec)
    });
    let opened = opened.0.unwrap();
    let mut wrong = Vec::new();
    let mut judge = |way: &str, chord: &str, found: Found| {
        let line = format!(
            "{} by {way} at {chord}: {found:?} of {}",
            part.name, part.volume
        );
        println!("{line}");
        let room = chord.parse::<f64>().unwrap() * part.area;
        if !found.is_ok_and(|(whole, volume, ..)| whole && (volume - part.volume).abs() < room) {
            wrong.push(line);
        }
    };
    let options = |chord: &str| PreviewOptions {
        chord_tolerance: Rational::parse(chord).unwrap(),
        angular_deviation: None,
        max_vertices: 1_000_000,
    };
    for chord in opened_at {
        let options = options(chord);
        let (way, found) = with_operation_budget(20_000_000, || match opened.body(0) {
            Some(BodyView::Certified { model, body }) => {
                ("exact", seen(preview_body(model, body, &options, dec)))
            }
            Some(BodyView::Tolerant { import, body }) => (
                "body",
                seen(drawing::of_opened(import, body, &options, dec)),
            ),
            Some(BodyView::Numerical(body)) => (
                "numerical body",
                seen(preview_body(body.solid().0, body.solid().1, &options, dec)),
            ),
            _ => panic!("{} is no solid", part.name),
        })
        .0;
        judge(way, chord, found);
    }
    wrong
}

/// The level edges of these walls cross their own chord in the parameters, some just in
/// its middle, or turn there at a corner of the surface.
#[test]
fn a_wall_whose_level_edge_bends_in_its_parameters_is_drawn_whole() {
    let flat = [0.; 4];
    let thirds = [0., 5., 10., 15.];
    let bowed = [0., 2., 2., 0.];
    let both = [0., 4., -4., 0.];
    let parts = [
        walled("both ways", 3, [&thirds, &both, &flat]),
        walled("both ways, bowed", 3, [&thirds, &both, &bowed]),
        walled(
            "both ways, little bowed",
            3,
            [&thirds, &both, &[0., 0.02, 0.02, 0.]],
        ),
        walled("uneven", 3, [&[0., 1., 4., 15.], &[0., 6., -3., 0.], &flat]),
        walled("corners", 1, [&thirds, &both, &flat]),
        walled("one corner", 1, [&[0., 4.7, 15.], &[0., 4., 0.], &[0.; 3]]),
        walled(
            "corner in the middle of a bend",
            2,
            [&[0., 2., 5., 8., 15.], &[0., 5., 1., -6., 0.], &[0.; 5]],
        ),
    ];
    let targets = ["0.1", "0.01", "0.001"];
    let wrong: Vec<String> = parts
        .iter()
        .flat_map(|part| wrong(part, &targets))
        .collect();
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// Walls whose parameters run as unevenly as chance makes them, by up to some hundred
/// times from one control to the next, and all of a sudden at the corner in the middle.
/// Their level edges lean against the parameters, or go up and down in them.
#[test]
fn a_wall_is_drawn_whole_however_unevenly_its_parameters_run() {
    let mut state = 20_261_229u64;
    let mut chance = move || {
        state = state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (state >> 40) as f64 / (1u64 << 24) as f64
    };
    let mut found = Vec::new();
    for i in 0..30 {
        let steps: Vec<f64> = (0..6).map(|_| chance().powi(3) + 0.004).collect();
        let long: f64 = steps.iter().sum();
        let mut x = vec![0.];
        for step in &steps {
            x.push(x[x.len() - 1] + 15. * step / long);
        }
        let lean = 1.2 * (chance() - 0.5);
        let up = if i % 2 == 0 { 0. } else { 6. };
        let rise: Vec<f64> = x.iter().map(|x| lean * x + up * (chance() - 0.5)).collect();
        let out = if i % 3 == 0 { 2. } else { 0. };
        let mut bow: Vec<f64> = (0..7).map(|_| out * chance()).collect();
        (bow[0], bow[6]) = (0., 0.);
        let part = walled(&format!("wall {i}"), 3, [&x, &rise, &bow]);
        let targets = [
            "0.05", "0.02", "0.0085", "0.0064", "0.0043", "0.0021", "0.001",
        ];
        found.extend(wrong(&part, &targets));
    }
    assert!(found.is_empty(), "{}", found.join("\n"));
}

/// A post of 1 mm over a drop 0.3 mm long, whose spline wall comes back to 0.0006 mm from
/// where it starts. A flat wall closes it.
fn drop_post(patch: bool) -> Part {
    const GAP: f64 = 0.0006;
    let mut f = File::default();
    let profile = [[GAP, 0.], [0.3, 0.4], [-0.3, 0.4], [0., 0.]];
    let level = |z: f64| profile.map(|[x, y]| [x, y, z]);
    let rows = [level(0.), level(1.)];
    let rims = rows.map(|row| curve(&mut f, 3, &row));
    let ends = rows.map(|row| [row[0], row[3]].map(|p| (f.vertex(p), p)));
    let round = [0, 1].map(|i| f.edge(ends[i][0].0, ends[i][1].0, rims[i]));
    let flat = ends.map(|[start, end]| f.segment(end, start));
    let [first, last] = [0, 1].map(|i| f.segment(ends[0][i], ends[1][i]));
    let wall = if patch {
        let net = (0..4).map(|i| {
            let [low, high] = rows.map(|row| f.point(row[i]));
            format!("(#{low},#{high})")
        });
        let net: Vec<String> = net.collect();
        f.add(format!(
            "B_SPLINE_SURFACE_WITH_KNOTS('',3,1,({}),.UNSPECIFIED.,.F.,.F.,.F.,\
             (4,4),(2,2),(0.,1.),(0.,1.),.UNSPECIFIED.)",
            net.join(",")
        ))
    } else {
        let way = f.direction(Z);
        let way = f.add(format!("VECTOR('',#{way},1.)"));
        f.add(format!(
            "SURFACE_OF_LINEAR_EXTRUSION('',#{},#{way})",
            rims[0]
        ))
    };
    let planes = [[0., -1., 0.], DOWN, Z].map(|out| {
        let z = if out == Z { 1. } else { 0. };
        f.on("PLANE", [[0., 0., z], out, X], "")
    });
    let around = |i: usize| vec![(round[i], true), (flat[i], true)];
    let bounds = [
        vec![
            (round[0], true),
            (last, true),
            (round[1], false),
            (first, false),
        ],
        vec![
            (flat[0], true),
            (first, true),
            (flat[1], false),
            (last, false),
        ],
        back(&around(0)),
        around(1),
    ];
    let surfaces = [wall, planes[0], planes[1], planes[2]];
    let faces: Vec<usize> = std::iter::zip(surfaces, bounds)
        .map(|(surface, bound)| f.face(surface, &[bound], true))
        .collect();
    Part {
        name: format!("a drop, as a patch {patch}"),
        source: f.solid(&faces),
        // With y = 1.2 t (1 - t) and x = 0.9 t (1 - t) (1 - 2 t) + GAP (1 - t)^3, the
        // integral of x dy.
        volume: 1.08 / 30. + 0.18 * GAP,
        area: 1.,
        straight: None,
    }
}

/// The wall is far smaller than the parts its ends are compared with elsewhere: what lies
/// between them is 0.3 mm of wall, so 0.0006 mm is a slit, however near a file's digits.
#[test]
fn a_wall_that_comes_back_beside_its_start_is_drawn_open() {
    for part in [false, true].map(drop_post) {
        for chord in ["0.01", "0.001", "0.0001"] {
            let mesh = drawn(&part, chord, 20_000_000).0.unwrap();
            let (found, target) = (volume(&mesh), chord.parse::<f64>().unwrap());
            println!("{} at {chord}: {found} of {}", part.name, part.volume);
            assert!(whole(&mesh), "{} at {chord}: {:?}", part.name, mesh.omitted);
            assert!((found - part.volume).abs() < target * part.area, "{found}");
        }
    }
}
