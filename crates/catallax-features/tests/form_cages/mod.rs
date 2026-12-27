//! Cages for the form tests: the agreed parts and made ones.

use catallax_recipe::{Cage, Number, Point3};
use std::collections::HashMap;

pub fn fixture(name: &str) -> Cage {
    let path = format!(
        "{}/tests/fixtures/forms/{name}.json",
        env!("CARGO_MANIFEST_DIR")
    );
    serde_json::from_str(&std::fs::read_to_string(path).unwrap()).unwrap()
}

/// A cage with its numbers given out in order.
pub fn cage(points: Vec<Point3>, faces: Vec<[usize; 4]>) -> Cage {
    let (p, f) = (points.len() as u64, faces.len() as u64);
    Cage {
        form: Cage::VERSION,
        points,
        point_ids: (1..=p).collect(),
        faces: faces.into_iter().map(Vec::from).collect(),
        face_ids: (p + 1..=p + f).collect(),
        next_id: p + f + 1,
        mirror: Vec::new(),
    }
}

/// The nearest number with five decimals.
fn number(x: f64) -> Number {
    Number::parse(&format!("{x:.5}")).unwrap()
}

fn point(p: [f64; 3]) -> Point3 {
    Point3(p.map(number))
}

/// `n` faces at each of two poles. The scales are for x and for z.
pub fn spindle(n: usize, [along, up]: [f64; 2]) -> Cage {
    let mut points = vec![point([0.0, 0.0, 40.0 * up]), point([0.0, 0.0, -40.0 * up])];
    let thousandth = |x: f64| (x * 1000.0).round() / 1000.0;
    for i in 0..n {
        for (turn, z) in [(0.0, 12.0), (0.5, -12.0)] {
            let angle = std::f64::consts::TAU * (i as f64 + turn) / n as f64;
            points.push(point([
                thousandth(50.0 * angle.cos()) * along,
                thousandth(50.0 * angle.sin()),
                z * up,
            ]));
        }
    }
    let high = |i: usize| 2 + 2 * (i % n);
    let low = |i: usize| 3 + 2 * (i % n);
    let faces = (0..n)
        .map(|i| [0, high(i), low(i), high(i + 1)])
        .chain((0..n).map(|i| [1, low(i + 1), high(i + 1), low(i)]))
        .collect();
    cage(points, faces)
}

/// The same cage drawn in inches, an inch and a half for each 40 mm.
pub fn inches(from: &Cage) -> Cage {
    let scale = Number::parse("0.9525").unwrap();
    let mut out = from.clone();
    for x in out.points.iter_mut().flat_map(|p| p.0.iter_mut()) {
        *x = (x.value() * scale.value()).into();
    }
    out
}

type Skin = (Vec<[f64; 3]>, Vec<[usize; 4]>);

fn skin(cells: [usize; 3]) -> Skin {
    let mut index = HashMap::new();
    let (mut points, mut faces) = (Vec::new(), Vec::new());
    for axis in 0..3 {
        let (u, v) = ((axis + 1) % 3, (axis + 2) % 3);
        for side in [0, cells[axis]] {
            for i in 0..cells[u] {
                for j in 0..cells[v] {
                    let mut face = [(0, 0), (1, 0), (1, 1), (0, 1)].map(|(di, dj)| {
                        let mut q = [0; 3];
                        (q[axis], q[u], q[v]) = (side, i + di, j + dj);
                        *index.entry(q).or_insert_with(|| {
                            points.push(q.map(|x| x as f64 * 10.0));
                            points.len() - 1
                        })
                    });
                    if side == 0 {
                        face.reverse();
                    }
                    faces.push(face);
                }
            }
        }
    }
    (points, faces)
}

fn drawn((points, faces): Skin) -> Cage {
    cage(points.into_iter().map(point).collect(), faces)
}

/// A box with each side cut into cells of 10 mm.
pub fn boxed(cells: [usize; 3]) -> Cage {
    drawn(skin(cells))
}

/// The same box with every cell pulled out to a smaller top, so that each
/// face has a hard point.
pub fn spikes(cells: [usize; 3]) -> Cage {
    let (mut points, base) = skin(cells);
    let mut faces = Vec::new();
    for face in base {
        let corners = face.map(|p| points[p]);
        let middle: [f64; 3] =
            std::array::from_fn(|x| corners.iter().map(|p| p[x]).sum::<f64>() / 4.0);
        let [a, b, _, c] = corners;
        let (p, q): ([f64; 3], [f64; 3]) = (
            std::array::from_fn(|x| b[x] - a[x]),
            std::array::from_fn(|x| c[x] - a[x]),
        );
        let normal: [f64; 3] = std::array::from_fn(|x| {
            let (y, z) = ((x + 1) % 3, (x + 2) % 3);
            (p[y] * q[z] - p[z] * q[y]) / 100.0
        });
        let first = points.len();
        points.extend(corners.map(|corner| {
            std::array::from_fn::<f64, 3, _>(|x| {
                middle[x] + (corner[x] - middle[x]) * 0.5 + normal[x] * 4.0
            })
        }));
        for i in 0..4 {
            let j = (i + 1) % 4;
            faces.push([face[i], face[j], first + j, first + i]);
        }
        faces.push([first, first + 1, first + 2, first + 3]);
    }
    drawn((points, faces))
}

/// A plate of 100 by 100 mm whose corners lie up to `bend` off a plane and
/// off a square, with six faces.
pub fn sheet(thick: f64, bend: f64) -> Cage {
    let corners = [
        [-50.0, -50.0, 0.7 * bend],
        [50.0 + 0.5 * bend, -50.0 + 0.8 * bend, -0.4 * bend],
        [50.0 - 0.9 * bend, 50.0, bend],
        [-50.0 + 0.3 * bend, 50.0 - 0.6 * bend, -0.8 * bend],
    ];
    let points = [-0.5, 0.5]
        .iter()
        .flat_map(|side| corners.map(|[x, y, z]| point([x, y, z + side * thick])))
        .collect();
    cage(
        points,
        vec![
            [0, 3, 2, 1],
            [4, 5, 6, 7],
            [0, 1, 5, 4],
            [1, 2, 6, 5],
            [2, 3, 7, 6],
            [3, 0, 4, 7],
        ],
    )
}

/// A plate of 100 by 100 mm in `cells`, one deep, curved both ways.
pub fn shell(cells: [usize; 2], thick: f64) -> Cage {
    let (points, faces) = skin([cells[0], cells[1], 1]);
    let points = points
        .into_iter()
        .map(|[x, y, z]| {
            let [x, y] = [x / cells[0] as f64, y / cells[1] as f64].map(|t| t * 10.0 - 50.0);
            [x, y, (x * x + y * y) / 150.0 + z / 10.0 * thick]
        })
        .collect();
    drawn((points, faces))
}

/// A bent strip of six faces, 9,300 by 92 by 0.8 mm.
pub fn strip() -> Cage {
    let points = [
        ["135.00025195", "0.008066732", "0.4103721105"],
        ["49.37731708", "-2.7268026502", "-0.4064011317"],
        ["4634.08033175", "3.1660479897", "0.1532533397"],
        ["2649.64832408", "45.1413925696", "-0.0961593039"],
        ["-2625.9863479", "39.930197581", "0.091595563"],
        ["-4714.89022363", "-3.2960577202", "-0.1212920225"],
        ["-2885.88564724", "-47.1546979328", "0.1197686979"],
        ["2375.92967136", "-46.5072191002", "-0.1517899157"],
    ];
    let points = points.map(|p| Point3(p.map(|x| Number::parse(x).unwrap())));
    let faces = [
        [0, 2, 3, 4],
        [0, 4, 5, 6],
        [0, 6, 7, 2],
        [1, 5, 4, 3],
        [1, 7, 6, 5],
        [1, 3, 2, 7],
    ];
    cage(points.to_vec(), faces.to_vec())
}
