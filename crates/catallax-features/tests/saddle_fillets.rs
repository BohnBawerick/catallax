//! Rolling-ball fillets on the ring where two nonparallel cylinders cross.

use std::collections::BTreeMap;
use std::f64::consts::PI;

use catallax_boolean::Containment;
use catallax_features::{BuildError, Built, certify_junction, evaluate, evaluate_incremental};
use catallax_field::Plan;
use catallax_measure::{
    Accuracy, Enclosure, bounding_box, edge_length, face_area, face_bounding_box, mass_properties,
    volume, volume_area_centroid,
};
use catallax_mesh::{Mesh, MeshOptions, mesh_body};
use catallax_numbers::{
    Ball as Interval, BudgetPolicy, Decider, Outcome, Rational, Real, with_operation_budget,
    with_operation_log,
};
use catallax_recipe::{Recipe, Role};
use catallax_shapes::{EnvelopeGrid, RPoint3, SplineSupport, Surface};
use catallax_step::write_step;
use catallax_topology::{BodyId, FaceId};
use serde_json::{Value, json};

const LEVEL: [&str; 4] = ["1", "0", "0", "0"];
/// A quarter turn about x, which lays a cylinder along y.
const FLAT: [&str; 4] = ["1", "1", "0", "0"];
/// Leans a cylinder's axis to `(0, 3/5, 4/5)`.
const LEAN: [&str; 4] = ["3", "-1", "0", "0"];

fn cylinder(id: &str, radius: &str, height: &str, rotation: [&str; 4], at: [&str; 3]) -> Value {
    json!({"id":id,"op":"cylinder","radius":radius,"height":height,
        "pose":{"rotation":rotation,"translation":at}})
}
fn wide() -> Value {
    cylinder("wide", "10", "60", FLAT, ["0", "30", "0"])
}
fn wall() -> Value {
    cylinder("wall", "4", "30", LEVEL, ["1", "0", "0"])
}
fn ring() -> Value {
    json!([{"between":[{"step":"wide","role":{"side":{"segment":"wall"}}},
        {"step":"wall","role":{"side":{"segment":"wall"}}}]}])
}
fn parse(steps: Vec<Value>, result: &str) -> Recipe {
    Recipe::parse(
        &json!({"format":"catallax-recipe/3","name":"ring","steps":steps,"result":result})
            .to_string(),
    )
    .unwrap()
}
/// The two cylinders joined, and rounded when a radius is given.
fn recipe(parts: [Value; 2], kind: &str, order: [&str; 2], radius: Option<&str>) -> Recipe {
    let [first, second] = parts;
    let mut steps = vec![
        first,
        second,
        json!({"id":"joined","op":"boolean","kind":kind,"target":order[0],"tool":order[1]}),
    ];
    if let Some(radius) = radius {
        steps.push(
            json!({"id":"round","op":"fillet","body":"joined","radius":radius,
            "edges":ring()}),
        );
    }
    parse(steps, if radius.is_some() { "round" } else { "joined" })
}
fn boss(radius: &str) -> Recipe {
    recipe([wide(), wall()], "union", ["wide", "wall"], Some(radius))
}
fn bore(radius: &str) -> Recipe {
    recipe([wide(), wall()], "subtract", ["wide", "wall"], Some(radius))
}
fn decider() -> Decider {
    Decider::new(BudgetPolicy {
        max_work: 1_000_000_000,
        ..Default::default()
    })
}
fn q(value: &str) -> Rational {
    Rational::parse(value).unwrap()
}
fn build(recipe: &Recipe) -> Built {
    let built = evaluate(recipe, &mut decider()).unwrap();
    assert_eq!(built.model.check(built.result), vec![]);
    built
}
fn classify(built: &mut Built, points: &[[&str; 3]], want: Containment) {
    for p in points {
        let [x, y, z] = p.map(q);
        let actual = catallax_boolean::classify_point(
            &mut built.model,
            built.result,
            &RPoint3::new(x, y, z),
            &mut decider(),
        );
        assert!(
            matches!(actual, Outcome::Proven(found) if found == want),
            "at {p:?}, wanted {want:?}: {actual:?}"
        );
    }
}
fn bands(built: &Built) -> Vec<FaceId> {
    built
        .model
        .faces_of_body(built.result)
        .into_iter()
        .filter(|face| {
            matches!(
                built.model.geom().surface(built.model.face(*face).surface),
                Surface::BSpline(SplineSupport::RollingSaddle(_))
            )
        })
        .collect()
}
fn fine(built: &Built) -> Mesh {
    let options = MeshOptions {
        chord_tolerance: q("1/4"),
        max_vertices: 4_000_000,
        ..Default::default()
    };
    mesh_body(&built.model, built.result, &options, &mut decider())
        .unwrap()
        .value
}

// Every mesh edge is used once each way, so the mesh is closed and consistently
// wound, and the positive volume says the winding faces out.
fn assert_closed(mesh: &Mesh) {
    let mut uses: BTreeMap<(usize, usize), i32> = BTreeMap::new();
    for triangle in &mesh.triangles {
        let [a, b, c] = triangle.vertices;
        for (from, to) in [(a, b), (b, c), (c, a)] {
            let sign = if from < to { 1 } else { -1 };
            *uses.entry((from.min(to), from.max(to))).or_default() += sign;
        }
    }
    let open = uses.values().filter(|count| **count != 0).count();
    assert_eq!(open, 0, "{open} of {} mesh edges are unmatched", uses.len());
    let size: f64 = mesh
        .triangles
        .iter()
        .map(|triangle| {
            let [a, b, c] = triangle.vertices.map(|v| mesh.positions[v]);
            (a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0])
                + a[2] * (b[0] * c[1] - b[1] * c[0]))
                / 6.0
        })
        .sum();
    assert!(size > 0.0, "the mesh is wound inward: {size}");
}

/// Two cylinders in the frame of their common perpendicular, written out here
/// from the rolling ball's two distance conditions and sharing no code with the
/// kernel. `across` runs from the wide axis to the narrow one, `up` is the
/// narrow axis, pointing out of the wide cylinder at this ring, and `round` with
/// `across` and `up` makes a right-handed frame about the narrow axis.
struct Setting {
    wide: f64,
    narrow: f64,
    ball: f64,
    gap: f64,
    cos: f64,
    sin: f64,
    across: [f64; 3],
    round: [f64; 3],
    up: [f64; 3],
    foot: [f64; 3],
}
fn dot(a: [f64; 3], c: [f64; 3]) -> f64 {
    a[0] * c[0] + a[1] * c[1] + a[2] * c[2]
}
impl Setting {
    // Heights along the narrow axis of the wide cylinder.
    fn floor(&self, radial: f64, angle: f64) -> f64 {
        let x = self.gap + radial * angle.cos();
        let y = (self.wide * self.wide - x * x).sqrt();
        (y - radial * self.cos * angle.sin()) / self.sin
    }
    // A ball centre at angle `t` round the narrow axis.
    fn centre(&self, t: f64, side: f64) -> (f64, f64) {
        let [big, small] = [self.wide + side * self.ball, self.narrow + self.ball];
        let x = self.gap + small * t.cos();
        let y = (big * big - x * x).sqrt();
        (small, (y - small * self.cos * t.sin()) / self.sin)
    }
    // How far the ball set stands off the wide cylinder, up the line at
    // `(radial, angle)`. Above the wide cylinder a ball of an added fillet
    // leaves material under it. Below it, a ball of a removed one takes the
    // material above it.
    fn column(&self, radial: f64, angle: f64, side: f64) -> f64 {
        let meets = |t: f64| {
            let (small, height) = self.centre(t, side);
            let (dx, dy) = (
                radial * angle.cos() - small * t.cos(),
                radial * angle.sin() - small * t.sin(),
            );
            let left = self.ball * self.ball - dx * dx - dy * dy;
            (left > 0.0).then(|| height - side * left.sqrt())
        };
        let reach = (self.ball / (self.narrow + self.ball)).asin();
        let beats = |a: f64, c: f64| if side > 0.0 { a < c } else { a > c };
        let mut best: Option<(f64, f64)> = None;
        const SAMPLES: usize = 64;
        for i in 0..=SAMPLES {
            let t = angle - reach + 2.0 * reach * i as f64 / SAMPLES as f64;
            if let Some(hit) = meets(t)
                && best.is_none_or(|(_, value)| beats(hit, value))
            {
                best = Some((t, hit));
            }
        }
        let Some((mut t, mut value)) = best else {
            return 0.0;
        };
        // Close in on the extreme by a shrinking local search.
        let mut step = 2.0 * reach / SAMPLES as f64;
        for _ in 0..24 {
            step /= 2.0;
            for candidate in [t - step, t + step] {
                if let Some(hit) = meets(candidate)
                    && beats(hit, value)
                {
                    (t, value) = (candidate, hit);
                }
            }
        }
        (side * (value - self.floor(radial, angle))).max(0.0)
    }
    // The volume between the wide cylinder and the rolling ball, by midpoint
    // sections round the narrow axis. Each section is a set of columns.
    // The ball touches the wide cylinder where a column falls to zero. Past that
    // point a column stands in open space, so each section stops there.
    fn section_integral(&self, side: f64) -> f64 {
        self.pocket(side)[0]
    }
    // The pocket's volume, then its first moments about the world origin.
    fn pocket(&self, side: f64) -> [f64; 4] {
        self.moments::<false>(side).0
    }
    // The pocket's volume and first moments, then its raw second moments, all
    // about the world origin.
    fn moments<const SECOND: bool>(&self, side: f64) -> ([f64; 4], [[f64; 3]; 3]) {
        const ANGLES: usize = 720;
        const RADII: usize = 480;
        let width = 2.0 * self.ball / RADII as f64;
        let turn = 2.0 * PI / ANGLES as f64;
        let (mut sum, mut along, mut round, mut up) = (0.0, 0.0, 0.0, 0.0);
        let mut second = SECOND.then_some([[0.0; 3]; 3]);
        for a in 0..ANGLES {
            let angle = (a as f64 + 0.5) * turn;
            let mut last = f64::INFINITY;
            for r in 0..RADII {
                let radial = self.narrow + (r as f64 + 0.5) * width;
                let height = self.column(radial, angle, side);
                if height > last + 1e-9 {
                    break;
                }
                last = height;
                let base = radial * width * turn;
                let size = height * base;
                let (u1, u2) = (radial * angle.cos(), radial * angle.sin());
                let floor = self.floor(radial, angle);
                sum += size;
                along += size * u1;
                round += size * u2;
                // A column runs from the floor up by `side * height`.
                up += size * (floor + side * height / 2.0);
                if let Some(second) = &mut second {
                    // Along the column a point is `a + up h`, so the integral of
                    // its coordinates' product over `h` is a cubic's.
                    let (low, high) = if side > 0.0 {
                        (floor, floor + height)
                    } else {
                        (floor - height, floor)
                    };
                    let point: [f64; 3] = std::array::from_fn(|i| {
                        self.foot[i] + self.across[i] * u1 + self.round[i] * u2
                    });
                    let [one, two, three] =
                        [1, 2, 3].map(|n| (high.powi(n) - low.powi(n)) / n as f64);
                    for i in 0..3 {
                        for j in 0..3 {
                            second[i][j] += base
                                * (point[i] * point[j] * one
                                    + (point[i] * self.up[j] + point[j] * self.up[i]) * two
                                    + self.up[i] * self.up[j] * three);
                        }
                    }
                }
            }
        }
        let moment: [f64; 3] = std::array::from_fn(|i| {
            self.foot[i] * sum + self.across[i] * along + self.round[i] * round + self.up[i] * up
        });
        (
            [sum, moment[0], moment[1], moment[2]],
            second.unwrap_or_default(),
        )
    }
    // The area the band adds less the two strips it covers, read off its grid: the
    // facets of the band, and each rail against the ring on its cylinder's flat
    // chart. The ring comes from the two cylinders alone.
    fn area_change(&self, grid: &EnvelopeGrid) -> f64 {
        let at = |column: usize, line: usize| {
            let p = &grid.points[column * grid.rows + line];
            let d: [f64; 3] = std::array::from_fn(|k| p[k].mid().to_f64_nearest() - self.foot[k]);
            [dot(d, self.across), dot(d, self.round), dot(d, self.up)]
        };
        let mut band = 0.0;
        for column in 0..grid.columns - 1 {
            for line in 0..grid.rows - 1 {
                let corners = [
                    at(column, line),
                    at(column + 1, line),
                    at(column + 1, line + 1),
                    at(column, line + 1),
                ];
                for [a, b, c] in [
                    [corners[0], corners[1], corners[2]],
                    [corners[0], corners[2], corners[3]],
                ] {
                    let u = [b[0] - a[0], b[1] - a[1], b[2] - a[2]];
                    let v = [c[0] - a[0], c[1] - a[1], c[2] - a[2]];
                    let n = [
                        u[1] * v[2] - u[2] * v[1],
                        u[2] * v[0] - u[0] * v[2],
                        u[0] * v[1] - u[1] * v[0],
                    ];
                    band += dot(n, n).sqrt() / 2.0;
                }
            }
        }
        // Angle round the wide axis, and height along it.
        let chart = |[u1, u2, h]: [f64; 3]| {
            let x = self.gap + u1;
            let y = self.cos * u2 + self.sin * h;
            let z = -self.sin * u2 + self.cos * h;
            [x.atan2(y), z]
        };
        let shoelace = |points: &[[f64; 2]]| {
            let count = points.len();
            (0..count)
                .map(|i| {
                    let (a, b) = (points[i], points[(i + 1) % count]);
                    a[0] * b[1] - a[1] * b[0]
                })
                .sum::<f64>()
                / 2.0
        };
        let on_rail: Vec<_> = (0..grid.columns - 1).map(|c| chart(at(c, 0))).collect();
        const STEPS: usize = 20_000;
        let ring: Vec<[f64; 3]> = (0..STEPS)
            .map(|i| {
                let angle = 2.0 * PI * i as f64 / STEPS as f64;
                let radial = self.narrow;
                [
                    radial * angle.cos(),
                    radial * angle.sin(),
                    self.floor(radial, angle),
                ]
            })
            .collect();
        let on_ring: Vec<_> = ring.iter().map(|p| chart(*p)).collect();
        let wide = self.wide * (shoelace(&on_rail).abs() - shoelace(&on_ring).abs()).abs();
        let mut narrow = 0.0;
        let count = grid.columns - 1;
        for c in 0..count {
            let [a, b] = [at(c, grid.rows - 1), at((c + 1) % count, grid.rows - 1)];
            let [from, to] = [a[1].atan2(a[0]), b[1].atan2(b[0])];
            let turn = (to - from + 3.0 * PI).rem_euclid(2.0 * PI) - PI;
            let middle = from + turn / 2.0;
            let rail = (a[2] + b[2]) / 2.0;
            narrow += (rail - self.floor(self.narrow, middle)).abs() * turn.abs() * self.narrow;
        }
        band - wide - narrow
    }
    // The same volume read off the fitted band alone: each triangle of its grid
    // casts a shadow on the narrow axis's plane and stands over the wide cylinder.
    fn band_integral(&self, grid: &EnvelopeGrid) -> f64 {
        let at = |column: usize, line: usize| {
            let p = &grid.points[column * grid.rows + line];
            let d: [f64; 3] = std::array::from_fn(|k| p[k].mid().to_f64_nearest() - self.foot[k]);
            [dot(d, self.across), dot(d, self.round), dot(d, self.up)]
        };
        let mut sum = 0.0;
        for column in 0..grid.columns - 1 {
            for line in 0..grid.rows - 1 {
                let corners = [
                    at(column, line),
                    at(column + 1, line),
                    at(column + 1, line + 1),
                    at(column, line + 1),
                ];
                for [a, b, c] in [
                    [corners[0], corners[1], corners[2]],
                    [corners[0], corners[2], corners[3]],
                ] {
                    let area =
                        ((b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])).abs() / 2.0;
                    let [x, y, h] = std::array::from_fn(|i| (a[i] + b[i] + c[i]) / 3.0);
                    sum += area * (h - self.floor(x.hypot(y), y.atan2(x))).abs();
                }
            }
        }
        sum
    }
}

// The square tee: wide along y, narrow along z through (1, 0, 0).
fn square(ball: f64) -> Setting {
    Setting {
        wide: 10.0,
        narrow: 4.0,
        ball,
        gap: 1.0,
        cos: 0.0,
        sin: 1.0,
        across: [1.0, 0.0, 0.0],
        round: [0.0, 1.0, 0.0],
        up: [0.0, 0.0, 1.0],
        foot: [1.0, 0.0, 0.0],
    }
}
// The narrow axis leans to (0, 3/5, 4/5) through (1, 0, 0). With the wide axis
// taken as (0, 1, 0), the common perpendicular is along -x.
fn leaning(ball: f64) -> Setting {
    Setting {
        wide: 10.0,
        narrow: 4.0,
        ball,
        gap: -1.0,
        cos: 0.6,
        sin: 0.8,
        across: [-1.0, 0.0, 0.0],
        round: [0.0, -0.8, 0.6],
        up: [0.0, 0.6, 0.8],
        foot: [1.0, 0.0, 0.0],
    }
}

// The band's chord is 1/1000, so the volume over a band of about 40 mm2 cannot
// be out by more than 0.04 mm3 from the mesh alone, and it is far closer.
// The solid's volume and centroid against its base and the pocket's sections.
fn assert_measures(built: &Built, base: BodyId, setting: &Setting, side: f64) {
    let ([want, moment @ ..], second) = setting.moments::<true>(side);
    let accuracy = Accuracy {
        relative: q("1/1000000"),
        absolute: q("1/1000"),
    };
    let measure = |body| {
        volume_area_centroid(&built.model, body, &accuracy, &mut decider())
            .unwrap()
            .value
    };
    let start = std::time::Instant::now();
    let plain = measure(base);
    let base_time = start.elapsed();
    let rounded = measure(built.result);
    eprintln!(
        "measurement: base {base_time:?}, rounded {:?} with its base",
        start.elapsed() - base_time
    );
    let mid = |value: &Enclosure| ((&value.lo + &value.hi) / q("2")).to_f64_nearest();
    // The ball removes material inside a cylinder it rolls in, and adds outside.
    let change = mid(&rounded.volume) - mid(&plain.volume);
    assert!(
        (change - side * want).abs() < want * 1e-3,
        "{change} {want}"
    );
    let of_body = |value: &catallax_measure::VolumeAreaCentroid| -> [f64; 3] {
        let centroid = value.centroid.as_ref().unwrap();
        std::array::from_fn(|i| mid(&centroid[i]) * mid(&value.volume))
    };
    let [a, b] = [of_body(&rounded), of_body(&plain)];
    for i in 0..3 {
        let found = a[i] - b[i];
        let target = side * moment[i];
        assert!(
            (found - target).abs() < 2e-3 * (want + moment[i].abs()),
            "{i}: {found} {target}"
        );
    }
    eprintln!("change {change:.5}, sections {:.5}", side * want);
    // Inertia: the raw second moments about the world origin, read back from
    // the centroidal tensor, the centre and the volume, change by the pocket's.
    let tight = Accuracy {
        relative: q("1/1000000000"),
        absolute: q("1/1000"),
    };
    let mass = |body| {
        mass_properties(&built.model, body, &tight, &mut decider())
            .unwrap()
            .value
    };
    let raw = |mass: &catallax_measure::MassProperties| -> [[f64; 3]; 3] {
        let volume = mid(&mass.volume);
        let centre = mass.centroid.as_ref().unwrap().each_ref().map(mid);
        let tensor = mass.inertia.as_ref().unwrap();
        for (i, j) in [(0, 1), (0, 2), (1, 2)] {
            assert_eq!(tensor[i][j], tensor[j][i]);
        }
        let tensor: [[f64; 3]; 3] =
            std::array::from_fn(|i| std::array::from_fn(|j| mid(&tensor[i][j])));
        let half = (tensor[0][0] + tensor[1][1] + tensor[2][2]) / 2.0;
        std::array::from_fn(|i| {
            std::array::from_fn(|j| {
                let central = if i == j {
                    half - tensor[i][i]
                } else {
                    -tensor[i][j]
                };
                central + volume * centre[i] * centre[j]
            })
        })
    };
    let start = std::time::Instant::now();
    let rounded_mass = mass(built.result);
    let [a, b] = [raw(&rounded_mass), raw(&mass(base))];
    eprintln!("inertia: {:?}", start.elapsed());
    let scale = second[0][0] + second[1][1] + second[2][2];
    for i in 0..3 {
        for j in 0..3 {
            let found = a[i][j] - b[i][j];
            let target = side * second[i][j];
            eprintln!("second {i}{j}: {found:.5}, sections {target:.5}");
            assert!(
                (found - target).abs() < 2e-3 * scale,
                "{i}{j}: {found} {target}"
            );
        }
    }
    let [band] = bands(built)[..] else {
        panic!("one band");
    };
    let Surface::BSpline(SplineSupport::RollingSaddle(saddle)) =
        built.model.geom().surface(built.model.face(band).surface)
    else {
        panic!("a saddle");
    };
    if setting.cos == 0.0 && side > 0.0 {
        let standalone =
            catallax_measure::inertia(&built.model, built.result, &tight, &mut decider())
                .unwrap()
                .value
                .unwrap();
        assert_carrier_inertia(built, saddle, &rounded_mass, &standalone[0][0]);
    }
    let grid = saddle
        .display_grid(&q("1/1000"), 4_000_000, &decider())
        .unwrap();
    let area = mid(&rounded.area) - mid(&plain.area);
    let target = setting.area_change(&grid);
    eprintln!("area change {area:.5}, grid {target:.5}");
    assert!((area - target).abs() < 2e-2, "{area} {target}");
}

fn assert_carrier_inertia(
    built: &Built,
    saddle: &catallax_shapes::RollingSaddle,
    mass: &catallax_measure::MassProperties,
    standalone: &Enclosure,
) {
    let mut dec = decider();
    let [wide_rail, _] = saddle.rails();
    assert!(
        (1..=8).any(|i| {
            let u = Real::from(Rational::from_ratio(i, 17).unwrap());
            let point = wide_rail.point_at(&u, &mut dec).unwrap();
            let centre_x = &point.x * &Real::from(q("11/10"));
            let residual =
                &(&(&centre_x - &Real::one()).square() + &point.y.square()) - &Real::from_i64(25);
            dec.enclose_at(&residual, 96)
                .is_ok_and(|value| !value.contains_zero())
        }),
        "the fitted rail must differ from the exact rolling contact"
    );

    let mesh = mesh_body(
        &built.model,
        built.result,
        &MeshOptions {
            chord_tolerance: q("1/4000"),
            max_vertices: 4_000_000,
            ..Default::default()
        },
        &mut dec,
    )
    .unwrap()
    .value;
    assert_closed(&mesh);
    let ball = |q: &Rational| Interval::from_rational(q, 96);
    let int = |i| ball(&Rational::from_i64(i));
    let [two, five, six, twenty] = [2, 5, 6, 20].map(int);
    let quarter = ball(&q("1/4"));
    let cross = |a: &[Interval; 3], c: &[Interval; 3]| {
        [
            &(&a[1] * &c[2]) - &(&a[2] * &c[1]),
            &(&a[2] * &c[0]) - &(&a[0] * &c[2]),
            &(&a[0] * &c[1]) - &(&a[1] * &c[0]),
        ]
    };
    let l1 = |v: &[Interval; 3]| {
        v.iter().fold(Rational::zero(), |sum, i| {
            sum + i.lo().abs().max(i.hi().abs())
        })
    };
    let vertices: Vec<[Interval; 3]> = mesh
        .positions
        .iter()
        .map(|p| p.map(|x| ball(&Rational::from_f64_exact(x).unwrap())))
        .collect();
    let mut sums = std::array::from_fn(|_| int(0));
    let mut errors = std::array::from_fn(|_| int(0));
    for face in &mesh.faces {
        let chord = ball(&face.max_chord_error);
        let chord2 = chord.square();
        for triangle in &mesh.triangles[face.triangles.clone()] {
            let [a, b, c] = triangle.vertices.map(|v| &vertices[v]);
            let n = cross(b, c);
            let signed = (&(&(&a[0] * &n[0]) + &(&a[1] * &n[1])) + &(&a[2] * &n[2]))
                .checked_div(&six)
                .unwrap();
            let [ab, ac, bc] =
                [(a, b), (a, c), (b, c)].map(|(a, b)| std::array::from_fn(|i| &b[i] - &a[i]));
            let twice_area = ball(&l1(&cross(&ab, &ac)));
            let perimeter = ball(&(l1(&ab) + l1(&ac) + l1(&bc)));
            let tube = &(&(&chord * &twice_area) + &(&two * &(&chord2 * &perimeter)))
                + &(&five * &(&chord2 * &chord));
            let [volume, first_y, first_z, second] = &mut sums;
            *volume = &*volume + &signed;
            let [volume_error, y_error, z_error, second_error] = &mut errors;
            *volume_error = &*volume_error + &tube;
            for (i, (first, first_error)) in [(1, (first_y, y_error)), (2, (first_z, z_error))] {
                let sum = &(&a[i] + &b[i]) + &c[i];
                *first = &*first + &(&(&signed * &sum) * &quarter);
                let squares =
                    &(&sum.square() + &a[i].square()) + &(&b[i].square() + &c[i].square());
                *second = &*second + &(&signed * &squares.checked_div(&twenty).unwrap());
                let far = [a, b, c]
                    .into_iter()
                    .map(|v| v[i].lo().abs().max(v[i].hi().abs()))
                    .max()
                    .unwrap();
                let reach = &ball(&far) + &chord;
                *first_error = &*first_error + &(&tube * &reach);
                *second_error = &*second_error + &(&tube * &reach.square());
            }
        }
    }

    let [volume, first_y, first_z, second] = std::array::from_fn(|i| {
        let spread = ball(&errors[i].hi());
        (&sums[i] - &spread).hull(&(&sums[i] + &spread))
    });
    let correction = (&first_y.square() + &first_z.square())
        .checked_div(&volume)
        .unwrap();
    let reference = &second - &correction;
    let projected_area = Interval::pi(96).lo() * q("74/11");
    let centre = &mass.centroid.as_ref().unwrap()[2].hi;
    let reach = (&q("10") - centre).max(Rational::zero());
    assert!(reach > Rational::zero());
    let slack = &(&(&q("4") * &saddle.bound().upper) * &projected_area) * &(&reach * &reach);
    for entry in [&mass.inertia.as_ref().unwrap()[0][0], standalone] {
        assert!(
            reference.hi() >= entry.lo && entry.hi >= reference.lo(),
            "carrier inertia {reference:?} misses the enclosure {entry:?}"
        );
        assert!(entry.width() >= slack);
    }
}

fn assert_volume(built: &Built, setting: &Setting, side: f64) {
    let [band] = bands(built)[..] else {
        panic!("one band");
    };
    assert_closed(&fine(built));
    let Surface::BSpline(SplineSupport::RollingSaddle(saddle)) =
        built.model.geom().surface(built.model.face(band).surface)
    else {
        panic!("a saddle");
    };
    let grid = saddle
        .display_grid(&q("1/1000"), 4_000_000, &decider())
        .unwrap();
    let want = setting.section_integral(side);
    let found = setting.band_integral(&grid);
    eprintln!("band {found:.5}, sections {want:.5}");
    assert!(
        (found - want).abs() < want * 1e-3,
        "band {found}, sections {want}"
    );
}

#[test]
fn a_boss_gains_exactly_its_band() {
    let mut built = build(&boss("1"));
    assert_eq!(built.model.faces_of_body(built.result).len(), 6);
    assert_eq!(bands(&built).len(), 1);
    assert_eq!(built.fillets.len(), 1);
    classify(
        &mut built,
        // Round the ring, in the corner: added.
        &[
            ["1", "81/20", "10"],
            ["1", "-81/20", "10"],
            ["101/20", "0", "87/10"],
            ["-61/20", "0", "48/5"],
        ],
        Containment::Inside,
    );
    classify(
        &mut built,
        // The ball's own centre at those stations, and well out.
        &[
            ["1", "5", "219/20"],
            ["1", "-5", "219/20"],
            ["6", "0", "46/5"],
            ["-4", "0", "41/4"],
            ["20", "0", "0"],
        ],
        Containment::Outside,
    );
    classify(
        &mut built,
        &[["1", "0", "20"], ["0", "20", "0"]],
        Containment::Inside,
    );
    assert_volume(&built, &square(1.0), 1.0);
}

#[test]
fn a_bore_loses_exactly_its_lip() {
    let mut built = build(&bore("1"));
    assert_eq!(built.model.faces_of_body(built.result).len(), 6);
    classify(
        &mut built,
        // At the mouth, just inside the wide cylinder and clear of the bore:
        // removed.
        &[
            ["1", "81/20", "99/10"],
            ["1", "-81/20", "99/10"],
            ["101/20", "0", "43/5"],
        ],
        Containment::Outside,
    );
    classify(
        &mut built,
        // The ball's centres stay in the material.
        &[["1", "5", "89/10"], ["6", "0", "71/10"], ["-6", "0", "0"]],
        Containment::Inside,
    );
    assert_volume(&built, &square(1.0), -1.0);
}

#[test]
fn a_larger_ball_and_either_face_order_round_the_same_ring() {
    let built = build(&recipe(
        [wide(), wall()],
        "union",
        ["wall", "wide"],
        Some("2"),
    ));
    assert_volume(&built, &square(2.0), 1.0);
}

#[test]
fn a_leaning_boss_matches_its_sections() {
    let lean = cylinder("wall", "4", "30", LEAN, ["1", "0", "0"]);
    let built = build(&recipe(
        [wide(), lean],
        "union",
        ["wide", "wall"],
        Some("1"),
    ));
    assert_volume(&built, &leaning(1.0), 1.0);
}

#[test]
fn a_through_bore_rounds_both_mouths() {
    let hole = cylinder("wall", "4", "60", LEVEL, ["1", "0", "-30"]);
    let mut built = build(&recipe(
        [wide(), hole],
        "subtract",
        ["wide", "wall"],
        Some("1"),
    ));
    assert_eq!(bands(&built).len(), 2);
    assert_eq!(built.model.faces_of_body(built.result).len(), 6);
    assert_closed(&fine(&built));
    // Both mouths lose their lip, and the ball's centres stay in the material.
    classify(
        &mut built,
        &[["1", "81/20", "99/10"], ["1", "81/20", "-99/10"]],
        Containment::Outside,
    );
    classify(
        &mut built,
        &[["1", "5", "89/10"], ["1", "5", "-89/10"]],
        Containment::Inside,
    );
}

#[test]
fn a_cached_ring_and_loop_record_their_phases() {
    for (name, parts, kind) in [
        ("ring", [wide(), wall()], "union"),
        ("loop boss", [wide(), past("8")], "union"),
        ("loop notch", [wide(), past("8")], "subtract"),
    ] {
        let order = ["wide", "wall"];
        let joined = recipe(parts.clone(), kind, order, None);
        let prefix = evaluate_incremental(&joined, None, &mut decider()).unwrap();
        let mut dec = decider();
        let rounded = recipe(parts, kind, order, Some("1"));
        let (result, phases) =
            with_operation_log(|| evaluate_incremental(&rounded, Some(prefix), &mut dec));
        let built = result.unwrap().into_built();
        for phase in ["fillet.contact", "fillet.fitting", "fillet.trimming"] {
            let measured: Vec<_> = phases.iter().filter(|p| p.operation == phase).collect();
            assert!(!measured.is_empty(), "{phase} was not recorded");
            let total: f64 = measured.iter().map(|p| p.wall_ms.unwrap()).sum();
            eprintln!("{name}: {phase}={total:.3}ms over {} spans", measured.len());
        }
        let start = std::time::Instant::now();
        assert_eq!(built.model.check(built.result), vec![]);
        eprintln!("{name}: certification={:?}", start.elapsed());
        let start = std::time::Instant::now();
        fine(&built);
        eprintln!("{name}: display={:?}", start.elapsed());
    }
}

#[test]
fn a_later_step_reuses_the_fit() {
    let rounded = evaluate_incremental(&boss("1"), None, &mut decider()).unwrap();
    let next = parse(
        vec![
            wide(),
            wall(),
            json!({"id":"joined","op":"boolean","kind":"union","target":"wide","tool":"wall"}),
            json!({"id":"round","op":"fillet","body":"joined","radius":"1","edges":ring()}),
            cylinder("far", "2", "4", LEVEL, ["50", "0", "0"]),
        ],
        "round",
    );
    let mut dec = decider();
    let (result, phases) =
        with_operation_log(|| evaluate_incremental(&next, Some(rounded), &mut dec));
    let built = result.unwrap().into_built();
    assert_eq!(bands(&built).len(), 1);
    assert!(phases.iter().all(|p| p.operation != "fillet.fitting"));
}

#[test]
fn a_radius_edit_keeps_the_blend_name() {
    let names = |radius: &str| {
        let rounded = build(&boss(radius));
        let mut found: Vec<_> = rounded
            .model
            .faces_of_body(rounded.result)
            .into_iter()
            .flat_map(|f| rounded.model.face_origins(f).to_vec())
            .filter(|o| matches!(o.role, Role::Blend { .. }))
            .collect();
        found.sort();
        found
    };
    let first = names("1");
    assert_eq!(first.len(), 1);
    assert_eq!(first, names("3/2"));
}

#[test]
fn a_mirrored_copy_keeps_its_band() {
    let rounded = |last: Value, result: &str| {
        let mut steps = vec![
            wide(),
            wall(),
            json!({"id":"joined","op":"boolean","kind":"union","target":"wide","tool":"wall"}),
            json!({"id":"round","op":"fillet","body":"joined","radius":"1","edges":ring()}),
        ];
        steps.push(last);
        build(&parse(steps, result))
    };
    let mut flipped = rounded(
        json!({"id":"flipped","op":"mirror","body":"round",
            "plane":{"point":["20","0","0"],"normal":["3","4","0"]},"keep_original":false}),
        "flipped",
    );
    assert_eq!(bands(&flipped).len(), 1);
    assert_closed(&fine(&flipped));
    // The boss's witnesses, reflected in that plane.
    classify(
        &mut flipped,
        &[["5396/500", "8553/500", "10"]],
        Containment::Inside,
    );
    classify(
        &mut flipped,
        &[["247/25", "421/25", "219/20"]],
        Containment::Outside,
    );
}

fn refusal(recipe: &Recipe) -> (String, String) {
    match evaluate(recipe, &mut decider()) {
        Err(BuildError::Geometry { refusal, .. }) => {
            (refusal.code.to_string(), refusal.detail.to_string())
        }
        Err(other) => panic!("expected a geometric refusal: {other}"),
        Ok(_) => panic!("expected a refusal, and it built"),
    }
}

#[test]
fn a_ball_that_does_not_fit_refuses() {
    // The bore's offset 4 + r stops passing through the wide offset 10 - r,
    // whose axis is 1 away, at r = 5/2.
    assert_eq!(refusal(&bore("3")).0, "fillet.radius-too-large");
    // The wide offset closes.
    assert_eq!(refusal(&bore("10")).0, "fillet.radius-too-large");
}

#[test]
fn a_band_past_the_end_of_the_narrow_cylinder_refuses() {
    let short = cylinder("wall", "4", "11", LEVEL, ["1", "0", "0"]);
    let (code, _) = refusal(&recipe(
        [wide(), short],
        "union",
        ["wide", "wall"],
        Some("1"),
    ));
    assert_eq!(code, "fillet.unsupported-overflow");
}

#[test]
fn a_band_past_the_end_of_the_wide_cylinder_refuses() {
    let short = cylinder("wide", "10", "12", FLAT, ["0", "6", "0"]);
    let (code, _) = refusal(&recipe(
        [short, wall()],
        "union",
        ["wide", "wall"],
        Some("3"),
    ));
    assert_eq!(code, "fillet.unsupported-overflow");
}

// The equal crossing is clipped by an input end at its shared poles.
#[test]
fn a_clipped_equal_crossing_refuses() {
    let same = cylinder("wall", "10", "30", LEVEL, ["0", "0", "0"]);
    let (code, _) = refusal(&recipe(
        [wide(), same],
        "union",
        ["wide", "wall"],
        Some("1"),
    ));
    assert_eq!(code, "fillet.unsupported-corner");
}

// A narrow cylinder that stops inside the wide one leaves open edges, not a ring.
#[test]
fn an_open_overlap_refuses() {
    let side = cylinder("wall", "4", "30", LEVEL, ["8", "0", "0"]);
    let (code, _) = refusal(&recipe(
        [wide(), side],
        "union",
        ["wide", "wall"],
        Some("1"),
    ));
    assert_eq!(code, "fillet.unsupported-topology");
}

fn with_neighbour(x: &str, radius: &str) -> Recipe {
    parse(
        vec![
            wide(),
            wall(),
            json!({"id":"joined","op":"boolean","kind":"union","target":"wide","tool":"wall"}),
            cylinder("next", radius, "30", LEVEL, [x, "0", "0"]),
            json!({"id":"both","op":"boolean","kind":"union","target":"joined","tool":"next"}),
            json!({"id":"round","op":"fillet","body":"both","radius":"1","edges":ring()}),
        ],
        "round",
    )
}

// A second boss in the way is a curved face nothing clears the band of.
#[test]
fn a_curved_neighbour_in_the_way_refuses() {
    assert_eq!(
        refusal(&with_neighbour("7", "7/4")).0,
        "fillet.unsupported-overflow"
    );
}

// The band's contact on the wide cylinder stops short of x = 11/2 here, and its
// hull proves that.
#[test]
fn a_curved_neighbour_clear_of_the_band_stays() {
    let mut built = build(&with_neighbour("15/2", "2"));
    assert_eq!(bands(&built).len(), 1);
    assert_closed(&fine(&built));
    classify(&mut built, &[["101/20", "0", "87/10"]], Containment::Inside);
}

fn measured(recipe: &Recipe, setting: &Setting, side: f64) {
    let built = build(recipe);
    let base = built.model.blend_base(built.result).unwrap();
    assert_measures(&built, base, setting, side);
}

#[test]
fn a_boss_measures_as_its_base_and_sections() {
    measured(&boss("1"), &square(1.0), 1.0);
}

#[test]
fn translating_a_saddle_boss_preserves_inertia_resolution() {
    use catallax_shapes::{Isometry, RVector3};

    let mut built = build(&boss("1"));
    let motion = Isometry::translation(RVector3::new(q("1000000"), q("-1000000"), q("1000000")));
    let moved =
        catallax_topology::transformed_body(&mut built.model, built.result, &motion, Clone::clone);
    let accuracy = Accuracy {
        relative: q("1/1000000000"),
        absolute: q("1/1000"),
    };
    let measure = |body, grouped| {
        if grouped {
            mass_properties(&built.model, body, &accuracy, &mut decider())
                .unwrap()
                .value
                .inertia
                .unwrap()
        } else {
            catallax_measure::inertia(&built.model, body, &accuracy, &mut decider())
                .unwrap()
                .value
                .unwrap()
        }
    };
    for grouped in [false, true] {
        let original = measure(built.result, grouped);
        let moved = measure(moved, grouped);
        for (before, after) in original.iter().flatten().zip(moved.iter().flatten()) {
            assert!(after.lo <= before.hi && before.lo <= after.hi);
            assert!(after.width() <= before.width() * q("2") + accuracy.absolute.clone());
        }
    }
}

#[test]
fn a_bore_measures_as_its_base_and_sections() {
    measured(&bore("1"), &square(1.0), -1.0);
}

#[test]
fn a_leaning_boss_measures_as_its_base_and_sections() {
    let lean = cylinder("wall", "4", "30", LEAN, ["1", "0", "0"]);
    measured(
        &recipe([wide(), lean], "union", ["wide", "wall"], Some("1")),
        &leaning(1.0),
        1.0,
    );
}

#[test]
fn a_mirrored_copy_measures_its_volume() {
    let original = build(&boss("1"));
    let flipped = build(&parse(
        vec![
            wide(),
            wall(),
            json!({"id":"joined","op":"boolean","kind":"union","target":"wide","tool":"wall"}),
            json!({"id":"round","op":"fillet","body":"joined","radius":"1","edges":ring()}),
            json!({"id":"flipped","op":"mirror","body":"round",
                "plane":{"point":["20","0","0"],"normal":["3","4","0"]},"keep_original":false}),
        ],
        "flipped",
    ));
    let accuracy = Accuracy {
        relative: q("1/1000000"),
        absolute: q("1/1000"),
    };
    let measure = |built: &Built| {
        volume(&built.model, built.result, &accuracy, &mut decider())
            .unwrap()
            .value
    };
    let [a, c] = [measure(&original), measure(&flipped)];
    assert!(a.lo <= c.hi && c.lo <= a.hi, "{a:?} {c:?}");
}

#[test]
fn a_through_bore_changes_by_both_mouths() {
    let hole = cylinder("wall", "4", "60", LEVEL, ["1", "0", "-30"]);
    let built = build(&recipe(
        [wide(), hole],
        "subtract",
        ["wide", "wall"],
        Some("1"),
    ));
    let base = built.model.blend_base(built.result).unwrap();
    let accuracy = Accuracy {
        relative: q("1/1000000"),
        absolute: q("1/1000"),
    };
    let measure = |body| {
        let value = volume(&built.model, body, &accuracy, &mut decider())
            .unwrap()
            .value;
        ((&value.lo + &value.hi) / q("2")).to_f64_nearest()
    };
    let change = measure(built.result) - measure(base);
    let want = -2.0 * square(1.0).section_integral(-1.0);
    assert!((change - want).abs() < -want * 1e-3, "{change} {want}");
}

// The base reads a step as rings alone, so anything else in the step takes it away.
#[test]
fn a_ring_with_another_strip_has_no_base() {
    let top = json!({"between":[{"step":"wall","role":{"side":{"segment":"wall"}}},
        {"step":"wall","role":"end"}]});
    let mut edges = ring();
    edges.as_array_mut().unwrap().push(top);
    let built = build(&parse(
        vec![
            wide(),
            wall(),
            json!({"id":"joined","op":"boolean","kind":"union","target":"wide","tool":"wall"}),
            json!({"id":"round","op":"fillet","body":"joined","radius":"1","edges":edges}),
        ],
        "round",
    ));
    assert_eq!(built.fillets.len(), 2);
    assert_eq!(built.model.blend_base(built.result), None);
    let accuracy = Accuracy {
        relative: q("1/1000"),
        absolute: q("1"),
    };
    let refused = volume(&built.model, built.result, &accuracy, &mut decider());
    assert_eq!(refused.unwrap_err().code, "measure.unsupported-surface");
}

#[test]
fn a_pattern_of_rounded_bodies_builds_with_a_box() {
    let copies = build(&parse(
        vec![
            wide(),
            wall(),
            json!({"id":"joined","op":"boolean","kind":"union","target":"wide","tool":"wall"}),
            json!({"id":"round","op":"fillet","body":"joined","radius":"1","edges":ring()}),
            json!({"id":"copies","op":"pattern","body":"round",
                "layout":{"linear":{"vector":["100","0","0"],"count":2}}}),
        ],
        "copies",
    ));
    assert_eq!(bands(&copies).len(), 2);
    let found = bounding_box(
        &copies.model,
        copies.result,
        &Default::default(),
        &mut decider(),
    )
    .unwrap()
    .value
    .unwrap();
    // The first copy's wall sets the low end of x, and the second copy's the high.
    assert!((&found.min[0] + &q("10")).abs() < q("1/1000000"));
    assert!((&found.max[0] - &q("110")).abs() < q("1/1000000"));
}

#[test]
fn face_measures_stay_refused_and_the_field_builds_the_ring() {
    let built = build(&boss("1"));
    let accuracy = Accuracy {
        relative: q("1/1000"),
        absolute: q("1"),
    };
    let [band] = bands(&built)[..] else {
        panic!("one band");
    };
    let area = face_area(&built.model, band, &accuracy, &mut decider());
    assert_eq!(area.unwrap_err().code, "measure.unsupported-surface");
    // The walls its rails trim, and a rail itself.
    for face in built.model.faces_of_body(built.result) {
        if matches!(
            built.model.geom().surface(built.model.face(face).surface),
            Surface::Cylinder(_)
        ) {
            let area = face_area(&built.model, face, &accuracy, &mut decider());
            assert_eq!(area.unwrap_err().code, "measure.unsupported-surface");
            let found = face_bounding_box(&built.model, face, &accuracy, &mut decider());
            assert_eq!(found.unwrap_err().code, "measure.unsupported-surface");
        }
    }
    let rail = catallax_topology::saddle_rows(&built.model, band).unwrap()[0].0;
    let length = edge_length(&built.model, rail, &accuracy, &mut decider());
    assert_eq!(length.unwrap_err().code, "measure.unsupported-surface");
    // The field derives the ring itself since 4.2a step 3.
    let field = Plan::compile_checked(&boss("1"), &mut decider()).unwrap();
    assert_eq!(field.rolling_pieces().count(), 1);
}

// A file's whole face, edge and vertex count, and its bound against the body.
fn written(built: &Built) -> catallax_step::StepReport {
    let mut bytes = Vec::new();
    let answer = write_step(
        &built.model,
        &[built.result],
        &Default::default(),
        &mut decider(),
        &mut bytes,
    )
    .unwrap();
    let file = String::from_utf8(bytes).unwrap();
    assert!(file.contains("SEAM_CURVE"));
    assert!(answer.value.max_deviation <= q("1/10000000"));
    // Against the exact definition the file states the ring's measured fit
    // bound on top of what the writer moved.
    let fit = catallax_topology::fitted_face_bound(&built.model, built.result).unwrap();
    assert!(fit > Rational::zero());
    assert_eq!(
        answer.value.definition_deviation,
        Some(&answer.value.max_deviation + &fit)
    );
    answer.value
}

#[test]
fn a_ring_certifies_and_writes_each_cylinder_chart() {
    let built = build(&boss("1"));
    let report = written(&built);
    // The band and each wall add a seam, and each closed edge gains a vertex.
    assert_eq!(
        (report.faces, report.edges, report.vertices),
        (6, 8, 5),
        "{report:?}"
    );
    assert_eq!((report.added_edges, report.added_vertices), (3, 5));
    let certified = certify_junction(built, &mut decider()).unwrap();
    let junction = certified.junction().unwrap();
    let [saddle] = junction.saddles() else {
        panic!("one fitted ring");
    };
    assert_eq!(junction.faces().len(), 6);
    assert!(junction.envelopes().is_empty());
    let fitted = junction
        .record()
        .regions
        .values()
        .filter(|region| region.exception.is_some())
        .count();
    assert_eq!(fitted, 1);
    // The band and both walls it trims carry the fit, and the end caps do not.
    let trimmed = junction
        .faces()
        .iter()
        .filter(|face| !junction.face_bound(**face).is_zero())
        .count();
    assert_eq!(trimmed, 3);
    assert_eq!(junction.face_bound(saddle.face()), saddle.bound().upper);
    assert!(saddle.bound().upper <= *junction.fit_target_mm());
}

#[test]
fn a_through_bore_a_mirrored_copy_and_a_lean_certify() {
    let hole = cylinder("wall", "4", "60", LEVEL, ["1", "0", "-30"]);
    let through = build(&recipe(
        [wide(), hole],
        "subtract",
        ["wide", "wall"],
        Some("1"),
    ));
    assert_eq!(written(&through).faces, 6);
    let certified = certify_junction(through, &mut decider()).unwrap();
    assert_eq!(certified.junction().unwrap().saddles().len(), 2);

    let flipped = build(&parse(
        vec![
            wide(),
            wall(),
            json!({"id":"joined","op":"boolean","kind":"union","target":"wide","tool":"wall"}),
            json!({"id":"round","op":"fillet","body":"joined","radius":"1","edges":ring()}),
            json!({"id":"flipped","op":"mirror","body":"round",
                "plane":{"point":["20","0","0"],"normal":["3","4","0"]},"keep_original":false}),
        ],
        "flipped",
    ));
    assert_eq!(written(&flipped).edges, 8);
    let certified = certify_junction(flipped, &mut decider()).unwrap();
    assert_eq!(certified.junction().unwrap().saddles().len(), 1);

    let lean = cylinder("wall", "4", "30", LEAN, ["1", "0", "0"]);
    let leaning = build(&recipe(
        [wide(), lean],
        "union",
        ["wide", "wall"],
        Some("1"),
    ));
    assert_eq!(written(&leaning).edges, 8);
    certify_junction(leaning, &mut decider()).unwrap();
}

/// A narrow cylinder that runs past the side of the wide one, so the two cross in
/// one closed edge that winds round neither.
fn past(x: &str) -> Value {
    cylinder("wall", "4", "60", LEVEL, [x, "0", "-30"])
}
fn over(kind: &str, order: [&str; 2], radius: &str) -> Recipe {
    recipe([wide(), past("8")], kind, order, Some(radius))
}

/// A ball on those two cylinders, from its two distance conditions and sharing
/// no code with the kernel. The wide axis is the y axis and the narrow one runs
/// along z through `(8, 0)`. A side of `1` puts the ball outside that cylinder.
#[derive(Clone, Copy)]
struct Ball {
    radius: f64,
    sides: [f64; 2],
}
impl Ball {
    fn offsets(&self) -> [f64; 2] {
        [
            10.0 + self.sides[0] * self.radius,
            4.0 + self.sides[1] * self.radius,
        ]
    }
    fn distances(p: [f64; 3]) -> [f64; 2] {
        [p[0].hypot(p[2]), (p[0] - 8.0).hypot(p[1])]
    }
    // The centre at angle `t` round the narrow axis, above or below the plane
    // of the wide axis and the common perpendicular.
    fn centre(&self, t: f64, up: f64) -> Option<[f64; 3]> {
        let [big, small] = self.offsets();
        let (x, y) = (8.0 + small * t.cos(), small * t.sin());
        (x.abs() < big).then(|| [x, y, up * (big * big - x * x).sqrt()])
    }
    // A unit ray from a centre, halfway between its two contacts.
    fn ray(&self, c: [f64; 3]) -> [f64; 3] {
        let [big, small] = self.offsets();
        let on_wide = [c[0] * 10.0 / big, c[1], c[2] * 10.0 / big];
        let on_narrow = [8.0 + (c[0] - 8.0) * 4.0 / small, c[1] * 4.0 / small, c[2]];
        let ray: [f64; 3] = std::array::from_fn(|i| on_wide[i] + on_narrow[i] - 2.0 * c[i]);
        ray.map(|value| value / dot(ray, ray).sqrt())
    }
    fn allowed(&self, p: [f64; 3]) -> bool {
        let [big, small] = self.offsets();
        let [to_wide, to_narrow] = Self::distances(p);
        // A foot pushed onto an offset lands on it only up to rounding.
        self.sides[0] * (to_wide - big) >= -1e-9 && self.sides[1] * (to_narrow - small) >= -1e-9
    }
    // Whether some ball that fits covers a point: one on either wall, or one on
    // the edge between them. `None` is too close to call.
    fn covers(&self, p: [f64; 3]) -> Option<bool> {
        let [big, small] = self.offsets();
        let [to_wide, to_narrow] = Self::distances(p);
        let on_wide = [p[0] * big / to_wide, p[1], p[2] * big / to_wide];
        let on_narrow = [
            8.0 + (p[0] - 8.0) * small / to_narrow,
            p[1] * small / to_narrow,
            p[2],
        ];
        let mut nearest = f64::INFINITY;
        if self.allowed(on_wide) {
            nearest = nearest.min((to_wide - big).abs());
        }
        if self.allowed(on_narrow) {
            nearest = nearest.min((to_narrow - small).abs());
        }
        for i in 0..2880 {
            let t = 2.0 * PI * f64::from(i) / 2880.0;
            for up in [1.0, -1.0] {
                if let Some(c) = self.centre(t, up) {
                    let d: [f64; 3] = std::array::from_fn(|k| p[k] - c[k]);
                    nearest = nearest.min(dot(d, d).sqrt());
                }
            }
        }
        ((nearest - self.radius).abs() > 1e-2).then_some(nearest < self.radius)
    }
    // Points round the loop on each side of the band, each with whether it stays
    // in the solid. Past the band a point is in the corner the ball cannot reach.
    fn witnesses(&self) -> Vec<([f64; 3], bool)> {
        let solid_at_ball = self.sides.iter().any(|side| *side < 0.0);
        let [outside_wide, outside_narrow] = self.sides.map(|side| side > 0.0);
        let mut found = Vec::new();
        for i in 0..8 {
            let t = 2.0 * PI * (f64::from(i) + 0.5) / 8.0;
            for up in [1.0, -1.0] {
                let Some(c) = self.centre(t, up) else {
                    continue;
                };
                let ray = self.ray(c);
                for share in [0.9, 1.04] {
                    let p: [f64; 3] = std::array::from_fn(|k| c[k] + share * self.radius * ray[k]);
                    let [to_wide, to_narrow] = Self::distances(p);
                    // Only the corner's own cell says anything about the ball.
                    if (to_wide > 10.0) != outside_wide || (to_narrow > 4.0) != outside_narrow {
                        continue;
                    }
                    if let Some(covered) = self.covers(p) {
                        found.push((p, covered == solid_at_ball));
                    }
                }
            }
        }
        found
    }
}

impl Ball {
    // The pocket's volume and first moments, by counting the cells of a grid in
    // the corner that no ball which fits can cover, slice by slice along the
    // wide axis. A wedge's tip lies up to `r / sin(half its angle)` from a
    // centre, so each slice looks three radii out.
    fn count(&self, step: f64) -> (f64, [f64; 3]) {
        let reach = 3.0 * self.radius;
        let mut centres = Vec::new();
        for i in 0..4000 {
            let t = 2.0 * PI * f64::from(i) / 4000.0;
            for up in [1.0, -1.0] {
                centres.extend(self.centre(t, up));
            }
        }
        let [outside_wide, outside_narrow] = self.sides.map(|side| side > 0.0);
        let [big, small] = self.offsets();
        let low = centres.iter().map(|c| c[1]).fold(f64::MAX, f64::min) - reach;
        let high = centres.iter().map(|c| c[1]).fold(f64::MIN, f64::max) + reach;
        let (mut size, mut moment) = (0.0, [0.0; 3]);
        let cell = step * step * step;
        // Cells sit on multiples of the step, so the count keeps the loop's symmetries.
        let first = |start: f64| ((start / step).floor() + 0.5) * step;
        let mut y = first(low);
        while y < high {
            let span: Vec<_> = centres
                .iter()
                .filter(|c| (c[1] - y).abs() < reach)
                .collect();
            let near: Vec<_> = span
                .iter()
                .filter(|c| (c[1] - y).abs() < self.radius)
                .collect();
            if !span.is_empty() {
                let bound = |k: usize, pick: fn(f64, f64) -> f64, start: f64| {
                    span.iter().map(|c| c[k]).fold(start, pick)
                };
                let [x0, x1] = [
                    bound(0, f64::min, f64::MAX) - reach,
                    bound(0, f64::max, f64::MIN) + reach,
                ];
                let [z0, z1] = [
                    bound(2, f64::min, f64::MAX) - reach,
                    bound(2, f64::max, f64::MIN) + reach,
                ];
                let mut x = first(x0);
                while x < x1 {
                    let mut z = first(z0);
                    while z < z1 {
                        let p = [x, y, z];
                        let [to_wide, to_narrow] = Self::distances(p);
                        let corner =
                            (to_wide > 10.0) == outside_wide && (to_narrow > 4.0) == outside_narrow;
                        if corner && !self.allowed(p) {
                            let on_wide = [x * big / to_wide, y, z * big / to_wide];
                            let on_narrow = [
                                8.0 + (x - 8.0) * small / to_narrow,
                                y * small / to_narrow,
                                z,
                            ];
                            let walls = (self.allowed(on_wide)
                                && (to_wide - big).abs() < self.radius)
                                || (self.allowed(on_narrow)
                                    && (to_narrow - small).abs() < self.radius);
                            let edge = near.iter().any(|c| {
                                let d: [f64; 3] = std::array::from_fn(|k| p[k] - c[k]);
                                dot(d, d) < self.radius * self.radius
                            });
                            if !walls && !edge {
                                size += cell;
                                for k in 0..3 {
                                    moment[k] += p[k] * cell;
                                }
                            }
                        }
                        z += step;
                    }
                    x += step;
                }
            }
            y += step;
        }
        (size, moment)
    }

    // The input loop, ordered round once: up its upper arc and back along its
    // lower one.
    fn sharp_loop() -> Vec<[f64; 3]> {
        let edge = Ball {
            radius: 0.0,
            sides: [1.0, 1.0],
        };
        let angles: Vec<f64> = (0..20_000)
            .map(|i| 2.0 * PI * f64::from(i) / 20_000.0)
            .collect();
        let upper = angles.iter().filter_map(|t| edge.centre(*t, 1.0));
        let lower: Vec<_> = angles
            .iter()
            .filter_map(|t| edge.centre(*t, -1.0))
            .collect();
        upper.chain(lower.into_iter().rev()).collect()
    }

    // The area the band adds less the two strips it covers, from its grid: the
    // band's facets, and on each cylinder's flat chart the rail against the input
    // loop, by the shoelace formula.
    fn area_change(grid: &EnvelopeGrid) -> f64 {
        let at = |column: usize, line: usize| -> [f64; 3] {
            let p = &grid.points[column * grid.rows + line];
            std::array::from_fn(|k| p[k].mid().to_f64_nearest())
        };
        let mut band = 0.0;
        for column in 0..grid.columns - 1 {
            for line in 0..grid.rows - 1 {
                let corners = [
                    at(column, line),
                    at(column + 1, line),
                    at(column + 1, line + 1),
                    at(column, line + 1),
                ];
                for [a, b, c] in [
                    [corners[0], corners[1], corners[2]],
                    [corners[0], corners[2], corners[3]],
                ] {
                    let u: [f64; 3] = std::array::from_fn(|k| b[k] - a[k]);
                    let v: [f64; 3] = std::array::from_fn(|k| c[k] - a[k]);
                    let n = [
                        u[1] * v[2] - u[2] * v[1],
                        u[2] * v[0] - u[0] * v[2],
                        u[0] * v[1] - u[1] * v[0],
                    ];
                    band += dot(n, n).sqrt() / 2.0;
                }
            }
        }
        let shoelace = |points: &[[f64; 2]]| {
            let count = points.len();
            ((0..count)
                .map(|i| {
                    let (a, b) = (points[i], points[(i + 1) % count]);
                    a[0] * b[1] - a[1] * b[0]
                })
                .sum::<f64>()
                / 2.0)
                .abs()
        };
        // The wide wall about y, and the narrow one about its axis, each from the
        // side the loop never reaches.
        let wide = |p: &[f64; 3]| [10.0 * p[2].atan2(p[0]), p[1]];
        let narrow = |p: &[f64; 3]| [4.0 * (-p[1]).atan2(8.0 - p[0]), p[2]];
        let rails: [Vec<[f64; 3]>; 2] =
            [0, grid.rows - 1].map(|line| (0..grid.columns - 1).map(|c| at(c, line)).collect());
        let edge = Self::sharp_loop();
        let strip = |chart: &dyn Fn(&[f64; 3]) -> [f64; 2], rail: &[[f64; 3]]| {
            let on_rail: Vec<_> = rail.iter().map(chart).collect();
            let on_edge: Vec<_> = edge.iter().map(chart).collect();
            (shoelace(&on_rail) - shoelace(&on_edge)).abs()
        };
        band - strip(&wide, &rails[0]) - strip(&narrow, &rails[1])
    }
}

// Each witness on `built`, whose x axis `flip` may have turned over.
fn assert_witnesses(built: &mut Built, ball: Ball, flip: f64) {
    let witnesses = ball.witnesses();
    let solid = witnesses.iter().filter(|(_, inside)| *inside).count();
    assert!(
        solid >= 4 && witnesses.len() - solid >= 4,
        "{solid} of {}",
        witnesses.len()
    );
    for ([x, y, z], inside) in witnesses {
        let text = [flip * x, y, z].map(|value| format!("{}/4096", (value * 4096.0).round()));
        let want = if inside {
            Containment::Inside
        } else {
            Containment::Outside
        };
        classify(built, &[text.each_ref().map(String::as_str)], want);
    }
}

// Rounding a closed solid moves its surface by a little, so a trim that kept the
// wrong side of a loop would change the size by far more than this.
fn assert_close_to(built: &Built, plain: &Recipe, display_allowance: u64) {
    let size = |mesh: &Mesh| -> f64 {
        mesh.triangles
            .iter()
            .map(|triangle| {
                let [a, b, c] = triangle.vertices.map(|v| mesh.positions[v]);
                (a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0])
                    + a[2] * (b[0] * c[1] - b[1] * c[0]))
                    / 6.0
            })
            .sum()
    };
    let (mesh, work) = with_operation_budget(display_allowance, || fine(built));
    assert!(!work.exhausted, "{work:?}");
    let saddle_faces = bands(built);
    let chord = q("1/4");
    for face in saddle_faces {
        let entry = mesh.faces.iter().find(|entry| entry.face == face).unwrap();
        assert!(!entry.triangles.is_empty());
        assert!(entry.max_chord_error <= chord);
    }
    assert_closed(&mesh);
    let [rounded, sharp] = [size(&mesh), size(&fine(&build(plain)))];
    assert!(
        (rounded - sharp).abs() < sharp * 2e-2,
        "rounded {rounded}, sharp {sharp}"
    );
}

#[test]
fn a_loop_rounds_each_way_two_cylinders_can_meet() {
    for (kind, order, radius, sides, faces) in [
        ("union", ["wide", "wall"], "1", [1.0, 1.0], 7),
        ("subtract", ["wide", "wall"], "1", [-1.0, 1.0], 5),
        ("intersect", ["wide", "wall"], "1", [-1.0, -1.0], 3),
        ("subtract", ["wall", "wide"], "1/2", [1.0, -1.0], 5),
    ] {
        let mut built = build(&over(kind, order, radius));
        assert_eq!(built.model.faces_of_body(built.result).len(), faces);
        assert_eq!(bands(&built).len(), 1, "{kind}");
        assert_close_to(
            &built,
            &recipe([wide(), past("8")], kind, order, None),
            100_000_000,
        );
        let ball = Ball {
            radius: q(radius).to_f64_nearest(),
            sides,
        };
        assert_witnesses(&mut built, ball, 1.0);
    }
}

#[test]
fn a_larger_ball_and_either_face_order_round_the_same_loop() {
    let ball = Ball {
        radius: 3.0,
        sides: [-1.0, 1.0],
    };
    assert_witnesses(
        &mut build(&over("subtract", ["wide", "wall"], "3")),
        ball,
        1.0,
    );
    let swapped = recipe([past("8"), wide()], "union", ["wall", "wide"], Some("1"));
    let ball = Ball {
        radius: 1.0,
        sides: [1.0, 1.0],
    };
    assert_witnesses(&mut build(&swapped), ball, 1.0);
}

// A loop on the other side, a lean, and one almost past the wide cylinder.
#[test]
fn a_loop_meshes_closed_wherever_it_sits() {
    let lean = cylinder("wall", "4", "60", LEAN, ["8", "-18", "-24"]);
    let equal = cylinder("wall", "10", "60", LEVEL, ["1", "0", "-30"]);
    for (narrow, kind, display_allowance) in [
        (past("-8"), "union", 100_000_000),
        (lean.clone(), "union", 100_000_000),
        (lean, "subtract", 100_000_000),
        (equal, "union", 20_000_000),
        (past("27/2"), "union", 100_000_000),
    ] {
        let parts = [wide(), narrow];
        let built = build(&recipe(parts.clone(), kind, ["wide", "wall"], Some("1")));
        assert_eq!(bands(&built).len(), 1);
        assert_close_to(
            &built,
            &recipe(parts, kind, ["wide", "wall"], None),
            display_allowance,
        );
    }
}

#[test]
fn a_mirrored_loop_keeps_its_band() {
    let mut steps = vec![
        wide(),
        past("8"),
        json!({"id":"joined","op":"boolean","kind":"union","target":"wide","tool":"wall"}),
        json!({"id":"round","op":"fillet","body":"joined","radius":"1","edges":ring()}),
    ];
    steps.push(json!({"id":"flipped","op":"mirror","body":"round",
        "plane":{"point":["0","0","0"],"normal":["1","0","0"]},"keep_original":false}));
    let mut flipped = build(&parse(steps, "flipped"));
    assert_eq!(bands(&flipped).len(), 1);
    assert_closed(&fine(&flipped));
    let ball = Ball {
        radius: 1.0,
        sides: [1.0, 1.0],
    };
    assert_witnesses(&mut flipped, ball, -1.0);
}

#[test]
fn a_loop_past_the_end_of_a_cylinder_refuses() {
    // The narrow rail climbs to about 10.58 over the wide cylinder.
    let short = cylinder("wall", "4", "21", LEVEL, ["8", "0", "-21/2"]);
    let (code, _) = refusal(&recipe(
        [wide(), short],
        "union",
        ["wide", "wall"],
        Some("1"),
    ));
    assert_eq!(code, "fillet.unsupported-overflow");
}

// At this radius the offsets' shadows touch, though the cylinders' own cross.
#[test]
fn a_ball_that_makes_a_loops_offsets_tangent_refuses() {
    let (code, _) = refusal(&over("subtract", ["wall", "wide"], "1"));
    assert_eq!(code, "fillet.radius-too-large");
}

#[test]
fn a_loops_box_comes_from_its_walls_and_band() {
    let accuracy = Accuracy {
        relative: q("1/1000"),
        absolute: q("1/1000"),
    };
    let found = |recipe: &Recipe| {
        let built = build(recipe);
        let bounds = bounding_box(&built.model, built.result, &accuracy, &mut decider())
            .unwrap()
            .value
            .unwrap();
        let read = |side: &[Rational; 3]| -> [f64; 3] {
            std::array::from_fn(|i| side[i].to_f64_nearest())
        };
        [read(&bounds.min), read(&bounds.max)]
    };
    let near = |a: f64, c: f64| assert!((a - c).abs() < 1e-2, "{a} {c}");
    let [low, high] = found(&over("union", ["wide", "wall"], "1"));
    near(low[0], -10.0);
    near(high[0], 12.0);
    // A lens's walls are bounded by the rails alone. Generators of each cylinder
    // stay on it, so three sides do not move, and rounding lowers its top.
    let [low, high] = found(&over("intersect", ["wide", "wall"], "1"));
    near(low[0], 4.0);
    near(high[1], 4.0);
    near(low[1], -4.0);
    near(high[0], 10.0);
    assert!(high[2] < 84f64.sqrt() && low[2] > -(84f64.sqrt()));
}

// Volume, centroid and area against the count and the grid. At this step the
// count lands within half a percent of the exact pocket on a through ring.
#[test]
fn a_loop_boss_measures_as_its_base_and_its_pocket() {
    assert_loop_measures("union", ["wide", "wall"], [1.0, 1.0]);
}

#[test]
fn a_loop_notch_measures_as_its_base_and_its_pocket() {
    assert_loop_measures("subtract", ["wide", "wall"], [-1.0, 1.0]);
}

#[test]
fn a_loop_lens_measures_as_its_base_and_its_pocket() {
    assert_loop_measures("intersect", ["wide", "wall"], [-1.0, -1.0]);
}

fn assert_loop_measures(kind: &str, order: [&str; 2], sides: [f64; 2]) {
    let accuracy = Accuracy {
        relative: q("1/1000000"),
        absolute: q("1/1000"),
    };
    let built = build(&over(kind, order, "1"));
    let base = built.model.blend_base(built.result).unwrap();
    let measure = |body| {
        volume_area_centroid(&built.model, body, &accuracy, &mut decider())
            .unwrap()
            .value
    };
    let start = std::time::Instant::now();
    let plain = measure(base);
    let rounded = measure(built.result);
    eprintln!("{kind}: measurement {:?} with its base", start.elapsed());
    let mid = |value: &Enclosure| ((&value.lo + &value.hi) / q("2")).to_f64_nearest();
    let ball = Ball { radius: 1.0, sides };
    let (want, moment) = ball.count(1.0 / 20.0);
    // The ball adds material in the open and takes it from the solid.
    let side = if sides.iter().all(|side| *side > 0.0) {
        1.0
    } else {
        -1.0
    };
    let change = mid(&rounded.volume) - mid(&plain.volume);
    eprintln!("{kind}: change {change:.5}, count {:.5}", side * want);
    assert!(
        (change - side * want).abs() < want * 1e-2,
        "{change} {want}"
    );
    let of_body = |value: &catallax_measure::VolumeAreaCentroid| -> [f64; 3] {
        let centroid = value.centroid.as_ref().unwrap();
        std::array::from_fn(|i| mid(&centroid[i]) * mid(&value.volume))
    };
    let [a, b] = [of_body(&rounded), of_body(&plain)];
    for i in 0..3 {
        let found = a[i] - b[i];
        let target = side * moment[i];
        assert!(
            (found - target).abs() < 1e-2 * (want + moment[i].abs()),
            "{kind} {i}: {found} {target}"
        );
    }
    let [band] = bands(&built)[..] else {
        panic!("one band");
    };
    let Surface::BSpline(SplineSupport::RollingSaddle(saddle)) =
        built.model.geom().surface(built.model.face(band).surface)
    else {
        panic!("a saddle");
    };
    let grid = saddle
        .display_grid(&q("1/1000"), 4_000_000, &decider())
        .unwrap();
    let area = mid(&rounded.area) - mid(&plain.area);
    let target = Ball::area_change(&grid);
    eprintln!("{kind}: area change {area:.5}, grid {target:.5}");
    assert!((area - target).abs() < 2e-2, "{area} {target}");
}

#[test]
fn a_mirrored_loop_measures_its_volume() {
    let mut steps = vec![
        wide(),
        past("8"),
        json!({"id":"joined","op":"boolean","kind":"union","target":"wide","tool":"wall"}),
        json!({"id":"round","op":"fillet","body":"joined","radius":"1","edges":ring()}),
    ];
    let original = build(&parse(steps.clone(), "round"));
    steps.push(json!({"id":"flipped","op":"mirror","body":"round",
        "plane":{"point":["20","0","0"],"normal":["3","4","0"]},"keep_original":false}));
    let flipped = build(&parse(steps, "flipped"));
    let accuracy = Accuracy {
        relative: q("1/1000000"),
        absolute: q("1/1000"),
    };
    let measure = |built: &Built| {
        volume(&built.model, built.result, &accuracy, &mut decider())
            .unwrap()
            .value
    };
    let [a, c] = [measure(&original), measure(&flipped)];
    assert!(a.lo <= c.hi && c.lo <= a.hi, "{a:?} {c:?}");
}

// A loop needs no wall seam to cross its rail. The band adds one seam, a wall
// with other edges keeps its own, and each closed edge gains a vertex. A notch's
// narrow wall and both of a lens's are bounded by the rail alone.
#[test]
fn a_loop_certifies_and_writes_each_cylinder_chart() {
    for (kind, counts, added) in [
        ("union", (7, 9, 6), (3, 6)),
        ("subtract", (5, 6, 4), (2, 4)),
        ("intersect", (3, 3, 2), (1, 2)),
    ] {
        let built = build(&over(kind, ["wide", "wall"], "1"));
        let report = written(&built);
        assert_eq!(
            (report.faces, report.edges, report.vertices),
            counts,
            "{kind}"
        );
        assert_eq!((report.added_edges, report.added_vertices), added, "{kind}");
        let certified = certify_junction(built, &mut decider()).unwrap();
        let junction = certified.junction().unwrap();
        let [saddle] = junction.saddles() else {
            panic!("one fitted loop");
        };
        assert_eq!(junction.face_bound(saddle.face()), saddle.bound().upper);
        assert!(saddle.bound().upper <= *junction.fit_target_mm());
    }
}

// Each of these reads more than the band's law gives. The field derives the
// loop itself since 4.2a step 3.
#[test]
fn a_loops_mass_properties_and_face_measures_stay_refused_and_the_field_builds_it() {
    let built = build(&over("union", ["wide", "wall"], "1"));
    let accuracy = Accuracy {
        relative: q("1/1000"),
        absolute: q("1"),
    };
    let found = mass_properties(&built.model, built.result, &accuracy, &mut decider());
    assert_eq!(found.unwrap_err().code, "measure.unsupported-surface");
    let [band] = bands(&built)[..] else {
        panic!("one band");
    };
    let found = face_area(&built.model, band, &accuracy, &mut decider());
    assert_eq!(found.unwrap_err().code, "measure.unsupported-surface");
    let rail = catallax_topology::saddle_rows(&built.model, band).unwrap()[0].0;
    let found = edge_length(&built.model, rail, &accuracy, &mut decider());
    assert_eq!(found.unwrap_err().code, "measure.unsupported-surface");
    let field = Plan::compile_checked(&over("union", ["wide", "wall"], "1"), &mut decider());
    assert_eq!(field.unwrap().rolling_pieces().count(), 1);
}
