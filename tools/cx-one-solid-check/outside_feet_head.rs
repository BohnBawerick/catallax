//! Outside check: nearest points against a dense search. Scratch branch only.
#![allow(clippy::all, clippy::pedantic)]
use super::carrier::{Carrier, Rail};
use super::{SkinCurve, SkinSurface};
use catallax_shapes::binary64::Conic;

type V = [f64; 3];

fn dist(a: V, b: V) -> f64 {
    ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2) + (a[2] - b[2]).powi(2)).sqrt()
}

struct Rng(u64);
impl Rng {
    fn next(&mut self) -> f64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        (self.0 >> 11) as f64 / (1u64 << 53) as f64
    }
    fn about(&mut self) -> f64 {
        2.0 * self.next() - 1.0
    }
}

fn clamped(degree: usize, count: usize) -> Vec<f64> {
    let inner = count - degree - 1;
    let mut k = vec![0.0; degree + 1];
    k.extend((1..=inner).map(|i| i as f64 / (inner + 1) as f64));
    k.extend(vec![1.0; degree + 1]);
    k
}

/// The quarter arcs of a whole turn, as a rational quadratic.
fn turn() -> (Vec<f64>, [[f64; 3]; 9]) {
    let k = vec![0., 0., 0., 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1., 1., 1.];
    let h = std::f64::consts::FRAC_1_SQRT_2;
    let at = [
        [1., 0., 1.], [1., 1., h], [0., 1., 1.], [-1., 1., h], [-1., 0., 1.],
        [-1., -1., h], [0., -1., 1.], [1., -1., h], [1., 0., 1.],
    ];
    (k, at)
}

/// A profile in (radius, height, weight) turned about the z axis.
fn turned(degree: usize, knots: Vec<f64>, profile: &[[f64; 3]]) -> SkinSurface {
    let (round, at) = turn();
    let controls = profile
        .iter()
        .map(|p| at.iter().map(|a| [p[0] * a[0], p[0] * a[1], p[1]]).collect())
        .collect();
    let weights = profile
        .iter()
        .map(|p| at.iter().map(|a| p[2] * a[2]).collect())
        .collect();
    SkinSurface { degrees: [degree, 2], knots: [knots, round], controls, weights: Some(weights) }
}

fn grid(degrees: [usize; 2], count: [usize; 2], f: impl Fn(f64, f64, &mut Rng) -> V, rng: &mut Rng) -> SkinSurface {
    let mut controls = Vec::new();
    for i in 0..count[0] {
        let mut row = Vec::new();
        for j in 0..count[1] {
            row.push(f(i as f64 / (count[0] - 1) as f64, j as f64 / (count[1] - 1) as f64, rng));
        }
        controls.push(row);
    }
    SkinSurface {
        degrees,
        knots: [clamped(degrees[0], count[0]), clamped(degrees[1], count[1])],
        controls,
        weights: None,
    }
}

fn surfaces(rng: &mut Rng) -> Vec<(String, SkinSurface)> {
    let mut out = Vec::new();
    for (n, size) in [1e-3, 1.0, 30.0, 4000.0].into_iter().enumerate() {
        out.push((format!("bumpy-{n}"), grid([3, 3], [7, 8], |u, v, r| [size * u, size * v, 0.3 * size * r.about()], rng)));
        out.push((format!("folded-{n}"), grid([2, 3], [9, 6], |u, v, r| [size * (u * 6.0).sin(), size * v, size * (u * 6.0).cos() * 0.6 + 0.05 * size * r.about()], rng)));
    }
    for (n, (long, wide)) in [(1000.0, 0.01), (500.0, 0.2), (2.0, 1e-5), (1e5, 1.0)].into_iter().enumerate() {
        out.push((format!("thin-{n}"), grid([3, 2], [9, 4], |u, v, r| [long * u, wide * v, 0.4 * wide * r.about() + 0.02 * long * (3.0 * u).sin()], rng)));
    }
    for (n, (r, x)) in [(1.0, 0.0), (25.0, 100.0), (1e-3, 0.0), (8.0, 1e6)].into_iter().enumerate() {
        let h = std::f64::consts::FRAC_1_SQRT_2;
        let half = vec![0., 0., 0., 0.5, 0.5, 1., 1., 1.];
        let mut ball = turned(2, half, &[[0., -r, 1.], [r, -r, h], [r, 0., 1.], [r, r, h], [0., r, 1.]]);
        let whole = vec![0., 0., 0., 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1., 1., 1.];
        let (major, minor) = (3.0 * r, r);
        let (_, at) = turn();
        let tube: Vec<[f64; 3]> = at.iter().map(|a| [major + minor * a[0], minor * a[1], a[2]]).collect();
        let mut ring = turned(2, whole, &tube);
        for s in [&mut ball, &mut ring] {
            for row in &mut s.controls {
                for p in row {
                    p[0] += x;
                    p[1] -= 0.5 * x;
                }
            }
        }
        out.push((format!("ball-{n}"), ball));
        out.push((format!("ring-{n}"), ring));
        let vase = [[0., 0., 1.], [r, 0.1 * r, 1.], [0.3 * r, r, 1.], [1.4 * r, 2. * r, 1.], [0.2 * r, 2.5 * r, 1.], [0., 3. * r, 1.]];
        out.push((format!("turned-{n}"), turned(3, clamped(3, 6), &vase)));
        let cone = [[0., 0., 1.], [r, 2. * r, 1.]];
        out.push((format!("cone-{n}"), turned(1, clamped(1, 2), &cone)));
    }
    for (n, size) in [1.0, 60.0].into_iter().enumerate() {
        let base: Vec<V> = (0..8).map(|i| [size * i as f64 / 7.0, 0.5 * size * rng.about(), 0.0]).collect();
        let swept = SkinSurface {
            degrees: [3, 1],
            knots: [clamped(3, 8), clamped(1, 2)],
            controls: base.iter().map(|p| vec![*p, [p[0] + 0.3 * size, p[1], 2.0 * size]]).collect(),
            weights: None,
        };
        out.push((format!("swept-{n}"), swept));
    }
    out
}

fn dense(c: &Carrier, p: V) -> ([f64; 2], f64) {
    let d = c.domain();
    let n = 240;
    let mut best: Vec<(f64, [f64; 2])> = Vec::new();
    for i in 0..=n {
        for j in 0..=n {
            let uv = [
                d[0][0] + (d[0][1] - d[0][0]) * i as f64 / n as f64,
                d[1][0] + (d[1][1] - d[1][0]) * j as f64 / n as f64,
            ];
            let g = dist(c.at(uv), p);
            if best.len() < 12 || g < best[11].0 {
                best.push((g, uv));
                best.sort_by(|a, b| a.0.total_cmp(&b.0));
                best.truncate(12);
            }
        }
    }
    let mut found = (best[0].1, best[0].0);
    for (mut g, mut uv) in best {
        let mut step = [(d[0][1] - d[0][0]) / n as f64, (d[1][1] - d[1][0]) / n as f64];
        for _ in 0..200 {
            let mut moved = false;
            for (a, b) in [(1., 0.), (-1., 0.), (0., 1.), (0., -1.), (1., 1.), (-1., -1.), (1., -1.), (-1., 1.)] {
                let next = [
                    (uv[0] + a * step[0]).clamp(d[0][0], d[0][1]),
                    (uv[1] + b * step[1]).clamp(d[1][0], d[1][1]),
                ];
                let h = dist(c.at(next), p);
                if h < g {
                    (g, uv, moved) = (h, next, true);
                }
            }
            if !moved {
                step = [step[0] * 0.5, step[1] * 0.5];
            }
        }
        if g < found.1 {
            found = (uv, g);
        }
    }
    found
}

#[test]
fn outside_feet() {
    let mut rng = Rng(0x9e3779b97f4a7c15);
    let list = surfaces(&mut rng);
    for (name, s) in &list {
        let c = match Carrier::new(s) {
            Ok(c) => c,
            Err(e) => {
                println!("REFUSED {name} {e:?}");
                continue;
            }
        };
        let d = c.domain();
        let points: Vec<V> = (0..60).flat_map(|i| (0..2).map(move |j| (i, j))).map(|(i, j)| {
            let uv = [d[0][0] + (d[0][1] - d[0][0]) * (i as f64 + 0.5 * j as f64) / 60.0, d[1][0] + (d[1][1] - d[1][0]) * ((i * 37 + j * 11) % 61) as f64 / 61.0];
            c.at(uv)
        }).collect();
        let size = points.iter().fold(0.0_f64, |m, p| m.max(dist(*p, points[0])));
        for i in 0..90 {
            let uv0 = [d[0][0] + (d[0][1] - d[0][0]) * rng.next(), d[1][0] + (d[1][1] - d[1][0]) * rng.next()];
            let uv = match i % 9 {
                7 => [d[0][0] + (d[0][1] - d[0][0]) * 1e-7 * rng.next(), uv0[1]],
                8 => [d[0][1], uv0[1]],
                _ => uv0,
            };
            let base = c.at(uv);
            let dir = [rng.about(), rng.about(), rng.about()];
            let (kind, reach) = match i % 6 {
                0 => ("on", 0.0),
                1 => ("near", 1e-6 * size),
                2 => ("close", 0.02 * size),
                3 => ("off", 0.4 * size),
                4 => ("far", 20.0 * size),
                _ => ("vfar", 1e4 * size),
            };
            let p: V = std::array::from_fn(|k| base[k] + reach * dir[k]);
            let (_, truth) = dense(&c, p);
            let free = c.foot(p, None);
            let start = [(uv[0] + 0.01 * rng.about() * (d[0][1] - d[0][0])).clamp(d[0][0], d[0][1]), (uv[1] + 0.01 * rng.about() * (d[1][1] - d[1][0])).clamp(d[1][0], d[1][1])];
            let near = c.foot(p, Some(start));
            let claim_free = dist(c.at(free.0), p) - free.1;
            let claim_near = dist(c.at(near.0), p) - near.1;
            // Whether small steps from the answer lead nearer still.
            let local = {
                let (mut uv, mut g) = (near.0, near.1);
                let mut step = [(d[0][1] - d[0][0]) * 1e-4, (d[1][1] - d[1][0]) * 1e-4];
                for _ in 0..4000 {
                    let mut moved = false;
                    for (a, b) in [(1., 0.), (-1., 0.), (0., 1.), (0., -1.), (1., 1.), (-1., -1.), (1., -1.), (-1., 1.)] {
                        let next = [(uv[0] + a * step[0]).clamp(d[0][0], d[0][1]), (uv[1] + b * step[1]).clamp(d[1][0], d[1][1])];
                        let h = dist(c.at(next), p);
                        if h < g { (g, uv, moved) = (h, next, true); }
                    }
                    if !moved {
                        step = [step[0] * 0.5, step[1] * 0.5];
                        if step[0] < 1e-13 && step[1] < 1e-13 { break; }
                    }
                }
                g
            };
            println!("L {name} {i} local={local:e} near={:e} start={start:?} at={:?} uv={:?}", near.1, near.0, uv);
            println!("S {name} {i} {kind} size={size:e} truth={truth:e} free={:e} near={:e} claim={:e}", free.1, near.1, claim_free.abs().max(claim_near.abs()));
        }
    }
    // Curves: an edge's nearest point about a station.
    for n in 0..24 {
        let size = [1e-3, 1.0, 40.0, 3000.0][n % 4];
        let degree = 1 + n % 5;
        let count = degree + 1 + n % 7;
        let controls: Vec<V> = (0..count).map(|i| [size * i as f64 / count as f64, size * 0.3 * rng.about(), size * 0.3 * rng.about()]).collect();
        let weights = (n % 2 == 0).then(|| (0..count).map(|_| 0.3 + 2.0 * rng.next()).collect());
        let curve = SkinCurve { degree, knots: clamped(degree, count), controls, weights };
        let rail = Rail::new(&curve).expect("a curve");
        for i in 0..40 {
            let t = rng.next();
            let base = rail.at(t);
            let reach = [0.0, 1e-9, 1e-4, 0.01, 0.1, 3.0][i % 6] * size;
            let p: V = std::array::from_fn(|k| base[k] + reach * rng.about());
            let range = [(t - 0.05).max(0.0), (t + 0.05).min(1.0)];
            let mut truth = f64::INFINITY;
            let (mut lo, mut hi) = (range[0], range[1]);
            for _ in 0..4 {
                let mut at = lo;
                for k in 0..=4000 {
                    let s = lo + (hi - lo) * k as f64 / 4000.0;
                    let g = dist(rail.at(s), p);
                    if g < truth {
                        (truth, at) = (g, s);
                    }
                }
                let step = (hi - lo) / 4000.0;
                (lo, hi) = ((at - step).max(range[0]), (at + step).min(range[1]));
            }
            let found = rail.foot(range, t, p);
            println!("C {n} {i} size={size:e} truth={truth:e} found={:e} at={:e}", found.0, found.1);
        }
    }
    // The mesh fit's ellipse.
    for (a, b) in [(1.0, 1.0), (10.0, 1.0), (1000.0, 0.01), (1e-4, 3e-5), (5e4, 4.9e4)] {
        for i in 0..200 {
            let t = rng.next() * std::f64::consts::TAU;
            let reach = [0.0, 1e-6, 0.1, 1.0, 30.0][i % 5] * b;
            let p = [a * t.cos() + reach * rng.about(), b * t.sin() + reach * rng.about()];
            let conic = Conic::Ellipse([a, b]);
            let [q, ..] = conic.jet(conic.foot(p));
            let found = (q[0] - p[0]).hypot(q[1] - p[1]);
            let mut truth = f64::INFINITY;
            let (mut lo, mut hi) = (0.0, std::f64::consts::TAU);
            for _ in 0..4 {
                let mut at = lo;
                for k in 0..=20000 {
                    let s = lo + (hi - lo) * k as f64 / 20000.0;
                    let g = (a * s.cos() - p[0]).hypot(b * s.sin() - p[1]);
                    if g < truth {
                        (truth, at) = (g, s);
                    }
                }
                let step = (hi - lo) / 20000.0;
                (lo, hi) = (at - step, at + step);
            }
            println!("E {a:e} {b:e} {i} truth={truth:e} found={found:e}");
        }
    }
}

/// The drawing views' point of a crossing curve nearest a point, old steps and the shared search.
#[test]
fn outside_draw_foot() {
    use catallax_shapes::binary64::{Jet, climb};
    let mut rng = Rng(0x1234567812345678);
    for n in 0..60 {
        let size = [1e-3, 1.0, 40.0, 3000.0][n % 4];
        let p: Vec<[f64; 2]> = (0..4).map(|i| [size * (i as f64 / 3.0 + 0.4 * rng.about()), size * 0.6 * rng.about()]).collect();
        let ellipse = n % 5 == 4;
        let (ea, eb) = (size, size * [1.0, 0.1, 0.01][n % 3]);
        let jet2 = |t: f64| -> ([f64; 2], [f64; 2]) {
            if ellipse {
                let (s, c) = (6.0 * t).sin_cos();
                return ([ea * c, eb * s], [-6.0 * ea * s, 6.0 * eb * c]);
            }
            let u = 1.0 - t;
            let at = std::array::from_fn(|k| u * u * u * p[0][k] + 3.0 * u * u * t * p[1][k] + 3.0 * u * t * t * p[2][k] + t * t * t * p[3][k]);
            let d = std::array::from_fn(|k| 3.0 * (u * u * (p[1][k] - p[0][k]) + 2.0 * u * t * (p[2][k] - p[1][k]) + t * t * (p[3][k] - p[2][k])));
            (at, d)
        };
        for i in 0..60 {
            let range = if i % 4 == 0 { [0.0, 1.0] } else { let a = 0.8 * rng.next(); [a, a + 0.2 * rng.next() + 1e-4] };
            let t = range[0] + (range[1] - range[0]) * rng.next();
            let base = jet2(t).0;
            let reach = [0.0, 1e-6, 0.002, 0.02, 0.2][i % 5] * size;
            let q = [base[0] + reach * rng.about(), base[1] + reach * rng.about()];
            let start = (t + 0.3 * (range[1] - range[0]) * rng.about()).clamp(range[0], range[1]);
            let gap = |u: f64| { let a = jet2(u).0; (a[0] - q[0]).hypot(a[1] - q[1]) };
            // Main's steps.
            let mut u = start;
            for _ in 0..16 {
                let (a, d) = jet2(u);
                let r = [a[0] - q[0], a[1] - q[1]];
                let h = d[0] * d[0] + d[1] * d[1];
                if h == 0.0 || !h.is_finite() { break; }
                let next = (u - (r[0] * d[0] + r[1] * d[1]) / h).clamp(range[0], range[1]);
                let done = (next - u).abs() <= 1e-15;
                u = next;
                if done { break; }
            }
            let old = gap(u);
            // The head's search.
            let jet = |uv: [f64; 2]| {
                let (a, d) = jet2(uv[0]);
                Some(Jet { p: [a[0], a[1], 0.0], d: [[d[0], d[1], 0.0], [0.0; 3]], ..Jet::default() })
            };
            let grain = 16.0 * f64::EPSILON * q[0].hypot(q[1]);
            let found = climb(jet, [q[0], q[1], 0.0], [start, 0.0], [Some(range), None], [false; 2], grain).expect("found");
            let new = found.gap;
            let claim = (gap(found.uv[0]) - new).abs();
            // Whether small steps from each answer lead nearer still.
            let down = |mut u: f64| {
                let (mut g, mut s) = (gap(u), 1e-4 * (range[1] - range[0]));
                while s > 1e-15 {
                    let mut moved = false;
                    for next in [(u + s).min(range[1]), (u - s).max(range[0])] {
                        if gap(next) < g { (g, u, moved) = (gap(next), next, true); }
                    }
                    if !moved { s *= 0.5; }
                }
                g
            };
            let truth = (0..=20000).map(|k| gap(range[0] + (range[1] - range[0]) * k as f64 / 20000.0)).fold(f64::INFINITY, f64::min);
            println!("X {n} {i} size={size:e} truth={:e} old={old:e} new={new:e} oldlocal={:e} newlocal={:e} claim={claim:e}", down_min(truth, down(start)), down(u), down(found.uv[0]));
        }
    }
}

fn down_min(a: f64, b: f64) -> f64 {
    a.min(b)
}
