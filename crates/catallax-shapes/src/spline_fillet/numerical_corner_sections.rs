//! Corners without the three square axes. Fit a height field to the actual
//! end sections, including the strips' first and second derivatives. The
//! free interior controls minimise third differences in both directions.

use super::{
    BSplineSurface, DEGREE, GRID_STEP, NumericalCornerPatch, NumericalFilletCorner, bad, dot3,
    solve,
};
use catallax_numbers::{Ball, Decider, Rational, Refusal};

type V = [f64; 3];
const N: usize = DEGREE + 1;
const SAMPLES: usize = 128;

fn cross(a: V, b: V) -> V {
    std::array::from_fn(|i| {
        let (j, k) = ((i + 1) % 3, (i + 2) % 3);
        a[j] * b[k] - a[k] * b[j]
    })
}

fn unit(v: V) -> Result<V, Refusal> {
    let length = dot3(v, v).sqrt();
    if !length.is_finite() || length <= 1e-12 {
        return Err(bad("the section fan has no regular projection plane"));
    }
    Ok(v.map(|c| c / length))
}

// Differentiate the Cox-de Boor recurrence twice in span units.
fn basis(knots: &[f64], x: f64) -> (usize, [V; N]) {
    let span = knots.partition_point(|&k| k <= x).clamp(N, knots.len() - N) - N;
    let knot = |index: usize| knots[index];
    let mut values = [[0.0; 3]; N];
    values[0][0] = 1.0;
    for degree in 1..=DEGREE {
        let mut saved = [0.0; 3];
        for (i, value) in values[..degree].iter_mut().enumerate() {
            let right = knot(span + N + i) - x;
            let left = x - knot(span + N + i - degree);
            let [a, b, c] = value.map(|v| v / (left + right));
            *value = [
                saved[0] + right * a,
                saved[1] + right * b - a,
                saved[2] + right * c - 2.0 * b,
            ];
            saved = [left * a, left * b + a, left * c + 2.0 * b];
        }
        values[degree] = saved;
    }
    (span, values)
}

struct Sample {
    uv: [f64; 2],
    // Height and derivatives in the graph coordinates: h, x, y, xx, xy, yy.
    jet: [f64; 6],
}

impl Sample {
    fn new(p: V, [a, b]: [V; 2], second: [V; 3]) -> Result<Self, Refusal> {
        let n = cross(a, b);
        let det = n[2];
        if !det.is_finite() || det.abs() <= 1e-8 * dot3(n, n).sqrt() {
            return Err(bad("a corner strip is tangent to the projection direction"));
        }
        let normal = n.map(|v| v / det);
        // Differentiate z=h(x,y) along the two surface coordinates, then
        // pull the resulting quadratic form back through the projected jet.
        let [aa, ab, bb] = second.map(|v| dot3(v, normal));
        let dx = [b[1] / det, -a[1] / det];
        let dy = [-b[0] / det, a[0] / det];
        let form = |u: [f64; 2], v: [f64; 2]| {
            aa * u[0] * v[0] + ab * (u[0] * v[1] + u[1] * v[0]) + bb * u[1] * v[1]
        };
        Ok(Self {
            uv: [p[0], p[1]],
            jet: [
                p[2],
                -normal[0],
                -normal[1],
                form(dx, dx),
                form(dx, dy),
                form(dy, dy),
            ],
        })
    }

    fn row(
        &self,
        knots: &[Vec<f64>; 2],
        ranges: [[f64; 2]; 2],
    ) -> ([(usize, [f64; 6]); N * N], [f64; 6]) {
        let spans = *knots[0].last().expect("nonempty knots");
        let [dx, dy] = ranges.map(|[lo, hi]| (hi - lo) / spans);
        let (i, u) = basis(&knots[0], (self.uv[0] - ranges[0][0]) / dx);
        let (j, v) = basis(&knots[1], (self.uv[1] - ranges[1][0]) / dy);
        let row = std::array::from_fn(|k| {
            let (a, b) = (k / N, k % N);
            let [x, x1, x2] = u[a];
            let [y, y1, y2] = v[b];
            (
                (i + a) * (knots[1].len() - N) + j + b,
                [x * y, x1 * y, x * y1, x2 * y, x1 * y1, x * y2],
            )
        });
        (row, [1.0, dx, dy, dx * dx, dx * dy, dy * dy])
    }
}

fn fit(
    samples: &[Sample],
    ranges: [[f64; 2]; 2],
    knots: &[Vec<f64>; 2],
    dec: &mut Decider,
) -> Result<Vec<f64>, Refusal> {
    let [nu, nv] = knots.each_ref().map(|k| k.len() - N);
    let band = DEGREE * (nv + 1);
    let width = band + 1;
    let size = nu * nv;
    let mut matrix = vec![0.0; size * width];
    let mut heights = vec![0.0; size];
    // Penalise changes in bending, not slope or height. A quadratic graph
    // on the uniform interior grid has zero penalty.
    let differences = [1.0, -3.0, 3.0, -1.0];
    for i in 0..size {
        for (stride, index, count) in [(1, i % nv, nv), (nv, i / nv, nu)] {
            if index + 3 >= count {
                continue;
            }
            for a in 0..4 {
                for b in 0..=a {
                    matrix[(i + a * stride) * width + band - (a - b) * stride] +=
                        1e-11 * differences[a] * differences[b];
                }
            }
        }
    }
    // All residuals are in units of height. Scale derivatives by their
    // Taylor contribution over a fraction of a cell on either side.
    let weights = [1.0, 0.09, 0.09, 0.002025, 0.00405, 0.002025];
    for sample in samples.iter().step_by(2) {
        dec.charge_work((N * N) as u64)?;
        let (row, scale) = sample.row(knots, ranges);
        for (k, &(i, a)) in row.iter().enumerate() {
            let weighted: [f64; 6] = std::array::from_fn(|d| weights[d] * a[d]);
            for d in 0..6 {
                heights[i] += weighted[d] * sample.jet[d] * scale[d];
            }
            for &(j, b) in &row[..=k] {
                matrix[i * width + band - (i - j)] +=
                    (0..6).map(|d| weighted[d] * b[d]).sum::<f64>();
            }
        }
    }
    solve(&mut matrix, &mut heights, band, dec)?;
    Ok(heights)
}

impl NumericalCornerPatch {
    /// Fit the graph over the fan's mean radial direction. Every section
    /// must pass through the common ball and project regularly onto the graph.
    pub fn fit_sections(
        corner: &NumericalFilletCorner,
        sections: &[(&BSplineSurface, &Rational)],
        plane_edge: Option<&crate::BSplineCurve>,
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        if !(3..=5).contains(&sections.len()) {
            return Err(bad("a section fan needs three to five strips"));
        }
        let radius = corner.radius().to_f64_nearest();
        let centre = corner.centre();
        let point = |p: &[Ball; 3]| -> V {
            std::array::from_fn(|i| (&p[i].mid() - &centre[i]).to_f64_nearest() / radius)
        };
        let ray = |index: usize| -> V {
            std::array::from_fn(|i| {
                (&corner.contacts()[index][i] - &centre[i]).to_f64_nearest() / radius
            })
        };
        let [a, b, c] = [0, 1, 2].map(ray);
        let direction = if plane_edge.is_some() {
            std::array::from_fn(|i| c[i] - a[i] - b[i])
        } else {
            // Equal projection slope at each contact, even on acute wedges.
            let normal = cross(
                std::array::from_fn(|i| b[i] - a[i]),
                std::array::from_fn(|i| c[i] - a[i]),
            );
            normal.map(|x| x * dot3(normal, a).signum())
        };
        let height = unit(direction)?;
        // Align the grid with the bisector at a symmetric three-way
        // junction. At a prism this is the contact on the end plane.
        let mut reference = a;
        if sections.len() == 3 && plane_edge.is_none() {
            let mut score = f64::INFINITY;
            for [p, q, r] in [[a, b, c], [b, c, a], [c, a, b]] {
                let difference = (dot3(p, q) - dot3(p, r)).abs();
                if difference < score {
                    reference = p;
                    score = difference;
                }
            }
        }
        let u = unit(cross(height, reference))?;
        let frame = [u, cross(height, u), height];
        let project = |p| frame.map(|axis| dot3(axis, p));
        let vector = |v: [Ball; 3]| project(v.map(|c| c.mid().to_f64_nearest() / radius));
        let mut samples = Vec::with_capacity(sections.len() * (2 * SAMPLES + 2));
        let mut ranges = [[f64::INFINITY, f64::NEG_INFINITY]; 2];
        for &(surface, tau) in sections {
            let [lo, hi] = surface.domain()[1];
            for k in 0..=2 * SAMPLES {
                let t = Rational::from_ratio(k as i64, (2 * SAMPLES) as i64)
                    .expect("sample denominator");
                let v = lo + &(&(hi - lo) * &t);
                let jet = surface.jet_box([tau, tau], [&v, &v], 128, dec)?;
                let sample = Sample::new(
                    project(point(&jet.value)),
                    jet.first.map(vector),
                    jet.second.map(vector),
                )?;
                for (range, x) in ranges.iter_mut().zip(sample.uv) {
                    range[0] = range[0].min(x);
                    range[1] = range[1].max(x);
                }
                samples.push(sample);
            }
            // Both ends are fit stations. Keep the even/odd split across seams.
            samples.push(Sample {
                uv: samples.last().unwrap().uv,
                jet: samples.last().unwrap().jet,
            });
        }
        if let Some(curve) = plane_edge {
            let [nx, ny, nz] = project(ray(2));
            if nz.abs() < 1e-8 {
                return Err(bad(
                    "mixed corner plane is tangent to the projection direction",
                ));
            }
            for k in 0..=2 * SAMPLES {
                let t = Rational::from_ratio(k as i64, (2 * SAMPLES) as i64)
                    .expect("sample denominator");
                let [x, y, h] = project(point(&curve.evaluate_box([&t, &t], 128, dec)?));
                for (range, value) in ranges.iter_mut().zip([x, y]) {
                    range[0] = range[0].min(value);
                    range[1] = range[1].max(value);
                }
                samples.push(Sample {
                    uv: [x, y],
                    jet: [h, -nx / nz, -ny / nz, 0.0, 0.0, 0.0],
                });
            }
        }
        for range in &mut ranges {
            range[0] -= 0.05;
            range[1] += 0.05;
        }
        let mut worst = [0.0_f64; 3];
        for spans in [6, 10, 12, 16, 20, 24, 32, 40] {
            // Two incident sections agree to order two but do not, in
            // general, admit a common cubic jet. Keep C2 at each contact
            // rather than forcing a fourth-order join through the vertex.
            let knots = std::array::from_fn(|axis| {
                let [lo, hi] = ranges[axis];
                let mut contacts = Vec::new();
                for section in samples.chunks(2 * SAMPLES + 2) {
                    for end in [&section[0], &section[2 * SAMPLES]] {
                        let t = (end.uv[axis] - lo) / (hi - lo) * spans as f64;
                        // Bound the denominator of the exact Bezier extraction.
                        let t = (t * 16384.0).round() / 16384.0;
                        if !contacts.contains(&t) {
                            contacts.push(t);
                        }
                    }
                }
                let mut knots: Vec<_> = (1..spans)
                    .map(f64::from)
                    .filter(|t| contacts.iter().all(|x| (t - x).abs() > 0.12))
                    .collect();
                for t in contacts {
                    knots.extend([t; 3]);
                }
                knots.extend([0.0; N]);
                knots.extend([spans as f64; N]);
                knots.sort_by(f64::total_cmp);
                knots
            });
            let heights = fit(&samples, ranges, &knots, dec)?;
            worst = [0.0; 3];
            for sample in &samples {
                dec.charge_work(1)?;
                let (row, scale) = sample.row(&knots, ranges);
                for (d, order) in [0, 1, 1, 2, 2, 2].into_iter().enumerate() {
                    let value: f64 = row.iter().map(|(i, b)| heights[*i] * b[d]).sum();
                    let gap = (value / scale[d] - sample.jet[d]).abs();
                    if !gap.is_finite() {
                        return Err(bad("non-finite section fit"));
                    }
                    worst[order] = worst[order].max(gap);
                }
            }
            if worst[0] * radius + GRID_STEP <= corner.tolerance_mm().to_f64_nearest() / 2.0
                && worst[1] <= 5e-5
                && worst[2] <= 0.0025
            {
                return Self::admitted(
                    centre,
                    radius,
                    frame,
                    ranges,
                    super::PatchGrid::Contacts(knots),
                    &heights,
                    dec,
                );
            }
        }
        Err(bad(format!(
            "corner graph misses the section jets by {worst:?} in radius units"
        )))
    }
}
