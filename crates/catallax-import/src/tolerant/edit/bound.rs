//! A bound on the distance of a whole edge from a surface.
//!
//! Points along an edge say nothing of what is between them. A plane, a
//! cylinder, a cone, a sphere and a torus have a polynomial equation, and
//! every curve here is a chain of rational Bezier pieces. The equation along a
//! piece is then a Bezier polynomial, which is no larger than its largest
//! coefficient (the convex hull property; Sederberg and Meyers, "Loop
//! detection in surface patch intersections", 1988, use it the same way). The
//! size of the gradient turns that into a distance.

use super::geom::{Curve, Frame, Surface};

/// Homogeneous coordinates in a surface's own frame.
type Point = [f64; 4];

/// The coefficients of a Bezier polynomial.
type Row = Vec<f64>;

/// Halvings of one piece. The excess of the largest coefficient over the
/// largest value falls by four each time.
const HALVINGS: usize = 8;

/// The largest distance of a curve's part from a surface, from above. `None`
/// where the surface has no polynomial equation or the curve no Bezier pieces.
pub(crate) fn whole_gap(curve: &Curve, range: [f64; 2], surface: &Surface) -> Option<f64> {
    let frame = match surface {
        Surface::Plane(f)
        | Surface::Cylinder { f, .. }
        | Surface::Cone { f, .. }
        | Surface::Sphere { f, .. }
        | Surface::Torus { f, .. } => f,
        Surface::Patch(_) | Surface::Revolution { .. } => return None,
    };
    let mut most = 0.0f64;
    for piece in pieces(curve, range)? {
        let local: Vec<Point> = piece.iter().map(|p| within(frame, *p)).collect();
        most = most.max(piece_gap(&local, surface)?);
    }
    Some(most)
}

fn within(f: &Frame, p: Point) -> Point {
    let d: [f64; 3] = std::array::from_fn(|i| p[i] - p[3] * f.o[i]);
    let on = |a: [f64; 3]| d[0] * a[0] + d[1] * a[1] + d[2] * a[2];
    [on(f.x), on(f.y), on(f.z), p[3]]
}

/// The curve's part as Bezier pieces in homogeneous coordinates.
pub(super) fn pieces(curve: &Curve, [low, high]: [f64; 2]) -> Option<Vec<Vec<Point>>> {
    let flat = |p: [f64; 3]| [p[0], p[1], p[2], 1.0];
    // The middle control of a conic's part between two parameters.
    let conic = |f: &Frame, x: f64, y: f64, w: f64| -> Point {
        let v = f.vector([x, y, 0.0]);
        [f.o[0] * w + v[0], f.o[1] * w + v[1], f.o[2] * w + v[2], w]
    };
    let split = |count: usize, middle: &dyn Fn(f64, f64) -> Point| {
        (0..count)
            .map(|i| {
                let at = |i: usize| low + (high - low) * i as f64 / count as f64;
                let (a, b) = (at(i), at(i + 1));
                vec![flat(curve.point(a)), middle(a, b), flat(curve.point(b))]
            })
            .collect()
    };
    Some(match curve {
        Curve::Line { .. } => vec![vec![flat(curve.point(low)), flat(curve.point(high))]],
        Curve::Ellipse { f, a, b } => {
            let count = ((high - low) / 0.8).ceil().max(1.0) as usize;
            split(count, &|s, t| {
                let (sine, cosine) = libm::sincos(0.5 * (s + t));
                conic(f, a * cosine, b * sine, libm::cos(0.5 * (t - s)))
            })
        }
        Curve::Hyperbola { f, a, b } => {
            let count = ((high - low) / 0.8).ceil().max(1.0) as usize;
            split(count, &|s, t| {
                let m = 0.5 * (s + t);
                conic(
                    f,
                    a * libm::cosh(m),
                    b * libm::sinh(m),
                    libm::cosh(0.5 * (t - s)),
                )
            })
        }
        Curve::Parabola { f, focal } => {
            split(1, &|s, t| conic(f, focal * s * t, focal * (s + t), 1.0))
        }
        Curve::Spline(spline) => {
            let domain = spline.domain();
            let slack = 1e-9 * (domain[1] - domain[0]);
            if low < domain[0] - slack || high > domain[1] + slack {
                return None;
            }
            let part = [low.max(domain[0]), high.min(domain[1])];
            spline
                .breaks(part)
                .windows(2)
                .filter(|pair| pair[0] < pair[1])
                .map(|pair| spline.piece([pair[0], pair[1]]))
                .collect()
        }
    })
}

fn choose(n: usize, k: usize) -> f64 {
    (0..k).fold(1.0, |c, i| c * (n - i) as f64 / (i + 1) as f64)
}

/// The product of two Bezier polynomials.
fn times(a: &[f64], b: &[f64]) -> Row {
    let (n, m) = (a.len() - 1, b.len() - 1);
    let mut out = vec![0.0; n + m + 1];
    for (i, x) in a.iter().enumerate() {
        for (j, y) in b.iter().enumerate() {
            out[i + j] += choose(n, i) * choose(m, j) / choose(n + m, i + j) * x * y;
        }
    }
    out
}

fn sum(rows: &[(&Row, f64)]) -> Row {
    (0..rows[0].0.len())
        .map(|i| rows.iter().map(|(row, s)| row[i] * s).sum())
        .collect()
}

fn size(row: &[f64]) -> f64 {
    row.iter().map(|x| x.abs()).fold(0.0, f64::max)
}

fn least(row: &[f64]) -> f64 {
    row.iter().copied().fold(f64::INFINITY, f64::min)
}

/// Both halves of every row.
fn halves(rows: &[Row]) -> [Vec<Row>; 2] {
    let mut out = [Vec::new(), Vec::new()];
    for row in rows {
        let mut now = row.clone();
        let (mut low, mut high) = (Vec::new(), Vec::new());
        while !now.is_empty() {
            low.push(now[0]);
            high.push(now[now.len() - 1]);
            now = now.windows(2).map(|w| 0.5 * (w[0] + w[1])).collect();
        }
        high.reverse();
        out[0].push(low);
        out[1].push(high);
    }
    out
}

/// The bound over one piece: halved until it is no more than a tenth above
/// what the piece's own ends and middles reach.
fn piece_gap(points: &[Point], surface: &Surface) -> Option<f64> {
    let row = |i: usize| -> Row { points.iter().map(|p| p[i]).collect() };
    let (x, y, z, w) = (row(0), row(1), row(2), row(3));
    if least(&w) <= 0.0 {
        return None;
    }
    let square = |r: &Row| times(r, r);
    // Rows the bound reads: the equation first, then the weight and what the
    // gradient needs.
    let round = |z2: Option<&Row>| {
        let mut rows = vec![(square(&x), 1.0), (square(&y), 1.0)];
        rows.extend(z2.map(|z2| (z2.clone(), 1.0)));
        sum(&rows.iter().map(|(r, s)| (r, *s)).collect::<Vec<_>>())
    };
    let rows: Vec<Row> = match surface {
        Surface::Plane(_) => vec![z, w],
        Surface::Cylinder { r, .. } => vec![sum(&[(&round(None), 1.0), (&square(&w), -r * r)]), w],
        Surface::Sphere { r, .. } => {
            vec![
                sum(&[(&round(Some(&square(&z))), 1.0), (&square(&w), -r * r)]),
                w,
            ]
        }
        Surface::Cone { r, slope, .. } => {
            let radius = sum(&[(&w, *r), (&z, *slope)]);
            vec![
                sum(&[(&round(None), 1.0), (&square(&radius), -1.0)]),
                w,
                radius,
            ]
        }
        Surface::Torus { major, minor, .. } => {
            // ((q - M)^2 + z^2 - m^2) ((q + M)^2 + z^2 - m^2), with q the
            // distance from the axis.
            let (flat, weight) = (round(None), square(&w));
            let whole = sum(&[
                (&flat, 1.0),
                (&square(&z), 1.0),
                (&weight, major * major - minor * minor),
            ]);
            let equation = sum(&[
                (&square(&whole), 1.0),
                (&times(&flat, &weight), -4.0 * major * major),
            ]);
            vec![equation, w, flat]
        }
        Surface::Patch(_) | Surface::Revolution { .. } => return None,
    };
    let gap = |rows: &[Row]| -> f64 {
        let w = least(&rows[1]);
        let e = size(&rows[0]);
        match surface {
            Surface::Plane(_) => e / w,
            // |q - r| = |q^2 - r^2| / (q + r), and q^2 is at least r^2 - e.
            Surface::Cylinder { r, .. } | Surface::Sphere { r, .. } => {
                let e = e / (w * w);
                (e / (r + (r * r - e).max(0.0).sqrt())).min(e.sqrt())
            }
            Surface::Cone { slope, .. } => {
                let e = e / (w * w);
                let far = size(&rows[1]);
                let (low, high) = (
                    least(&rows[2]),
                    -least(&rows[2].iter().map(|x| -x).collect::<Row>()),
                );
                let r = (low.max(-high) / far).max(0.0);
                let across = if r > 0.0 {
                    e / (r + (r * r - e).max(0.0).sqrt())
                } else {
                    f64::INFINITY
                };
                across.min(e.sqrt()) / (1.0 + slope * slope).sqrt()
            }
            Surface::Torus { major, minor, .. } => {
                let e = e / w.powi(4);
                let far = size(&rows[1]);
                let q = 2.0 * major * (least(&rows[2]).max(0.0)).sqrt() / far;
                // The second factor is the first and 4 M q more.
                if e >= q * q {
                    return f64::INFINITY;
                }
                let first = e / (q + (q * q - e).sqrt());
                first / (minor + (minor * minor - first).max(0.0).sqrt())
            }
            Surface::Patch(_) | Surface::Revolution { .. } => f64::INFINITY,
        }
    };
    // What a point of the piece reaches: the end coefficients are values.
    let reached = |rows: &[Row]| -> f64 {
        let ends: Vec<Row> = rows.iter().map(|r| vec![r[0]]).collect();
        let last: Vec<Row> = rows.iter().map(|r| vec![r[r.len() - 1]]).collect();
        let [a, b] = [gap(&ends), gap(&last)];
        [a, b]
            .into_iter()
            .filter(|x| x.is_finite())
            .fold(0.0, f64::max)
    };
    let mut seen = reached(&rows);
    let mut most = 0.0f64;
    let mut stack = vec![(rows, 0)];
    while let Some((rows, depth)) = stack.pop() {
        let bound = gap(&rows);
        if bound <= 1.1 * seen + 1e-10 || bound <= most {
            most = most.max(bound);
            continue;
        }
        if depth == HALVINGS {
            most = most.max(bound);
            continue;
        }
        for half in halves(&rows) {
            seen = seen.max(reached(&half));
            stack.push((half, depth + 1));
        }
    }
    most.is_finite().then_some(most)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::tolerant::edit::geom::Spline;

    #[test]
    fn a_bump_between_any_two_points_is_counted() {
        // An edge along a wall with one point 0.2 off it, at a place and with
        // a width no spacing of points is sure to meet.
        for (at, width) in [(0.5, 0.1), (17.0 / 32.0, 1.0 / 64.0), (0.7123, 1e-3)] {
            let t = [0.0, at - width, at, at + width, 1.0];
            let line = Curve::Spline(Spline {
                degree: 1,
                knots: [vec![0.0], t.to_vec(), vec![1.0]].concat(),
                controls: t
                    .iter()
                    .enumerate()
                    .map(|(i, t)| [20.0 * t, if i == 2 { 0.2 } else { 0.0 }, 5.0])
                    .collect(),
                weights: None,
            });
            let wall = Frame::new([3.0, 0.0, 1.0], [0.0, 1.0, 0.0], None).unwrap();
            let gap = whole_gap(&line, [0.0, 1.0], &Surface::Plane(wall)).unwrap();
            assert!((0.2 - 1e-12..0.2 + 1e-9).contains(&gap), "{at}: {gap}");
        }
    }

    #[test]
    fn a_circle_that_leaves_each_round_surface_is_bounded_closely() {
        let axis = |o| Frame::new(o, [0.0, 0.0, 1.0], None).unwrap();
        let ring = Curve::circle(axis([0.0, 0.0, 2.0]), 5.0);
        let turn = [0.0, std::f64::consts::TAU];
        for off in [0.0, 1e-7, 1e-3, 0.05] {
            // Each surface holds the circle when its axis is not moved.
            let f = axis([off, 0.0, 0.0]);
            let (r, slope) = (4.0, 0.5);
            for (surface, share) in [
                (Surface::Cylinder { f, r: 5.0 }, 1.0),
                (Surface::Cone { f, r, slope }, 1.0 / 1.25f64.sqrt()),
                (Surface::Sphere { f, r: 29f64.sqrt() }, 5.0 / 29f64.sqrt()),
                (
                    Surface::Torus {
                        f,
                        major: 5.0,
                        minor: 2.0,
                    },
                    0.0,
                ),
                (
                    Surface::Torus {
                        f,
                        major: 3.0,
                        minor: 8f64.sqrt(),
                    },
                    0.5f64.sqrt(),
                ),
            ] {
                let gap = whole_gap(&ring, turn, &surface).unwrap();
                let most = (0..=720)
                    .map(|k| ring.point(f64::from(k).to_radians() / 2.0))
                    .map(|p| surface.foot(p, None).signed.abs())
                    .fold(0.0, f64::max);
                assert!(gap >= most - 1e-14, "{surface:?} {off}: {gap} under {most}");
                assert!(
                    gap <= 1.15 * most + 1e-9,
                    "{surface:?} {off}: {gap} over {most}"
                );
                assert!(
                    (most - share * off).abs() <= off * off + 1e-12,
                    "{surface:?} {off}: {most}"
                );
            }
        }
    }
}
