//! Bounds on the distance of a whole edge, and of a whole part of a surface,
//! from another surface.
//!
//! Points along an edge say nothing of what is between them. A plane, a
//! cylinder, a cone, a sphere and a torus have a polynomial equation, and
//! every curve here is a chain of rational Bezier pieces. The equation along a
//! piece is then a Bezier polynomial, which is no larger than its largest
//! coefficient (the convex hull property; Sederberg and Meyers, "Loop
//! detection in surface patch intersections", 1988, use it the same way). The
//! size of the gradient turns that into a distance.
//!
//! Between two surfaces the distance itself is held as a polynomial over the
//! part with a bound on what it leaves out ([`super::series`]).

use super::boolean::CONTACT;
use super::geom::{
    Curve, Frame, Near, Part, Patch, Surface, Uv, V, dot, norm, normal_cone, piece_halves,
    piece_hold, sub, turned_patch,
};
use super::series::{self, Net, Series, Vector};

/// Homogeneous coordinates in a surface's own frame.
type Point = [f64; 4];

/// The coefficients of a Bezier polynomial.
type Row = Vec<f64>;

/// Halvings of one piece. The excess of the largest coefficient over the
/// largest value falls by four each time.
const HALVINGS: usize = 8;

/// The largest distance of a curve's part from any surface, from above. `None`
/// where the curve has no Bezier pieces, or the surface is not told.
///
/// A bound no larger than `enough` is as good as a close one to a caller that only asks
/// whether the part keeps within it, and then `None` also says that it does not. `tries`
/// counts the parts read of a spline or turned surface, each one work to charge.
pub(crate) fn curve_gap(
    curve: &Curve,
    range: [f64; 2],
    surface: &Surface,
    enough: f64,
    tries: &mut u64,
) -> Option<f64> {
    if !matches!(surface, Surface::Patch(_) | Surface::Revolution { .. }) {
        return whole_gap(curve, range, surface);
    }
    pieces(curve, range)?
        .into_iter()
        .map(|piece| fitted_gap(piece, surface, enough, tries))
        .try_fold(0.0, |most: f64, gap| Some(most.max(gap?)))
}

/// The largest distance of a curve's part from a surface with a polynomial
/// equation, from above. `None` for any other, and where the curve has no
/// Bezier pieces.
pub(crate) fn whole_gap(curve: &Curve, range: [f64; 2], surface: &Surface) -> Option<f64> {
    whole_gap_at(curve, range, surface).map(|(gap, _)| gap)
}

/// [`whole_gap`], and the point where the most of it was seen.
pub(crate) fn whole_gap_at(curve: &Curve, range: [f64; 2], surface: &Surface) -> Option<(f64, V)> {
    let frame = match surface {
        Surface::Plane(f)
        | Surface::Cylinder { f, .. }
        | Surface::Cone { f, .. }
        | Surface::Sphere { f, .. }
        | Surface::Torus { f, .. } => f,
        Surface::Patch(_) | Surface::Revolution { .. } => return None,
    };
    let mut most = (0.0f64, curve.point(range[0]));
    for piece in pieces(curve, range)? {
        let local: Vec<Point> = piece.iter().map(|p| within(frame, *p)).collect();
        let (gap, at) = piece_gap(&local, surface)?;
        if gap > most.0 {
            most = (gap, frame.point(at));
        }
    }
    Some(most)
}

/// The largest distance of a Bezier piece from a spline or a turned curve. No
/// point is farther from the surface than from any one point of it, so a guess
/// at the feet of a whole piece bounds it ([`beside_feet`]), and so does the
/// foot of its middle with how far the piece reaches.
fn fitted_gap(piece: Vec<Point>, surface: &Surface, enough: f64, tries: &mut u64) -> Option<f64> {
    const MOST: usize = 1024;
    const ASKED: usize = 8;
    let mut stack = vec![piece];
    let (mut most, mut read) = (0.0f64, 0.0f64);
    // One that is only asked whether it keeps near is cut again by its caller, which
    // reads far more cheaply than more halves of it would be here.
    for _ in 0..if enough > 0.0 { ASKED } else { MOST } {
        let Some(piece) = stack.pop() else {
            return Some(most);
        };
        *tries += 1;
        let (o, reach, _) = piece_hold(&piece);
        let foot = surface.foot(o, None);
        read = read.max(foot.signed.abs());
        if enough > 0.0 && read > enough {
            return None;
        }
        // No more than a tenth above what was read of the piece so far, or within what
        // was asked about.
        let close = |far: &f64| *far <= (1.1 * read + 1e-9).max(enough);
        let far = Some(foot.signed.abs() + reach).filter(close).or_else(|| {
            // Any parameters give a bound, and those the feet are in a good one.
            let all = match surface {
                Surface::Patch(patch) => patch.beside(foot.uv, foot.signed.abs() + 2.0 * reach),
                _ => None,
            }
            .or_else(|| {
                let near = surface.turns_near(o, reach, foot.signed, foot.normal);
                near.over
            })?;
            let row = piece
                .iter()
                .map(|c| std::array::from_fn(|i| if i < 3 { c[i] - o[i] * c[3] } else { c[3] }));
            let net = Net::of(&[row.collect()]);
            let (point, along) = net.whole(series::ORDER).in_space()?;
            let sheet = Sheet {
                point,
                along,
                order: series::ORDER,
            };
            beside_feet(&sheet, o, surface, foot.uv, all).filter(close)
        });
        match far {
            Some(far) => most = most.max(far),
            None => stack.extend(piece_halves(&piece)),
        }
    }
    None
}

/// The largest distance of a curve from the points of a spline or a turned
/// curve that are guessed as its feet, on the one piece that has the foot of
/// its middle. A guess past the end of the piece is taken back to the end.
fn beside_feet(sheet: &Sheet, o: V, surface: &Surface, uv: Uv, all: Part) -> Option<f64> {
    let turned;
    let (patch, domain) = match surface {
        Surface::Patch(patch) => (patch, patch.domain()),
        Surface::Revolution { curve, f, range } => {
            turned = turned_patch(curve, f, all)?;
            (&turned, [[f64::NEG_INFINITY, f64::INFINITY], *range])
        }
        _ => return None,
    };
    let pieces = Pieces::of(patch, all, uv, o)?;
    let read = read_piece(sheet, &pieces.net(pieces.own), pieces.start())?;
    let mut past = 0.0;
    for i in 0..2 {
        let (s, shift) = pieces.own[i];
        // The ends of the piece, no farther than the surface itself goes.
        let ends = [patch.knots[i][s], patch.knots[i][s + 1]].map(|t| t + shift);
        let closed = pieces.periods[i].is_some();
        let low = if closed {
            ends[0]
        } else {
            ends[0].max(domain[i][0])
        };
        let high = if closed {
            ends[1]
        } else {
            ends[1].min(domain[i][1])
        };
        let [first, last] = read.feet[i]
            .range()
            .map(|x| pieces.middle[i] + x * pieces.half[i]);
        past += (low - first).max(last - high).max(0.0) / pieces.half[i] * read.far[i];
    }
    // The way to the guess is square to the surface but for what the guess is
    // off by, and the way back to the end runs along it.
    let way = series::dot(&read.way, &read.way).range()[1].max(0.0);
    Some((way + past * (past + 2.0 * read.aside)).sqrt())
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
/// what the piece's own ends and middles reach. With it comes the one of those that
/// reaches farthest, in the surface's own frame.
fn piece_gap(points: &[Point], surface: &Surface) -> Option<(f64, V)> {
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
    let own = [x.clone(), y.clone(), z.clone(), w.clone()];
    let mut rows: Vec<Row> = match surface {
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
    // The piece itself is halved with them, last.
    let space = rows.len();
    rows.extend(own);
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
                let even = across.min(e.sqrt()) / (1.0 + slope * slope).sqrt();
                even.min(beside_line(&rows[2], &rows[space..], *slope))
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
    let reached = |rows: &[Row]| -> [(f64, V); 2] {
        [0, rows[0].len() - 1].map(|end| {
            let there: Vec<Row> = (rows.iter())
                .map(|row| vec![if end == 0 { row[0] } else { row[row.len() - 1] }])
                .collect();
            let w = there[space + 3][0];
            let at = std::array::from_fn(|i| there[space + i][0] / w);
            (
                Some(gap(&there)).filter(|x| x.is_finite()).unwrap_or(0.0),
                at,
            )
        })
    };
    let farther = |a: (f64, V), b: (f64, V)| if b.0 > a.0 { b } else { a };
    let [first, last] = reached(&rows);
    let mut seen = farther(first, last);
    let mut most = 0.0f64;
    let mut stack = vec![(rows, 0)];
    while let Some((rows, depth)) = stack.pop() {
        let bound = gap(&rows);
        if bound <= 1.1 * seen.0 + 1e-10 || bound <= most {
            most = most.max(bound);
            continue;
        }
        if depth == HALVINGS {
            most = most.max(bound);
            continue;
        }
        for half in halves(&rows) {
            seen = reached(&half).into_iter().fold(seen, farther);
            stack.push((half, depth + 1));
        }
    }
    most.is_finite().then_some((most, seen.1))
}

/// The largest distance of a piece from the straight line of a cone beside the end of
/// the piece that is farther from the axis, from above.
///
/// The cone's equation has no slope at its tip, so near it tells little of a distance.
/// The distance from a line is convex: no point of the piece is farther from it than the
/// farthest of its controls.
fn beside_line(radius: &Row, own: &[Row], slope: f64) -> f64 {
    let [x, y, w] = [0, 1, 3].map(|i| &own[i]);
    let across = |k: usize| x[k].hypot(y[k]) / w[k];
    let last = w.len() - 1;
    let end = if across(last) > across(0) { last } else { 0 };
    let q = x[end].hypot(y[end]);
    let way = if q > 0.0 {
        [x[end] / q, y[end] / q]
    } else {
        [1.0, 0.0]
    };
    let side = 1.0f64.copysign(radius[end]);
    (0..=last)
        .map(|k| {
            let out = x[k] * way[0] + y[k] * way[1] - side * radius[k];
            let aside = y[k] * way[0] - x[k] * way[1];
            aside.hypot(out / (1.0 + slope * slope).sqrt()) / w[k]
        })
        .fold(0.0, f64::max)
}

/// How far the last digits of a sum of products may be off, over the sizes of
/// what is multiplied.
const DIGITS: f64 = 1e-13;

/// What the distance of a part of one surface from another surface is, all over
/// the part.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Gap {
    /// The least and the greatest signed distance, from outside.
    pub range: [f64; 2],
    /// Whether the distance has no turning point on the part.
    pub even: bool,
    /// How much the slope at the middle changes the distance from there to a
    /// side of the part.
    pub slope: f64,
    /// The least and the greatest distance on each side of the part: where its
    /// second parameter is least and greatest, then its first.
    pub sides: [[f64; 2]; 4],
    /// The parameter to halve the part along: the one that bends the distance
    /// more. `None` where that is not told, and the longer way is as good.
    pub way: Option<usize>,
}

/// A part of a surface as series over the part: its points about an origin and
/// their two derivatives.
struct Sheet {
    point: Vector,
    along: [Vector; 2],
    order: usize,
}

/// The distance from one smooth piece of a surface over a part of another.
struct Height {
    /// The distance times a length that is never nothing, and the least and
    /// the greatest that length is.
    off: Series,
    unit: [f64; 2],
    /// The slopes of the distance along the part, times `normal`: any length.
    slope: [Series; 2],
    normal: f64,
    /// How far the distance and the slopes may be off these.
    aside: f64,
    lean: [f64; 2],
}
impl Height {
    /// The range of the distance itself.
    fn told(&self, [low, high]: [f64; 2]) -> [f64; 2] {
        let [least, most] = self.unit;
        [
            low / if low < 0.0 { least } else { most } - self.aside,
            high / if high > 0.0 { least } else { most } + self.aside,
        ]
    }
}

/// Bounds the distance of a part of a surface from another surface.
///
/// The part is written as polynomials in its two parameters. For a plane, a
/// cylinder, a cone, a sphere or a torus the distance of a point is a formula,
/// and the polynomials go into it. For a spline or a turned curve the
/// parameters of the nearest points are guessed as polynomials too, and the
/// guess is then measured: the way from the guessed point splits into a part
/// along the normal, which is the distance, and a part along the surface, which
/// moves the distance by no more than its square times the curvature
/// (Patrikalakis and Maekawa, "Shape Interrogation for Computer Aided Design
/// and Manufacturing", 2002, chapters 5 and 10). So surfaces that agree have a
/// distance that is told as small, on a part of any size over which both are
/// held closely by polynomials.
///
/// `o` is a point of the part, `uv` its foot on the other surface and `near`
/// what the other surface is within reach of the part. Polynomials of a low
/// `order` are quick to work out, and those of a high one hold the distance
/// closely over a larger part. `None` where the part is too large for any of
/// this to hold, or has a tip or a pole near it.
pub(crate) fn gap(
    over: &Surface,
    part: Part,
    o: V,
    other: &Surface,
    uv: Uv,
    near: &Near,
    order: usize,
) -> Option<Gap> {
    let sheet = sheet(over, part, o, order)?;
    let heights = match other {
        Surface::Patch(_) | Surface::Revolution { .. } => from_fitted(&sheet, o, other, uv, near)?,
        _ => vec![from_equation(&sheet, o, other)?],
    };
    // Along the way in which the distance grows fastest at the middle it grows
    // everywhere, on every piece.
    let steep = heights[0].slope.each_ref().map(Series::middle);
    let long = steep[0].hypot(steep[1]);
    let way = steep.map(|x| x / long);
    let grows = |height: &Height| {
        let along = height.slope[0].by(way[0]).plus(&height.slope[1].by(way[1]));
        let lean = way[0].abs() * height.lean[0] + way[1].abs() * height.lean[1];
        along.range()[0] > lean
    };
    let all = |own: &dyn Fn(&Height) -> [f64; 2]| {
        let none = [f64::INFINITY, f64::NEG_INFINITY];
        heights.iter().fold(none, |all, height| {
            let [low, high] = height.told(own(height));
            [all[0].min(low), all[1].max(high)]
        })
    };
    let range = all(&|height| height.off.range());
    if range.iter().any(|x| !x.is_finite()) {
        return None;
    }
    let first = &heights[0];
    let (bends, rest) = first.off.bends();
    let clear = rest + first.aside * first.unit[1] <= 0.5 * (bends[0] + bends[1]);
    Some(Gap {
        range,
        even: long > 0.0 && heights.iter().all(grows),
        slope: (0..2)
            .map(|i| steep[i].abs() / first.normal)
            .fold(0.0, f64::max),
        sides: std::array::from_fn(|k| {
            let end = if k % 2 == 0 { -1.0 } else { 1.0 };
            all(&|height| height.off.side(1 - k / 2, end))
        }),
        way: clear.then(|| usize::from(bends[1] > bends[0])),
    })
}

fn sheet(surface: &Surface, part: Part, o: V, order: usize) -> Option<Sheet> {
    let middle = part.map(|[a, b]| 0.5 * (a + b));
    let half = part.map(|[a, b]| 0.5 * (b - a));
    // From a frame's own coordinates.
    let placed = |f: &Frame, point: Vector, along: [Vector; 2]| {
        let vector = |l: &Vector| -> Vector {
            std::array::from_fn(|i| {
                l[0].by(f.x[i])
                    .plus(&l[1].by(f.y[i]))
                    .plus(&l[2].by(f.z[i]))
            })
        };
        let off = sub(f.o, o);
        let point = vector(&point);
        Sheet {
            point: std::array::from_fn(|i| point[i].plus(&Series::constant(off[i]))),
            along: along.each_ref().map(vector),
            order,
        }
    };
    // A profile turned about an axis: a point of it, across, aside and up, and
    // its derivative.
    let turned = |f: &Frame, own: Vector, steep: Vector| {
        let [s, c] = Series::turn(middle[0], half[0], 0, order);
        let round = |l: &Vector| -> Vector {
            [
                l[0].times(&c).less(&l[1].times(&s)),
                l[0].times(&s).plus(&l[1].times(&c)),
                l[2],
            ]
        };
        let point = round(&own);
        let first = [
            point[1].by(-half[0]),
            point[0].by(half[0]),
            Series::constant(0.0),
        ];
        placed(f, point, [first, round(&steep)])
    };
    let none = Series::constant(0.0);
    let up = Series::line(middle[1], [0.0, half[1]]);
    Some(match surface {
        Surface::Plane(f) => {
            let across = Series::line(middle[0], [half[0], 0.0]);
            let ways = half.map(Series::constant);
            let along = [[ways[0], none, none], [none, ways[1], none]];
            placed(f, [across, up, none], along)
        }
        Surface::Cylinder { f, r } => turned(
            f,
            [Series::constant(*r), none, up],
            [none, none, Series::constant(half[1])],
        ),
        Surface::Cone { f, r, slope } => {
            let radius = Series::line(r + slope * middle[1], [0.0, slope * half[1]]);
            let steep = [slope * half[1], 0.0, half[1]].map(Series::constant);
            turned(f, [radius, none, up], steep)
        }
        Surface::Sphere { f, .. } | Surface::Torus { f, .. } => {
            let (major, r) = match surface {
                Surface::Torus { major, minor, .. } => (*major, *minor),
                Surface::Sphere { r, .. } => (0.0, *r),
                _ => return None,
            };
            let [s, c] = Series::turn(middle[1], half[1], 1, order);
            let radius = c.by(r).plus(&Series::constant(major));
            let steep = [s.by(-r * half[1]), none, c.by(r * half[1])];
            turned(f, [radius, none, s.by(r)], steep)
        }
        Surface::Revolution { curve, f, .. } => {
            let mut all = pieces(curve, part[1])?;
            let piece = all.pop().filter(|_| all.is_empty())?;
            let row = piece.into_iter().map(|p| within(f, p)).collect();
            let (own, [_, steep]) = Net::of(&[row]).whole(order).in_space()?;
            turned(f, own, steep)
        }
        Surface::Patch(p) => {
            let spans = std::array::from_fn(|i| p.span_at(i, middle[i]));
            let (point, along) = Net::of(&moved(p.net4(spans, part), o))
                .whole(order)
                .in_space()?;
            Sheet {
                point,
                along,
                order,
            }
        }
    })
}

/// Control points about another origin.
fn moved(mut net: Vec<Vec<Point>>, o: V) -> Vec<Vec<Point>> {
    for c in net.iter_mut().flatten() {
        for i in 0..3 {
            c[i] -= o[i] * c[3];
        }
    }
    net
}

/// The distance from a surface that has a formula for it.
fn from_equation(sheet: &Sheet, o: V, surface: &Surface) -> Option<Height> {
    let f = match surface {
        Surface::Plane(f)
        | Surface::Cylinder { f, .. }
        | Surface::Cone { f, .. }
        | Surface::Sphere { f, .. }
        | Surface::Torus { f, .. } => f,
        Surface::Patch(_) | Surface::Revolution { .. } => return None,
    };
    let (point, along) = local(sheet, o, f);
    let [x, y, z] = &point;
    let far = series::long(&point);
    let flat = || x.times(x).plus(&y.times(y));
    // Half the slope of the square of the distance from the axis.
    let round = |d: &Vector| x.times(&d[0]).plus(&y.times(&d[1]));
    // The distance, its slopes, and how long the normal is that they are taken
    // with.
    let (off, slope, normal) = match surface {
        Surface::Plane(_) => (*z, along.each_ref().map(|d| d[2]), 1.0),
        Surface::Cylinder { r, .. } => (
            flat().root()?.less(&Series::constant(*r)),
            along.each_ref().map(round),
            far,
        ),
        Surface::Sphere { r, .. } => (
            flat().plus(&z.times(z)).root()?.less(&Series::constant(*r)),
            along.each_ref().map(|d| series::dot(&point, d)),
            far,
        ),
        Surface::Cone { r, slope, .. } => {
            let radius = z.by(*slope).plus(&Series::constant(*r));
            let [low, high] = radius.range();
            if low <= 0.0 && high >= 0.0 {
                return None;
            }
            // The half cone that the part is beside.
            let side = if low > 0.0 { 1.0 } else { -1.0 };
            let q = flat().root()?;
            let up = q.by(-side * slope);
            (
                q.less(&radius.by(side)).by(1.0 / slope.hypot(1.0)),
                along.each_ref().map(|d| round(d).plus(&up.times(&d[2]))),
                far * slope.hypot(1.0),
            )
        }
        Surface::Torus { major, minor, .. } => {
            let q = flat().root()?;
            let out = q.less(&Series::constant(*major));
            let up = q.times(z);
            (
                out.times(&out)
                    .plus(&z.times(z))
                    .root()?
                    .less(&Series::constant(*minor)),
                along
                    .each_ref()
                    .map(|d| out.times(&round(d)).plus(&up.times(&d[2]))),
                far * (out.size() + z.size()),
            )
        }
        Surface::Patch(_) | Surface::Revolution { .. } => return None,
    };
    Some(Height {
        off,
        unit: [1.0; 2],
        slope,
        normal,
        aside: 0.0,
        lean: along.each_ref().map(|d| DIGITS * normal * series::long(d)),
    })
}

/// A sheet in a frame's own coordinates.
fn local(sheet: &Sheet, o: V, f: &Frame) -> (Vector, [Vector; 2]) {
    let off = sub(o, f.o);
    let part = |v: &Vector| -> Vector {
        [f.x, f.y, f.z].map(|a| v[0].by(a[0]).plus(&v[1].by(a[1])).plus(&v[2].by(a[2])))
    };
    let (point, along) = (part(&sheet.point), sheet.along.each_ref().map(part));
    let shift = [f.x, f.y, f.z].map(|a| Series::constant(dot(off, a)));
    (std::array::from_fn(|i| point[i].plus(&shift[i])), along)
}

/// The distance from a spline surface or a turned curve near a part.
fn from_fitted(sheet: &Sheet, o: V, other: &Surface, uv: Uv, near: &Near) -> Option<Vec<Height>> {
    match other {
        Surface::Patch(patch) => from_patch(sheet, o, patch, uv, near.over?),
        Surface::Revolution { curve, f, .. } => {
            let all = near.over?;
            from_patch(sheet, o, &turned_patch(curve, f, all)?, uv, all)
        }
        _ => None,
    }
}

/// Whether a spline surface is within a length of another at the same parameters,
/// anywhere on the first: one carried on past its borders is there the surface it was
/// made from. Over a part that no knot of either goes through each is one polynomial,
/// and the controls of the two hold their difference. No where the second lacks
/// parameters that the first has.
pub(crate) fn agree(a: &Surface, b: &Surface, within: f64) -> bool {
    /// Parts to compare before the two are left to a search.
    const MOST: usize = 4096;
    let (Surface::Patch(p), Surface::Patch(q)) = (a, b) else {
        return false;
    };
    if p.degree != q.degree {
        return false;
    }
    let o = p.controls[0][0];
    let near = |a: Vec<Vec<Point>>, b: Vec<Vec<Point>>| {
        let gap = differ(&moved(a, o), &moved(b, o), [0.0; 2]);
        gap.is_some_and(|(gap, _)| gap <= within)
    };
    if p.knots == q.knots {
        return near(p.homogeneous(), q.homogeneous());
    }
    let (own, other) = (p.domain(), q.domain());
    if (0..2).any(|i| other[i][0] > own[i][0] || other[i][1] < own[i][1]) {
        return false;
    }
    let breaks: [Vec<f64>; 2] = std::array::from_fn(|i| {
        let knots = p.knots[i].iter().chain(&q.knots[i]).copied();
        let mut all: Vec<f64> = knots
            .filter(|k| (own[i][0]..=own[i][1]).contains(k))
            .collect();
        all.sort_by(f64::total_cmp);
        all.dedup_by(|a, b| a.total_cmp(b).is_eq());
        all
    });
    let [us, vs] = breaks.each_ref().map(|all| all.windows(2));
    us.len() * vs.len() <= MOST
        && us.into_iter().all(|u| {
            vs.clone().all(|v| {
                let part = [[u[0], u[1]], [v[0], v[1]]];
                let net = |p: &Patch| {
                    let middle = part.map(|[a, b]| 0.5 * (a + b));
                    p.net4(std::array::from_fn(|i| p.span_at(i, middle[i])), part)
                };
                near(net(p), net(q))
            })
        })
}

/// The orders to which the parameters of the nearest points are worked out, one
/// after the other. What they are off by counts by its square.
const FEET: [usize; 3] = [1, 2, 3];

/// A knot span of a spline, and how far it is moved on where the surface closes
/// and the parameters go past its end.
type Span = (usize, f64);

/// The polynomial pieces of a spline surface over some of its parameters.
struct Pieces<'a> {
    patch: &'a Patch,
    all: Part,
    middle: Uv,
    half: Uv,
    periods: [Option<f64>; 2],
    ways: [Vec<Span>; 2],
    /// The parameters of one foot, and the piece that has it.
    foot: Uv,
    own: [Span; 2],
    /// What the controls are taken from.
    o: V,
}
impl<'a> Pieces<'a> {
    fn of(patch: &'a Patch, all: Part, uv: Uv, o: V) -> Option<Self> {
        let middle = all.map(|[a, b]| 0.5 * (a + b));
        let periods = patch.periods();
        let ways = [0, 1].map(|i| patch.spans_over(i, all[i], periods[i]));
        if ways[0].len() * ways[1].len() > 64 {
            return None;
        }
        let foot: Uv = std::array::from_fn(|i| {
            periods[i].map_or(uv[i], |turn| {
                uv[i] + ((middle[i] - uv[i]) / turn).round() * turn
            })
        });
        let has = |i: usize| {
            let past = |(s, shift): &&Span| patch.knots[i][s + 1] + shift >= foot[i];
            ways[i].iter().find(past).or(ways[i].last()).copied()
        };
        Some(Self {
            own: [has(0)?, has(1)?],
            half: all.map(|[a, b]| 0.5 * (b - a)),
            patch,
            all,
            middle,
            periods,
            ways,
            foot,
            o,
        })
    }
    /// The controls of a piece over any parameters, inside its span or not.
    fn controls(&self, [a, b]: [Span; 2], part: Part) -> Vec<Vec<Point>> {
        let part = [part[0].map(|t| t - a.1), part[1].map(|t| t - b.1)];
        moved(self.patch.net4([a.0, b.0], part), self.o)
    }
    /// A piece over all the parameters.
    fn net(&self, piece: [Span; 2]) -> Net {
        Net::of(&self.controls(piece, self.all))
    }
    /// The foot over all the parameters, from -1 to 1.
    fn start(&self) -> Uv {
        std::array::from_fn(|i| (self.foot[i] - self.middle[i]) / self.half[i])
    }
}

/// The distance from a spline surface near a part.
///
/// The piece of the surface that has the foot of the part's middle gives it, as
/// if the piece went on past its knots. Where the feet of the part go over a
/// knot, the next piece is off the first by what the two differ over the
/// parameters the feet reach there, which is little beside a smooth joint. A
/// next piece that is not near the first gives the distance too, as if it had
/// the whole part, and what holds for both holds for the part.
fn from_patch(sheet: &Sheet, o: V, patch: &Patch, uv: Uv, all: Part) -> Option<Vec<Height>> {
    let pieces = Pieces::of(patch, all, uv, o)?;
    let (own, middle, half) = (pieces.own, pieces.middle, pieces.half);
    let net = pieces.net(own);
    // The part of a range that a piece has, over a width that keeps its digits.
    let within = |[a, b]: [(usize, f64); 2], range: Part| -> Option<(Part, [f64; 2])> {
        let mut part = range;
        for (i, (s, shift)) in [a, b].into_iter().enumerate() {
            let low = part[i][0].max(patch.knots[i][s] + shift);
            let high = part[i][1].min(patch.knots[i][s + 1] + shift);
            if low > high {
                return None;
            }
            let more = (0.5 * (2e-6 * half[i] - (high - low))).max(0.0);
            part[i] = [low - more, high + more];
        }
        Some((
            part,
            std::array::from_fn(|i| half[i] / (part[i][1] - part[i][0])),
        ))
    };
    let others = || {
        let [first, second] = &pieces.ways;
        let pairs = first.iter().flat_map(|a| second.iter().map(|b| [*a, *b]));
        pairs.filter(|pair| *pair != own)
    };
    // Everything of the surface near the part is one sheet: its derivatives
    // keep so close to one pair that any mean of them has a normal, so no two
    // places of it are one.
    let mut off = [0.0f64; 2];
    for pair in others() {
        if let Some((part, scale)) = within(pair, all) {
            let (_, along) = differ(
                &pieces.controls(own, part),
                &pieces.controls(pair, part),
                scale,
            )?;
            off = [off[0].max(along[0]), off[1].max(along[1])];
        }
    }
    let (_, along) = net.whole(sheet.order).in_space()?;
    let [u, v]: [(V, f64); 2] = std::array::from_fn(|i| {
        let spread = along[i].each_ref().map(Series::spread);
        (
            along[i].each_ref().map(Series::middle),
            norm(spread) + off[i],
        )
    });
    normal_cone(u, v)?;
    let main = read_piece(sheet, &net, pieces.start())?;
    let mut out = Vec::new();
    // The parameters the feet are at, from outside. At a crease the foot on the
    // piece beside it is past the knot by the height times the crease.
    let reached: Part = std::array::from_fn(|i| {
        let [low, end] = main.feet[i].range();
        let more = 1e-7 + (main.aside + main.high) / main.short[i];
        [low - more, end + more].map(|x| middle[i] + x.clamp(-1.0, 1.0) * half[i])
    });
    let mut slack = main.slack(main.bent(&net, [0.0; 2]), 0.0)?;
    for pair in others() {
        let Some((part, scale)) = within(pair, reached) else {
            continue;
        };
        let (place, along) = differ(
            &pieces.controls(own, part),
            &pieces.controls(pair, part),
            scale,
        )?;
        let lean = 2.0 * (along[0] / main.short[0] + along[1] / main.short[1]) / main.sine.sqrt();
        let next = pieces.net(pair);
        let shift = place + main.high * lean;
        // A knot that only parts the parameters, as those of the arcs of one
        // circle, parts nothing in space. So where the two are not close at the
        // same parameters, the next piece is read by itself.
        if shift > 1e-2 * CONTACT || lean > 0.1 {
            let near: Uv = std::array::from_fn(|i| main.feet[i].middle());
            let read = read_piece(sheet, &next, near)
                .and_then(|read| Some((read.slack(read.bent(&next, [0.0; 2]), 0.0)?, read)));
            if let Some((slack, read)) = read {
                out.push(read.height(sheet, slack));
                continue;
            }
        }
        if lean.is_nan() || lean > 0.5 {
            return None;
        }
        let other = main.slack(main.bent(&next, along), shift)?;
        slack.place = slack.place.max(other.place + shift);
        slack.lean = slack.lean.max(other.lean + lean);
    }
    out.insert(0, main.height(sheet, slack));
    Some(out)
}

/// A polynomial piece of a spline surface at guessed feet of a part.
struct Reading {
    feet: [Series; 2],
    /// The way from there to the part, and the normal, as long as the two
    /// derivatives make it.
    way: Vector,
    normal: Vector,
    unit: [f64; 2],
    /// The greatest and least lengths of the derivatives, and the least square
    /// of the sine of the angle between them.
    far: [f64; 2],
    short: [f64; 2],
    sine: f64,
    /// The least weight, how fast it changes, and how far the piece is from the
    /// origin.
    least: f64,
    turn: [f64; 2],
    reach: f64,
    /// The greatest height of the part, and how far along the surface the guess
    /// is off.
    high: f64,
    aside: f64,
}

/// Guesses the feet of a part on a piece, from the foot of its middle, and
/// reads the piece there.
fn read_piece(sheet: &Sheet, net: &Net, start: Uv) -> Option<Reading> {
    catallax_numbers::count_uncharged_work(24);
    let mut feet = start.map(Series::constant);
    for order in FEET.map(|order| order.min(sheet.order)) {
        let guess = feet.map(|x| x.settled().cut(order));
        let (q, steep) = net.at(&guess).in_space()?;
        let way = series::less(&sheet.point.map(|x| x.cut(order)), &q);
        let [u, v] = steep.each_ref().map(|d| d.each_ref().map(Series::middle));
        let (a, b, c) = (dot(u, u), dot(u, v), dot(v, v));
        let det = a * c - b * b;
        if det.is_nan() || det <= 1e-12 * a * c {
            return None;
        }
        let [e, g] = steep.each_ref().map(|d| series::dot(&way, d));
        feet[0] = guess[0].plus(&e.by(c / det)).less(&g.by(b / det));
        feet[1] = guess[1].plus(&g.by(a / det)).less(&e.by(b / det));
    }
    let feet = feet.map(|x| x.settled().to(sheet.order));
    let read = net.at(&feet);
    let (q, steep) = read.in_space()?;
    let way = series::less(&sheet.point, &q);
    let normal = series::cross(&steep[0], &steep[1]);
    let square = series::dot(&normal, &normal).range();
    let far = steep.each_ref().map(series::long);
    let short = steep
        .each_ref()
        .map(|d| norm(d.each_ref().map(Series::middle)) - norm(d.each_ref().map(Series::spread)));
    let sine = square[0] / (far[0] * far[0] * far[1] * far[1]);
    if [short[0], short[1], sine]
        .iter()
        .any(|x| x.is_nan() || *x <= 0.0)
    {
        return None;
    }
    let unit = square.map(f64::sqrt);
    let [e, g] = [0, 1].map(|i| series::dot(&way, &steep[i]).size() / short[i]);
    Some(Reading {
        unit,
        far,
        short,
        sine,
        least: read.point[3].range()[0],
        turn: std::array::from_fn(|i| read.along[i][3].size()),
        reach: series::long(&q),
        high: series::dot(&way, &normal).size() / unit[0],
        aside: (2.0 * (e * e + g * g) / sine).sqrt(),
        feet,
        way,
        normal,
    })
}

impl Reading {
    /// The most that a piece bends at the feet, where its derivatives are no
    /// more than `along` off those that were read.
    fn bent(&self, net: &Net, along: [f64; 2]) -> f64 {
        let far: [f64; 2] = std::array::from_fn(|i| self.far[i] + along[i]);
        let second = net.second(self.feet.each_ref().map(|x| x.size().max(1.0)));
        let bend =
            |k: usize, twice: f64| (second[k][0] + twice + self.reach * second[k][1]) / self.least;
        let (short, turn) = (self.short, self.turn);
        let bends = bend(0, 2.0 * far[0] * turn[0]) / (short[0] * short[0])
            + 2.0 * bend(1, far[0] * turn[1] + far[1] * turn[0]) / (short[0] * short[1])
            + bend(2, 2.0 * far[1] * turn[1]) / (short[1] * short[1]);
        2.0 * bends / self.sine
    }
    /// What the reading is off on a piece no more bent than `bent` and
    /// `shift` from this one. Within half the least radius of the surface the
    /// distance bends no more than twice as much as the surface does.
    fn slack(&self, bent: f64, shift: f64) -> Option<Slack> {
        let (high, aside) = (self.high + shift, self.aside + shift);
        ((high + aside) * bent <= 0.5).then_some(Slack {
            place: bent * aside * aside,
            lean: 2.0 * bent * aside,
        })
    }
    fn height(&self, sheet: &Sheet, slack: Slack) -> Height {
        let long = |d: &Vector| (slack.lean + DIGITS) * self.unit[1] * series::long(d);
        Height {
            off: series::dot(&self.way, &self.normal),
            unit: self.unit,
            slope: sheet.along.each_ref().map(|d| series::dot(d, &self.normal)),
            normal: self.unit[1],
            aside: slack.place,
            lean: sheet.along.each_ref().map(long),
        }
    }
}

/// How far a distance read at a guessed foot is off, and how far the normal
/// there leans from the one at the foot.
struct Slack {
    place: f64,
    lean: f64,
}

/// How far two pieces are from each other at the same parameters, and their
/// two derivatives, from their controls over the same part. `scale` turns a
/// derivative over the part into one over the parameters that are asked.
fn differ(a: &[Vec<Point>], b: &[Vec<Point>], scale: [f64; 2]) -> Option<(f64, [f64; 2])> {
    let long = |c: &Point| norm([c[0], c[1], c[2]]);
    let all = || a.iter().flatten().chain(b.iter().flatten());
    let least = all().map(|c| c[3]).fold(f64::INFINITY, f64::min);
    if least.is_nan() || least <= 0.0 {
        return None;
    }
    let far = all().map(|c| long(c) / c[3]).fold(0.0, f64::max);
    let off: Vec<Vec<Point>> = a
        .iter()
        .zip(b)
        .map(|(a, b)| {
            let pairs = a.iter().zip(b);
            pairs
                .map(|(a, b)| std::array::from_fn(|k| a[k] - b[k]))
                .collect()
        })
        .collect();
    let size = |net: &[Vec<Point>]| {
        net.iter().flatten().fold([0.0f64; 2], |most, c| {
            [most[0].max(long(c)), most[1].max(c[3].abs())]
        })
    };
    // The controls of the derivative along one of the parameters.
    let steps = |net: &[Vec<Point>], way: usize| -> Vec<Vec<Point>> {
        let (rows, columns) = (net.len(), net[0].len());
        let count = if way == 0 { rows - 1 } else { columns - 1 };
        let times = count as f64 * scale[way];
        let own = |i: usize, j: usize| {
            let (a, b) = (
                &net[i][j],
                if way == 0 {
                    &net[i + 1][j]
                } else {
                    &net[i][j + 1]
                },
            );
            std::array::from_fn(|k| times * (b[k] - a[k]))
        };
        let (rows, columns) = if way == 0 {
            (count, columns)
        } else {
            (rows, count)
        };
        (0..rows)
            .map(|i| (0..columns).map(|j| own(i, j)).collect())
            .collect()
    };
    let [place, weight] = size(&off);
    let place = (place + far * weight) / least;
    let along = [0, 1].map(|way| {
        let [own, turn] = size(&steps(&off, way));
        let [steep, heavy] = size(&steps(a, way));
        let steep = (steep + far * heavy) / least;
        (own + far * turn + place * heavy + steep * weight) / least
    });
    Some((place, along))
}

#[cfg(test)]
mod tests {
    use super::super::profile::Profile;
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
                kept: Default::default(),
            });
            let wall = Frame::new([3.0, 0.0, 1.0], [0.0, 1.0, 0.0], None).unwrap();
            let gap = whole_gap(&line, [0.0, 1.0], &Surface::Plane(wall)).unwrap();
            assert!((0.2 - 1e-12..0.2 + 1e-9).contains(&gap), "{at}: {gap}");
        }
    }

    /// The edge of a chamfer's cone that goes up to its tip, beside a cone moved along
    /// by a little, as in public part 00003612. No line is farther from the cone than its
    /// farther end, right up to the tip.
    #[test]
    fn a_line_up_to_the_tip_of_a_cone_is_bounded_closely() {
        for off in [0.0, 2.3245811e-5, 1e-3] {
            for back in [false, true] {
                let f = Frame::new([off, 0.0, 0.0], [0.0, 0.0, 1.0], None).unwrap();
                let cone = Surface::Cone {
                    f,
                    r: 2.0,
                    slope: -1.0,
                };
                let half = 0.5f64.sqrt();
                let (o, d) = if back {
                    ([0.0, 0.0, 2.0], [-half, 0.0, -half])
                } else {
                    ([-2.0, 0.0, 0.0], [half, 0.0, half])
                };
                let gap = whole_gap(&Curve::Line { o, d }, [0.0, 8f64.sqrt()], &cone).unwrap();
                let real = off * half;
                assert!(
                    (real - 1e-9..1.1 * real + 1e-9).contains(&gap),
                    "{off}: {gap}"
                );
            }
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

    /// A wavy bicubic wall over a square of 10, with one weight or many.
    fn wavy(lift: impl Fn(usize, usize) -> f64, rational: bool) -> Surface {
        let knots = vec![0.0, 0.0, 0.0, 0.0, 1.0, 2.0, 3.0, 3.0, 3.0, 3.0];
        let grid = |of: &dyn Fn(usize, usize) -> f64| -> Vec<Vec<f64>> {
            (0..6).map(|i| (0..6).map(|j| of(i, j)).collect()).collect()
        };
        let place = |i: usize, j: usize| [2.0 * i as f64, 2.0 * j as f64, lift(i, j)];
        Surface::Patch(Patch {
            degree: [3, 3],
            knots: [knots.clone(), knots],
            controls: (0..6)
                .map(|i| (0..6).map(|j| place(i, j)).collect())
                .collect(),
            weights: rational.then(|| grid(&|i, j| 1.0 + 0.1 * ((3 * i + 5 * j) % 7) as f64)),
            samples: Default::default(),
        })
    }

    /// Parts of every kind of surface against the surface itself, moved and
    /// tilted by nothing up to a hundredth. Every point of a part is as far off
    /// as the bound says, inside it and on its sides, and where the bound says
    /// that the distance grows one way it does. A part a tenth of the radius
    /// wide is known to lie in its own surface at once.
    #[test]
    fn every_point_of_a_part_is_within_the_bound() {
        use crate::tolerant::edit::geom::{Bounds, Map, along};
        let f = Frame::new([0.0; 3], [0.0, 0.0, 1.0], None).unwrap();
        let profile = Curve::Spline(Spline {
            degree: 3,
            knots: vec![0.0, 0.0, 0.0, 0.0, 1.0, 2.0, 2.0, 2.0, 2.0],
            controls: vec![
                [4.0, 0.0, 0.0],
                [5.0, 0.0, 1.0],
                [4.5, 0.0, 2.5],
                [5.5, 0.0, 4.0],
                [5.0, 0.0, 6.0],
            ],
            weights: None,
            kept: Default::default(),
        });
        let across = Frame::new([5.0, 0.0, 0.0], [0.0, 1.0, 0.0], None).unwrap();
        let turned = |curve: Curve, range| Surface::Revolution {
            curve: Profile::from(curve),
            f,
            range,
        };
        let wave = |i: usize, j: usize| 0.5 * libm::sin((3 * i + 2 * j) as f64);
        let kinds = [
            Surface::Cylinder { f, r: 5.0 },
            Surface::Cone {
                f,
                r: 5.0,
                slope: 0.4,
            },
            Surface::Sphere { f, r: 5.0 },
            Surface::Torus {
                f,
                major: 5.0,
                minor: 1.0,
            },
            turned(profile, [0.0, 2.0]),
            turned(Curve::circle(across, 1.0), [0.0, std::f64::consts::TAU]),
            wavy(wave, false),
            wavy(wave, true),
        ];
        let place = Bounds {
            low: [-9.0, -9.0, -3.0],
            high: [12.0, 12.0, 8.0],
        };
        for (k, base) in kinds.iter().enumerate() {
            for (n, off) in [0.0, 1e-6, 1e-4, 1e-2].into_iter().enumerate() {
                let (s, c) = libm::sincos(0.3 * off);
                let map = Map {
                    rows: [[1.0, 0.0, 0.0], [0.0, c, -s], [0.0, s, c]],
                    shift: [0.6 * off, -0.5 * off, 0.62 * off],
                };
                let (other, _) = map.surface(base);
                let parts = base.parts_in(&place);
                for i in 0..24 {
                    let whole = parts[(7 * i + 3 * n + k) % parts.len()];
                    let size = [0.1, 0.03, 0.004][i % 3];
                    let share = (0.37 * (i + 1) as f64).fract();
                    let part: Part = whole.map(|[low, high]| {
                        let half = 0.5 * size * (high - low).min(1.0);
                        let middle = low + half + share * (high - low - 2.0 * half);
                        [middle - half, middle + half]
                    });
                    let (o, reach, _) = base.hold(part);
                    let foot = other.foot(o, None);
                    let near = other.turns_near(o, reach, foot.signed, foot.normal);
                    let found = gap(base, part, o, &other, foot.uv, &near, series::ORDER);
                    let name = format!("kind {k}, off {off}, part {part:?}");
                    let Some(found) = found else {
                        assert!(size > 0.09, "{name}: not told");
                        continue;
                    };
                    let [low, high] = found.range;
                    assert!(n > 0 || high - low < 1e-6, "{name}: {low} to {high}");
                    let read = |u: f64, v: f64| {
                        let at = |i: usize, s: f64| part[i][0] + s * (part[i][1] - part[i][0]);
                        other.foot(base.point([at(0, u), at(1, v)]), None)
                    };
                    let mut slopes: Vec<[f64; 2]> = Vec::new();
                    for (u, v) in (0..=4).flat_map(|u| (0..=4).map(move |v| (u, v))) {
                        let (s, t) = (f64::from(u) / 4.0, f64::from(v) / 4.0);
                        let far = read(s, t);
                        if far.border {
                            continue;
                        }
                        let mut ranges = vec![found.range];
                        ranges.extend((v == 0).then_some(found.sides[0]));
                        ranges.extend((v == 4).then_some(found.sides[1]));
                        ranges.extend((u == 0).then_some(found.sides[2]));
                        ranges.extend((u == 4).then_some(found.sides[3]));
                        for [low, high] in ranges {
                            let within = far.signed >= low - 1e-11 && far.signed <= high + 1e-11;
                            assert!(within, "{name}: {} not in {low} to {high}", far.signed);
                        }
                        let uv = [0, 1].map(|i| {
                            let share = [s, t][i];
                            part[i][0] + share * (part[i][1] - part[i][0])
                        });
                        let (_, du, dv) = base.at(uv);
                        slopes.push([
                            dot(du, far.normal) * (part[0][1] - part[0][0]),
                            dot(dv, far.normal) * (part[1][1] - part[1][0]),
                        ]);
                    }
                    let first = slopes.get(slopes.len() / 2).copied().unwrap_or_default();
                    let one_way = |s: &[f64; 2]| s[0] * first[0] + s[1] * first[1] > 0.0;
                    assert!(!found.even || slopes.iter().all(one_way), "{name}");
                }
            }
        }
        // The bound of an edge against a spline or a turned wall, by the way.
        let rod = Surface::Cylinder { f, r: 5.0 };
        let line = Curve::Line {
            o: along(rod.point([0.3, 0.0]), f.z, 1.0),
            d: f.z,
        };
        let wall = turned(
            Curve::Line {
                o: [5.0, 0.0, 0.0],
                d: f.z,
            },
            [0.0, 6.0],
        );
        assert!(curve_gap(&line, [0.0, 3.0], &wall, 0.0, &mut 0).unwrap() < 1e-9);
    }
}
