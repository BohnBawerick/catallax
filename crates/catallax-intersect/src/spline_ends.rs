//! Meetings of two finite native B-splines that touch only at shared ends,
//! such as two splines that follow each other along a path.
//!
//! Each span's rational Bezier controls hold the span in their convex hull, as
//! the weights are positive. Pieces of the two curves whose control boxes are
//! strictly apart do not meet. A piece of each curve that ends at the same
//! exact point `q` meets the other only at `q` when a plane through `q`
//! has every other control of one piece strictly on one side and every other
//! control of the other strictly on the other: a convex combination of such
//! controls reaches the plane only with all its weight on `q`, at the end.
//! Pieces that pass neither test are halved, to a fixed depth. Anything else,
//! a crossing in a span's interior, an overlap or a cusp at the shared end,
//! returns None, so the caller's refusal stands.

use catallax_numbers::{Decider, Rational, Real, Refusal, Sign};
use catallax_shapes::{BSplineCurve, Curve, CurveId, GeomStore, Point3};

/// Halvings of each piece before the pair is left undecided.
const DEPTH: usize = 18;

type P = [Rational; 3];
type H = [Rational; 4];

#[derive(Clone)]
struct Piece {
    controls: Vec<H>,
    points: Vec<P>,
    /// The shared point each end of the piece lies on, if any.
    ends: [Option<usize>; 2],
}

impl Piece {
    fn new(controls: Vec<H>, shared: &[P]) -> Option<Self> {
        let mut points = Vec::with_capacity(controls.len());
        for h in &controls {
            if h[3].sign() != Sign::Positive {
                return None;
            }
            points.push(std::array::from_fn(|k| {
                h[k].checked_div(&h[3]).expect("positive weight")
            }));
        }
        let at = |p: &P| shared.iter().position(|q| q == p);
        let ends = [at(&points[0]), at(points.last().expect("a control"))];
        Some(Self {
            controls,
            points,
            ends,
        })
    }

    fn halves(&self, shared: &[P]) -> Option<[Self; 2]> {
        let half = Rational::from_ratio(1, 2).expect("a half");
        let n = self.controls.len() - 1;
        let mut row = self.controls.clone();
        let mut left = vec![row[0].clone()];
        let mut right = vec![row[n].clone()];
        for round in 1..=n {
            for j in 0..=n - round {
                row[j] = std::array::from_fn(|k| &(&row[j][k] + &row[j + 1][k]) * &half);
            }
            left.push(row[0].clone());
            right.push(row[n - round].clone());
        }
        right.reverse();
        let mut first = Self::new(left, shared)?;
        let mut second = Self::new(right, shared)?;
        // The halves keep the outer ends' shared points; the new inner ends
        // are interior points of the piece, even where they land on a shared
        // point.
        first.ends = [self.ends[0], None];
        second.ends = [None, self.ends[1]];
        Some([first, second])
    }
}

fn spans(
    curve: &BSplineCurve,
    shared: &[P],
    dec: &mut Decider,
) -> Result<Option<Vec<Piece>>, Refusal> {
    let mut out = Vec::new();
    let indices: Vec<usize> = curve.spans().map(|(span, _)| span).collect();
    let last = indices.len().saturating_sub(1);
    for (i, span) in indices.into_iter().enumerate() {
        let mut controls = Vec::new();
        for h in curve.span_bezier_controls(span, dec)? {
            let mut exact: H = std::array::from_fn(|_| Rational::zero());
            for (k, value) in h.iter().enumerate() {
                match value.as_rational() {
                    Some(r) => exact[k] = r,
                    None => return Ok(None),
                }
            }
            controls.push(exact);
        }
        let Some(mut piece) = Piece::new(controls, shared) else {
            return Ok(None);
        };
        // Only the curve's own ends count as shared ends.
        if i > 0 {
            piece.ends[0] = None;
        }
        if i < last {
            piece.ends[1] = None;
        }
        out.push(piece);
    }
    Ok(Some(out))
}

fn boxes_apart(a: &Piece, b: &Piece) -> bool {
    (0..3).any(|k| {
        let low = |p: &Piece| {
            p.points
                .iter()
                .map(|x| &x[k])
                .min()
                .expect("a control")
                .clone()
        };
        let high = |p: &Piece| {
            p.points
                .iter()
                .map(|x| &x[k])
                .max()
                .expect("a control")
                .clone()
        };
        high(a) < low(b) || high(b) < low(a)
    })
}

fn sub(a: &P, b: &P) -> P {
    std::array::from_fn(|k| &a[k] - &b[k])
}

fn dot(a: &P, b: &P) -> Rational {
    &(&(&a[0] * &b[0]) + &(&a[1] * &b[1])) + &(&a[2] * &b[2])
}

/// A positive rational near the length of `v`; any positive value keeps
/// the test below exact.
fn length(v: &P) -> Option<Rational> {
    let l = dot(v, v).to_f64_nearest().sqrt();
    if !(l.is_finite() && l > 0.0) {
        return None;
    }
    Rational::from_f64_exact(l)
}

/// The control next to the end of `piece` on shared point `q`, as a
/// direction from `q`.
fn leaving(piece: &Piece, q: usize) -> Option<P> {
    let n = piece.points.len() - 1;
    if piece.ends[0] == Some(q) {
        Some(sub(&piece.points[1], &piece.points[0]))
    } else if piece.ends[1] == Some(q) {
        Some(sub(&piece.points[n - 1], &piece.points[n]))
    } else {
        None
    }
}

/// Whether a plane through shared point `q` parts the two pieces.
fn parted(a: &Piece, b: &Piece, q: usize, shared: &[P]) -> bool {
    let (Some(da), Some(db)) = (leaving(a, q), leaving(b, q)) else {
        return false;
    };
    let (Some(la), Some(lb)) = (length(&da), length(&db)) else {
        return false;
    };
    // n = da |db| - db |da|: da . n > 0 and db . n < 0 unless the pieces
    // leave q in the same direction.
    let normal: P = std::array::from_fn(|k| &(&da[k] * &lb) - &(&db[k] * &la));
    let at = &shared[q];
    let strict = |piece: &Piece, side: Sign| {
        let n = piece.points.len() - 1;
        piece.points.iter().enumerate().all(|(i, p)| {
            let end = (i == 0 && piece.ends[0] == Some(q)) || (i == n && piece.ends[1] == Some(q));
            end || dot(&sub(p, at), &normal).sign() == side
        })
    };
    strict(a, Sign::Positive) && strict(b, Sign::Negative)
}

fn rational(point: &Point3) -> Option<P> {
    Some([
        point.x.as_rational()?,
        point.y.as_rational()?,
        point.z.as_rational()?,
    ])
}

/// The meetings of two finite native B-splines when they meet only at ends
/// they share, which are then returned. Other curve pairs, and spline pairs
/// this cannot decide, return None.
pub fn native_spline_end_meetings(
    geom: &GeomStore,
    a: CurveId,
    b: CurveId,
    dec: &mut Decider,
) -> Result<Option<Vec<Point3>>, Refusal> {
    let (Curve::BSpline(first), Curve::BSpline(second)) = (geom.curve(a), geom.curve(b)) else {
        return Ok(None);
    };
    let ends = |curve: &BSplineCurve| -> Option<[P; 2]> {
        Some([
            rational(curve.control(0))?,
            rational(curve.control(curve.control_count() - 1))?,
        ])
    };
    let (Some(ea), Some(eb)) = (ends(first), ends(second)) else {
        return Ok(None);
    };
    let mut shared: Vec<P> = Vec::new();
    for p in &ea {
        if eb.contains(p) && !shared.contains(p) {
            shared.push(p.clone());
        }
    }
    let (Some(pa), Some(pb)) = (spans(first, &shared, dec)?, spans(second, &shared, dec)?) else {
        return Ok(None);
    };
    let mut work: Vec<(Piece, Piece, usize)> = Vec::new();
    for x in &pa {
        for y in &pb {
            work.push((x.clone(), y.clone(), 0));
        }
    }
    while let Some((x, y, depth)) = work.pop() {
        dec.charge_work(x.points.len() as u64 + y.points.len() as u64)?;
        if boxes_apart(&x, &y) {
            continue;
        }
        let common = x
            .ends
            .iter()
            .flatten()
            .find(|q| y.ends.contains(&Some(**q)))
            .copied();
        if let Some(q) = common
            && parted(&x, &y, q, &shared)
        {
            continue;
        }
        if depth == DEPTH {
            return Ok(None);
        }
        let (Some(xs), Some(ys)) = (x.halves(&shared), y.halves(&shared)) else {
            return Ok(None);
        };
        for p in &xs {
            for r in &ys {
                work.push((p.clone(), r.clone(), depth + 1));
            }
        }
    }
    Ok(Some(
        shared
            .into_iter()
            .map(|[x, y, z]| {
                Point3::new(
                    Real::from_rational(x),
                    Real::from_rational(y),
                    Real::from_rational(z),
                )
            })
            .collect(),
    ))
}
