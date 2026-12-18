//! Meetings of two finite native B-splines that touch only at shared ends,
//! such as two splines that follow each other along a path, and of a spline
//! or a line with a patch swept along one direction that it touches only at
//! an end of the patch's base row, such as the section of one face of a
//! swept sheet against the next face.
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
//!
//! A patch swept along a direction `d` is the set of points `P(u) + s d`
//! for a base row `P` and `s` in `[0, 1]`. A point lies on it exactly when
//! its shadow along `d`, in the plane through the origin square to `d`,
//! lies on the shadow of `P` and its height along `d` is in range. Moving
//! every control along `d` into that plane keeps the hull property, so the
//! same proofs run on the shadows: a spline's against the base row's, and a
//! line's, a line in that plane, against the base row by the side of each
//! control.

use catallax_numbers::{Decider, Rational, Real, Refusal, Sign};
use catallax_shapes::{
    BSplineCurve, BSplineSurface, Curve, CurveId, GeomStore, Point3, SplineSupport, Surface,
    SurfaceId, Vector3,
};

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

/// Each span of `curve` as a piece, its controls moved along `flat` into
/// the plane through the origin square to it when given.
fn spans(
    curve: &BSplineCurve,
    shared: &[P],
    flat: Option<&P>,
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
            if let Some(along) = flat {
                exact = flattened(&exact, along);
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

fn cross(a: &P, b: &P) -> P {
    [
        &(&a[1] * &b[2]) - &(&a[2] * &b[1]),
        &(&a[2] * &b[0]) - &(&a[0] * &b[2]),
        &(&a[0] * &b[1]) - &(&a[1] * &b[0]),
    ]
}

/// The homogeneous point `h` moved along `along`, a nonzero vector, into
/// the plane through the origin square to it. The map is linear, so a span's
/// moved controls are the controls of its moved span.
fn flattened(h: &H, along: &P) -> H {
    let point: P = [h[0].clone(), h[1].clone(), h[2].clone()];
    let height = dot(&point, along)
        .checked_div(&dot(along, along))
        .expect("a nonzero direction");
    [
        &h[0] - &(&height * &along[0]),
        &h[1] - &(&height * &along[1]),
        &h[2] - &(&height * &along[2]),
        h[3].clone(),
    ]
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

/// Whether the pieces of one curve and of another meet only at shared
/// points where both end. `false` when that is not proved.
fn meet_only_at_shared(
    pa: &[Piece],
    pb: &[Piece],
    shared: &[P],
    dec: &mut Decider,
) -> Result<bool, Refusal> {
    let mut work: Vec<(Piece, Piece, usize)> = Vec::new();
    for x in pa {
        for y in pb {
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
            && parted(&x, &y, q, shared)
        {
            continue;
        }
        if depth == DEPTH {
            return Ok(false);
        }
        let (Some(xs), Some(ys)) = (x.halves(shared), y.halves(shared)) else {
            return Ok(false);
        };
        for p in &xs {
            for r in &ys {
                work.push((p.clone(), r.clone(), depth + 1));
            }
        }
    }
    Ok(true)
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
    let (Some(pa), Some(pb)) = (
        spans(first, &shared, None, dec)?,
        spans(second, &shared, None, dec)?,
    ) else {
        return Ok(None);
    };
    if !meet_only_at_shared(&pa, &pb, &shared, dec)? {
        return Ok(None);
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

fn rational_vector(vector: &Vector3) -> Option<P> {
    Some([
        vector.x.as_rational()?,
        vector.y.as_rational()?,
        vector.z.as_rational()?,
    ])
}

/// The first and last controls of a clamped spline, which are its ends.
fn ends(curve: &BSplineCurve) -> Option<[P; 2]> {
    Some([
        rational(curve.control(0))?,
        rational(curve.control(curve.control_count() - 1))?,
    ])
}

/// A patch swept along one direction: `P(u) + s along` for its base row
/// `P` and `s` in `[0, 1]`, the ruling parameter running over `ruling`.
struct Sweep {
    base: BSplineCurve,
    along: P,
    ruling: [Rational; 2],
    /// The parameter rectangles of the charts that make up the surface.
    charts: Vec<[[Rational; 2]; 2]>,
}

/// The sweep a spline surface is, when its source has two rows in its second
/// parameter, linear between them, the second the first moved by one
/// rational vector with the same weights.
fn sweep(surface: &Surface, dec: &mut Decider) -> Result<Option<Sweep>, Refusal> {
    let Surface::BSpline(support) = surface else {
        return Ok(None);
    };
    let (source, charts): (&BSplineSurface, Vec<[[Rational; 2]; 2]>) = match support {
        SplineSupport::RationalAtlas(atlas) => (
            atlas.source(),
            atlas
                .charts()
                .iter()
                .map(|chart| chart.patch().domain().clone())
                .collect(),
        ),
        SplineSupport::RationalPatch(patch) => (patch.carrier(), vec![patch.domain().clone()]),
        _ => return Ok(None),
    };
    let [degree, ruling_degree] = source.degrees();
    let [count, rows] = source.control_count();
    if ruling_degree != 1 || rows != 2 {
        return Ok(None);
    }
    let (controls, weights) = (source.controls(), source.weights());
    let mut along: Option<P> = None;
    for i in 0..count {
        dec.charge_work(1)?;
        let (Some(low), Some(high)) = (rational(&controls[2 * i]), rational(&controls[2 * i + 1]))
        else {
            return Ok(None);
        };
        let (Some(first), Some(second)) = (
            weights[2 * i].as_rational(),
            weights[2 * i + 1].as_rational(),
        ) else {
            return Ok(None);
        };
        let step = sub(&high, &low);
        if first != second || along.as_ref().is_some_and(|along| *along != step) {
            return Ok(None);
        }
        along = Some(step);
    }
    let Some(along) = along.filter(|along| along.iter().any(|k| !k.is_zero())) else {
        return Ok(None);
    };
    let [knots, ruling] = source.knots();
    let base = BSplineCurve::new(
        degree,
        knots.to_vec(),
        (0..count).map(|i| controls[2 * i].clone()).collect(),
        (0..count).map(|i| weights[2 * i].clone()).collect(),
        dec,
    )?;
    Ok(Some(Sweep {
        base,
        along,
        ruling: [ruling[0].clone(), ruling[ruling.len() - 1].clone()],
        charts,
    }))
}

impl Sweep {
    /// The parameters of the base row's two ends.
    fn end_parameters(&self) -> [Rational; 2] {
        let [lo, hi] = self.base.domain();
        [lo.clone(), hi.clone()]
    }

    /// `point`, which lies over the base row's end `end` at parameter `u`,
    /// when it lies on the patch: at a height along the direction in range,
    /// inside one of the charts.
    fn lifted(&self, point: &P, end: &P, u: &Rational) -> Option<P> {
        let height =
            dot(&sub(point, end), &self.along).checked_div(&dot(&self.along, &self.along))?;
        let back: P = std::array::from_fn(|k| &end[k] + &(&height * &self.along[k]));
        if back != *point || height.sign() == Sign::Negative || height > Rational::one() {
            return None;
        }
        let [lo, hi] = &self.ruling;
        let v = lo + &(&height * &(hi - lo));
        self.charts
            .iter()
            .any(|[us, vs]| &us[0] <= u && u <= &us[1] && vs[0] <= v && v <= vs[1])
            .then(|| point.clone())
    }
}

/// The meetings of a spline with a sweep, when the spline's shadow meets the
/// base row's only at ends they share there.
fn spline_meetings(
    curve: &BSplineCurve,
    sweep: &Sweep,
    dec: &mut Decider,
) -> Result<Option<Vec<P>>, Refusal> {
    let (Some(curve_ends), Some(base_ends)) = (ends(curve), ends(&sweep.base)) else {
        return Ok(None);
    };
    let shadow = |p: &P| -> P {
        let h = flattened(
            &[p[0].clone(), p[1].clone(), p[2].clone(), Rational::one()],
            &sweep.along,
        );
        [h[0].clone(), h[1].clone(), h[2].clone()]
    };
    let mut shared: Vec<P> = Vec::new();
    for end in &curve_ends {
        let at = shadow(end);
        if base_ends.iter().any(|base| shadow(base) == at) && !shared.contains(&at) {
            shared.push(at);
        }
    }
    let (Some(pa), Some(pb)) = (
        spans(curve, &shared, Some(&sweep.along), dec)?,
        spans(&sweep.base, &shared, Some(&sweep.along), dec)?,
    ) else {
        return Ok(None);
    };
    if !meet_only_at_shared(&pa, &pb, &shared, dec)? {
        return Ok(None);
    }
    let parameters = sweep.end_parameters();
    let mut points: Vec<P> = Vec::new();
    for end in &curve_ends {
        for (base, u) in base_ends.iter().zip(&parameters) {
            if shadow(base) == shadow(end)
                && let Some(point) = sweep.lifted(end, base, u)
                && !points.contains(&point)
            {
                points.push(point);
            }
        }
    }
    Ok(Some(points))
}

/// The meetings of the line through `origin` along `direction` with a
/// sweep, when the line's shadow meets the base row's only at its ends: no
/// two controls of a piece of the row lie strictly on opposite sides of the
/// plane through the line along the sweep, and a piece reaches that plane
/// only at a row end.
fn line_meetings(
    origin: &P,
    direction: &P,
    sweep: &Sweep,
    dec: &mut Decider,
) -> Result<Option<Vec<P>>, Refusal> {
    let normal = cross(direction, &sweep.along);
    if normal.iter().all(Rational::is_zero) {
        return Ok(None);
    }
    let side = |p: &P| dot(&sub(p, origin), &normal).sign();
    let Some(base_ends) = ends(&sweep.base) else {
        return Ok(None);
    };
    let mut shared: Vec<P> = Vec::new();
    for end in &base_ends {
        if side(end) == Sign::Zero && !shared.contains(end) {
            shared.push(end.clone());
        }
    }
    let Some(pieces) = spans(&sweep.base, &shared, None, dec)? else {
        return Ok(None);
    };
    let mut work: Vec<(Piece, usize)> = pieces.into_iter().map(|piece| (piece, 0)).collect();
    while let Some((piece, depth)) = work.pop() {
        dec.charge_work(piece.points.len() as u64)?;
        // Inside the piece every control has a positive weight, so the piece
        // keeps the side of its strict controls when none lies on the other
        // side. It reaches the plane only at an end control on it, which must
        // be a shared row end.
        let sides: Vec<Sign> = piece.points.iter().map(side).collect();
        let last = sides.len() - 1;
        let mut strict = sides.iter().filter(|s| **s != Sign::Zero);
        if let Some(first) = strict.next()
            && strict.all(|s| s == first)
            && (sides[0] != Sign::Zero || piece.ends[0].is_some())
            && (sides[last] != Sign::Zero || piece.ends[1].is_some())
        {
            continue;
        }
        if depth == DEPTH {
            return Ok(None);
        }
        let Some(halves) = piece.halves(&shared) else {
            return Ok(None);
        };
        for half in halves {
            work.push((half, depth + 1));
        }
    }
    // The point of the line over a row end on its plane: (origin - end) x
    // along + t (direction x along) = 0.
    let parameters = sweep.end_parameters();
    let mut points: Vec<P> = Vec::new();
    for (end, u) in base_ends.iter().zip(&parameters) {
        if side(end) != Sign::Zero {
            continue;
        }
        let Some(t) = dot(&cross(&sub(origin, end), &sweep.along), &normal)
            .checked_div(&dot(&normal, &normal))
        else {
            return Ok(None);
        };
        let point: P = std::array::from_fn(|k| &origin[k] - &(&t * &direction[k]));
        if let Some(point) = sweep.lifted(&point, end, u)
            && !points.contains(&point)
        {
            points.push(point);
        }
    }
    Ok(Some(points))
}

/// The meetings of a finite native B-spline or a line with a spline patch
/// swept along one direction, when the curve's shadow along that direction
/// meets the shadow of the patch's base row only at an end of that row,
/// such as the section of one face of a swept sheet against the next face
/// where the two share a ruling. Those points are returned. Other pairs,
/// and pairs this cannot decide, return None.
pub fn native_translation_meetings(
    geom: &GeomStore,
    curve: CurveId,
    surface: SurfaceId,
    dec: &mut Decider,
) -> Result<Option<Vec<Point3>>, Refusal> {
    let Some(sweep) = sweep(geom.surface(surface), dec)? else {
        return Ok(None);
    };
    let found = match geom.curve(curve) {
        Curve::BSpline(spline) => spline_meetings(spline, &sweep, dec)?,
        Curve::Line(line) => {
            let (Some(origin), Some(direction)) =
                (rational(&line.origin), rational_vector(&line.dir))
            else {
                return Ok(None);
            };
            line_meetings(&origin, &direction, &sweep, dec)?
        }
        _ => None,
    };
    Ok(found.map(|points| {
        points
            .into_iter()
            .map(|[x, y, z]| {
                Point3::new(
                    Real::from_rational(x),
                    Real::from_rational(y),
                    Real::from_rational(z),
                )
            })
            .collect()
    }))
}
