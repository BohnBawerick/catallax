//! The pieces of a finite loop and their enclosures at a working precision.
//!
//! A piece is one trim's edge between its own ends, evaluated from the
//! edge, in the trim's direction. A cell is part of a piece over a
//! parameter interval, or a bridge from one piece's own end to the next
//! piece's own start. Its control points enclose it: a segment lies in the
//! hull of its two ends, and a circular arc shorter than a quarter turn in
//! the hull of the three controls of its rational quadratic, whose weights
//! 1, cos(h), 1 are positive. A cell is named by its piece and interval
//! alone, so it can be rebuilt at any precision from the exact edge.

use super::*;

pub(super) type Box2 = [Ball; 2];

/// A trim's edge, with the exact data that rebuilds it.
#[derive(Clone, Copy)]
pub(super) enum Kind<'a> {
    Arc(&'a catallax_shapes::Circle),
    Line,
}

/// One trim of an eligible loop.
pub(super) struct Piece<'a> {
    pub(super) boundary: usize,
    pub(super) trim: usize,
    pub(super) kind: Kind<'a>,
    pub(super) edge: &'a NumericalEdge,
    /// The edge parameters at the trim's start and end.
    pub(super) span: [Rational; 2],
}

impl Piece<'_> {
    /// The intervals the piece starts as: arcs in four equal parts, each
    /// under a quarter turn because the whole arc is under one turn.
    pub(super) fn top(&self) -> Vec<[Rational; 2]> {
        let [a, b] = &self.span;
        match self.kind {
            Kind::Line => vec![[a.clone(), b.clone()]],
            Kind::Arc(_) => {
                let step = (b - a).mul_pow2(-2);
                (0..4)
                    .map(|i| {
                        let start = if i == 0 {
                            a.clone()
                        } else {
                            a + &(&step * &Rational::from_i64(i))
                        };
                        let end = if i == 3 {
                            b.clone()
                        } else {
                            a + &(&step * &Rational::from_i64(i + 1))
                        };
                        [start, end]
                    })
                    .collect()
            }
        }
    }
}

/// What a cell is part of.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub(super) enum Part {
    Piece(usize),
    /// From the own end of this piece to the own start of the next piece
    /// of its loop.
    Bridge(usize),
}

/// Part of a piece over an interval of its edge parameter, or a bridge.
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub(super) struct Cell {
    pub(super) part: Part,
    pub(super) span: [Rational; 2],
    /// Bisections below the top cell.
    pub(super) depth: u32,
}

impl Cell {
    pub(super) fn halves(&self) -> [Self; 2] {
        let [a, b] = &self.span;
        let mid = (a + b).mul_pow2(-1);
        [
            Self {
                part: self.part,
                span: [a.clone(), mid.clone()],
                depth: self.depth + 1,
            },
            Self {
                part: self.part,
                span: [mid, b.clone()],
                depth: self.depth + 1,
            },
        ]
    }
}

/// A piece's enclosed carrier at one working precision.
#[derive(Clone, Debug)]
pub(super) enum Frame {
    /// The projected circle `center + x cos(t) + y sin(t)`.
    Arc { center: Box2, x: Box2, y: Box2 },
    /// The projected line through the own ends at the piece's span ends.
    Line { start: Box2, end: Box2 },
}

/// Cosines and sines of a step's arc parameters, each enclosed once.
#[derive(Default)]
pub(super) struct Angles(BTreeMap<Rational, [Ball; 2]>);

impl Angles {
    pub(super) fn of(&mut self, t: &Rational, bits: u32) -> [Ball; 2] {
        self.0
            .entry(t.clone())
            .or_insert_with(|| {
                let angle = Ball::from_rational(t, bits);
                [angle.cos(), angle.sin()]
            })
            .clone()
    }
}

impl Frame {
    /// The point at edge parameter `t` of `piece`.
    pub(super) fn at(
        &self,
        piece: &Piece<'_>,
        t: &Rational,
        bits: u32,
        angles: &mut Angles,
    ) -> Box2 {
        match self {
            Self::Arc { center, x, y } => {
                let [cos, sin] = angles.of(t, bits);
                std::array::from_fn(|i| &center[i] + &(&(&x[i] * &cos) + &(&y[i] * &sin)))
            }
            Self::Line { start, end } => {
                let [a, b] = &piece.span;
                if t == a {
                    return start.clone();
                }
                if t == b {
                    return end.clone();
                }
                let share = Ball::from_rational(&((t - a) / (b - a)), bits);
                std::array::from_fn(|i| &start[i] + &(&(&end[i] - &start[i]) * &share))
            }
        }
    }

    /// The controls of `piece` over `span`: its two ends for a line, and
    /// for an arc its ends with the meeting point of their tangents between
    /// them, whose weight is the cosine of half the span.
    ///
    /// The middle control is where the tangents at the ends meet:
    /// `tan(h)` along the start's tangent `-X sin(t) + Y cos(t)`, for the
    /// half span `h`, so only the ends' angles are enclosed.
    pub(super) fn controls(
        &self,
        piece: &Piece<'_>,
        [a, b]: &[Rational; 2],
        bits: u32,
        angles: &mut Angles,
    ) -> Controls {
        let start = self.at(piece, a, bits, angles);
        let end = self.at(piece, b, bits, angles);
        let Self::Arc { x, y, .. } = self else {
            return Controls::new(vec![start, end], None);
        };
        let [weight, sine] = angles.of(&(b - a).mul_pow2(-1), bits);
        let tan = sine
            .checked_div(&weight)
            .expect("a cell is shorter than a quarter turn");
        let [cos, sin] = angles.of(a, bits);
        let tangents = std::array::from_fn(|i| {
            let along = &(&y[i] * &cos) - &(&x[i] * &sin);
            &start[i] + &(&tan * &along)
        });
        Controls::new(vec![start, tangents, end], Some(weight))
    }
}

/// A cell's controls, their box and, for an arc, the middle weight.
#[derive(Clone, Debug)]
pub(super) struct Controls {
    pub(super) points: Vec<Box2>,
    pub(super) bounds: Bounds,
    pub(super) weight: Option<Ball>,
}

impl Controls {
    /// A straight cell's controls: its two ends.
    pub(super) fn segment(points: Vec<Box2>) -> Self {
        Self::new(points, None)
    }

    fn new(points: Vec<Box2>, weight: Option<Ball>) -> Self {
        let bounds = Bounds::of(&points);
        Self {
            points,
            bounds,
            weight,
        }
    }

    /// The controls of the two halves, without evaluating the carrier: a
    /// segment at its midpoint, and a rational quadratic by de Casteljau.
    /// With weights `1, w, 1` the halves have middle controls
    /// `(P0 + w P1)/(1 + w)` and `(w P1 + P2)/(1 + w)`, meet at the mean of
    /// those two, and have middle weight `sqrt((1 + w)/2)`: the cosine of
    /// half the half span.
    pub(super) fn halves(&self) -> [Self; 2] {
        let p = &self.points;
        let bits = p[0][0].precision();
        let half = Ball::from_rational(&Rational::one().mul_pow2(-1), bits);
        let mean =
            |a: &Box2, b: &Box2| -> Box2 { std::array::from_fn(|i| &(&a[i] + &b[i]) * &half) };
        let Some(w) = &self.weight else {
            let middle = mean(&p[0], &p[1]);
            return [
                Self::new(vec![p[0].clone(), middle.clone()], None),
                Self::new(vec![middle, p[1].clone()], None),
            ];
        };
        let one = Ball::from_rational(&Rational::one(), bits);
        let sum = &one + w;
        let pull = |a: &Box2| -> Box2 {
            std::array::from_fn(|i| {
                (&a[i] + &(w * &p[1][i]))
                    .checked_div(&sum)
                    .expect("a positive weight")
            })
        };
        let (left, right) = (pull(&p[0]), pull(&p[2]));
        let middle = mean(&left, &right);
        let weight = (&sum * &half).sqrt().expect("a positive weight");
        [
            Self::new(
                vec![p[0].clone(), left, middle.clone()],
                Some(weight.clone()),
            ),
            Self::new(vec![middle, right, p[2].clone()], Some(weight)),
        ]
    }
}

/// The axis-aligned box of some controls, as exact bounds.
#[derive(Clone, Debug)]
pub(super) struct Bounds {
    pub(super) lo: [Rational; 2],
    pub(super) hi: [Rational; 2],
}

impl Bounds {
    pub(super) fn of(points: &[Box2]) -> Self {
        let lo = std::array::from_fn(|i| {
            points
                .iter()
                .map(|p| p[i].lo())
                .min()
                .expect("a cell has controls")
        });
        let hi = std::array::from_fn(|i| {
            points
                .iter()
                .map(|p| p[i].hi())
                .max()
                .expect("a cell has controls")
        });
        Self { lo, hi }
    }

    pub(super) fn meets(&self, other: &Self) -> bool {
        (0..2).all(|i| self.lo[i] <= other.hi[i] && other.lo[i] <= self.hi[i])
    }

    /// The larger side, to choose which of two cells to bisect.
    pub(super) fn size(&self) -> Rational {
        (0..2)
            .map(|i| &self.hi[i] - &self.lo[i])
            .max()
            .expect("two axes")
    }
}
