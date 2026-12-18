//! Where a chart's samples can be, in binary64: lower bounds on how far any
//! of them is from a point. A projection uses them to leave out what cannot
//! be nearest. See [`super::expression`]'s enclosures for why each bound
//! holds.

use super::expression::{Enclosing, Inside, Model};
use catallax_numbers::{Decider, Interval, Refusal};

/// A lower bound has to clear a residual by this factor before anything is
/// left out. A sample's residual is its rounded distance from the target plus
/// its enclosure's width, which is at least the true distance less a few
/// roundings; the factor is far past those.
pub(crate) const KEPT: f64 = 1.0 - 1.0 / (1u64 << 30) as f64;

fn point(value: f64) -> Interval {
    Interval::point(value).unwrap_or(Interval::entire())
}

fn magnitude(value: &Interval) -> f64 {
    value.lo().abs().max(value.hi().abs())
}

/// The least size of anything in `value`.
fn least(value: &Interval) -> f64 {
    if !value.is_finite() || value.contains_zero() {
        0.0
    } else {
        value.lo().abs().min(value.hi().abs())
    }
}

/// At least how far a point with these coordinates is from `target`. A
/// coordinate that is not known counts for nothing.
fn gap(coordinates: &[Interval; 3], target: [f64; 3]) -> f64 {
    let mut squares = point(0.0);
    for (coordinate, at) in coordinates.iter().zip(target) {
        squares = squares + point(least(&(*coordinate - point(at)))).square();
    }
    squares.sqrt().map_or(0.0, |root| root.lo().max(0.0))
}

/// A [`super::ParameterChart`] compiled for binary64 enclosures.
#[derive(Clone, Debug)]
pub(crate) struct EnclosingChart {
    pub(super) program: Enclosing,
    pub(super) dimension: usize,
    /// The chart's exact parameter limits, each between two doubles.
    pub(super) limits: [[Option<Interval>; 2]; 2],
    /// A parameter with no limit that moves the point along one fixed vector
    /// for each unit, and that vector.
    pub(super) ruling: Option<(usize, [Interval; 3])>,
    /// The three coordinates as models over the chart's whole domain, a
    /// ruled chart's with its ruled parameter at zero, and the parameters a
    /// piece of the domain can be halved along.
    pub(super) models: [Model; 3],
    pub(super) split: [bool; 2],
    /// The coordinates read exactly about the middle of the domain, where
    /// binary64 lost the expressions to cancellation.
    pub(super) local: Option<Local>,
}

/// A chart's three coordinates as models over its domain, from the
/// expressions read exactly as polynomials of local coordinates
/// ([`super::expression`]'s `spans`), with the middle and half-width of
/// each parameter they take. For a ruled chart they are the coordinates
/// where the ruled parameter is zero.
#[derive(Clone, Debug)]
pub(crate) struct Local {
    pub(super) models: [Model; 3],
    pub(super) middle: [Interval; 2],
    pub(super) half: [Interval; 2],
    /// Whether the polynomials take the parameter.
    pub(super) taken: [bool; 2],
}

/// What both intervals hold of one value: each holds it, so their overlap
/// does. Rounding can leave no overlap to speak of, and then either stands.
fn both(a: Interval, b: Interval) -> Interval {
    if !a.is_finite() {
        return b;
    }
    if !b.is_finite() {
        return a;
    }
    Interval::new(a.lo().max(b.lo()), a.hi().min(b.hi())).unwrap_or(a)
}

impl EnclosingChart {
    /// Work one sample's bound is charged: what a binary64 display sample is.
    pub(crate) fn work(&self) -> u64 {
        self.program.len().div_ceil(64) as u64
    }

    /// At least how far the enclosing sample at `parameters` is from
    /// `target`, whatever that sample's own rounding. The sample moves a
    /// parameter outside the chart's limits onto the nearer one, so a
    /// parameter that may be outside stands for both.
    pub(crate) fn floor_at(&self, parameters: [f64; 2], target: [f64; 3]) -> f64 {
        let mut boxes = [point(0.0); 2];
        for axis in 0..self.dimension.min(2) {
            let parameter = parameters[axis];
            let mut read = point(parameter);
            if let Some(low) = &self.limits[axis][0]
                && (parameter.is_nan() || low.hi() > parameter)
            {
                read = read.hull(low);
            }
            if let Some(high) = &self.limits[axis][1]
                && (parameter.is_nan() || parameter > high.lo())
            {
                read = read.hull(high);
            }
            boxes[axis] = read;
        }
        gap(&self.coordinates(&boxes), target)
    }

    /// The chart's point at `parameters`, which the caller keeps inside the
    /// chart's limits: an enclosure of each coordinate.
    pub(crate) fn point_at(&self, parameters: [f64; 2]) -> [Interval; 3] {
        self.coordinates(&parameters.map(point))
    }

    /// The coordinates over a box of parameters, from the chart's
    /// expressions and, where it has them, its span's own polynomials.
    fn coordinates(&self, boxes: &[Interval; 2]) -> [Interval; 3] {
        let mut values = self.program.over(&boxes[..self.dimension.min(2)]);
        if let Some(local) = &self.local {
            // The same point from the span's own polynomials, which binary64
            // can hold where the chart's expressions cancel past it.
            let inside = Interval::new(-1.0, 1.0).unwrap_or(Interval::entire());
            let at: [Interval; 2] = std::array::from_fn(|axis| {
                if local.taken[axis] {
                    both(
                        (boxes[axis] - local.middle[axis]) / local.half[axis],
                        inside,
                    )
                } else {
                    point(0.0)
                }
            });
            for (axis, value) in values.iter_mut().enumerate() {
                let mut placed = local.models[axis].at(&at);
                if let Some((ruled, vector)) = &self.ruling {
                    placed = placed + boxes[*ruled] * vector[axis];
                }
                *value = both(placed, *value);
            }
        }
        values
    }

    /// Where every sample of the chart can be.
    pub(crate) fn patch(&self) -> Patch {
        Patch {
            models: self.models,
            ranges: self.models.each_ref().map(Model::range),
            split: self.split,
            ruling: self.ruling.map(|(_, vector)| vector),
        }
    }
}

/// Where the samples of one chart can be: the chart's three coordinates as
/// models over its whole domain. A parameter with no limit is unknown, which
/// its sine and cosine survive. A ruled chart's models hold its point where
/// the ruled parameter is zero, and the point is that moved any distance
/// along the ruling.
#[derive(Clone, Debug)]
pub(crate) struct Patch {
    models: [Model; 3],
    /// The models' ranges over the whole domain, which every scan reads.
    ranges: [Interval; 3],
    /// The parameters a piece can be halved along.
    split: [bool; 2],
    ruling: Option<[Interval; 3]>,
}

impl Patch {
    /// At least how far every sample of the chart is from `target`.
    pub(crate) fn floor(&self, target: [f64; 3]) -> f64 {
        self.floor_from(&self.models, &self.ranges, target)
    }

    fn piece_floor(&self, models: &[Model; 3], target: [f64; 3]) -> f64 {
        self.floor_from(models, &models.each_ref().map(Model::range), target)
    }

    fn floor_from(&self, models: &[Model; 3], ranges: &[Interval; 3], target: [f64; 3]) -> f64 {
        match &self.ruling {
            None => gap(ranges, target),
            Some(vector) => ruled_gap(models, ranges, vector, target),
        }
    }

    /// The parameter a piece is halved along: the one that moves it most.
    fn halved(&self, models: &[Model; 3]) -> Option<usize> {
        let mut moved = [0.0f64; 2];
        for model in models {
            let slopes = model.slopes();
            for axis in 0..2 {
                moved[axis] += slopes[axis];
            }
        }
        let axis = usize::from(!self.split[0] || (self.split[1] && moved[1] > moved[0]));
        (self.split[axis] && moved[axis] > 0.0).then_some(axis)
    }

    /// Whether every sample of the chart is farther from `target` than
    /// `reach`. It halves the pieces that are not, nearest first, and gives
    /// up on a piece it has halved ten times or after 64 pieces: `false`
    /// says nothing was shown. One unit of work a piece.
    /// The caller already compared the whole chart's floor with `reach`.
    pub(crate) fn subdivision_clear_of(
        &self,
        target: [f64; 3],
        reach: f64,
        dec: &mut Decider,
    ) -> Result<bool, Refusal> {
        const HALVINGS: usize = 10;
        const PIECES: usize = 64;
        let mut pieces = vec![(self.models, 0)];
        let mut halved = 0;
        while let Some((models, depth)) = pieces.pop() {
            let Some(axis) = self.halved(&models) else {
                return Ok(false);
            };
            if depth == HALVINGS || halved == PIECES {
                return Ok(false);
            }
            halved += 1;
            dec.charge_work(1)?;
            let mut halves = Vec::with_capacity(2);
            for side in [-0.5, 0.5] {
                let (mut centre, mut half) = ([0.0; 2], [1.0; 2]);
                centre[axis] = side;
                half[axis] = 0.5;
                let inner = Inside::new(centre, half);
                let part = models.each_ref().map(|model| model.inside(&inner));
                let floor = self.piece_floor(&part, target);
                if floor * KEPT > reach {
                    continue;
                }
                halves.push((floor, part));
            }
            // The nearer half goes on last and comes off first.
            halves.sort_by(|a, b| b.0.total_cmp(&a.0));
            pieces.extend(halves.into_iter().map(|(_, part)| (part, depth + 1)));
        }
        Ok(true)
    }
}

/// At least how far `target` is from every point `p + w d`, with `p` in the
/// piece, `d` in `vector` and `w` any number.
///
/// Take a vector `n` square to the middle of `vector`. Then `n . d` is at
/// most a rounding, `e`. With `g` the least of `|n . (p - target)|` over the
/// piece and `m` the most of `|p - target|`, a point at `w` is at least
/// `(g - |w| e) / |n|` away, and at least `|w| |d| - m`. The larger of the
/// two is least where they cross, at `(g |d| - m e) / (|n| |d| + e)`.
fn ruled_gap(
    models: &[Model; 3],
    ranges: &[Interval; 3],
    vector: &[Interval; 3],
    target: [f64; 3],
) -> f64 {
    if ranges.iter().any(|range| !range.is_finite()) {
        return 0.0;
    }
    let mut far = point(0.0);
    let mut length = point(0.0);
    for axis in 0..3 {
        far = far + point(magnitude(&(ranges[axis] - point(target[axis])))).square();
        length = length + vector[axis].square();
    }
    let (Some(far), Some(length)) = (far.sqrt(), length.sqrt()) else {
        return 0.0;
    };
    let (far, length) = (point(far.hi()), point(length.lo()));
    let middle = vector.each_ref().map(Interval::mid);
    let mut floor = 0.0f64;
    // The middle of the vector crossed with each coordinate direction.
    for skipped in 0..3 {
        let (a, b) = ((skipped + 1) % 3, (skipped + 2) % 3);
        let normal = [point(middle[b]), point(-middle[a])];
        let across = models[a]
            .scaled(normal[0])
            .add(&models[b].scaled(normal[1]))
            .range()
            - (normal[0] * point(target[a]) + normal[1] * point(target[b]));
        let drift = point(magnitude(&(normal[0] * vector[a] + normal[1] * vector[b])));
        let Some(size) = (normal[0].square() + normal[1].square()).sqrt() else {
            continue;
        };
        let bound =
            (point(least(&across)) * length - far * drift) / (point(size.hi()) * length + drift);
        if bound.is_finite() {
            floor = floor.max(bound.lo());
        }
    }
    floor
}
