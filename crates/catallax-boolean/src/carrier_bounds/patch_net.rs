//! Control-net exclusions for rational patch supports.
//!
//! A rational Bezier patch with positive weights lies in the hull of its
//! control points, and so does each part it is cut into at the middle of a
//! parameter. A strict gap between such a hull and a point, a ray, a box, a
//! surface or another hull proves that they do not meet. Everything here runs
//! in hardware intervals rounded outward: it charges no work, makes no
//! decision and never claims a meeting. A net left unsettled at the last
//! depth is simply not excluded.

use super::{Box3, cross, excludes, point, vector};
use catallax_numbers::Interval;
use catallax_shapes::{Point3, RationalPatch, SplineSupport, Surface, Vector3};

/// Halvings tried against a point or a ray.
const POINT_DEPTH: u32 = 12;
/// Halvings tried against a box or an analytic surface.
const SURFACE_DEPTH: u32 = 4;
/// Halvings of each of two nets tried against one another.
const PAIR_DEPTH: u32 = 4;

/// The homogeneous controls (x w, y w, z w, w) of one Bezier span, with the
/// first parameter's index outermost.
#[derive(Clone)]
pub(crate) struct Net {
    controls: Vec<[Interval; 4]>,
    count: [usize; 2],
}

/// The quotient by a strictly positive interval, rounded outward.
fn over(value: Interval, weight: Interval) -> Option<Interval> {
    if weight.lo().is_nan() || weight.lo() <= 0.0 {
        return None;
    }
    let quotients = [
        value.lo() / weight.lo(),
        value.lo() / weight.hi(),
        value.hi() / weight.lo(),
        value.hi() / weight.hi(),
    ];
    let lo = quotients.iter().copied().fold(f64::INFINITY, f64::min);
    let hi = quotients.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    Interval::new(lo.next_down(), hi.next_up())
}

fn apart(a: &Box3, b: &Box3) -> bool {
    (0..3).any(|axis| a[axis].hi() < b[axis].lo() || b[axis].hi() < a[axis].lo())
}

impl Net {
    /// The net of a rational patch support of one span with finite controls
    /// and strictly positive weights.
    pub(crate) fn of(surface: &Surface) -> Option<Self> {
        let Surface::BSpline(SplineSupport::RationalPatch(patch)) = surface else {
            return None;
        };
        Self::of_patch(patch)
    }

    /// The nets of every chart of a rational atlas support, when each chart
    /// has one.
    pub(crate) fn of_atlas(surface: &Surface) -> Option<Vec<Self>> {
        let Surface::BSpline(SplineSupport::RationalAtlas(atlas)) = surface else {
            return None;
        };
        atlas
            .charts()
            .iter()
            .map(|chart| Self::of_patch(chart.patch()))
            .collect()
    }

    /// The nets that hold a support: a rational patch's, every chart's of an
    /// atlas, or a Bezier extrusion's one span, under the conditions of
    /// [`Net::of`].
    pub(crate) fn all_of(surface: &Surface) -> Option<Vec<Self>> {
        match surface {
            Surface::BSpline(SplineSupport::RationalPatch(patch)) => {
                Some(vec![Self::of_patch(patch)?])
            }
            Surface::BSpline(SplineSupport::RationalAtlas(_)) => Self::of_atlas(surface),
            Surface::BSpline(SplineSupport::BezierExtrusion(extrusion)) => {
                Some(vec![Self::of_carrier(extrusion.carrier())?])
            }
            _ => None,
        }
    }

    /// The net of one rational patch, such as a chart of an atlas, under the
    /// same conditions as [`Net::of`].
    pub(crate) fn of_patch(patch: &RationalPatch) -> Option<Self> {
        Self::of_carrier(patch.carrier())
    }

    /// The net of a one-span carrier with finite controls and strictly
    /// positive weights.
    fn of_carrier(carrier: &catallax_shapes::BSplineSurface) -> Option<Self> {
        let count = carrier.control_count();
        let degrees = carrier.degrees();
        if count[0] != degrees[0] + 1 || count[1] != degrees[1] + 1 {
            return None;
        }
        let controls: Vec<[Interval; 4]> = carrier
            .controls()
            .iter()
            .zip(carrier.weights())
            .map(|(control, weight)| {
                let weight = weight.approx();
                let [x, y, z] = point(control);
                [x * weight, y * weight, z * weight, weight]
            })
            .collect();
        controls
            .iter()
            .all(|control| control[3].lo() > 0.0 && control.iter().all(Interval::is_finite))
            .then_some(Self { controls, count })
    }

    /// The two parts at the middle of one parameter, by de Casteljau's
    /// averages.
    fn halves(&self, along_u: bool) -> [Self; 2] {
        let half = Interval::point(0.5).expect("finite");
        let [nu, nv] = self.count;
        let (lines, length) = if along_u { (nv, nu) } else { (nu, nv) };
        let mut low = self.controls.clone();
        let mut high = self.controls.clone();
        for line in 0..lines {
            let at = |i: usize| {
                if along_u {
                    i * nv + line
                } else {
                    line * nv + i
                }
            };
            let mut row: Vec<[Interval; 4]> = (0..length).map(|i| self.controls[at(i)]).collect();
            for level in 0..length {
                low[at(level)] = row[0];
                high[at(length - 1 - level)] = row[length - 1 - level];
                for i in 0..length - 1 - level {
                    row[i] = std::array::from_fn(|k| (row[i][k] + row[i + 1][k]) * half);
                }
            }
        }
        [low, high].map(|controls| Self {
            controls,
            count: self.count,
        })
    }

    /// The parts at the next depth; the parameters take turns.
    fn parts(&self, depth: u32) -> [Self; 2] {
        self.halves(depth.is_multiple_of(2))
    }

    /// The box of the control points, which holds the patch.
    fn bounds(&self) -> Option<Box3> {
        let mut result: Option<Box3> = None;
        for control in &self.controls {
            let next = [
                over(control[0], control[3])?,
                over(control[1], control[3])?,
                over(control[2], control[3])?,
            ];
            result = Some(match result {
                Some(old) => {
                    let mut joined = old;
                    for axis in 0..3 {
                        joined[axis] = Interval::new(
                            old[axis].lo().min(next[axis].lo()),
                            old[axis].hi().max(next[axis].hi()),
                        )?;
                    }
                    joined
                }
                None => next,
            });
        }
        result
    }

    /// A direction about square to the net, from its corner controls, for a
    /// plane that hugs it. Any direction is sound; this one is tight.
    fn facing(&self) -> Option<Box3> {
        let [nu, nv] = self.count;
        let corner = |index: usize| -> Option<[f64; 3]> {
            let control = &self.controls[index];
            let weight = control[3].mid();
            let at = [
                control[0].mid() / weight,
                control[1].mid() / weight,
                control[2].mid() / weight,
            ];
            at.iter().all(|x| x.is_finite()).then_some(at)
        };
        let (a, b, c, d) = (
            corner(0)?,
            corner(nu * nv - 1)?,
            corner((nu - 1) * nv)?,
            corner(nv - 1)?,
        );
        let (p, q): ([f64; 3], [f64; 3]) = (
            std::array::from_fn(|i| b[i] - a[i]),
            std::array::from_fn(|i| d[i] - c[i]),
        );
        let normal = [
            p[1] * q[2] - p[2] * q[1],
            p[2] * q[0] - p[0] * q[2],
            p[0] * q[1] - p[1] * q[0],
        ];
        let [x, y, z] = normal.map(Interval::point);
        Some([x?, y?, z?])
    }

    /// Whether every control lies strictly on one side of the plane through
    /// `through` with normal `normal`. The patch then does too: its points are
    /// positive combinations of the controls.
    fn beside(&self, through: &Box3, normal: &Box3) -> bool {
        let (mut above, mut below) = (true, true);
        for control in &self.controls {
            let offset = (control[0] - through[0] * control[3]) * normal[0]
                + (control[1] - through[1] * control[3]) * normal[1]
                + (control[2] - through[2] * control[3]) * normal[2];
            above &= offset.lo() > 0.0;
            below &= offset.hi() < 0.0;
        }
        above || below
    }
}

fn unit(axis: usize) -> Box3 {
    std::array::from_fn(|i| Interval::point(if i == axis { 1.0 } else { 0.0 }).expect("finite"))
}

/// Whether a point is proved off a rational patch support.
pub(crate) fn point_misses_patch(surface: &Surface, query: &Point3) -> bool {
    Net::of(surface).is_some_and(|net| net.misses_point(query))
        || Net::of_atlas(surface).is_some_and(|nets| nets.iter().all(|net| net.misses_point(query)))
}

/// Whether a point is proved off one rational patch, such as an atlas chart.
pub(crate) fn point_misses_chart(patch: &RationalPatch, query: &Point3) -> bool {
    Net::of_patch(patch).is_some_and(|net| net.misses_point(query))
}

impl Net {
    pub(crate) fn misses_point(&self, query: &Point3) -> bool {
        self.misses_box(&point(query))
    }

    /// Whether the patch is proved clear of every point of `target`.
    pub(crate) fn misses_box(&self, target: &Box3) -> bool {
        fn misses(net: &Net, target: &Box3, depth: u32) -> bool {
            (0..3).any(|axis| net.beside(target, &unit(axis)))
                || net
                    .facing()
                    .is_some_and(|normal| net.beside(target, &normal))
                || (depth > 0
                    && net
                        .parts(depth)
                        .iter()
                        .all(|part| misses(part, target, depth - 1)))
        }
        misses(self, target, POINT_DEPTH)
    }
}

/// Whether the ray from `origin` along `direction` is proved clear of a
/// rational patch support, of every chart of an atlas or of a Bezier
/// extrusion's patch: a net wholly to one side of a plane through the ray's
/// line, or wholly behind its origin, holds no point of the ray.
pub(crate) fn ray_misses_patch(surface: &Surface, origin: &Point3, direction: &Vector3) -> bool {
    fn clear(net: &Net, from: &Box3, along: &Box3, normals: &[Box3], depth: u32) -> bool {
        // The plane through the line that most nearly hugs the net: the
        // net's facing direction with its part along the line taken off.
        let hugging = net.facing().and_then(|facing| {
            let (a, f) = (along.map(|x| x.mid()), facing.map(|x| x.mid()));
            let scale =
                (0..3).map(|i| a[i] * f[i]).sum::<f64>() / (0..3).map(|i| a[i] * a[i]).sum::<f64>();
            let [x, y, z] = std::array::from_fn(|i| Interval::point(f[i] - scale * a[i]));
            Some(cross(cross(*along, [x?, y?, z?]), *along))
        });
        normals.iter().any(|normal| net.beside(from, normal))
            || hugging.is_some_and(|normal| net.beside(from, &normal))
            || net.controls.iter().all(|control| {
                ((control[0] - from[0] * control[3]) * along[0]
                    + (control[1] - from[1] * control[3]) * along[1]
                    + (control[2] - from[2] * control[3]) * along[2])
                    .hi()
                    < 0.0
            })
            || (depth > 0
                && net
                    .parts(depth)
                    .iter()
                    .all(|part| clear(part, from, along, normals, depth - 1)))
    }
    let Some(nets) = Net::all_of(surface) else {
        return false;
    };
    let along = vector(direction);
    // Planes through the line: its direction crossed with each axis.
    let normals: Vec<Box3> = (0..3)
        .map(|axis| cross(along, unit(axis)))
        .filter(|normal| normal.iter().any(|x| !x.contains_zero()))
        .collect();
    let from = point(origin);
    normals.len() >= 2
        && nets
            .iter()
            .all(|net| clear(net, &from, &along, &normals, POINT_DEPTH))
}

/// A parameter of a span as a fraction of its width, with an odd denominator
/// so that no halving puts it on a cell boundary.
pub(crate) type Fraction = (u64, u64);

/// Whether the half-open halving cell `index` at `depth` holds the fraction.
fn holds(index: u64, depth: u32, (numerator, denominator): Fraction) -> bool {
    let scaled = u128::from(numerator) << depth;
    let denominator = u128::from(denominator);
    u128::from(index) * denominator < scaled && scaled < (u128::from(index) + 1) * denominator
}

/// Whether the line through `origin` along `direction` is proved to meet a
/// rational patch support at exactly one point, crossing it there, given that
/// the patch point at the parameter fractions `target` lies on the line.
///
/// Every cell away from the target is proved clear of the line. On the cell
/// that holds the target, the two plane equations of the line have gradients
/// whose every pairing is independent, so the equations take each pair of
/// values at most once there and their one root is a crossing.
pub(crate) fn line_crosses_patch_once(
    surface: &Surface,
    origin: &Point3,
    direction: &Vector3,
    target: [Fraction; 2],
) -> bool {
    struct Line {
        from: Box3,
        normals: [Box3; 2],
        target: [Fraction; 2],
    }
    /// The hull of the differences of neighbouring values along one parameter.
    fn slope(values: &[Interval], [nu, nv]: [usize; 2], along_u: bool) -> Option<Interval> {
        let mut result: Option<Interval> = None;
        for i in 0..nu {
            for k in 0..nv {
                let next = if along_u { (i + 1, k) } else { (i, k + 1) };
                if next.0 >= nu || next.1 >= nv {
                    continue;
                }
                let step = values[next.0 * nv + next.1] - values[i * nv + k];
                result = Some(result.map_or(step, |old| old.hull(&step)));
            }
        }
        result
    }
    fn once(net: &Net, index: [u64; 2], halved: [u32; 2], line: &Line, depth: u32) -> bool {
        let offsets: [Vec<Interval>; 2] = line.normals.each_ref().map(|normal| {
            net.controls
                .iter()
                .map(|control| {
                    (control[0] - line.from[0] * control[3]) * normal[0]
                        + (control[1] - line.from[1] * control[3]) * normal[1]
                        + (control[2] - line.from[2] * control[3]) * normal[2]
                })
                .collect()
        });
        let here = (0..2).all(|axis| holds(index[axis], halved[axis], line.target[axis]));
        if here {
            let slopes = offsets.each_ref().map(|values| {
                [
                    slope(values, net.count, true),
                    slope(values, net.count, false),
                ]
            });
            if let [[Some(a), Some(b)], [Some(c), Some(d)]] = slopes
                && !(a * d - b * c).contains_zero()
            {
                return true;
            }
        } else if offsets.iter().any(|values| {
            values.iter().all(|value| value.lo() > 0.0)
                || values.iter().all(|value| value.hi() < 0.0)
        }) {
            return true;
        }
        if depth == 0 {
            return false;
        }
        let along_u = depth.is_multiple_of(2);
        let axis = usize::from(!along_u);
        net.halves(along_u).iter().enumerate().all(|(side, part)| {
            let (mut index, mut halved) = (index, halved);
            index[axis] = 2 * index[axis] + side as u64;
            halved[axis] += 1;
            once(part, index, halved, line, depth - 1)
        })
    }
    let Some(net) = Net::of(surface) else {
        return false;
    };
    let along = vector(direction);
    let mut normals = (0..3)
        .map(|axis| cross(along, unit(axis)))
        .filter(|normal| normal.iter().any(|x| !x.contains_zero()));
    let (Some(first), Some(second)) = (normals.next(), normals.next()) else {
        return false;
    };
    let line = Line {
        from: point(origin),
        normals: [first, second],
        target,
    };
    once(&net, [0, 0], [0, 0], &line, POINT_DEPTH)
}

/// The middle of a rational patch support's control box, for ranking only.
pub(crate) fn patch_centre(surface: &Surface) -> Option<[f64; 3]> {
    Some(Net::of(surface)?.bounds()?.map(|side| side.mid()))
}

/// Whether a box is proved clear of a rational patch support.
pub(super) fn box_misses_patch(bounds: &Box3, surface: &Surface) -> bool {
    fn clear(net: &Net, bounds: &Box3, depth: u32) -> bool {
        net.bounds().is_some_and(|own| apart(&own, bounds))
            || (depth > 0
                && net
                    .parts(depth)
                    .iter()
                    .all(|part| clear(part, bounds, depth - 1)))
    }
    Net::of(surface).is_some_and(|net| clear(&net, bounds, SURFACE_DEPTH))
}

/// Whether a rational patch support is proved clear of another support: an
/// analytic surface its control boxes exclude, or another patch whose control
/// boxes stand apart from its own.
#[cfg(test)]
fn patch_misses_surface(patch: &Surface, other: &Surface) -> bool {
    Net::of(patch).is_some_and(|net| net.misses_surface(other, Net::of(other).as_ref()))
}

impl Net {
    pub(crate) fn misses_surface(&self, other: &Surface, other_net: Option<&Net>) -> bool {
        fn clear(net: &Net, other: &Surface, depth: u32) -> bool {
            net.bounds().is_some_and(|own| excludes(&own, other))
                || (depth > 0
                    && net
                        .parts(depth)
                        .iter()
                        .all(|part| clear(part, other, depth - 1)))
        }
        fn nets_apart(a: &Net, b: &Net, depth: u32) -> bool {
            let (Some(first), Some(second)) = (a.bounds(), b.bounds()) else {
                return false;
            };
            apart(&first, &second)
                || (depth > 0
                    && a.parts(depth)
                        .iter()
                        .all(|a| b.parts(depth).iter().all(|b| nets_apart(a, b, depth - 1))))
        }
        match other_net {
            Some(other) => nets_apart(self, other, PAIR_DEPTH),
            None if matches!(other, Surface::BSpline(_)) => false,
            None => clear(self, other, SURFACE_DEPTH),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use catallax_numbers::{Decider, Rational, Real};
    use catallax_shapes::{BSplineSurface, RationalPatch};

    fn q(n: i64, d: i64) -> Real {
        Rational::from_ratio(n, d).unwrap().into()
    }

    /// An arc of a circular section turned about the z axis and raised.
    fn turned(dec: &mut Decider) -> RationalPatch {
        let turn = [
            (q(1, 1), q(0, 1), q(1, 1), q(0, 1)),
            (q(1, 1), q(3, 4), q(4, 5), q(1, 10)),
            (q(7, 25), q(24, 25), q(1, 1), q(1, 5)),
        ];
        let section = [
            (q(4, 1), q(0, 1), q(1, 1)),
            (q(4, 1), q(3, 4), q(4, 5)),
            (q(82, 25), q(24, 25), q(1, 1)),
        ];
        let mut controls = Vec::new();
        let mut weights = Vec::new();
        for (cosine, sine, along, rise) in &turn {
            for (radius, height, across) in &section {
                controls.push(Point3::new(radius * cosine, radius * sine, height + rise));
                weights.push(along * across);
            }
        }
        let knots = || [0, 0, 0, 1, 1, 1].map(Rational::from_i64).to_vec();
        let carrier =
            BSplineSurface::new([2, 2], [knots(), knots()], [3, 3], controls, weights, dec)
                .unwrap();
        RationalPatch::new(carrier, dec).unwrap()
    }

    #[test]
    fn nets_exclude_only_what_misses_the_patch() {
        let mut dec = Decider::default();
        let patch = turned(&mut dec);
        // The patch point at three sevenths and one third of its span.
        let on = patch.point_at(&[q(3, 7), q(1, 3)], &mut dec).unwrap();
        let surface = Surface::BSpline(patch.into());
        let lifted = |by: Real| Point3::new(on.x.clone(), on.y.clone(), &on.z + &by);
        assert!(!point_misses_patch(&surface, &on));
        assert!(point_misses_patch(&surface, &lifted(q(1, 100))));
        // A ray from above that passes through the patch point, and one beside it.
        let from = lifted(q(2, 1));
        let down = on.minus(&from);
        assert!(!ray_misses_patch(&surface, &from, &down));
        assert!(line_crosses_patch_once(
            &surface,
            &from,
            &down,
            [(3, 7), (1, 3)]
        ));
        let beside = Point3::new(&from.x + &q(3, 1), from.y.clone(), from.z.clone());
        assert!(ray_misses_patch(&surface, &beside, &down));
        // A ray that points away from the patch never reaches it.
        assert!(ray_misses_patch(
            &surface,
            &from,
            &down.scaled(&Real::from_i64(-1))
        ));
        // A far plane and a far copy are clear; the patch's own plane of
        // section is not.
        let far = Surface::Plane(catallax_shapes::Plane {
            origin: Point3::new(q(0, 1), q(0, 1), q(9, 1)),
            normal: Vector3::new(q(0, 1), q(0, 1), q(1, 1)),
            ref_dir: Vector3::new(q(1, 1), q(0, 1), q(0, 1)),
        });
        let through = Surface::Plane(catallax_shapes::Plane {
            origin: on.clone(),
            normal: Vector3::new(q(0, 1), q(0, 1), q(1, 1)),
            ref_dir: Vector3::new(q(1, 1), q(0, 1), q(0, 1)),
        });
        assert!(patch_misses_surface(&surface, &far));
        assert!(!patch_misses_surface(&surface, &through));
        assert!(!patch_misses_surface(&surface, &surface));
    }
}
