//! Tolerance rules T0 to T7 of roadmap item 3.0A (decision Q7, section 4.3
//! of the Checkpoint 2 decisions), and rule T8, which the editing engine added
//! on 2 January 2027.
//!
//! The rules that are in force. The decisions also asked for warnings at 1 km, at
//! d/5 and at ten times an input's tolerance; nothing read them, and they are gone.
//!
//! | Rule | Content |
//! |---|---|
//! | T0 | Exact entities store no tolerance and have no size limit |
//! | T1 | Floor for f64 geometry: eps(R) = max(1e-7 mm, 1e-11 x R), R the coordinate size in the frame the operation runs in. Operations run in local frames reached by exact rational transforms |
//! | T2 | Own fitted geometry: fit to max(1e-6 mm, 10 x eps), tightened to L/100 near small features; cap max(1e-5 mm, 100 x eps) |
//! | T3 | Imports: measure every entity; the file's declared value is only a hint. Automatic cap 0.01 mm for edges and faces, 0.02 mm for vertices. Above that, refit first, then the user may opt in up to 0.1 mm |
//! | T4 | Margin: 1.1 x (measured gap + measurement error), applied only to fresh measurements, never stacked |
//! | T5 | Pair rule: for two entities that share no topology, error if t_a + t_b > d/2 |
//! | T6 | Short edges and slivers are invalid only through T5 |
//! | T7 | After each operation: refit the 2D copy, measure again, lower where possible. |
//! | T8 | Along a curve: a distance t across is `2t / (a + sqrt(a² + 2κt))` along, a the sine of the crossing and κ how fast the two bend from each other. Two places on one curve nearer than that are one place. An edge that an operation makes and that is no longer than that length at its two ends together is no edge. The rule binds what an operation makes, not what a file brought |
//!
//! "The cap that applies is always the smaller of the class cap and the
//! local term." The class cap is the body's limit,
//! [`NumericalOptions::tolerance_mm`](super::NumericalOptions); the local
//! term is rule T5, which refuses a pair whose tolerances add up to more than
//! half their distance. This module holds the numbers and the checks that
//! read them. The milestone note `docs/archive/milestones/3.0A-tolerance-rules.md`
//! says where each rule acts.

use catallax_numbers::{Ball, Decider, Rational, Refusal};
use catallax_shapes::Curve;

use super::gap;
use crate::{BodyId, Model};

fn mm(numerator: i64, denominator: i64) -> Rational {
    Rational::from_ratio(numerator, denominator).expect("nonzero")
}

// ---------------------------------------------------------------- T0 and T1

/// Rule T1's fixed part: 1e-7 mm.
/// Source: rule T1 of the Checkpoint 2 decisions, section 4.3.
pub fn floor_minimum_mm() -> Rational {
    mm(1, 10_000_000)
}

/// Rule T1's share of the coordinate size: 1e-11.
/// Source: rule T1 of the Checkpoint 2 decisions, section 4.3 (Parasolid's
/// resolution-to-size-box ratio, `tolerance-scenarios.md`, section 1).
pub fn floor_ratio() -> Rational {
    mm(1, 100_000_000_000)
}

/// Rule T1: `eps(R) = max(1e-7 mm, 1e-11 x R)`, the floor for binary64
/// geometry whose coordinates are `R` millimetres in size in the frame its
/// operation runs in. Rule T0: an exact entity stores no tolerance, so this
/// floor applies to binary64 entities only.
pub fn floor_mm(coordinate_size_mm: &Rational) -> Rational {
    (floor_ratio() * coordinate_size_mm.abs()).max(floor_minimum_mm())
}

/// The frame rule T1 measures a body in: centred on the middle of the box of
/// its vertices and edge controls, reached by an exact rational shift.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct BodyFrame {
    /// The exact centre of the box, in millimetres.
    pub centre: [Rational; 3],
    /// `R`: the largest coordinate size in that frame, in millimetres.
    pub coordinate_size_mm: Rational,
}

/// The box of what a body is made of.
#[derive(Default)]
struct Extent(Option<[[Rational; 3]; 2]>);

impl Extent {
    /// Takes in every point within `reach` of `point` along each axis.
    fn take(&mut self, point: &[Rational; 3], reach: &Rational) {
        let low = point.each_ref().map(|c| c - reach);
        let high = point.each_ref().map(|c| c + reach);
        self.0 = Some(match self.0.take() {
            None => [low, high],
            Some([a, b]) => [
                std::array::from_fn(|i| a[i].clone().min(low[i].clone())),
                std::array::from_fn(|i| b[i].clone().max(high[i].clone())),
            ],
        });
    }

    fn frame(self) -> BodyFrame {
        let zero = Rational::zero;
        let Some([low, high]) = self.0 else {
            return BodyFrame {
                centre: [zero(), zero(), zero()],
                coordinate_size_mm: zero(),
            };
        };
        let half = mm(1, 2);
        let extent_mm = (0..3)
            .map(|i| &high[i] - &low[i])
            .fold(zero(), Rational::max);
        BodyFrame {
            centre: std::array::from_fn(|i| (&low[i] + &high[i]) * half.clone()),
            coordinate_size_mm: extent_mm * half,
        }
    }
}

impl BodyFrame {
    /// The frame of a body of the model, by the same points. A line without a
    /// range lies between its vertices.
    pub fn of_body(model: &Model, body: BodyId, dec: &mut Decider) -> Result<Self, Refusal> {
        let mut extent = Extent::default();
        let zero = Rational::zero();
        for vertex in model.vertices_of_body(body) {
            dec.charge_work(1)?;
            let at = super::vertex_box(model, vertex, dec)?;
            extent.take(&at.each_ref().map(Ball::lo), &zero);
            extent.take(&at.each_ref().map(Ball::hi), &zero);
        }
        for edge in model.edges_of_body(body) {
            let curve = model.geom().curve(model.edge(edge).curve);
            let range = match (model.edge_range(edge), curve) {
                (Some(range), _) => range.each_ref(),
                (None, Curve::Line(_)) => continue,
                // The others are held whole.
                (None, _) => [&zero, &zero],
            };
            for (point, reach) in gap::defining_points(curve, range, dec)? {
                dec.charge_work(1)?;
                extent.take(&point, &reach);
            }
        }
        Ok(extent.frame())
    }

    /// The frame of a set of exact points, such as an exact model's vertices.
    pub fn of_points(points: &[[Rational; 3]]) -> Self {
        let mut extent = Extent::default();
        for point in points {
            extent.take(point, &Rational::zero());
        }
        extent.frame()
    }

    /// Rule T1's floor in this frame.
    pub fn floor_mm(&self) -> Rational {
        floor_mm(&self.coordinate_size_mm)
    }
}

// ---------------------------------------------------------------------- T2

/// The fit target and cap of rule T2 for own fitted geometry.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct FittedTolerance {
    /// What a fitter aims at, in millimetres.
    pub target_mm: Rational,
    /// The largest tolerance an entity may store, in millimetres: the class
    /// cap a producer states as its body's limit.
    pub cap_mm: Rational,
}

/// Rule T2's fixed part of the fit target: 1e-6 mm.
/// Source: rule T2 of the Checkpoint 2 decisions, section 4.3.
pub fn fitted_target_minimum_mm() -> Rational {
    mm(1, 1_000_000)
}

/// Rule T2's fixed part of the cap: 1e-5 mm.
/// Source: rule T2 of the Checkpoint 2 decisions, section 4.3.
pub fn fitted_cap_minimum_mm() -> Rational {
    mm(1, 100_000)
}

/// Rule T2's multiple of the floor in the fit target, 10, and in the cap,
/// 100. Source: rule T2 of the Checkpoint 2 decisions, section 4.3.
const TARGET_FLOORS: i64 = 10;
/// See [`TARGET_FLOORS`].
const CAP_FLOORS: i64 = 100;
/// Rule T2's share of a small feature's size: the target is tightened to
/// `L/100`. Source: rule T2 of the Checkpoint 2 decisions, section 4.3.
const FEATURE_SHARE: i64 = 100;

/// Rule T2 for a floor `eps` (rule T1) and, where the producer knows one, the
/// size `L` of the smallest feature near what it fits.
///
/// The target is `max(1e-6 mm, 10 x eps)`, tightened to `L/100`. The
/// tightening never goes under `eps`, which rule T1 makes the floor of every
/// binary64 entity. The cap is `max(1e-5 mm, 100 x eps)`; a small feature
/// does not lower it, because rule T5 is the local term the cap is compared
/// with.
pub fn own_fitted(eps: &Rational, small_feature_mm: Option<&Rational>) -> FittedTolerance {
    let mut target_mm = fitted_target_minimum_mm().max(eps * &Rational::from_i64(TARGET_FLOORS));
    if let Some(size) = small_feature_mm {
        let tightened = size / &Rational::from_i64(FEATURE_SHARE);
        target_mm = target_mm.min(tightened).max(eps.clone());
    }
    FittedTolerance {
        target_mm,
        cap_mm: fitted_cap_minimum_mm().max(eps * &Rational::from_i64(CAP_FLOORS)),
    }
}

/// The distance under which a feature tightens rule T2's target: a feature
/// of size `L` tightens it only when `L/100` is under the untightened target.
pub fn fitted_feature_reach_mm(eps: &Rational) -> Rational {
    own_fitted(eps, None).target_mm * Rational::from_i64(FEATURE_SHARE)
}

// ---------------------------------------------------------------------- T3

/// The kinds of entity a tolerance belongs to.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash, catallax_numbers::Transfer)]
pub enum EntityKind {
    /// A vertex.
    Vertex,
    /// An edge.
    Edge,
    /// A face.
    Face,
}

impl EntityKind {
    /// A stable lower-case name.
    pub fn name(self) -> &'static str {
        match self {
            Self::Vertex => "vertex",
            Self::Edge => "edge",
            Self::Face => "face",
        }
    }
}

/// Rule T3's automatic cap for imported edges and faces: 0.01 mm.
/// Source: rule T3 of the Checkpoint 2 decisions, section 4.3.
pub fn import_cap_mm() -> Rational {
    mm(1, 100)
}

/// Rule T3's automatic cap for imported vertices: 0.02 mm.
/// Source: rule T3 of the Checkpoint 2 decisions, section 4.3.
pub fn import_vertex_cap_mm() -> Rational {
    mm(2, 100)
}

/// Rule T3's largest value a user may opt in to: 0.1 mm.
/// Source: rule T3 of the Checkpoint 2 decisions, section 4.3.
pub fn import_opt_in_limit_mm() -> Rational {
    mm(1, 10)
}

/// Rule T3's cap for one imported entity. Without an opt-in it is the
/// automatic cap of the entity's kind. An opt-in raises the cap of every
/// kind to the stated value, which may not exceed 0.1 mm; an opt-in under an
/// automatic cap does not lower it.
pub fn import_cap_for(kind: EntityKind, opt_in_mm: Option<&Rational>) -> Result<Rational, Refusal> {
    let automatic = match kind {
        EntityKind::Vertex => import_vertex_cap_mm(),
        EntityKind::Edge | EntityKind::Face => import_cap_mm(),
    };
    match opt_in_mm {
        None => Ok(automatic),
        Some(value) => {
            if *value <= Rational::zero() || *value > import_opt_in_limit_mm() {
                return Err(Refusal::new(
                    "numerical.import-opt-in",
                    format!(
                        "an import tolerance opt-in must be positive and at most {} mm (rule T3); {value} mm was asked",
                        import_opt_in_limit_mm()
                    ),
                ));
            }
            Ok(automatic.max(value.clone()))
        }
    }
}

// ---------------------------------------------------------------------- T5

/// Rule T5's error share: error when `t_a + t_b > d/2`.
/// Source: rule T5 of the Checkpoint 2 decisions, section 4.3.
pub const PAIR_ERROR_DIVISOR: f64 = 2.0;

/// Rule T5 for two entities with tolerances `t_a` and `t_b` whose distance
/// was found by a search in binary64: whether they are too close. The distance
/// is known to `rounding_mm`, and within that of the limit the pair fails too.
///
/// The search finds a least distance by samples and polish, so the value it
/// finds is at least the true one.
///
/// Two entities with no tolerance are clear at any distance: the rule
/// compares tolerances, and they have none.
pub fn too_close(t_a: f64, t_b: f64, distance_mm: f64, rounding_mm: f64) -> bool {
    let sum = t_a + t_b;
    sum > 0.0 && sum > (distance_mm - rounding_mm) / PAIR_ERROR_DIVISOR
}

// ---------------------------------------------------------------------- T8

/// Rule T8, along a curve: the length over which a distance across cannot be
/// told. Two things come within `across_mm` of each other at a place. Along
/// one of them, by arc length `s` from the place, their gap grows as
/// `sine * s + (bend / 2) * s * s`: `sine` is the sine of the angle at which
/// they cross and `bend_per_mm` how fast they bend from each other. The gap
/// is known to `across_mm` only, so the two are one over the length at which
/// that growth reaches it:
///
/// ```text
/// along = 2 t / (a + sqrt(a * a + 2 k t))
/// ```
///
/// With no bend this is `t / a`, the rule for a crossing at an angle. With no
/// angle it is `sqrt(2 t / k)`, the rule for a touch. With neither the two
/// cannot be told apart anywhere and the length is infinite.
///
/// The signs of `sine` and `bend_per_mm` do not count: both are taken to
/// push the same way, which gives the shortest length.
pub fn along_mm(across_mm: f64, sine: f64, bend_per_mm: f64) -> f64 {
    if across_mm <= 0.0 {
        return 0.0;
    }
    let (a, k) = (sine.abs(), bend_per_mm.abs());
    2.0 * across_mm / (a + (a * a + 2.0 * k * across_mm).sqrt())
}

/// Rule T8 for an edge that an operation makes: whether it is no edge. Its two
/// ends cannot be told apart where it is no longer than the lengths of
/// [`along_mm`] at its two ends together.
pub fn no_edge(length_mm: f64, ends_mm: [f64; 2]) -> bool {
    length_mm <= ends_mm[0] + ends_mm[1]
}

#[cfg(test)]
mod tests {
    use super::*;

    fn q(text: &str) -> Rational {
        Rational::parse(text).expect("number")
    }

    #[test]
    fn t1_floor_is_the_larger_of_its_two_terms() {
        assert_eq!(floor_mm(&q("0")), q("0.0000001"));
        assert_eq!(floor_mm(&q("10000")), q("0.0000001"));
        assert_eq!(floor_mm(&q("30000")), q("0.0000003"));
        // About 1e-5 mm at 1 km, as the decisions say.
        assert_eq!(floor_mm(&q("1000000")), q("0.00001"));
    }

    #[test]
    fn t2_target_and_cap_follow_the_floor() {
        let at_ten_metres = own_fitted(&floor_mm(&q("10000")), None);
        assert_eq!(at_ten_metres.target_mm, q("0.000001"));
        assert_eq!(at_ten_metres.cap_mm, q("0.00001"));
        let at_a_kilometre = own_fitted(&floor_mm(&q("1000000")), None);
        assert_eq!(at_a_kilometre.target_mm, q("0.0001"));
        assert_eq!(at_a_kilometre.cap_mm, q("0.001"));
        // A feature of 1e-5 mm tightens the target to its hundredth, but not
        // under the floor; the cap stays.
        let eps = floor_mm(&q("100"));
        let near = own_fitted(&eps, Some(&q("0.00005")));
        assert_eq!(near.target_mm, q("0.0000005"));
        assert_eq!(near.cap_mm, q("0.00001"));
        assert_eq!(own_fitted(&eps, Some(&q("0.000001"))).target_mm, eps);
        // A feature larger than 100 times the target does not tighten it.
        assert_eq!(fitted_feature_reach_mm(&eps), q("0.0001"));
        assert_eq!(
            own_fitted(&eps, Some(&q("0.0001"))).target_mm,
            q("0.000001")
        );
    }

    #[test]
    fn t3_caps_and_opt_in() {
        assert_eq!(import_cap_for(EntityKind::Edge, None).unwrap(), q("0.01"));
        assert_eq!(import_cap_for(EntityKind::Face, None).unwrap(), q("0.01"));
        assert_eq!(import_cap_for(EntityKind::Vertex, None).unwrap(), q("0.02"));
        let opt = q("0.1");
        assert_eq!(import_cap_for(EntityKind::Edge, Some(&opt)).unwrap(), opt);
        assert_eq!(
            import_cap_for(EntityKind::Vertex, Some(&q("0.015"))).unwrap(),
            q("0.02")
        );
        assert_eq!(
            import_cap_for(EntityKind::Edge, Some(&q("0.11")))
                .unwrap_err()
                .code,
            "numerical.import-opt-in"
        );
    }

    #[test]
    fn t5_thresholds() {
        // t_a + t_b = 0.75: clear at d = 1.5 and too close just under it.
        assert!(!too_close(0.25, 0.5, 1.5, 0.0));
        assert!(too_close(0.25, 0.5, 1.49, 0.0));
        // A measured distance is known to its rounding.
        assert!(too_close(0.25, 0.5, 1.5, 0.01));
        assert!(!too_close(0.25, 0.5, 1.52, 0.01));
        // Two exact entities have no tolerance to compare.
        assert!(!too_close(0.0, 0.0, 0.001, 0.01));
    }

    #[test]
    fn t8_lengths_along() {
        let near = |found: f64, expected: f64| (found - expected).abs() <= 1e-12 * expected;
        // A crossing at an angle: t / a.
        assert_eq!(along_mm(2e-6, 1.0, 0.0), 2e-6);
        assert_eq!(along_mm(2e-6, 0.5, 0.0), 4e-6);
        // A touch: sqrt(2 t / k). A curve fitted to 2e-6 mm beside a radius of 4 mm.
        assert!(near(
            along_mm(2e-6, 0.0, 0.25),
            (2.0 * 2e-6 / 0.25_f64).sqrt()
        ));
        assert!(near(along_mm(2e-6, 0.0, 0.25), 4e-3));
        // Two rods of radius 5 that touch, known to 5e-8 mm.
        assert!(near(along_mm(5e-8, 0.0, 0.4), 5e-4));
        // Between the two: a = 1e-3 and k = 0.25 give 4e-6 / ((1 + sqrt 2) 1e-3).
        assert!(near(
            along_mm(2e-6, 1e-3, 0.25),
            4e-6 / ((1.0 + 2.0_f64.sqrt()) * 1e-3)
        ));
        // The length solves a s + (k / 2) s s = t.
        for (t, a, k) in [(2e-6, 0.3, 0.25), (1e-7, 1e-4, 2.0), (1e-9, 0.9, 1e-3)] {
            let s = along_mm(t, a, k);
            assert!(near(a * s + 0.5 * k * s * s, t));
        }
        // Signs do not count, a distance of nothing has no length, and two
        // things that neither cross nor bend apart are one everywhere.
        assert_eq!(along_mm(2e-6, -0.5, 0.0), 4e-6);
        assert_eq!(along_mm(2e-6, 0.0, -0.25), along_mm(2e-6, 0.0, 0.25));
        assert_eq!(along_mm(0.0, 0.0, 0.0), 0.0);
        assert_eq!(along_mm(2e-6, 0.0, 0.0), f64::INFINITY);
        // An edge of 5e-6 mm between two touches that each reach 2.83e-6 mm is none.
        let reach = along_mm(1e-12, 0.0, 0.25);
        assert!(near(reach, 8.0_f64.sqrt() * 1e-6));
        assert!(no_edge(5e-6, [reach, reach]));
        assert!(!no_edge(6e-6, [reach, reach]));
    }
}
